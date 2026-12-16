
// If we don't have ParMETIS this should fall back on Metis or SFC or
// Linear so we'll test heedless of configuration
#include <libmesh/parmetis_partitioner.h>
#include <libmesh/boundary_info.h>
#include <libmesh/int_range.h>
#include <libmesh/parallel.h>

#include "partitioner_test.h"

#include <set>
#include <tuple>

INSTANTIATE_PARTITIONER_TEST(ParmetisPartitioner,ReplicatedMesh);
INSTANTIATE_PARTITIONER_TEST(ParmetisPartitioner,DistributedMesh);

/**
 * Exposes the dual graph that Partitioner::build_graph() builds
 */
class DualGraphPartitioner : public ParmetisPartitioner
{
public:
  /**
   * \returns Every link of the dual graph, as a pair of global
   * indices, gathered on every processor
   */
  std::set<std::pair<dof_id_type, dof_id_type>> links (const MeshBase & mesh);
};

std::set<std::pair<dof_id_type, dof_id_type>>
DualGraphPartitioner::links (const MeshBase & mesh)
{
  this->Partitioner::build_graph(mesh);

  dof_id_type first_local_elem = 0;
  for (auto pid : make_range(mesh.processor_id()))
    first_local_elem += _n_active_elem_on_proc[pid];

  std::vector<std::pair<dof_id_type, dof_id_type>> local_links;
  for (auto i : index_range(_dual_graph))
    for (auto j : _dual_graph[i])
      local_links.emplace_back(first_local_elem + i, j);
  mesh.comm().allgather(local_links, /*identical_buffer_sizes=*/false);

  return {local_links.begin(), local_links.end()};
}

class ParmetisPartitionerGraphTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE( ParmetisPartitionerGraphTest );

#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testBoundaryElementLinks );
#endif

  CPPUNIT_TEST_SUITE_END();

  // ParMETIS needs a symmetric dual graph.  A boundary element and
  // an interior element it touches must be linked in both directions
  // even when they have different owners and only one of the owners
  // sees both elements.
  void testBoundaryElementLinks()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square (mesh, 4, 4, 0., 1., 0., 1., QUAD4);

    const processor_id_type n_proc = mesh.n_processors();

    // Processor 0 owns the interior elements left of x = 0.5 and
    // processor 1 the others
    for (Elem * elem : mesh.element_ptr_range())
      elem->processor_id() = (elem->vertex_average()(0) < 0.5) ? 0 : 1 % n_proc;

    // Add EDGE2 boundary elements on the left boundary, owned by
    // processor 1, and on the line x = 0.5, owned alternately by
    // processors 1 and 2.  Processor 0 sees none of them.  Processor 1
    // ghosts the boundary elements of processor 2 next to its own and
    // sees both of their interior neighbors, while processor 2 sees
    // only their interior parents, left of x = 0.5.
    std::vector<std::tuple<Elem *, unsigned int, processor_id_type>> sides;
    unsigned int n_interface_sides = 0;
    for (Elem * elem : mesh.element_ptr_range())
      for (auto s : elem->side_index_range())
        {
          const Elem * neighbor = elem->neighbor_ptr(s);
          if (!neighbor && mesh.get_boundary_info().has_boundary_id(elem, s, 3))
            sides.emplace_back(elem, s, 1 % n_proc);
          else if (neighbor && elem->vertex_average()(0) < 0.5 &&
                   neighbor->vertex_average()(0) > 0.5)
            sides.emplace_back(elem, s, (1 + n_interface_sides++ % 2) % n_proc);
        }

    dof_id_type next_id = mesh.max_elem_id();
#ifdef LIBMESH_ENABLE_UNIQUE_ID
    unique_id_type next_unique_id = mesh.parallel_max_unique_id();
#endif
    for (auto [elem, s, pid] : sides)
      {
        auto edge = elem->build_side_ptr(s);
        edge->set_interior_parent(elem);
        edge->subdomain_id() = 1;
        edge->set_id(next_id++);
#ifdef LIBMESH_ENABLE_UNIQUE_ID
        edge->set_unique_id(next_unique_id++);
#endif
        edge->processor_id() = pid;
        mesh.add_elem(std::move(edge));
      }

    Partitioner::set_node_processor_ids(mesh);
    mesh.skip_partitioning(true);
    mesh.prepare_for_use();
    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    DualGraphPartitioner partitioner;
    const auto links = partitioner.links(mesh);
    for (const auto & [i, j] : links)
      CPPUNIT_ASSERT(links.count(std::make_pair(j, i)));
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION( ParmetisPartitionerGraphTest );
