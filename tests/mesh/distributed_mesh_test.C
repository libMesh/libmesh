// libmesh includes
#include <libmesh/boundary_info.h>
#include <libmesh/distributed_mesh.h>
#include <libmesh/elem.h>
#include <libmesh/mesh_communication.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/partitioner.h>
#include <libmesh/remote_elem.h>
#include <libmesh/utility.h>

// cppunit includes
#include "test_comm.h"
#include "libmesh_cppunit.h"

// C++ includes
#include <regex>

using namespace libMesh;


/**
 * Assigns the four element columns of a 4x4 unit square to
 * processors: the left column to the last processor, the next column
 * to processor 0 and the two right columns to processor 1.
 * Lower-dimensional elements go to a chosen processor.
 */
class ColumnPartitioner : public Partitioner
{
public:
  ColumnPartitioner (processor_id_type lower_dim_pid) : _lower_dim_pid(lower_dim_pid) {}

  std::unique_ptr<Partitioner> clone () const override
  { return std::make_unique<ColumnPartitioner>(*this); }

protected:
  void _do_partition (MeshBase & mesh, const unsigned int n) override;

private:
  /// The processor, modulo the number of partitions, that gets the
  /// lower-dimensional elements
  processor_id_type _lower_dim_pid;
};


void ColumnPartitioner::_do_partition (MeshBase & mesh, const unsigned int n)
{
  for (auto & elem : mesh.active_element_ptr_range())
    if (elem->dim() < 2)
      elem->processor_id() = _lower_dim_pid % n;
    else
      {
        const auto column = static_cast<unsigned int>(elem->vertex_average()(0) * 4);
        elem->processor_id() = (column == 0) ? n - 1 : (column == 1) ? 0 : 1 % n;
      }
}


namespace
{
// Builds a serial 4x4 unit square with EDGE2 elements on its left
// side, which link to the elements of the left column as their
// interior parents.  The edge elements go to processor 0 and their
// interior parents to the last processor.  Renumbering numbers each
// processor's elements in turn, so the edge elements get smaller ids
// than their interior parents.
void build_mesh_with_lower_dim_elems (DistributedMesh & mesh)
{
  mesh.allow_remote_element_removal(false);
  MeshTools::Generation::build_square (mesh, 4, 4, 0., 1., 0., 1., QUAD4);

  std::vector<std::pair<Elem *, unsigned int>> sides;
  for (Elem * elem : mesh.element_ptr_range())
    for (auto s : elem->side_index_range())
      if (mesh.get_boundary_info().has_boundary_id(elem, s, 3))
        sides.emplace_back(elem, s);

  dof_id_type next_id = mesh.max_elem_id();
#ifdef LIBMESH_ENABLE_UNIQUE_ID
  unique_id_type next_unique_id = mesh.parallel_max_unique_id();
#endif
  for (auto [elem, s] : sides)
    {
      auto edge = elem->build_side_ptr(s);
      edge->set_interior_parent(elem);
      edge->subdomain_id() = 1;
      edge->set_id(next_id++);
#ifdef LIBMESH_ENABLE_UNIQUE_ID
      edge->set_unique_id(next_unique_id++);
#endif
      mesh.add_elem(std::move(edge));
    }

  mesh.partitioner() = std::make_unique<ColumnPartitioner>(0);
  mesh.prepare_for_use();
}

// Checks that every lower-dimensional element in elems links to an
// interior parent which holds its nodes
template <typename ElemRange>
void check_interior_parents (const ElemRange & elems)
{
  for (const Elem * elem : elems)
    if (elem->dim() < 2)
      {
        const Elem * ip = elem->interior_parent();
        CPPUNIT_ASSERT(ip);
        CPPUNIT_ASSERT(ip != remote_elem);
        for (const Node & node : elem->node_ref_range())
          CPPUNIT_ASSERT(ip->get_node_index(&node) != invalid_uint);
      }
}
}


class DistributedMeshTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( DistributedMeshTest );

  CPPUNIT_TEST( testRemoteElemError );
  CPPUNIT_TEST( testCopyConstructorUnsynchedIdCounts );
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testInteriorParentsRedistribute );
  CPPUNIT_TEST( testInteriorParentsAllgather );
  CPPUNIT_TEST( testInteriorParentsBroadcast );
#endif

  CPPUNIT_TEST_SUITE_END();

private:

public:
  void setUp()
  {}

  void tearDown()
  {}

  void testRemoteElemError()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);

    // Build enough elements to be sure some will be remote on 2
    // processors
    MeshTools::Generation::build_line(mesh, 10, EDGE2);

#ifdef LIBMESH_ENABLE_EXCEPTIONS
    if (mesh.n_processors() > 1)
      {
        // We only expect a throw if we can get to a remote_elem to
        // throw from, which can't happen if we're on 11+ procs
        bool threw_expected_error = true;
        try
        {
          for (const auto & elem : mesh.element_ptr_range())
            {
              threw_expected_error = false;
              for (const Elem * neigh : elem->neighbor_ptr_range())
                if (neigh && neigh->n_sides() != 2) // this should throw if not 2
                  CPPUNIT_ASSERT(false);
            }
        }
        catch (libMesh::LogicError & e)
        {
          std::regex msg_regex("merely a shim");
          CPPUNIT_ASSERT(std::regex_search(e.what(), msg_regex));
          threw_expected_error = true;
        }

        CPPUNIT_ASSERT(threw_expected_error);
      }
#endif // LIBMESH_ENABLE_EXCEPTIONS
  }

  void testCopyConstructorUnsynchedIdCounts()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);
    MeshTools::Generation::build_line(mesh, 10, EDGE2);

    CPPUNIT_ASSERT(mesh.preparation().has_synched_id_counts);

    mesh.unset_has_synched_id_counts();
    CPPUNIT_ASSERT(!mesh.preparation().has_synched_id_counts);

    DistributedMesh mesh_copy(mesh);
    CPPUNIT_ASSERT(!mesh_copy.preparation().has_synched_id_counts);
  }

  void testInteriorParentsRedistribute()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);
    build_mesh_with_lower_dim_elems(mesh);
    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    // Move the edge elements to processor 1.  On three or more
    // processors it holds neither them nor their interior parents, so
    // processor 0 sends both.
    mesh.partitioner() = std::make_unique<ColumnPartitioner>(1);
    mesh.partition();
    mesh.delete_remote_elements();

    check_interior_parents(mesh.local_element_ptr_range());
  }

  void testInteriorParentsAllgather()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);
    build_mesh_with_lower_dim_elems(mesh);
    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    mesh.allgather();

    check_interior_parents(mesh.element_ptr_range());
  }

  void testInteriorParentsBroadcast()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);
    build_mesh_with_lower_dim_elems(mesh);

    MeshCommunication().broadcast(mesh);

    check_interior_parents(mesh.element_ptr_range());
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION( DistributedMeshTest );
