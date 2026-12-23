#include "libmesh/boundary_info.h"
#include "libmesh/cell_c0polyhedron.h"
#include "libmesh/checkpoint_io.h"
#include "libmesh/disjoint_neighbor_boundary.h"
#include "libmesh/distributed_mesh.h"
#include "libmesh/face_c0polygon.h"
#include "libmesh/int_range.h"
#include "libmesh/mesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"
#include "libmesh/parallel.h"
#include "libmesh/partitioner.h"
#include "libmesh/periodic_boundaries.h"
#include "libmesh/periodic_boundary_base.h"
#include "libmesh/replicated_mesh.h"
#include "libmesh/utility.h"

#include "test_comm.h"
#include "libmesh_cppunit.h"

#include <regex>


using namespace libMesh;

class CheckpointIOTest : public CppUnit::TestCase {
  /**
   * This test verifies that we can write files with the CheckpointIO object.
   */
public:
  LIBMESH_CPPUNIT_TEST_SUITE( CheckpointIOTest );

#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testAsciiDistRepSplitter );
  CPPUNIT_TEST( testBinaryDistRepSplitter );
  CPPUNIT_TEST( testAsciiRepDistSplitter );
  CPPUNIT_TEST( testBinaryRepDistSplitter );
  CPPUNIT_TEST( testAsciiRepRepSplitter );
  CPPUNIT_TEST( testBinaryRepRepSplitter );
  CPPUNIT_TEST( testAsciiDistDistSplitter );
  CPPUNIT_TEST( testBinaryDistDistSplitter );
  CPPUNIT_TEST( testAsciiC0Polygon );
  CPPUNIT_TEST( testBinaryC0Polygon );
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testAsciiC0Polyhedron );
  CPPUNIT_TEST( testBinaryC0Polyhedron );
#endif
  CPPUNIT_TEST( testMissingSplitError );
#ifdef LIBMESH_ENABLE_PERIODIC
  CPPUNIT_TEST( testAsciiDisjointNeighborPairs );
  CPPUNIT_TEST( testBinaryDisjointNeighborPairs );
  CPPUNIT_TEST( testAsciiDisjointNeighborKeys );
  CPPUNIT_TEST( testBinaryDisjointNeighborKeys );
  CPPUNIT_TEST( testDisjointNeighborPairsVersion17 );
#endif
#endif

  CPPUNIT_TEST_SUITE_END();

protected:

public:
  void setUp()
  {
  }

  void tearDown()
  {
  }

  // Test that we can write multiple checkpoint files from a single processor.
  template <typename MeshA, typename MeshB>
  void testSplitter(bool binary, bool using_distmesh, bool skip_partition = false)
  {
    // The CheckpointIO-based splitter requires XDR.
#ifdef LIBMESH_HAVE_XDR

    // In this test, we partition the mesh into n_procs parts.  Don't
    // try to partition a DistributedMesh into more parts than we have
    // processors, though.
    const unsigned int n_procs = using_distmesh ?
      std::min(static_cast<processor_id_type>(2), TestCommWorld->size()) :
      2;

    // The number of elements in the original mesh.  For verification
    // later.
    dof_id_type original_n_elem = 0;

    const std::string filename =
      std::string("checkpoint_splitter.cp") + (binary ? "r" : "a");

    {
      MeshA mesh(*TestCommWorld);

      MeshTools::Generation::build_square(mesh,
                                          4,  4,
                                          0., 1.,
                                          0., 1.,
                                          QUAD4);

      // Store the number of elements that were in the original mesh.
      original_n_elem = mesh.n_elem();

      // Partition the mesh into n_procs pieces
      mesh.partition(n_procs);

      // Write out checkpoint files for each piece.  Since on a
      // ReplicatedMesh we might have more pieces than we do
      // processors, some processors may have to write out more than
      // one piece.
      CheckpointIO cpr(mesh);
      cpr.current_processor_ids().clear();
      for (processor_id_type pid = mesh.processor_id(); pid < n_procs; pid += mesh.n_processors())
        cpr.current_processor_ids().push_back(pid);
      cpr.current_n_processors() = n_procs;
      cpr.binary() = binary;
      cpr.parallel() = true;
      cpr.write(filename);
    }

    TestCommWorld->barrier();

    // Test that we can read in the files we wrote and sum up to the
    // same total number of elements.
    {
      MeshB mesh(*TestCommWorld);
      if (skip_partition)
        mesh.skip_partitioning(true);

      CheckpointIO cpr(mesh);
      cpr.current_n_processors() = n_procs;
      cpr.binary() = binary;
      cpr.read(filename);

      // If we decided to skip partitioning, then we shouldn't be
      // waiting for a partition() call to get our n_partitions()
      // cache in order
      if (skip_partition)
        CPPUNIT_ASSERT_EQUAL(mesh.n_partitions(), n_procs);

      std::size_t read_in_elements = 0;

      for (unsigned pid=mesh.processor_id(); pid<n_procs; pid += mesh.n_processors())
        {
          read_in_elements += std::distance(mesh.pid_elements_begin(pid),
                                            mesh.pid_elements_end(pid));
        }
      mesh.comm().sum(read_in_elements);

      // Verify that we read in exactly as many elements as we started with.
      CPPUNIT_ASSERT_EQUAL(static_cast<dof_id_type>(read_in_elements), original_n_elem);
    }
#endif // LIBMESH_HAVE_XDR
  }

  void testC0PolygonCheckpoint(bool binary)
  {
#ifdef LIBMESH_HAVE_XDR
    // Parallel element packing does not yet support runtime topology,
    // so exercise serial CheckpointIO independently on rank 0.
    if (TestCommWorld->rank() != 0)
      return;

    Parallel::Communicator comm_self;
    const std::string filename =
      std::string("checkpoint_c0polygon.cp") + (binary ? "r" : "a");
    const std::vector<Point> points =
      {{0., 0.}, {1., 0.}, {1.5, 0.5}, {1., 1.}, {0., 1.}};

    {
      Mesh mesh(comm_self, 2);
      mesh.allow_renumbering(false);

      auto polygon =
        std::make_unique<C0Polygon>(cast_int<unsigned int>(points.size()));
      polygon->set_id() = 0;
      for (auto n : index_range(points))
        polygon->set_node(n, mesh.add_point(points[n], n));

      mesh.add_elem(std::move(polygon));
      mesh.prepare_for_use();

      CheckpointIO checkpoint(mesh, binary);
      checkpoint.write(filename);
    }

    {
      Mesh mesh(comm_self);
      CheckpointIO checkpoint(mesh, binary);
      checkpoint.read(filename);

      CPPUNIT_ASSERT_EQUAL(dof_id_type(1), mesh.n_elem());
      CPPUNIT_ASSERT_EQUAL(dof_id_type(5), mesh.n_nodes());
      CPPUNIT_ASSERT_EQUAL(2u, static_cast<unsigned int>(mesh.mesh_dimension()));

      const Elem * elem = mesh.query_elem_ptr(0);
      bool found_elem = elem;
      mesh.comm().max(found_elem);
      CPPUNIT_ASSERT(found_elem);

      if (elem)
        {
          CPPUNIT_ASSERT_EQUAL(C0POLYGON, elem->type());
          CPPUNIT_ASSERT_EQUAL(5u, elem->n_nodes());
          CPPUNIT_ASSERT_EQUAL(5u, elem->n_vertices());
          CPPUNIT_ASSERT_EQUAL(5u, elem->n_sides());
          CPPUNIT_ASSERT_EQUAL(5u, elem->n_edges());

          for (auto n : index_range(points))
            {
              CPPUNIT_ASSERT_EQUAL(cast_int<dof_id_type>(n), elem->node_id(n));
              CPPUNIT_ASSERT_EQUAL(points[n], elem->point(n));

              const auto side_nodes = elem->nodes_on_side(n);
              CPPUNIT_ASSERT_EQUAL(std::size_t(2), side_nodes.size());
              CPPUNIT_ASSERT_EQUAL(cast_int<unsigned int>(n), side_nodes[0]);
              CPPUNIT_ASSERT_EQUAL
                (cast_int<unsigned int>((n + 1) % points.size()), side_nodes[1]);
            }
        }
    }

    CheckpointIO::cleanup(filename, 1);
#endif // LIBMESH_HAVE_XDR
  }

#if LIBMESH_DIM > 2
  void testC0PolyhedronCheckpoint(bool binary)
  {
#ifdef LIBMESH_HAVE_XDR
    // Parallel element packing does not yet support runtime topology,
    // so exercise serial CheckpointIO independently on rank 0.
    if (TestCommWorld->rank() != 0)
      return;

    Parallel::Communicator comm_self;
    const std::string filename =
      std::string("checkpoint_c0polyhedron.cp") + (binary ? "r" : "a");
    const std::vector<Point> points =
      {{0., -2., 0.}, {-1., -1., 0.}, {-1., 1., 0.},
       {0., 2., 0.}, {1., 1., 0.}, {1., -1., 0.},
       {0., -2., 1.}, {-1., -1., 1.}, {-1., 1., 1.},
       {0., 2., 1.}, {1., 1., 1.}, {1., -1., 1.}};
    const std::vector<std::vector<unsigned int>> nodes_on_sides =
      {{0, 1, 2, 3, 4, 5},
       {0, 1, 7, 6},
       {1, 2, 8, 7},
       {2, 3, 9, 8},
       {3, 4, 10, 9},
       {4, 5, 11, 10},
       {5, 0, 6, 11},
       {6, 7, 8, 9, 10, 11}};

    {
      Mesh mesh(comm_self, 3);
      mesh.allow_renumbering(false);
      for (auto n : index_range(points))
        mesh.add_point(points[n], n);

      std::vector<std::shared_ptr<Polygon>> sides(nodes_on_sides.size());
      for (auto s : index_range(nodes_on_sides))
        {
          const auto & side_nodes = nodes_on_sides[s];
          auto side =
            std::make_shared<C0Polygon>
              (cast_int<unsigned int>(side_nodes.size()));
          for (auto n : index_range(side_nodes))
            side->set_node(n, mesh.node_ptr(side_nodes[n]));
          sides[s] = std::move(side);
        }

      std::unique_ptr<Node> mid_elem_node;
      auto polyhedron =
        std::make_unique<C0Polyhedron>(sides, mid_elem_node);
      CPPUNIT_ASSERT(mid_elem_node);

      // Explicit id so DistributedMesh matches ReplicatedMesh
      mid_elem_node->set_id(points.size());

      mesh.add_node(std::move(mid_elem_node));
      polyhedron->set_id() = 0;
      mesh.add_elem(std::move(polyhedron));
      mesh.prepare_for_use();

      CheckpointIO checkpoint(mesh, binary);
      checkpoint.write(filename);
    }

    {
      Mesh mesh(comm_self);
      CheckpointIO checkpoint(mesh, binary);
      checkpoint.read(filename);

      CPPUNIT_ASSERT_EQUAL(dof_id_type(1), mesh.n_elem());
      CPPUNIT_ASSERT_EQUAL(dof_id_type(13), mesh.n_nodes());
      CPPUNIT_ASSERT_EQUAL(3u, static_cast<unsigned int>(mesh.mesh_dimension()));

      const Elem * elem = mesh.query_elem_ptr(0);
      bool found_elem = elem;
      mesh.comm().max(found_elem);
      CPPUNIT_ASSERT(found_elem);

      if (elem)
        {
          CPPUNIT_ASSERT_EQUAL(C0POLYHEDRON, elem->type());
          CPPUNIT_ASSERT_EQUAL(12u, elem->n_vertices());
          CPPUNIT_ASSERT_EQUAL(13u, elem->n_nodes());
          CPPUNIT_ASSERT_EQUAL(8u, elem->n_sides());
          CPPUNIT_ASSERT_EQUAL(18u, elem->n_edges());
          CPPUNIT_ASSERT_EQUAL(dof_id_type(12),
                               elem->node_id(elem->n_vertices()));

          for (auto s : index_range(nodes_on_sides))
            {
              const auto side_nodes = elem->nodes_on_side(s);
              CPPUNIT_ASSERT_EQUAL(nodes_on_sides[s].size(), side_nodes.size());
              for (auto n : index_range(side_nodes))
                CPPUNIT_ASSERT_EQUAL
                  (cast_int<dof_id_type>(nodes_on_sides[s][n]),
                   elem->node_id(side_nodes[n]));
            }
        }
    }

    CheckpointIO::cleanup(filename, 1);
#endif // LIBMESH_HAVE_XDR
  }
#endif

  // Test that a read() for a split count with no matching split (and no
  // serial fallback) reports the split counts that do exist, per #4560.
  void testMissingSplitError()
  {
    LOG_UNIT_TEST;

#ifdef LIBMESH_HAVE_XDR
#ifdef LIBMESH_ENABLE_EXCEPTIONS
    // The error message we're checking only depends on the checkpoint
    // directory's contents, so there's no need to exercise this on more
    // than one rank.
    if (TestCommWorld->rank() != 0)
      return;

    Parallel::Communicator comm_self;
    const std::string filename = "checkpoint_missing_split.cpa";
    const processor_id_type n_procs = 2;

    {
      ReplicatedMesh mesh(comm_self);
      MeshTools::Generation::build_square(mesh, 2, 2, 0., 1., 0., 1., QUAD4);
      mesh.partition(n_procs);

      CheckpointIO cpr(mesh);
      cpr.current_processor_ids().clear();
      for (processor_id_type pid = 0; pid < n_procs; pid++)
        cpr.current_processor_ids().push_back(pid);
      cpr.current_n_processors() = n_procs;
      cpr.parallel() = true;
      cpr.write(filename);
    }

    {
      // Ask for a split count for which neither that split nor the
      // serial fallback exists; only the split for n_procs does.
      ReplicatedMesh mesh(comm_self);
      CheckpointIO cpr(mesh);
      cpr.current_n_processors() = n_procs + 1;

      bool threw_desired_exception = false;
      try {
        cpr.read(filename);
      }
      catch (libMesh::LogicError & e) {
        std::regex msg_regex("Splits that do exist in '" + filename + "': " +
                             std::to_string(n_procs) + "\\.");
        CPPUNIT_ASSERT(std::regex_search(e.what(), msg_regex));
        threw_desired_exception = true;
      }
      CPPUNIT_ASSERT(threw_desired_exception);
    }

    CheckpointIO::cleanup(filename, n_procs);
#endif
#endif
  }

  void testAsciiDistRepSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<DistributedMesh, ReplicatedMesh>(false, true);
  }

  void testBinaryDistRepSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<DistributedMesh, ReplicatedMesh>(true, true);
  }

  void testAsciiRepDistSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<ReplicatedMesh, DistributedMesh>(false, true);
  }

  void testBinaryRepDistSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<ReplicatedMesh, DistributedMesh>(true, true);
  }

  void testAsciiRepRepSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<ReplicatedMesh, ReplicatedMesh>(false, false);
  }

  void testBinaryRepRepSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<ReplicatedMesh, ReplicatedMesh>(true, false);
  }

  void testAsciiDistDistSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<DistributedMesh, DistributedMesh>(false, true);
  }

  void testBinaryDistDistSplitter()
  {
    LOG_UNIT_TEST;

    testSplitter<DistributedMesh, DistributedMesh>(true, true);
  }

#ifdef LIBMESH_ENABLE_PERIODIC
  // Test that disjoint neighbor boundary pairs survive a checkpoint
  // round trip, so neighbors across a split interface are restored.
  // The neighbors must also survive opening the interface and
  // gathering the mesh, with node keys set explicitly or from positions.
  template <typename MeshType = Mesh>
  void testDisjointNeighborPairsCheckpoint(bool binary, bool node_keys = false,
                                           const std::string & version = "")
  {
#ifdef LIBMESH_HAVE_XDR
    const std::string filename =
      std::string(node_keys ? "checkpoint_disjoint_keys.cp" : "checkpoint_disjoint_pairs.cp") +
      (binary ? "r" : "a");
    const boundary_id_type left_id = 5, right_id = 6;
    const RealVectorValue translation(0.25, 0.);
    processor_id_type n_splits = 1;

    {
      // Two unit quads whose facing sides share coordinates but not
      // nodes; only the disjoint pair makes them neighbors.
      MeshType mesh(*TestCommWorld, 2);
      mesh.allow_renumbering(false);

      for (auto i : make_range(2))
        {
          const Real x0 = 1.25 * i;
          const dof_id_type n0 = 4 * i;
          mesh.add_point(Point(x0, 0.), n0);
          mesh.add_point(Point(x0 + 1, 0.), n0 + 1);
          mesh.add_point(Point(x0 + 1, 1.), n0 + 2);
          mesh.add_point(Point(x0, 1.), n0 + 3);

          Elem * elem = mesh.add_elem(Elem::build_with_id(QUAD4, i));
          for (auto n : make_range(4))
            elem->set_node(n, mesh.node_ptr(n0 + n));
        }

      BoundaryInfo & boundary_info = mesh.get_boundary_info();
      boundary_info.add_side(mesh.elem_ptr(0), 1, left_id);
      boundary_info.add_side(mesh.elem_ptr(1), 3, right_id);

      // Give the facing vertices of the two quads shared keys
      if (node_keys)
        {
          mesh.add_disjoint_neighbor_boundary_pairs(left_id, right_id);
          for (const auto & [left, right] : {std::make_pair(1, 4), std::make_pair(2, 7)})
            {
              mesh.set_disjoint_neighbor_node_key(mesh.node_ref(left), left);
              mesh.set_disjoint_neighbor_node_key(mesh.node_ref(right), left);
            }
        }
      else
        mesh.add_disjoint_neighbor_boundary_pairs(left_id, right_id, translation);

      mesh.prepare_for_use();

      n_splits = mesh.is_serial() ? 1 : mesh.n_processors();
      CheckpointIO checkpoint(mesh, binary);
      if (!version.empty())
        checkpoint.version() = version;
      checkpoint.write(filename);
    }

    {
      MeshType mesh(*TestCommWorld);
      mesh.allow_renumbering(false);

      // A stale pair on the mesh being read into must not survive
      const boundary_id_type stale_id = 7;
      mesh.add_disjoint_neighbor_boundary_pairs(left_id, stale_id, RealVectorValue(1., 0.));

      CheckpointIO checkpoint(mesh, binary);
      checkpoint.read(filename);
      mesh.prepare_for_use();

      const PeriodicBoundaries * db = mesh.get_disjoint_neighbor_boundary_pairs();
      CPPUNIT_ASSERT(db);
      CPPUNIT_ASSERT_EQUAL(std::size_t(2), db->size());
      CPPUNIT_ASSERT_EQUAL(right_id, libmesh_map_find(*db, left_id)->pairedboundary);
      CPPUNIT_ASSERT_EQUAL(left_id, libmesh_map_find(*db, right_id)->pairedboundary);
      // A pair matched only by keys stores no translation
      const PeriodicBoundaryBase & pb = *libmesh_map_find(*db, left_id);
      if (node_keys)
        CPPUNIT_ASSERT(dynamic_cast<const DisjointNeighborBoundary *>(&pb));
      else
        LIBMESH_ASSERT_FP_EQUAL
          (0., (pb.get_corresponding_pos(Point(0)) - translation).norm(),
           TOLERANCE*TOLERANCE);

      if (const Elem * elem = mesh.query_elem_ptr(0))
        {
          CPPUNIT_ASSERT(elem->neighbor_ptr(1));
          CPPUNIT_ASSERT_EQUAL(dof_id_type(1), elem->neighbor_ptr(1)->id());
        }
      if (const Elem * elem = mesh.query_elem_ptr(1))
        {
          CPPUNIT_ASSERT(elem->neighbor_ptr(3));
          CPPUNIT_ASSERT_EQUAL(dof_id_type(0), elem->neighbor_ptr(3)->id());
        }

      CPPUNIT_ASSERT(mesh.has_disjoint_neighbor_node_keys());

      // Move the right quad. Matching by keys must give the same
      // neighbors after the move.
      for (auto & node : mesh.node_ptr_range())
        if ((*node)(0) > 1.1)
          (*node)(0) += 0.5;

      // allgather() also calls find_neighbors(), but on the gathered
      // mesh. This call matches on the distributed mesh, where a
      // disjoint neighbor may be remote.
      mesh.find_neighbors();

      // Gather the mesh, as Exodus output of a distributed mesh does (although
      // just on rank 0)
      mesh.allgather();

      const Elem & left = mesh.elem_ref(0);
      const Elem & right = mesh.elem_ref(1);
      CPPUNIT_ASSERT_EQUAL(&right, left.neighbor_ptr(1));
      CPPUNIT_ASSERT_EQUAL(&left, right.neighbor_ptr(3));
    }

    TestCommWorld->barrier();
    if (TestCommWorld->rank() == 0)
      CheckpointIO::cleanup(filename, n_splits);
#endif // LIBMESH_HAVE_XDR
  }

  void testAsciiDisjointNeighborPairs()
  {
    LOG_UNIT_TEST;

    testDisjointNeighborPairsCheckpoint(false);
  }

  void testBinaryDisjointNeighborPairs()
  {
    LOG_UNIT_TEST;

    testDisjointNeighborPairsCheckpoint(true);
  }

  void testAsciiDisjointNeighborKeys()
  {
    LOG_UNIT_TEST;

    testDisjointNeighborPairsCheckpoint<DistributedMesh>(/*binary=*/false, /*node_keys=*/true);
  }

  void testBinaryDisjointNeighborKeys()
  {
    LOG_UNIT_TEST;

    testDisjointNeighborPairsCheckpoint<DistributedMesh>(/*binary=*/true, /*node_keys=*/true);
  }

  // Version 1.7 files store a translation for every pair
  void testDisjointNeighborPairsVersion17()
  {
    LOG_UNIT_TEST;

    testDisjointNeighborPairsCheckpoint(/*binary=*/false, /*node_keys=*/false, "checkpoint-1.7");
  }
#endif // LIBMESH_ENABLE_PERIODIC

  void testAsciiC0Polygon()
  {
    LOG_UNIT_TEST;

    testC0PolygonCheckpoint(false);
  }

  void testBinaryC0Polygon()
  {
    LOG_UNIT_TEST;

    testC0PolygonCheckpoint(true);
  }

#if LIBMESH_DIM > 2
  void testAsciiC0Polyhedron()
  {
    LOG_UNIT_TEST;

    testC0PolyhedronCheckpoint(false);
  }

  void testBinaryC0Polyhedron()
  {
    LOG_UNIT_TEST;

    testC0PolyhedronCheckpoint(true);
  }
#endif

  void testAsciiDistDistSplitterCache()
  {
    LOG_UNIT_TEST;

    testSplitter<DistributedMesh, DistributedMesh>(false, true, true);
  }


};

CPPUNIT_TEST_SUITE_REGISTRATION( CheckpointIOTest );
