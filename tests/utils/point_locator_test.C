#include <libmesh/face_c0polygon.h>
#include <libmesh/fe_map.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/elem.h>
#include <libmesh/node.h>
#include <libmesh/parallel.h>
#include <libmesh/replicated_mesh.h>

#include "test_comm.h"
#include "libmesh_cppunit.h"

#include <regex>

using namespace libMesh;



class PointLocatorTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( PointLocatorTest );

  CPPUNIT_TEST( testLocatorOnEdge3 );
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testLocatorOnSkewedC0Polygon );
  CPPUNIT_TEST( testInverseMapNearC0PolygonSides );
#endif
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testLocatorOnOffsetC0Polyhedron );
#endif
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testLocatorOnQuad9 );
  CPPUNIT_TEST( testLocatorOnTri6 );
#endif
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testLocatorOnHex27 );
  CPPUNIT_TEST( testPlanar );
#endif

  CPPUNIT_TEST_SUITE_END();

private:

public:
  void setUp()
  {}

  void tearDown()
  {}

  void testLocator(const ElemType elem_type)
  {
    Mesh mesh(*TestCommWorld);

    const unsigned int n_elem_per_side = 5;
    const unsigned int dim = Elem::type_to_dim_map[elem_type];
    const unsigned int ymax = dim > 1;
    const unsigned int zmax = dim > 2;
    const unsigned int ny = ymax * n_elem_per_side;
    const unsigned int nz = zmax * n_elem_per_side;

    MeshTools::Generation::build_cube (mesh,
                                       n_elem_per_side,
                                       ny,
                                       nz,
                                       0., 1.,
                                       0., ymax,
                                       0., zmax,
                                       elem_type);

    std::unique_ptr<PointLocatorBase> locator = mesh.sub_point_locator();

    // Make sure we throw in default (not out-of-mesh) mode when
    // debugging and querying a point out of the mesh
    const Point p{2,0,0};
#if defined(LIBMESH_ENABLE_EXCEPTIONS) && !defined(NDEBUG)
    auto test_exception = [&locator, p]()
    {
      bool threw_desired_exception = false;
      try {
        locator->operator()(p);
      }
      catch (libMesh::LogicError & e) {
        std::regex msg_regex("out_of_mesh_mode");
        CPPUNIT_ASSERT(std::regex_search(e.what(), msg_regex));
        threw_desired_exception = true;
      }
      catch (...) {
        CPPUNIT_ASSERT_MESSAGE("Unexpected exception type thrown", false);
      }
      CPPUNIT_ASSERT(threw_desired_exception);
    };
    test_exception();
#endif

    if (!mesh.is_serial())
      locator->enable_out_of_mesh_mode();

    for (unsigned int i=0; i != n_elem_per_side+1; ++i)
      {
        for (unsigned int j=0; j != ny+1; ++j)
          {
            for (unsigned int k=0; k != nz+1; ++k)
              {
                const libMesh::Real h = libMesh::Real(1)/n_elem_per_side;
                Point p(i*h, j*h, k*h);

                const Elem *elem = locator->operator()(p);

                bool found_elem = elem;
                if (!mesh.is_serial())
                  mesh.comm().max(found_elem);

                CPPUNIT_ASSERT(found_elem);
                if (elem)
                  {
                    CPPUNIT_ASSERT(elem->contains_point(p));
                  }

                const Node *node = locator->locate_node(p);

                bool found_node = node;
                if (!mesh.is_serial())
                  mesh.comm().max(found_node);

                CPPUNIT_ASSERT(found_node);

                if (node)
                  {
                    LIBMESH_ASSERT_FP_EQUAL(i*h, (*node)(0),
                                            TOLERANCE*TOLERANCE);
                    if (LIBMESH_DIM > 1)
                      LIBMESH_ASSERT_FP_EQUAL(j*h, (*node)(1),
                                              TOLERANCE*TOLERANCE);
                    if (LIBMESH_DIM > 2)
                      LIBMESH_ASSERT_FP_EQUAL(k*h, (*node)(2),
                                              TOLERANCE*TOLERANCE);
                  }
              }
          }
      }

    // Make sure we do not throw in out-of-mesh mode when looking for
    // a point out of the mesh
    locator->enable_out_of_mesh_mode();
    const Elem *elem = locator->operator()(p);
    CPPUNIT_ASSERT(!elem);

    // Make sure we throw again after disabling out-of-mesh mode again.
    locator->disable_out_of_mesh_mode();
#if defined(LIBMESH_ENABLE_EXCEPTIONS) && !defined(NDEBUG)
    test_exception();
#endif // LIBMESH_ENABLE_EXCEPTIONS

    locator->clear();
    CPPUNIT_ASSERT(!locator->initialized());

    locator->init();
    CPPUNIT_ASSERT(locator->initialized());

    locator->set_close_to_point_tol(1e-1);
    Point p2{1.001,0,0};
    const Elem *elem2 = locator->operator()(p2);
    bool found_elem = elem2;
    if (!mesh.is_serial())
      mesh.comm().max(found_elem);

    CPPUNIT_ASSERT(found_elem);
  }

  void testPlanar()
  {
    LOG_UNIT_TEST;

    // Here we test locating points in a Mesh which lies slightly above the z-axis
    Mesh mesh(*TestCommWorld);

    MeshTools::Generation::build_square(mesh,
                                        /*nx=*/10, /*ny=*/10,
                                        /*xmin=*/0., /*xmax=*/1.,
                                        /*ymin=*/0., /*ymax=*/1.,
                                        TRI3);

    // Move all nodes a small amount in the +z-direction
    for (auto & node : mesh.node_ptr_range())
      (*node)(2) += 3.1e-15;

    // Construct a PointLocator object
    std::unique_ptr<PointLocatorBase> locator = mesh.sub_point_locator();

    // Turn on out-of-mesh-mode to handle parallel testing
    if (!mesh.is_serial())
      locator->enable_out_of_mesh_mode();

    // Test locating a Point which is in the z=0 plane, i.e. slightly
    // below the plane of the Mesh, but which should otherwise be
    // found within the Mesh.
    Point p(0.53, 0.7, 0.0);
    const Elem *elem = (*locator)(p);

    bool found_elem = elem;
    if (!mesh.is_serial())
      mesh.comm().max(found_elem);

    CPPUNIT_ASSERT(found_elem);

    // Note: Tri3::contains_point() returns true for points which are
    // out-of-plane by less than TOLERANCE by default.
    if (elem)
      CPPUNIT_ASSERT(elem->contains_point(p));
  }

  void testLocatorOnSkewedC0Polygon()
  {
    LOG_UNIT_TEST;

    ReplicatedMesh mesh(*TestCommWorld);

    // A convex quadrilateral, with a skewed enough map from its
    // reference element to defeat a Newton iteration
    const std::vector<Point> points {{0,0}, {4,0}, {2,3}, {1,2}};

    std::unique_ptr<Elem> polygon = std::make_unique<C0Polygon>(4);
    for (auto i : index_range(points))
      polygon->set_node(i, mesh.add_point(points[i], i));
    polygon->set_id() = 0;
    const Elem * elem = mesh.add_elem(std::move(polygon));
    mesh.prepare_for_use();

    std::unique_ptr<PointLocatorBase> locator = mesh.sub_point_locator();

    // The vertex average, and points near every vertex
    const Point center = elem->vertex_average();
    std::vector<Point> queries {center};
    for (const Point & vertex : points)
      queries.push_back(center + (vertex - center) * 0.9);

    for (const Point & p : queries)
      {
        CPPUNIT_ASSERT(elem->contains_point(p));
        CPPUNIT_ASSERT_EQUAL(elem, (*locator)(p));

        const Point ref = FEMap::inverse_map(2, elem, p);
        CPPUNIT_ASSERT(elem->on_reference_element(ref));
        LIBMESH_ASSERT_FP_EQUAL(0, (FEMap::map(2, elem, ref) - p).norm(),
                                TOLERANCE*TOLERANCE);
      }

    // Points just outside each side must not be mapped into the
    // reference element
    for (auto i : index_range(points))
      for (const Real t : {0.1, 0.5, 0.9})
        {
          const Point on_side =
            points[i]*(1-t) + points[(i+1)%points.size()]*t;
          const Point p = center + (on_side - center) * 1.05;
          CPPUNIT_ASSERT(!elem->contains_point(p));
          CPPUNIT_ASSERT(!elem->on_reference_element
                         (FEMap::inverse_map(2, elem, p)));
        }
  }

  void testInverseMapNearC0PolygonSides()
  {
    LOG_UNIT_TEST;

    std::vector<std::unique_ptr<Node>> nodes;
    auto build_polygon = [&nodes](const std::vector<Point> & points)
    {
      auto polygon = std::make_unique<C0Polygon>(points.size());
      for (auto i : index_range(points))
        {
          nodes.push_back(Node::build(points[i], nodes.size()));
          polygon->set_node(i, nodes.back().get());
        }
      return polygon;
    };

    // A hanging node on the bottom side, which makes one of the default
    // subtriangles degenerate
    const auto hanging = build_polygon({{0,0}, {1,0}, {2,0}, {2,2}, {0,2}});
    CPPUNIT_ASSERT(hanging->contains_point(Point(1, 0.1)));
    CPPUNIT_ASSERT(!hanging->on_reference_element
                   (FEMap::inverse_map(2, hanging.get(), Point(1, -0.1))));

    // Just outside a side: by more than TOLERANCE in the barycentric
    // coordinates of a subtriangle, but by less on the reference element
    const auto pentagon = build_polygon({{0,0}, {2,0}, {2,1}, {1,2}, {0,1}});
    CPPUNIT_ASSERT(pentagon->contains_point(Point(1, -1.02*TOLERANCE)));
  }

  void testLocatorOnOffsetC0Polyhedron()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);

    // Elements well away from the origin of physical space
    MeshTools::Generation::build_cube (mesh, 2, 2, 2,
                                       2., 3., 4., 5., 6., 7.,
                                       C0POLYHEDRON);

    std::unique_ptr<PointLocatorBase> locator = mesh.sub_point_locator();

    if (!mesh.is_serial())
      locator->enable_out_of_mesh_mode();

    for (const auto & elem : mesh.active_local_element_ptr_range())
      {
        const Point p = elem->vertex_average();
        CPPUNIT_ASSERT(elem->contains_point(p));

        LIBMESH_ASSERT_FP_EQUAL(0, (FEMap::inverse_map(3, elem, p) - p).norm(),
                                TOLERANCE*TOLERANCE);
      }

    // Look up a point which is in just one of the eight elements
    const Point p(2.3, 4.3, 6.3);
    const Elem * elem = (*locator)(p);

    bool found_elem = elem;
    if (!mesh.is_serial())
      mesh.comm().max(found_elem);

    CPPUNIT_ASSERT(found_elem);
    if (elem)
      CPPUNIT_ASSERT(elem->contains_point(p));
  }

  void testLocatorOnEdge3() { LOG_UNIT_TEST; testLocator(EDGE3); }
  void testLocatorOnQuad9() { LOG_UNIT_TEST; testLocator(QUAD9); }
  void testLocatorOnTri6()  { LOG_UNIT_TEST; testLocator(TRI6); }
  void testLocatorOnHex27() { LOG_UNIT_TEST; testLocator(HEX27); }

};

CPPUNIT_TEST_SUITE_REGISTRATION( PointLocatorTest );
