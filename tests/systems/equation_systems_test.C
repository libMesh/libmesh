#include <libmesh/dof_map.h>
#include <libmesh/elem.h>
#include <libmesh/enum_xdr_mode.h>
#include <libmesh/equation_systems.h>
#include <libmesh/int_range.h>
#include <libmesh/ghost_point_neighbors.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/mesh_refinement.h>
#include <libmesh/remote_elem.h>
#include <libmesh/replicated_mesh.h>
#include <libmesh/node_elem.h>

#include "test_comm.h"
#include "libmesh_cppunit.h"


using namespace libMesh;

// Anonymous namespace to avoid linker conflicts
namespace {

Number bilinear_test (const Point& p,
                      const Parameters&,
                      const std::string&,
                      const std::string&)
{
  const Real & x = p(0);
  const Real & y = p(1);

  return 4*x*y - 3*x + 2*y - 1;
}

#ifdef LIBMESH_ENABLE_AMR
// Used only by testRefinedTriReadWrite(), which refines a mesh
Number affine_test (const Point& p,
                    const Parameters&,
                    const std::string&,
                    const std::string&)
{
  return 2*p(0) - 3*p(1) + 1;
}
#endif

}

class EquationSystemsTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( EquationSystemsTest );

  CPPUNIT_TEST( testConstruction );
  CPPUNIT_TEST( testAddSystem );
  CPPUNIT_TEST( testInit );
  CPPUNIT_TEST( testPostInitAddSystem );
  CPPUNIT_TEST( testPostInitAddElem );
  CPPUNIT_TEST( testReinitWithNodeElem );
  CPPUNIT_TEST( testBadVarNames );
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testRefineThenReinitPreserveFlags );
#ifdef LIBMESH_ENABLE_AMR // needs project_solution, even for reordering
  CPPUNIT_TEST( testRepartitionThenReinit );
  CPPUNIT_TEST( testSelectivePRefine );
  CPPUNIT_TEST( testRefineThenReinitMixedDimHdiv );
  CPPUNIT_TEST( testRefinedTriReadWrite );
#endif
#endif
  CPPUNIT_TEST( testDisableDefaultGhosting );

  CPPUNIT_TEST_SUITE_END();

private:

public:
  void setUp()
  {}

  void tearDown()
  {}



  void testConstruction()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    EquationSystems es(mesh);
  }

  void testAddSystem()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    EquationSystems es(mesh);
    /*System &sys = */es.add_system<System> ("SimpleSystem");
  }

  void testInit()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    EquationSystems es(mesh);
    /*System &sys = */es.add_system<System> ("SimpleSystem");
    MeshTools::Generation::build_point(mesh);
    es.init();
  }

  void testPostInitAddSystem()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_point(mesh);
    EquationSystems es(mesh);
    /*System &sys1 = */es.add_system<System> ("SimpleSystem");
    es.init();
    /*System &sys2 = */es.add_system<System> ("SecondSystem");
    es.reinit();
  }

  void testPostInitAddRealSystem()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_point(mesh);
    EquationSystems es(mesh);
    System &sys1 = es.add_system<System> ("SimpleSystem");
    sys1.add_variable("u1", FIRST);
    es.init();
    System &sys2 = es.add_system<System> ("SecondSystem");
    sys2.add_variable("u2", FIRST);
    es.reinit();
  }

  void testPostInitAddElem()
  {
    LOG_UNIT_TEST;

    ReplicatedMesh mesh(*TestCommWorld);

    EquationSystems es(mesh);
    System &sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", FIRST);

    MeshTools::Generation::build_line (mesh, 10, 0., 1., EDGE2);
    es.init();

    Elem * e = mesh.add_elem(Elem::build_with_id(EDGE2, mesh.max_elem_id()));
    e->processor_id() = 0;
    e->set_node(0, mesh.node_ptr(2));
    e->set_node(1, mesh.node_ptr(8));
    mesh.prepare_for_use();

    es.reinit();
  }

  void testBadVarNames()
  {
#ifdef LIBMESH_ENABLE_EXCEPTIONS
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 1, 1);
    EquationSystems es(mesh);
    System &sys1 = es.add_system<System> ("SimpleSystem");
    sys1.add_variable("u", FIRST, MONOMIAL_VEC);
    es.init();

    const FEType & fe_type = sys1.variable_type ("u");
    std::vector<std::string> var_names;
    std::set<std::string> system_names = {"SimpleSystem"};
    es.build_variable_names(var_names, &fe_type);

    System &sys2 = es.add_system<System> ("SecondSystem");
    sys2.add_variable("u_x", FIRST);
    sys2.add_variable("u_y", FIRST);
    sys2.add_variable("u_z", FIRST);
    es.reinit();

    var_names.clear();
    CPPUNIT_ASSERT_THROW_MESSAGE("Duplicate var names not detected",
                                 es.build_variable_names(var_names,
                                                         &fe_type),
                                 libMesh::LogicError);
#endif // LIBMESH_ENABLE_EXCEPTIONS
  }

  void testReinitWithNodeElem()
  {
    LOG_UNIT_TEST;

    ReplicatedMesh mesh(*TestCommWorld);

    MeshTools::Generation::build_line (mesh, 10, 0., 1., EDGE2);
    auto node_elem = mesh.add_elem(Elem::build(NODEELEM));
    node_elem->set_node(0, mesh.node_ptr(0));
    mesh.prepare_for_use();

    EquationSystems es(mesh);
    System &sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", CONSTANT, MONOMIAL);
    es.init();
    es.reinit();
  }

  void testRefineThenReinitPreserveFlags()
  {
    // This test requires AMR support since it sets refinement flags.
#ifdef LIBMESH_ENABLE_AMR
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    mesh.allow_renumbering(false);
    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", FIRST);
    MeshTools::Generation::build_square(mesh,2,1);
    es.init();

    Elem * to_refine = mesh.query_elem_ptr(0);
    if (to_refine)
      to_refine->set_refinement_flag(Elem::REFINE);

    MeshRefinement mr(mesh);
    mr.refine_elements();
    es.disable_refine_in_reinit();
    es.reinit();

    if (mesh.query_elem_ptr(1))
      CPPUNIT_ASSERT( mesh.elem_ptr(1)->active() );

    const Elem * elem = mesh.query_elem_ptr(0);
    if (elem)
      {
        CPPUNIT_ASSERT_EQUAL( Elem::INACTIVE,elem->refinement_flag() );

        for (unsigned int c=0; c<elem->n_children(); c++)
          if (elem->child_ptr(c) != remote_elem)
            CPPUNIT_ASSERT_EQUAL(Elem::JUST_REFINED,
                                 elem->child_ptr(c)->refinement_flag());
      }
#endif
  }


  void testSelectivePRefine()
  {
    // This test requires AMR support since it sets refinement flags.
#ifdef LIBMESH_ENABLE_AMR
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    const auto un = sys.add_variable("u", FIRST);
    const auto vn = sys.add_variable("v", CONSTANT, MONOMIAL);
    MeshTools::Generation::build_line(mesh,1);
    es.init();
    auto & dof_map = sys.get_dof_map();
    const auto ug = dof_map.var_group_from_var_number(un);
    const auto vg = dof_map.var_group_from_var_number(vn);
    dof_map.should_p_refine(ug, false);
    dof_map.should_p_refine(vg, true);

    Elem * to_refine = mesh.query_elem_ptr(0);
    if (to_refine)
      to_refine->set_refinement_flag(Elem::REFINE);

    MeshRefinement mr(mesh);
    mr.switch_h_to_p_refinement();
    mr.refine_elements();
    es.disable_refine_in_reinit();
    es.reinit();

    CPPUNIT_ASSERT_EQUAL(mesh.n_elem(), dof_id_type(1));
    const Elem * elem = mesh.query_elem_ptr(0);
    if (elem)
      {
        std::vector<dof_id_type> dof_indices;
        dof_map.dof_indices(elem, dof_indices, un);
        CPPUNIT_ASSERT_EQUAL(dof_indices.size(), std::size_t(2));
        dof_map.dof_indices(elem, dof_indices, vn);
        CPPUNIT_ASSERT_EQUAL(dof_indices.size(), std::size_t(2));
      }
#endif
  }


  // A variable from an H(div) or H(curl) family has no 1-D FE
  // implementation at all, so building one in order to query it (e.g. for
  // its continuity) aborts.  Projection must therefore not do that for
  // element dimensions the variable is not active on.
  void testRefineThenReinitMixedDimHdiv()
  {
    // This test requires AMR support since it sets refinement flags.
#ifdef LIBMESH_ENABLE_AMR
    LOG_UNIT_TEST;

    ReplicatedMesh mesh(*TestCommWorld);

    // A 2-D block of QUAD9s, on which the H(div) variable lives ...
    MeshTools::Generation::build_square(mesh, 2, 2,
                                        0., 1., 0., 1., QUAD9);
    for (auto * elem : mesh.element_ptr_range())
      elem->subdomain_id() = 1;

    // ... plus a disjoint 1-D block of EDGE3s, on which it does not.
    Node * left = mesh.add_point(Point(2.));
    Node * middle = mesh.add_point(Point(2.5));
    Node * right = mesh.add_point(Point(3.));
    Elem * edge = mesh.add_elem(Elem::build(EDGE3));
    edge->set_node(0, left);
    edge->set_node(1, right);
    edge->set_node(2, middle);
    edge->subdomain_id() = 2;

    mesh.prepare_for_use();

    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    const std::set<subdomain_id_type> quad_block {1};
    const std::set<subdomain_id_type> edge_block {2};
    sys.add_variable("q", FEType(FIRST, RAVIART_THOMAS), &quad_block);
    sys.add_variable("u", FEType(FIRST, LAGRANGE), &edge_block);
    es.init();

    // Refine only the 1-D element, so the H(div) variable has no hanging
    // faces of its own and the abort can only come from the projection.
    edge->set_refinement_flag(Elem::REFINE);

    MeshRefinement mr(mesh);
    mr.refine_elements();

    // This reinit projects the solution onto the new mesh
    es.reinit();
#endif
  }


  void testRepartitionThenReinit()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    mesh.allow_renumbering(false);
    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", FIRST);
    MeshTools::Generation::build_square(mesh,5,5);
    es.init();
    sys.project_solution(bilinear_test, NULL, es.parameters);

    // Force (in parallel) a different partitioning - we'll simply put
    // everything on rank 0, which hopefully is not what our default
    // partitioner did!
    mesh.partition(1);

    // Make sure the solution is still intact after reinit
    es.reinit();

    for (Real x = 0.1; x < 1; x += 0.2)
      for (Real y = 0.1; y < 1; y += 0.2)
        {
          Point p(x,y);
          LIBMESH_ASSERT_NUMBERS_EQUAL
            (sys.point_value(0,p),
             bilinear_test(p,es.parameters,"",""),
             TOLERANCE*TOLERANCE);
        }
  }

  void testDisableDefaultGhosting()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    EquationSystems es(mesh);

    auto n_ghosts = [&mesh]() {
      return int(std::distance(mesh.ghosting_functors_begin(),
                               mesh.ghosting_functors_end()));
    };

    auto n_evaluables = [](System &sys) {
      return int(std::distance(sys.get_dof_map().algebraic_ghosting_functors_begin(),
                               sys.get_dof_map().algebraic_ghosting_functors_end()));
    };

    auto n_couplings = [](System &sys) {
      return int(std::distance(sys.get_dof_map().coupling_functors_begin(),
                               sys.get_dof_map().coupling_functors_end()));
    };

    // One default ghosting functor on the mesh
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 1);

    // Add another functor, making two
    auto gpn = std::make_shared<GhostPointNeighbors>(mesh);
    mesh.add_ghosting_functor(gpn);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 2);

    // Remove the default, leaving just the user functor
    es.enable_default_ghosting(false);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 1);

    // Which can be removed too
    mesh.remove_ghosting_functor(*gpn);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 0);

    // Adding a new system shouldn't add any default ghosting if the
    // EquationSystems disabled it
    System & sys1 = es.add_system<System>("System1");
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 0);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys1), 0);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys1), 0);

    // But if we reenable it then now we should have three functors,
    // with the default algebraic and coupling functors from sys1.
    //
    // We currently iterate over coupling functors manually even when
    // using them for evaluability... this test will need to change
    // eventually, when that does.
    es.enable_default_ghosting(true);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 3);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys1), 1);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys1), 1);

    // Adding a second system with default ghosting reenabled should
    // give us 2 more functors.
    System & sys2 = es.add_system<System>("System2");
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 5);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys2), 1);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys2), 1);

    // Adding a user functor to evaluables and couplings should add it
    // to the mesh
    GhostPointNeighbors gpn2(mesh);
    sys1.get_dof_map().add_algebraic_ghosting_functor(gpn2);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 6);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys1), 2);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys1), 1);

    // Unless we say not to.
    auto gpn3 = std::make_shared<GhostPointNeighbors>(mesh);
    sys1.get_dof_map().add_coupling_functor(gpn3, /*to_mesh=*/false);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 6);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys1), 2);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys1), 2);

    // Turning off default coupling again should get rid of everything
    // except the user functors.
    es.enable_default_ghosting(false);
    CPPUNIT_ASSERT_EQUAL(n_ghosts(), 1);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys1), 1);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys1), 1);
    CPPUNIT_ASSERT_EQUAL(n_evaluables(sys2), 0);
    CPPUNIT_ASSERT_EQUAL(n_couplings(sys2), 0);
  }


  /**
   * Writes a refined TRI3 mesh and a solution with nodal and element degrees of freedom, reads
   * both back, and checks the restored solution. The partition-agnostic numbering used for
   * reading and writing sorts objects by the Hilbert index of their vertex average. The center
   * child of a refined triangle has the same vertex average as its parent, so the numbering must
   * break that tie for each element to receive its own id and its own solution values.
   */
  void testRefinedTriReadWrite()
  {
#ifdef LIBMESH_ENABLE_AMR
    LOG_UNIT_TEST;

    {
      Mesh mesh(*TestCommWorld);
      MeshTools::Generation::build_square(mesh, 2, 2, 0., 1., 0., 1., TRI3);
      MeshRefinement(mesh).uniformly_refine(1);

      EquationSystems es(mesh);
      System & sys = es.add_system<System>("SimpleSystem");
      sys.add_variable("u", FIRST);
      // Element degrees of freedom are read by element id
      sys.add_variable("v", CONSTANT, MONOMIAL);
      es.init();
      sys.project_solution(affine_test, nullptr, es.parameters);

      mesh.write("refined_tri.xda");
      es.write("refined_tri_solution.xda", WRITE);
    }

    Mesh mesh(*TestCommWorld);
    mesh.read("refined_tri.xda");
    EquationSystems es(mesh);
    es.read("refined_tri_solution.xda", READ);

    // The FIRST order interpolant of an affine function is exact. The CONSTANT projection equals
    // the function at the vertex average of a TRI3, which is its centroid. So a mismatch in the
    // restored numbering shows up as a wrong value at the vertex average.
    const System & sys = es.get_system("SimpleSystem");
    for (const auto * const elem : mesh.active_local_element_ptr_range())
      {
        const Point p = elem->vertex_average();
        const Number exact = affine_test(p, es.parameters, "", "");
        for (const auto var : make_range(sys.n_vars()))
          LIBMESH_ASSERT_NUMBERS_EQUAL(exact, sys.point_value(var, p, *elem), TOLERANCE * TOLERANCE);
      }
#endif
  }





};

CPPUNIT_TEST_SUITE_REGISTRATION( EquationSystemsTest );
