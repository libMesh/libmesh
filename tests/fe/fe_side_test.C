#include "fe_test.h" // For linear_test(), headers, FETestBase, etc

// Helper functions for restricting normal components
namespace {

template <typename MyTensor, typename MyVector>
MyTensor tangential_hessian (const MyTensor hess,
                             const MyVector normal)
{
  auto full_hess_n = hess*normal;
  MyTensor tang_hess = hess;

  const MyTensor n_n = outer_product(normal, normal);
  for (unsigned int k=0; k != 3; ++k)
    {
      MyVector ek {0};
      ek(k) = 1;
      const auto Hkn = ek * full_hess_n;
      const auto Hkn_ek = Hkn*ek;
      tang_hess -= outer_product(Hkn_ek, normal);
      tang_hess -= outer_product(normal, Hkn_ek);
      tang_hess += 2.*(Hkn_ek*normal) * n_n;
    }
  tang_hess -= normal*(full_hess_n) * n_n;

  return tang_hess;
}

} // anonymous namespace

#define SIDEFETEST                              \
  CPPUNIT_TEST( testU );                        \
  CPPUNIT_TEST( testGradU );                    \
  CPPUNIT_TEST( testGradUComp );                \
  CPPUNIT_TEST( testHessU );                    \
  CPPUNIT_TEST( testHessUComp );

const unsigned int N_x=2;

template <Order order, FEFamily family, ElemType elem_type>
class FESideTest : public FETestBase<order, family, elem_type, N_x> {

private:
  std::unique_ptr<FEBase> _fe_side;
  std::unique_ptr<QGauss> _qrule_side;

public:
  void setUp()
  {
    FETestBase<order,family,elem_type,N_x>::setUp();

    // If we're a 2D mesh on a 3D libMesh build we should be able to
    // handle inverted elements just fine.  Let's test that.
    BoundaryInfo & bdy_info = this->_nonconst_mesh->get_boundary_info();
    for (auto e : this->_nonconst_mesh->element_ptr_range())
      if (!(e->id() % 3) && e->dim() < LIBMESH_DIM)
        e->flip(&bdy_info);

    const FEType fe_type = this->_sys->variable_type(0);
    _qrule_side = std::make_unique<QGauss>(this->_dim-1, fe_type.default_quadrature_order());
  }

  void setUpNewSideFE()
  {
    const FEType fe_type = this->_sys->variable_type(0);
    _fe_side = FEBase::build(this->_dim, fe_type);
    _fe_side->attach_quadrature_rule(this->_qrule_side.get());
  }

  void tearDown()
  {
    FETestBase<order,family,elem_type,N_x>::tearDown();
  }

  template <typename Functor>
  void testSideLoop(Functor f)
  {
    // Clough-Tocher elements still don't work multithreaded
    if (family == CLOUGH && libMesh::n_threads() > 1)
      return;

    std::vector<dof_id_type> dof_indices;
    const auto & dof_map = this->_sys->get_dof_map();

    for (auto & e : this->_mesh->active_local_element_ptr_range())
      {
        dof_map.dof_indices(e, dof_indices);

        for (unsigned int s=0; s != e->n_sides(); ++s)
          {
            _fe_side->reinit(e, s);

            f(*e, dof_indices);
          }
      }
  }

  void testU()
  {
    LOG_UNIT_TEST;

    this->setUpNewSideFE();
    this->_fe_side->get_phi();

    auto f = [this](const Elem &,
                    const std::vector<dof_id_type> & dof_indices) {
      Parameters dummy;

      auto phi = this->_fe_side->get_phi();
      CPPUNIT_ASSERT(phi.size());
      CPPUNIT_ASSERT_EQUAL(phi.size(), dof_indices.size());

      std::size_t n_qp = phi[0].size();
      CPPUNIT_ASSERT(n_qp > 0);

      auto xyz = this->_fe_side->get_xyz();
      CPPUNIT_ASSERT_EQUAL(n_qp, xyz.size());

      for (auto qp : index_range(phi[0]))
        {
          Number u = 0;
          for (auto d : index_range(phi))
            u += phi[d][qp] * (*this->_current_sol)(dof_indices[d]);

          const Point p = xyz[qp];
          Real x = p(0),
               y = LIBMESH_DIM > 1 ? p(1) : 0,
               z = LIBMESH_DIM > 2 ? p(2) : 0;

          if (family == RATIONAL_BERNSTEIN && order > 1)
            LIBMESH_ASSERT_NUMBERS_EQUAL
              (rational_test(p, dummy, "", ""), u, this->_value_tol);
          else if (order > 3)
            LIBMESH_ASSERT_NUMBERS_EQUAL
              (fe_quartic_test(p, dummy, "", ""), u, this->_value_tol);
          else if (order > 2)
            LIBMESH_ASSERT_NUMBERS_EQUAL
              (fe_cubic_test(p, dummy, "", ""), u, this->_value_tol);
          else if (order > 1)
            LIBMESH_ASSERT_NUMBERS_EQUAL
              (x*x + 0.5*y*y + 0.25*z*z + 0.125*x*y +
                            0.0625*x*z + 0.03125*y*z,
               u, this->_value_tol);
          else
            LIBMESH_ASSERT_NUMBERS_EQUAL (x + 0.25*y + 0.0625*z, u,
                                         this->_value_tol);
        }
    };

    testSideLoop(f);
  }

  void testGradU()
  {
    LOG_UNIT_TEST;

    this->setUpNewSideFE();
    this->_fe_side->get_dphi();

    auto f = [this](const Elem & elem,
                    const std::vector<dof_id_type> & dof_indices) {
      Parameters dummy;

      auto dphi = this->_fe_side->get_dphi();
      CPPUNIT_ASSERT(dphi.size() > 0);
      CPPUNIT_ASSERT_EQUAL(dphi.size(), dof_indices.size());

      std::size_t n_qp = dphi[0].size();
      CPPUNIT_ASSERT(n_qp > 0);

      auto xyz = this->_fe_side->get_xyz();
      CPPUNIT_ASSERT_EQUAL(n_qp, xyz.size());

      auto normals = this->_fe_side->get_normals();
      CPPUNIT_ASSERT_EQUAL(n_qp, normals.size());

      const Point c = elem.vertex_average();

      for (auto qp : index_range(dphi[0]))
        {
          Gradient grad_u = 0;
          for (auto d : index_range(dphi))
            grad_u += dphi[d][qp] * (*this->_current_sol)(dof_indices[d]);

          const Point p = xyz[qp];
          const Point n = normals[qp];

          // All our normals should be unit normals.
          LIBMESH_ASSERT_FP_EQUAL(Real(n.norm()),
                                  Real(1),
                                  this->_grad_tol);

          // All our normals should be outward-facing.  For the simple
          // meshes here this is sufficient to make sure they're not
          // flipped:
          CPPUNIT_ASSERT_GREATER(Real(0), (p-c)*n);

          // We can only trust the tangential component of gradient to
          // match!  The gradient in the normal direction should be 0
          // for a shape-preserving master->physical element
          // transformation, and could be just about anything for a
          // skew transformation (as occurs when we build meshes with
          // triangles, tets, prisms, pyramids...)

          const Gradient tangential_grad_u = grad_u - ((grad_u * n) * n);

          if (family == RATIONAL_BERNSTEIN && order > 1)
            {
              // TODO: Yeah we'll test the ugly expressions later.
              return;
            }

          RealGradient true_grad = this->true_gradient(p);
          if (order == 0)
            true_grad.zero();

          const Gradient true_tangential_grad = true_grad - ((true_grad * n) * n);

          LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_grad_u(0),
                                      true_tangential_grad(0),
                                      this->_grad_tol);
          if (this->_dim > 1)
            LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_grad_u(1),
                                        true_tangential_grad(1),
                                        this->_grad_tol);
          if (this->_dim > 2)
            LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_grad_u(2),
                                        true_tangential_grad(2),
                                        this->_grad_tol);
        }
    };

    testSideLoop(f);
  }

  void testGradUComp()
  {
    LOG_UNIT_TEST;

    this->setUpNewSideFE();
    this->_fe_side->get_dphi();

    auto f = [this](const Elem &,
                    const std::vector<dof_id_type> & dof_indices) {
      Parameters dummy;

      auto dphidx = this->_fe_side->get_dphidx();
      CPPUNIT_ASSERT(dphidx.size() > 0);
      CPPUNIT_ASSERT_EQUAL(dphidx.size(), dof_indices.size());
#if LIBMESH_DIM > 1
      auto dphidy = this->_fe_side->get_dphidy();
      CPPUNIT_ASSERT_EQUAL(dphidy.size(), dof_indices.size());
#endif
#if LIBMESH_DIM > 2
      auto dphidz = this->_fe_side->get_dphidz();
      CPPUNIT_ASSERT_EQUAL(dphidz.size(), dof_indices.size());
#endif

      std::size_t n_qp = dphidx[0].size();
      CPPUNIT_ASSERT(n_qp > 0);

      auto xyz = this->_fe_side->get_xyz();
      CPPUNIT_ASSERT_EQUAL(n_qp, xyz.size());

      auto normals = this->_fe_side->get_normals();
      CPPUNIT_ASSERT_EQUAL(n_qp, normals.size());

      for (auto qp : index_range(dphidx[0]))
        {
          Number grad_u_x = 0, grad_u_y = 0, grad_u_z = 0;
          for (auto d : index_range(dphidx))
            {
              grad_u_x += dphidx[d][qp] * (*this->_current_sol)(dof_indices[d]);
#if LIBMESH_DIM > 1
              grad_u_y += dphidy[d][qp] * (*this->_current_sol)(dof_indices[d]);
#endif
#if LIBMESH_DIM > 2
              grad_u_z += dphidz[d][qp] * (*this->_current_sol)(dof_indices[d]);
#endif
            }

          const Point p = xyz[qp];

          // We can only trust the tangential component of gradient to
          // match!  The gradient in the normal direction should be 0
          // for a shape-preserving master->physical element
          // transformation, and could be just about anything for a
          // skew transformation (as occurs when we build meshes with
          // triangles, tets, prisms, pyramids...)
          Point n = normals[qp];

          const Gradient grad_u {grad_u_x, grad_u_y, grad_u_z};
          const Gradient tangential_grad_u = grad_u - ((grad_u * n) * n);

          if (family == RATIONAL_BERNSTEIN && order > 1)
            {
              // TODO: Yeah we'll test the ugly expressions later.
              return;
            }

          RealGradient true_grad = this->true_gradient(p);
          if (order == 0)
            true_grad.zero();

          const Gradient true_tangential_grad = true_grad - ((true_grad * n) * n);

          LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_grad_u(0),
                                      true_tangential_grad(0),
                                      this->_grad_tol);
          if (this->_dim > 1)
            LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_grad_u(1),
                                    true_tangential_grad(1),
                                    this->_grad_tol);
          if (this->_dim > 2)
            LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_grad_u(2),
                                        true_tangential_grad(2),
                                        this->_grad_tol);
        }
    };

    testSideLoop(f);
  }


  void testHessU()
  {
    LOG_UNIT_TEST;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
    // Szabab elements don't have second derivatives yet
    if (family == SZABAB)
      return;

    this->setUpNewSideFE();
    this->_fe_side->get_d2phi();

    auto f = [this](const Elem &,
                    const std::vector<dof_id_type> & dof_indices) {
      Parameters dummy;

      auto d2phi = this->_fe_side->get_d2phi();
      CPPUNIT_ASSERT(d2phi.size() > 0);
      CPPUNIT_ASSERT_EQUAL(d2phi.size(), dof_indices.size());

      std::size_t n_qp = d2phi[0].size();
      CPPUNIT_ASSERT(n_qp > 0);

      auto xyz = this->_fe_side->get_xyz();
      CPPUNIT_ASSERT_EQUAL(n_qp, xyz.size());

      auto normals = this->_fe_side->get_normals();
      CPPUNIT_ASSERT_EQUAL(n_qp, normals.size());

      for (auto qp : index_range(d2phi[0]))
        {
          Tensor hess_u;
          for (auto d : index_range(d2phi))
            hess_u += d2phi[d][qp] * (*this->_current_sol)(dof_indices[d]);

          // We can only trust the tangential-tangential components of
          // hessians, t1'*H*t2 for tangential vectors t1 and t2, to
          // match!  The hessian components in the normal direction
          // should be 0 for a shape-preserving master->physical
          // element transformation, but could be just about anything
          // for a skew transformation (as occurs when we build meshes
          // with triangles, tets, prisms, pyramids...)
          Point n = normals[qp];
          hess_u = tangential_hessian(hess_u, n);

          if (family == RATIONAL_BERNSTEIN && order > 1)
            {
              // TODO: Yeah we'll test the ugly expressions later.
              return;
            }

          const Point p = xyz[qp];
          RealTensor true_hess = this->true_hessian(p);

          // Subtract off values only relevant in normal directions
          RealTensor tangential_hess = tangential_hessian(true_hess, n);

          LIBMESH_ASSERT_NUMBERS_EQUAL(tangential_hess(0,0),
                                      hess_u(0,0), this->_hess_tol);
          if (this->_dim > 1)
            {
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (hess_u(0,1), hess_u(1,0), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(0,1), hess_u(0,1), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(1,1), hess_u(1,1), this->_hess_tol);
            }
          if (this->_dim > 2)
            {
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (hess_u(0,2), hess_u(2,0), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (hess_u(1,2), hess_u(2,1), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(0,2), hess_u(0,2), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(1,2), hess_u(1,2), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(2,2), hess_u(2,2), this->_hess_tol);
            }
        }
    };

    testSideLoop(f);
#endif // LIBMESH_ENABLE_SECOND_DERIVATIVES
  }

  void testHessUComp()
  {
    LOG_UNIT_TEST;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
    // Szabab elements don't have second derivatives yet
    if (family == SZABAB)
      return;

    this->setUpNewSideFE();
    this->_fe_side->get_d2phi();

    auto f = [this](const Elem &,
                    const std::vector<dof_id_type> & dof_indices) {
      Parameters dummy;

      auto d2phidx2 = this->_fe_side->get_d2phidx2();
      CPPUNIT_ASSERT(d2phidx2.size() > 0);
      CPPUNIT_ASSERT_EQUAL(d2phidx2.size(), dof_indices.size());
#if LIBMESH_DIM > 1
      auto d2phidxdy = this->_fe_side->get_d2phidxdy();
      CPPUNIT_ASSERT_EQUAL(d2phidxdy.size(), dof_indices.size());
      auto d2phidy2 = this->_fe_side->get_d2phidy2();
      CPPUNIT_ASSERT_EQUAL(d2phidy2.size(), dof_indices.size());
#endif
#if LIBMESH_DIM > 2
      auto d2phidxdz = this->_fe_side->get_d2phidxdz();
      CPPUNIT_ASSERT_EQUAL(d2phidxdz.size(), dof_indices.size());
      auto d2phidydz = this->_fe_side->get_d2phidydz();
      CPPUNIT_ASSERT_EQUAL(d2phidydz.size(), dof_indices.size());
      auto d2phidz2 = this->_fe_side->get_d2phidz2();
      CPPUNIT_ASSERT_EQUAL(d2phidz2.size(), dof_indices.size());
#endif

      std::size_t n_qp = d2phidx2[0].size();
      CPPUNIT_ASSERT(n_qp > 0);

      auto xyz = this->_fe_side->get_xyz();
      CPPUNIT_ASSERT_EQUAL(n_qp, xyz.size());

      auto normals = this->_fe_side->get_normals();
      CPPUNIT_ASSERT_EQUAL(n_qp, normals.size());

      for (auto qp : index_range(d2phidx2[0]))
        {
          Tensor hess_u;
          for (auto d : index_range(d2phidx2))
            {
              hess_u(0,0) += d2phidx2[d][qp] * (*this->_current_sol)(dof_indices[d]);
#if LIBMESH_DIM > 1
              hess_u(0,1) += d2phidxdy[d][qp] * (*this->_current_sol)(dof_indices[d]);
              hess_u(1,1) += d2phidy2[d][qp] * (*this->_current_sol)(dof_indices[d]);
#endif
#if LIBMESH_DIM > 2
              hess_u(0,2) += d2phidxdz[d][qp] * (*this->_current_sol)(dof_indices[d]);
              hess_u(1,2) += d2phidydz[d][qp] * (*this->_current_sol)(dof_indices[d]);
              hess_u(2,2) += d2phidz2[d][qp] * (*this->_current_sol)(dof_indices[d]);
#endif
            }

#if LIBMESH_DIM > 1
          hess_u(1,0) = hess_u(0,1);
#endif
#if LIBMESH_DIM > 2
          hess_u(2,0) = hess_u(0,2);
          hess_u(2,1) = hess_u(1,2);
#endif

          // We can only trust the tangential-tangential components of
          // hessians, t1'*H*t2 for tangential vectors t1 and t2, to
          // match!  The hessian components in the normal direction
          // should be 0 for a shape-preserving master->physical
          // element transformation, but could be just about anything
          // for a skew transformation (as occurs when we build meshes
          // with triangles, tets, prisms, pyramids...)
          Point n = normals[qp];
          hess_u = tangential_hessian(hess_u, n);

          if (family == RATIONAL_BERNSTEIN && order > 1)
            return;

          const Point p = xyz[qp];
          RealTensor true_hess = this->true_hessian(p);

          // Subtract off values only relevant in normal directions
          RealTensor tangential_hess = tangential_hessian(true_hess, n);

          LIBMESH_ASSERT_NUMBERS_EQUAL
            (tangential_hess(0,0), hess_u(0,0), this->_hess_tol);
          if (this->_dim > 1)
            {
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(0,1), hess_u(0,1), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(1,1), hess_u(1,1), this->_hess_tol);
            }
          if (this->_dim > 2)
            {
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(0,2), hess_u(0,2), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(1,2), hess_u(1,2), this->_hess_tol);
              LIBMESH_ASSERT_NUMBERS_EQUAL
                (tangential_hess(2,2), hess_u(2,2), this->_hess_tol);
            }
        }
    };

    testSideLoop(f);
#endif // LIBMESH_ENABLE_SECOND_DERIVATIVES
  }

};


class SideHierarchicNodalSolnTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE( SideHierarchicNodalSolnTest );
  CPPUNIT_TEST( testConstantQuad9 );
  CPPUNIT_TEST_SUITE_END();

  void testConstantQuad9()
  {
    LOG_UNIT_TEST;

#if LIBMESH_DIM > 1
    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 1, 1, 0., 1., 0., 1., QUAD9);

    auto range = mesh.active_local_element_ptr_range();
    if (range.begin() == range.end())
      return;

    const Elem * elem = *range.begin();
    CPPUNIT_ASSERT_EQUAL(static_cast<int>(QUAD9),
                         static_cast<int>(elem->type()));

    const FEType fe_type(CONSTANT, SIDE_HIERARCHIC);
    const std::vector<Number> elem_soln = {1, 3, 5, 7};

    std::vector<Number> nodal_soln;
    FEInterface::nodal_soln(/*dim=*/2,
                            fe_type,
                            elem,
                            elem_soln,
                            nodal_soln,
                            /*add_p_level=*/false);

    CPPUNIT_ASSERT_EQUAL(std::size_t(9), nodal_soln.size());

    std::vector<Number> expected(nodal_soln.size(), 0);
    std::vector<unsigned int> expected_count(nodal_soln.size(), 0);
    for (const auto side : elem->side_index_range())
      for (const auto n : elem->nodes_on_side(side))
        {
          expected[n] += elem_soln[side];
          ++expected_count[n];
        }

    unsigned int n_nodes_without_side_value = 0;
    for (const auto n : index_range(expected))
      {
        if (expected_count[n])
          expected[n] /= expected_count[n];
        else
          ++n_nodes_without_side_value;

        LIBMESH_ASSERT_NUMBERS_EQUAL(expected[n],
                                     nodal_soln[n],
                                     TOLERANCE * TOLERANCE);
      }

    CPPUNIT_ASSERT_EQUAL(1u, n_nodes_without_side_value);
#endif
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION( SideHierarchicNodalSolnTest );


#define INSTANTIATE_FESIDETEST(order, family, elemtype)                 \
  class FESideTest_##order##_##family##_##elemtype : public FESideTest<order, family, elemtype> { \
  public:                                                               \
  FESideTest_##order##_##family##_##elemtype() :                        \
    FESideTest<order,family,elemtype>() {                               \
    if (unitlog->summarized_logs_enabled())                             \
      this->libmesh_suite_name = "FESideTest";                          \
    else                                                                \
      this->libmesh_suite_name = "FESideTest_" #order "_" #family "_" #elemtype; \
  }                                                                     \
  CPPUNIT_TEST_SUITE( FESideTest_##order##_##family##_##elemtype );     \
  SIDEFETEST                                                            \
  CPPUNIT_TEST_SUITE_END();                                             \
  };                                                                    \
                                                                        \
  CPPUNIT_TEST_SUITE_REGISTRATION( FESideTest_##order##_##family##_##elemtype );


INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, EDGE3);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, EDGE3);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, EDGE3);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, EDGE3);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, EDGE3);

#if LIBMESH_DIM > 1
INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, QUAD9);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, QUAD9);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, QUAD9);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, QUAD9);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, QUAD9);

INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, QUAD8);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, QUAD8);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, QUAD8);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, QUAD8);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, QUAD8);

INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, TRI6);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, TRI6);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, TRI6);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, TRI6);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, TRI6);

INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, TRI7);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, TRI7);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, TRI7);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, TRI7);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, TRI7);
#endif

#if LIBMESH_DIM > 2
INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, HEX27);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, HEX27);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, HEX27);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, HEX27);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, HEX27);
//
INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, TET14);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, TET14);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, TET14);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, TET14);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, TET14);
//
INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, PRISM20);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, PRISM20);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, PRISM20);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, PRISM20);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, PRISM20);
//
INSTANTIATE_FESIDETEST(CONSTANT, SIDE_HIERARCHIC, PRISM21);
INSTANTIATE_FESIDETEST(FIRST, SIDE_HIERARCHIC, PRISM21);
INSTANTIATE_FESIDETEST(SECOND, SIDE_HIERARCHIC, PRISM21);
INSTANTIATE_FESIDETEST(THIRD, SIDE_HIERARCHIC, PRISM21);
INSTANTIATE_FESIDETEST(FOURTH, SIDE_HIERARCHIC, PRISM21);

// The SIDE_HIERARCHIC derivatives on a HEX27 should match differences
// of the shape functions, however its faces are oriented
class FESideDerivativeTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE( FESideDerivativeTest );
  CPPUNIT_TEST( testHex27Second );
  CPPUNIT_TEST_SUITE_END();

public:
  void testHex27Second()
  {
    LOG_UNIT_TEST;

    auto elem = Elem::build(HEX27);
    std::vector<std::unique_ptr<Node>> nodes;
    for (const auto n : make_range(elem->n_nodes()))
      {
        nodes.push_back(Node::build(elem->master_point(n), n));
        elem->set_node(n, nodes.back().get());
      }

    const FEType fe_type(SECOND, SIDE_HIERARCHIC);
    const unsigned int n_dofs = FEInterface::n_shape_functions(fe_type, elem.get());
    // These shapes are at most quadratic in each reference coordinate,
    // so central differences are exact and a large step limits roundoff
    const Real h = 0.1;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
    const auto second_deriv =
      FEInterface::shape_second_deriv_function(fe_type, elem.get());
    // Components of each second derivative: xx, xy, yy, xz, yz, zz
    const unsigned int first[] = {0,0,1,0,1,2}, second[] = {0,1,1,2,2,2};
#endif

    for (const auto perm : make_range(elem->n_permutations()))
      {
        elem->permute(perm);

        // A point inside each face of the reference hex
        for (const auto d : make_range(3u))
          for (const Real side : {-1., 1.})
            {
              Point p(0.3, -0.45, 0.6);
              p(d) = side;

              for (const auto i : make_range(n_dofs))
                for (const auto j : make_range(3u))
                  {
                    // Only tangential derivatives stay on this face
                    if (j == d)
                      continue;

                    Point pp = p, pm = p;
                    pp(j) += h;
                    pm(j) -= h;

                    const Real difference =
                      (FEInterface::shape(fe_type, elem.get(), i, pp) -
                       FEInterface::shape(fe_type, elem.get(), i, pm)) / (2*h);

                    LIBMESH_ASSERT_FP_EQUAL
                      (difference,
                       FEInterface::shape_deriv(fe_type, elem.get(), i, j, p),
                       TOLERANCE);
                  }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
              for (const auto i : make_range(n_dofs))
                for (const auto k : make_range(6))
                  {
                    if (first[k] == d || second[k] == d)
                      continue;

                    Point pp = p, pm = p;
                    pp(second[k]) += h;
                    pm(second[k]) -= h;

                    const Real difference =
                      (FEInterface::shape_deriv(fe_type, elem.get(), i, first[k], pp) -
                       FEInterface::shape_deriv(fe_type, elem.get(), i, first[k], pm)) / (2*h);

                    LIBMESH_ASSERT_FP_EQUAL
                      (difference,
                       second_deriv(fe_type, elem.get(), i, k, p, true),
                       TOLERANCE);
                  }
#endif
            }
      }
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION( FESideDerivativeTest );
#endif
