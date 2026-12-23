#include <libmesh/boundary_info.h>
#include <libmesh/const_function.h>
#include <libmesh/constraint_elimination_dof_map.h>
#include <libmesh/dense_matrix.h>
#include <libmesh/dense_vector.h>
#include <libmesh/dirichlet_boundaries.h>
#include <libmesh/dof_map.h>
#include <libmesh/elem.h>
#include <libmesh/equation_systems.h>
#include <libmesh/fe.h>
#include <libmesh/fem_context.h>
#include <libmesh/fem_system.h>
#include <libmesh/libmesh_exceptions.h>
#include <libmesh/linear_implicit_system.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/mesh_refinement.h>
#include <libmesh/newmark_system.h>
#include <libmesh/newton_solver.h>
#include <libmesh/nonlinear_implicit_system.h>
#include <libmesh/nonlinear_solver.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/parameter_vector.h>
#include <libmesh/periodic_boundary.h>
#include <libmesh/point_locator_base.h>
#include <libmesh/petsc_diff_solver.h>
#include <libmesh/petsc_linear_solver.h>
#include <libmesh/petsc_matrix.h>
#include <libmesh/qoi_set.h>
#include <libmesh/quadrature_gauss.h>
#include <libmesh/reduced_sparse_matrix.h>
#include <libmesh/reduced_vector.h>
#include <libmesh/sensitivity_data.h>
#include <libmesh/static_condensation.h>
#include <libmesh/static_condensation_dof_map.h>
#include <libmesh/steady_solver.h>

#include <initializer_list>
#include <regex>
#include <set>
#include <tuple>

#include "test_comm.h"
#include "libmesh_cppunit.h"

using namespace libMesh;

// The tests use PETSc solvers and a mesh with hanging nodes, periodic and Dirichlet constraints
#if defined(LIBMESH_HAVE_PETSC) && defined(LIBMESH_ENABLE_AMR) &&                                  \
    defined(LIBMESH_ENABLE_PERIODIC) && defined(LIBMESH_ENABLE_DIRICHLET) && LIBMESH_DIM > 1

namespace
{
/**
 * An affine function, whose nodal interpolant does not depend on the degree of freedom numbering
 */
Number
affine_function(const Point & p, const Parameters &, const std::string &, const std::string &)
{
  return 1. + p(0) + 2. * p(1);
}

/**
 * Residual and Jacobian of -div((1 + u^2) grad u) + u_x = 1, a nonlinear problem whose Newton
 * iterates pass through states that violate no constraint only if the solver forms C y + h
 */
class NonlinearDiffusion : public NonlinearImplicitSystem::ComputeResidualandJacobian
{
public:
  virtual void residual_and_jacobian(const NumericVector<Number> & soln,
                                     NumericVector<Number> * residual,
                                     SparseMatrix<Number> * jacobian,
                                     NonlinearImplicitSystem & sys) override
  {
    const DofMap & dof_map = sys.get_dof_map();
    const FEType fe_type = dof_map.variable_type(0);
    std::unique_ptr<FEBase> fe(FEBase::build(2, fe_type));
    QGauss qrule(2, fe_type.default_quadrature_order());
    fe->attach_quadrature_rule(&qrule);
    const auto & JxW = fe->get_JxW();
    const auto & phi = fe->get_phi();
    const auto & dphi = fe->get_dphi();

    std::vector<dof_id_type> dofs;
    DenseVector<Number> Re;
    DenseMatrix<Number> Ke;
    for (const Elem * elem : sys.get_mesh().active_local_element_ptr_range())
      {
        dof_map.dof_indices(elem, dofs);
        fe->reinit(elem);
        const auto n = dofs.size();
        Re.resize(n);
        Ke.resize(n, n);
        for (const auto qp : index_range(JxW))
          {
            Number u = 0;
            Gradient grad_u;
            for (const auto j : make_range(n))
              {
                u += phi[j][qp] * soln(dofs[j]);
                grad_u.add_scaled(dphi[j][qp], soln(dofs[j]));
              }
            const Number k = 1. + u * u;
            for (const auto i : make_range(n))
              {
                Re(i) += JxW[qp] * (k * grad_u * dphi[i][qp] + (grad_u(0) - 1.) * phi[i][qp]);
                for (const auto j : make_range(n))
                  Ke(i, j) += JxW[qp] * (k * dphi[j][qp] * dphi[i][qp] +
                                         2. * u * phi[j][qp] * (grad_u * dphi[i][qp]) +
                                         dphi[j][qp](0) * phi[i][qp]);
              }
          }
        dof_map.constrain_element_matrix_and_vector(Ke, Re, dofs, false);
        if (residual)
          residual->add_vector(Re, dofs);
        if (jacobian)
          {
#ifdef LIBMESH_HAVE_EIGEN
            // A statically condensed Jacobian accumulates element matrices by element
            if (auto * sc = dynamic_cast<StaticCondensation *>(jacobian))
              sc->set_current_elem(*elem);
#endif
            jacobian->add_matrix(Ke, dofs);
          }
      }
  }
};

/**
 * Caps the solution from above, so a variational inequality solve has active bounds
 */
class UpperBound : public NonlinearImplicitSystem::ComputeBounds
{
public:
  explicit UpperBound(Real cap) : _cap(cap) {}

  virtual void bounds(NumericVector<Number> &,
                      NumericVector<Number> & XU,
                      NonlinearImplicitSystem &) override
  {
    for (const auto i : make_range(XU.first_local_index(), XU.last_local_index()))
      XU.set(i, _cap);
    XU.close();
  }

private:
  const Real _cap;
};

/**
 * The residual and Jacobian of the Laplacian with a zero-mean source, -div(grad u) = x - 1/2, whose
 * fully periodic solutions differ by constants
 */
class PeriodicPoisson : public NonlinearImplicitSystem::ComputeResidualandJacobian
{
public:
  virtual void residual_and_jacobian(const NumericVector<Number> & soln,
                                     NumericVector<Number> * residual,
                                     SparseMatrix<Number> * jacobian,
                                     NonlinearImplicitSystem & sys) override
  {
    const DofMap & dof_map = sys.get_dof_map();
    const FEType fe_type = dof_map.variable_type(0);
    std::unique_ptr<FEBase> fe(FEBase::build(2, fe_type));
    QGauss qrule(2, fe_type.default_quadrature_order());
    fe->attach_quadrature_rule(&qrule);
    const auto & JxW = fe->get_JxW();
    const auto & phi = fe->get_phi();
    const auto & dphi = fe->get_dphi();
    const auto & xyz = fe->get_xyz();

    std::vector<dof_id_type> dofs;
    DenseVector<Number> Re;
    DenseMatrix<Number> Ke;
    for (const Elem * elem : sys.get_mesh().active_local_element_ptr_range())
      {
        dof_map.dof_indices(elem, dofs);
        fe->reinit(elem);
        const auto n = dofs.size();
        Re.resize(n);
        Ke.resize(n, n);
        for (const auto qp : index_range(JxW))
          for (const auto i : make_range(n))
            {
              Re(i) -= JxW[qp] * (xyz[qp](0) - 0.5) * phi[i][qp];
              for (const auto j : make_range(n))
                {
                  Ke(i, j) += JxW[qp] * dphi[j][qp] * dphi[i][qp];
                  Re(i) += JxW[qp] * dphi[j][qp] * dphi[i][qp] * soln(dofs[j]);
                }
            }
        dof_map.constrain_element_matrix_and_vector(Ke, Re, dofs, false);
        if (residual)
          residual->add_vector(Re, dofs);
        if (jacobian)
          jacobian->add_matrix(Ke, dofs);
      }
  }
};

/**
 * The constants, the null space of the fully periodic Laplacian
 */
class Constants : public NonlinearImplicitSystem::ComputeVectorSubspace
{
public:
  virtual void operator()(std::vector<NumericVector<Number> *> & sp,
                          NonlinearImplicitSystem & sys) override
  {
    _mode = sys.solution->zero_clone();
    _mode->add(1.);
    _mode->close();
    sp.push_back(_mode.get());
  }

private:
  std::unique_ptr<NumericVector<Number>> _mode;
};

/**
 * Constrains the first variable to equal the second at the nodes on one boundary, so that the
 * constrained degrees of freedom of one variable depend on those of another
 */
class CrossVariableConstraint : public System::Constraint
{
public:
  CrossVariableConstraint(System & sys, boundary_id_type bid) : _sys(sys), _bid(bid) {}

  virtual void constrain() override
  {
    const auto sys_num = _sys.number();
    const MeshBase & mesh = _sys.get_mesh();
    for (const Node * node : mesh.node_ptr_range())
      if (mesh.get_boundary_info().has_boundary_id(node, _bid))
        {
          DofConstraintRow row;
          row[node->dof_number(sys_num, 1, 0)] = 1.;
          _sys.get_dof_map().add_constraint_row(node->dof_number(sys_num, 0, 0), row);
        }
  }

private:
  System & _sys;
  const boundary_id_type _bid;
};

/**
 * Constrains the dof on the first vertex of element 0 to equal the first interior dof of the
 * element, so that a condensed dof is a constraining dof
 */
class InteriorConstrainingDofConstraint : public System::Constraint
{
public:
  InteriorConstrainingDofConstraint(System & sys) : _sys(sys) {}

  virtual void constrain() override
  {
    const auto sys_num = _sys.number();
    const Elem * const elem = _sys.get_mesh().query_elem_ptr(0);
    if (!elem || elem->processor_id() != _sys.processor_id())
      return;
    // HIERARCHIC interior dofs belong to the element, not to its interior node
    DofConstraintRow row;
    row[elem->dof_number(sys_num, 0, 0)] = 1.;
    _sys.get_dof_map().add_constraint_row(elem->node_ref(0).dof_number(sys_num, 0, 0), row);
  }

private:
  System & _sys;
};

/**
 * Assembles the matrix of the linear operator -div(grad u) + u_x into \p mat outside of any solve,
 * with homogeneous constraints. The advection term makes the operator non-symmetric, so that the
 * test can tell a constrained row of C^T K C from a constrained column. The
 * ComputeResidualandJacobian objects above instead assemble a residual and its Jacobian for
 * nonlinear solves
 */
void assemble_operator(const System & sys, SparseMatrix<Number> & mat)
{
  const MeshBase & mesh = sys.get_mesh();
  const DofMap & dof_map = sys.get_dof_map();
  const FEType fe_type = dof_map.variable_type(0);

  std::unique_ptr<FEBase> fe(FEBase::build(2, fe_type));
  QGauss qrule(2, fe_type.default_quadrature_order());
  fe->attach_quadrature_rule(&qrule);
  const auto & JxW = fe->get_JxW();
  const auto & phi = fe->get_phi();
  const auto & dphi = fe->get_dphi();

  std::vector<dof_id_type> dof_indices;
  DenseMatrix<Number> Ke;

  for (const Elem * elem : mesh.active_local_element_ptr_range())
    {
      dof_map.dof_indices(elem, dof_indices);
      fe->reinit(elem);
      Ke.resize(dof_indices.size(), dof_indices.size());
      for (const auto qp : index_range(JxW))
        for (const auto i : index_range(dof_indices))
          for (const auto j : index_range(dof_indices))
            Ke(i, j) += JxW[qp] * (dphi[i][qp] * dphi[j][qp] + phi[i][qp] * dphi[j][qp](0));

      // Homogeneous condensation: the element matrix becomes C^T K C on unconstrained rows and
      // columns
      dof_map.constrain_element_matrix(Ke, dof_indices, false);
      mat.add_matrix(Ke, dof_indices);
    }
  mat.close();
}

/**
 * Refines the active element of the unit-square test meshes that contains the point (0.375,
 * 0.375). That element touches no boundary, so its hanging nodes are constrained only by
 * refinement, away from the Dirichlet boundary and the periodic seam
 */
void refine_interior_element(MeshBase & mesh)
{
  // Building the locator is collective. A rank that does not hold the element gets null
  auto locator = mesh.sub_point_locator();
  locator->enable_out_of_mesh_mode();
  if (const Elem * elem = (*locator)(Point(0.375, 0.375)))
    mesh.elem_ref(elem->id()).set_refinement_flag(Elem::REFINE);
  MeshRefinement(mesh).refine_elements();
}

/**
 * Adds the constrained load vector of f = 1 + x on the first variable of \p sys to \p vec,
 * inserting with full dof indices
 */
void assemble_load(const System & sys, NumericVector<Number> & vec)
{
  const DofMap & dof_map = sys.get_dof_map();
  const FEType fe_type = dof_map.variable_type(0);

  std::unique_ptr<FEBase> fe(FEBase::build(2, fe_type));
  QGauss qrule(2, fe_type.default_quadrature_order());
  fe->attach_quadrature_rule(&qrule);
  const auto & JxW = fe->get_JxW();
  const auto & phi = fe->get_phi();
  const auto & xyz = fe->get_xyz();

  std::vector<dof_id_type> dof_indices;
  DenseVector<Number> Fe;

  for (const Elem * elem : sys.get_mesh().active_local_element_ptr_range())
    {
      dof_map.dof_indices(elem, dof_indices);
      fe->reinit(elem);
      Fe.resize(dof_indices.size());
      for (const auto qp : index_range(JxW))
        for (const auto i : index_range(dof_indices))
          Fe(i) += JxW[qp] * phi[i][qp] * (1 + xyz[qp](0));

      // The vector becomes C^T F on unconstrained rows
      dof_map.constrain_element_vector(Fe, dof_indices, false);
      vec.add_vector(Fe, dof_indices);
    }
  vec.close();
}

/**
 * Assembles the linear problem -div(grad u) + u_x = 1 with heterogeneous constraints, and the
 * derivative of the quantity of interest given by the integral of u
 */
class LinearAdvectionDiffusion : public System::Assembly, public System::QOIDerivative
{
public:
  explicit LinearAdvectionDiffusion(LinearImplicitSystem & sys) : _sys(sys) {}

  virtual void assemble() override { this->assemble_into(_sys.matrix, _sys.rhs, nullptr); }

  virtual void qoi_derivative(const QoISet &, bool, bool) override
  {
    this->assemble_into(nullptr, nullptr, &_sys.add_adjoint_rhs(0));
  }

private:
  void assemble_into(SparseMatrix<Number> * mat,
                     NumericVector<Number> * rhs,
                     NumericVector<Number> * qoi_rhs)
  {
    const DofMap & dof_map = _sys.get_dof_map();
    const FEType fe_type = dof_map.variable_type(0);
    std::unique_ptr<FEBase> fe(FEBase::build(2, fe_type));
    QGauss qrule(2, fe_type.default_quadrature_order());
    fe->attach_quadrature_rule(&qrule);
    const auto & JxW = fe->get_JxW();
    const auto & phi = fe->get_phi();
    const auto & dphi = fe->get_dphi();

    std::vector<dof_id_type> dofs;
    DenseMatrix<Number> Ke;
    DenseVector<Number> Fe;
    for (const Elem * elem : _sys.get_mesh().active_local_element_ptr_range())
      {
        dof_map.dof_indices(elem, dofs);
        fe->reinit(elem);
        const auto n = dofs.size();
        Ke.resize(n, n);
        Fe.resize(n);
        for (const auto qp : index_range(JxW))
          for (const auto i : make_range(n))
            {
              Fe(i) += JxW[qp] * phi[i][qp];
              for (const auto j : make_range(n))
                Ke(i, j) += JxW[qp] * (dphi[j][qp] * dphi[i][qp] + dphi[j][qp](0) * phi[i][qp]);
            }
        if (qoi_rhs)
          {
            dof_map.constrain_element_vector(Fe, dofs, false);
            qoi_rhs->add_vector(Fe, dofs);
          }
        else
          {
            // The asymmetric constraint rows give the constrained values in the full solve and
            // are dropped in the reduced solve
            dof_map.heterogenously_constrain_element_matrix_and_vector(Ke, Fe, dofs);
            mat->add_matrix(Ke, dofs);
            rhs->add_vector(Fe, dofs);
          }
      }
  }

  LinearImplicitSystem & _sys;
};

/**
 * The steady nonlinear problem -div((1 + u^2) grad u) + u_x = 1 as an FEMSystem with a single
 * variable u
 */
class NonlinearDiffusionFEMSystem : public FEMSystem
{
public:
  NonlinearDiffusionFEMSystem(EquationSystems & es, const std::string & name, unsigned int number)
    : FEMSystem(es, name, number)
  {
  }

  virtual void init_context(DiffContext & context) override
  {
    FEMContext & c = cast_ref<FEMContext &>(context);
    FEBase * fe;
    c.get_element_fe(_u, fe);
    fe->get_JxW();
    fe->get_phi();
    fe->get_dphi();

    // FEMSystem reinitializes the side FE on boundary sides, which have no terms here
    FEBase * side_fe;
    c.get_side_fe(_u, side_fe);
    side_fe->get_nothing();
  }

  virtual bool element_time_derivative(bool request_jacobian, DiffContext & context) override
  {
    FEMContext & c = cast_ref<FEMContext &>(context);
    FEBase * fe;
    c.get_element_fe(_u, fe);
    const auto & JxW = fe->get_JxW();
    const auto & phi = fe->get_phi();
    const auto & dphi = fe->get_dphi();
    auto & F = c.get_elem_residual(_u);
    auto & K = c.get_elem_jacobian(_u, _u);
    const auto n = c.n_dof_indices(_u);
    for (const auto qp : index_range(JxW))
      {
        const Number u = c.interior_value(_u, qp);
        const Gradient grad_u = c.interior_gradient(_u, qp);
        const Number k = 1. + u * u;
        for (const auto i : make_range(n))
          {
            F(i) += JxW[qp] * (k * grad_u * dphi[i][qp] + (grad_u(0) - 1.) * phi[i][qp]);
            if (request_jacobian)
              for (const auto j : make_range(n))
                K(i, j) += c.get_elem_solution_derivative() * JxW[qp] *
                           (k * dphi[j][qp] * dphi[i][qp] +
                            2. * u * phi[j][qp] * (grad_u * dphi[i][qp]) +
                            dphi[j][qp](0) * phi[i][qp]);
          }
      }
    return request_jacobian;
  }

private:
  /// The only variable
  static constexpr unsigned int _u = 0;
};

/**
 * The steady nonlinear problem -div((1 + u^2) grad u) + u_x = lambda with the SCALAR equation
 * lambda = 1, which is a nonlocal term. The element terms couple u to lambda
 */
class ScalarSourceFEMSystem : public FEMSystem
{
public:
  ScalarSourceFEMSystem(EquationSystems & es, const std::string & name, unsigned int number)
    : FEMSystem(es, name, number)
  {
  }

  virtual void init_context(DiffContext & context) override
  {
    FEMContext & c = cast_ref<FEMContext &>(context);
    FEBase * fe;
    c.get_element_fe(_u, fe);
    fe->get_JxW();
    fe->get_phi();
    fe->get_dphi();

    // FEMSystem reinitializes the side FE on boundary sides, which have no terms here
    FEBase * side_fe;
    c.get_side_fe(_u, side_fe);
    side_fe->get_nothing();

    // FEMSystem also reinitializes the FE objects of the SCALAR variable, whose values come from
    // its dofs
    FEBase * scalar_fe;
    c.get_element_fe(_lambda, scalar_fe);
    scalar_fe->get_nothing();
    c.get_side_fe(_lambda, scalar_fe);
    scalar_fe->get_nothing();
  }

  virtual bool element_time_derivative(bool request_jacobian, DiffContext & context) override
  {
    FEMContext & c = cast_ref<FEMContext &>(context);
    FEBase * fe;
    c.get_element_fe(_u, fe);
    const auto & JxW = fe->get_JxW();
    const auto & phi = fe->get_phi();
    const auto & dphi = fe->get_dphi();
    const Number lambda = c.get_elem_solution(_lambda)(0);
    const Real d = c.get_elem_solution_derivative();
    auto & F = c.get_elem_residual(_u);
    auto & Kuu = c.get_elem_jacobian(_u, _u);
    auto & Kul = c.get_elem_jacobian(_u, _lambda);
    const auto n = c.n_dof_indices(_u);
    for (const auto qp : index_range(JxW))
      {
        const Number u = c.interior_value(_u, qp);
        const Gradient grad_u = c.interior_gradient(_u, qp);
        const Number k = 1. + u * u;
        for (const auto i : make_range(n))
          {
            F(i) += JxW[qp] * (k * grad_u * dphi[i][qp] + (grad_u(0) - lambda) * phi[i][qp]);
            if (request_jacobian)
              {
                for (const auto j : make_range(n))
                  Kuu(i, j) += d * JxW[qp] *
                               (k * dphi[j][qp] * dphi[i][qp] +
                                2. * u * phi[j][qp] * (grad_u * dphi[i][qp]) +
                                dphi[j][qp](0) * phi[i][qp]);
                Kul(i, 0) -= d * JxW[qp] * phi[i][qp];
              }
          }
      }
    return request_jacobian;
  }

  virtual bool nonlocal_time_derivative(bool request_jacobian, DiffContext & context) override
  {
    FEMContext & c = cast_ref<FEMContext &>(context);
    c.get_elem_residual(_lambda)(0) += c.get_elem_solution(_lambda)(0) - 1.;
    if (request_jacobian)
      c.get_elem_jacobian(_lambda, _lambda)(0, 0) += c.get_elem_solution_derivative();
    return request_jacobian;
  }

private:
  /// The field variable
  static constexpr unsigned int _u = 0;
  /// The SCALAR variable
  static constexpr unsigned int _lambda = 1;
};

/**
 * A \p LinearImplicitSystem that exposes its restriction to the reduced space
 */
class RestrictingSystem : public LinearImplicitSystem
{
public:
  using LinearImplicitSystem::LinearImplicitSystem;
  using LinearImplicitSystem::restrict_to_reduced_space;
};

/**
 * \returns The options prefix of a PETSc object
 */
std::string
prefix_of(PetscObject obj)
{
  const char * prefix;
  LibmeshPetscCallA(PETSC_COMM_WORLD, PetscObjectGetOptionsPrefix(obj, &prefix));
  return std::string(prefix ? prefix : "");
}

/**
 * \returns The type of a PETSc object
 */
std::string
type_of(PetscObject obj)
{
  const char * type;
  LibmeshPetscCallA(PETSC_COMM_WORLD, PetscObjectGetType(obj, &type));
  return std::string(type);
}
}

class ConstraintEliminationTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE(ConstraintEliminationTest);

  CPPUNIT_TEST(testReducedOperator);
  CPPUNIT_TEST(testReducedVector);
  CPPUNIT_TEST(testDualVectorTypes);
  CPPUNIT_TEST(testReducedOptionsPrefix);
  CPPUNIT_TEST(testDualVectorIO);
#ifdef LIBMESH_ENABLE_EXCEPTIONS
  CPPUNIT_TEST(testUnsupportedOperations);
#endif
  CPPUNIT_TEST(testReducedLinearSolve);
  CPPUNIT_TEST(testReducedDiffSolve);
  CPPUNIT_TEST(testReducedSolve);
  CPPUNIT_TEST(testCrossVariableConstraintDofs);
  CPPUNIT_TEST(testReducedBounds);
  CPPUNIT_TEST(testReducedNullSpace);
#ifdef LIBMESH_HAVE_EIGEN
  CPPUNIT_TEST(testCondensedReducedSolve);
  CPPUNIT_TEST(testCondensedReducedDiffSolve);
  CPPUNIT_TEST(testCondensedNonlocalJacobian);
#ifdef LIBMESH_ENABLE_EXCEPTIONS
  CPPUNIT_TEST(testCondensedConstrainingDof);
#endif
#endif

  CPPUNIT_TEST_SUITE_END();

private:
  /**
   * On a mesh with hanging nodes, a periodic pair of sides and a Dirichlet side, the reduced
   * matrix assembled with full indices must equal the unconstrained rows and columns of the full
   * constrained matrix, and every constrained degree of freedom must be eliminated
   */
  void testReducedOperator()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    // build_square's boundary ids: 0 bottom, 1 right, 2 top, 3 left
    EquationSystems es(mesh);
    auto & full_sys = es.add_system<LinearImplicitSystem>("full");
    auto & reduced_sys = es.add_system<LinearImplicitSystem>("reduced_sys");
    reduced_sys.create_constraint_elimination();

    for (System * sys : {static_cast<System *>(&full_sys), static_cast<System *>(&reduced_sys)})
      {
        const auto u = sys->add_variable("u", SECOND, LAGRANGE);
        PeriodicBoundary periodic(RealVectorValue(0., 1.));
        periodic.myboundary = 0;
        periodic.pairedboundary = 2;
        sys->get_dof_map().add_periodic_boundary(periodic);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(1.)));
      }

    // Refine one element to create hanging nodes
    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);

    es.init();

    const DofMap & dof_map = full_sys.get_dof_map();
    const auto & reduced_map = reduced_sys.get_dof_map().get_constraint_elimination();
    CPPUNIT_ASSERT(dof_map.n_constrained_dofs() > 0);
    CPPUNIT_ASSERT_EQUAL(dof_map.n_dofs() - dof_map.n_constrained_dofs(), reduced_map.n_dofs());

    assemble_operator(full_sys, *full_sys.matrix);
    assemble_operator(reduced_sys, *reduced_sys.matrix);

    // Both systems number their full dofs alike, so the reduced matrix's rows and columns are
    // the unconstrained rows and columns of the full matrix
    const std::vector<numeric_index_type> retained(reduced_map.local_retained_dofs().begin(),
                                                   reduced_map.local_retained_dofs().end());
    auto expected = SparseMatrix<Number>::build(full_sys.comm());
    full_sys.matrix->create_submatrix(*expected, retained, retained);

    const auto & reduced = cast_ref<ReducedSparseMatrix<Number> &>(*reduced_sys.matrix);
    std::vector<numeric_index_type> cols;
    std::vector<Number> vals;
    for (const auto i : index_range(retained))
      {
        expected->get_row(expected->row_start() + i, cols, vals);
        for (const auto k : index_range(cols))
          LIBMESH_ASSERT_NUMBERS_EQUAL(
              vals[k], reduced(reduced_map.first_dof() + i, cols[k]), TOLERANCE * TOLERANCE);
      }

    // The reduced operator has no other entries
    LIBMESH_ASSERT_FP_EQUAL(expected->l1_norm(), reduced.l1_norm(), TOLERANCE * TOLERANCE);
  }

  /**
   * A \p ReducedVector assembled with full indices must equal the unconstrained entries of the
   * full constrained vector, read with reduced indices. Restriction and prolongation must invert
   * each other on vectors that satisfy the constraints
   */
  void testReducedVector()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & sys = es.add_system<LinearImplicitSystem>("sys");
    sys.create_constraint_elimination();
    const auto u = sys.add_variable("u", SECOND, LAGRANGE);
    PeriodicBoundary periodic(RealVectorValue(0., 1.));
    periodic.myboundary = 0;
    periodic.pairedboundary = 2;
    sys.get_dof_map().add_periodic_boundary(periodic);
    sys.get_dof_map().add_dirichlet_boundary(
        DirichletBoundary({3}, {u}, ConstFunction<Number>(2.)));

    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);

    es.init();

    const DofMap & dof_map = sys.get_dof_map();
    const auto & reduced_map = dof_map.get_constraint_elimination();
    const auto & retained = reduced_map.local_retained_dofs();
    CPPUNIT_ASSERT(dof_map.n_constrained_dofs() > 0);

    // Insertion with full indices drops the constrained rows
    auto full = NumericVector<Number>::build(sys.comm());
    full->init(dof_map.n_dofs(), dof_map.n_local_dofs(), false, PARALLEL);
    ReducedVector<Number> reduced(sys.comm(), reduced_map, PARALLEL);
    reduced_map.init_vector(reduced);
    CPPUNIT_ASSERT_EQUAL(numeric_index_type(reduced_map.n_dofs()), reduced.size());
    CPPUNIT_ASSERT_EQUAL(numeric_index_type(reduced_map.first_dof()), reduced.first_local_index());
    assemble_load(sys, *full);
    assemble_load(sys, reduced);
    Real retained_l1 = 0;
    for (const auto i : index_range(retained))
      {
        LIBMESH_ASSERT_NUMBERS_EQUAL(
            (*full)(retained[i]), reduced(reduced_map.first_dof() + i), TOLERANCE * TOLERANCE);
        retained_l1 += std::abs((*full)(retained[i]));
      }
    sys.comm().sum(retained_l1);
    LIBMESH_ASSERT_FP_EQUAL(retained_l1, reduced.l1_norm(), TOLERANCE * TOLERANCE);

    // Clones stay on the reduced space
    const auto clone = reduced.clone();
    CPPUNIT_ASSERT(dynamic_cast<ReducedVector<Number> *>(clone.get()));
    LIBMESH_ASSERT_FP_EQUAL(reduced.l1_norm(), clone->l1_norm(), TOLERANCE * TOLERANCE);
    CPPUNIT_ASSERT(dynamic_cast<ReducedVector<Number> *>(reduced.zero_clone().get()));

    // y has entries 1 + full index, and x = C y + h satisfies the constraints
    ReducedVector<Number> y(sys.comm(), reduced_map, PARALLEL);
    reduced_map.init_vector(y);
    for (const auto dof : retained)
      y.set(dof, 1. + dof);
    y.close();
    auto x = full->zero_clone();
    reduced_map.prolong(y, *x, /*homogeneous=*/false);
    for (const auto dof : retained)
      LIBMESH_ASSERT_NUMBERS_EQUAL((*x)(dof), 1. + dof, TOLERANCE * TOLERANCE);
    auto x_ghosted = NumericVector<Number>::build(sys.comm());
    x_ghosted->init(
        dof_map.n_dofs(), dof_map.n_local_dofs(), dof_map.get_send_list(), false, GHOSTED);
    x->localize(*x_ghosted, dof_map.get_send_list());
    Real constraint_error = dof_map.max_constraint_error(sys, x_ghosted.get()).first;
    sys.comm().max(constraint_error);
    LIBMESH_ASSERT_FP_EQUAL(0., constraint_error, TOLERANCE * TOLERANCE);

    // Restriction inverts prolongation
    ReducedVector<Number> ry(sys.comm(), reduced_map, GHOSTED);
    reduced_map.init_vector(ry);
    reduced_map.restrict_vector(*x, ry);
    ry -= y;
    LIBMESH_ASSERT_FP_EQUAL(0., ry.linfty_norm(), TOLERANCE * TOLERANCE);

    // Prolongation of the retained entries leaves the other entries unchanged
    *x = 7.;
    reduced_map.prolong_retained(y, *x);
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      LIBMESH_ASSERT_NUMBERS_EQUAL(
          (*x)(i), dof_map.is_constrained_dof(i) ? Number(7.) : Number(1. + i), TOLERANCE * TOLERANCE);
  }

  /**
   * Under constraint elimination, dual vectors are \p ReducedVector objects on the reduced space,
   * before and after the mesh changes, and every other vector stays on the full space
   */
  void testDualVectorTypes()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD4);

    EquationSystems es(mesh);
    auto & sys = es.add_system<LinearImplicitSystem>("sys");
    // rhs and this dual vector exist before the elimination does
    sys.add_sensitivity_rhs(0);
    sys.create_constraint_elimination();
    const auto u = sys.add_variable("u", FIRST, LAGRANGE);
    sys.get_dof_map().add_dirichlet_boundary(
        DirichletBoundary({3}, {u}, ConstFunction<Number>(1.)));
    sys.add_adjoint_rhs(0, GHOSTED);
    sys.add_vector("full", false);
    sys.add_sensitivity_solution(0);
    es.init();
    // A dual vector added after init() should be initialized on the reduced space
    sys.add_adjoint_rhs(1);

    const DofMap & dof_map = sys.get_dof_map();
    CPPUNIT_ASSERT(dof_map.n_constrained_dofs() > 0);

    const auto check = [&sys, &dof_map]() {
      const auto & reduced_map = dof_map.get_constraint_elimination();
      for (const NumericVector<Number> * vec :
           std::initializer_list<const NumericVector<Number> *>{sys.rhs,
                                                                &sys.get_sensitivity_rhs(0),
                                                                &sys.get_adjoint_rhs(0),
                                                                &sys.get_adjoint_rhs(1)})
        {
          const auto * const reduced = dynamic_cast<const ReducedVector<Number> *>(vec);
          CPPUNIT_ASSERT(reduced);
          CPPUNIT_ASSERT(&reduced_map == &reduced->reduced_dof_map());
          CPPUNIT_ASSERT_EQUAL(numeric_index_type(reduced_map.n_dofs()), vec->size());
          CPPUNIT_ASSERT_EQUAL(numeric_index_type(reduced_map.n_local_dofs()), vec->local_size());
        }
      CPPUNIT_ASSERT(&sys.get_vector("RHS Vector") == sys.rhs);
      if (sys.n_processors() > 1)
        CPPUNIT_ASSERT_EQUAL(GHOSTED, sys.get_adjoint_rhs(0).type());

      for (const NumericVector<Number> * vec :
           std::initializer_list<const NumericVector<Number> *>{sys.solution.get(),
                                                                &sys.get_vector("full"),
                                                                &sys.get_sensitivity_solution(0)})
        {
          CPPUNIT_ASSERT(!dynamic_cast<const ReducedVector<Number> *>(vec));
          CPPUNIT_ASSERT_EQUAL(numeric_index_type(dof_map.n_dofs()), vec->size());
        }
    };
    check();

    // Refinement changes both spaces, so every vector must follow its own
    const dof_id_type old_n_dofs = dof_map.n_dofs();
    MeshRefinement(mesh).uniformly_refine(1);
    es.reinit();
    CPPUNIT_ASSERT(dof_map.n_dofs() > old_n_dofs);
    check();
  }

  /**
   * Under constraint elimination, the PETSc matrix and vectors of the reduced space read options
   * with the options prefix of the system
   */
  void testReducedOptionsPrefix()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD4);

    EquationSystems es(mesh);
    auto & sys = es.add_system<RestrictingSystem>("sys");
    sys.create_constraint_elimination();
    const auto u = sys.add_variable("u", FIRST, LAGRANGE);
    sys.get_dof_map().add_dirichlet_boundary(
        DirichletBoundary({3}, {u}, ConstFunction<Number>(1.)));
    sys.set_options_prefix("sys_");
    es.init();

    const auto vec_prefix = [](const NumericVector<Number> & vec)
    { return prefix_of((PetscObject)cast_ref<const PetscVector<Number> &>(vec).vec()); };

    CPPUNIT_ASSERT(dynamic_cast<ReducedSparseMatrix<Number> *>(sys.matrix));
    CPPUNIT_ASSERT_EQUAL(
        std::string("sys_"),
        prefix_of((PetscObject)cast_ref<PetscMatrixBase<Number> &>(*sys.matrix).mat()));
    CPPUNIT_ASSERT_EQUAL(std::string("sys_"), vec_prefix(*sys.rhs));
    CPPUNIT_ASSERT_EQUAL(std::string("sys_"),
                         vec_prefix(*sys.restrict_to_reduced_space(*sys.solution)));
  }

  /**
   * Writes the solution and the additional vectors of a system with constraint elimination, in
   * serial and in parallel files, and reads them into a new system on the same mesh. Parallel
   * files require the partition of the written mesh. A dual vector is written as its zero
   * embedding in the full space, and it is restricted when it is read
   */
  void testDualVectorIO()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD4);

    for (const unsigned int parallel_files : {0u, unsigned(EquationSystems::WRITE_PARALLEL_FILES)})
      {
        const std::string es_file = "constraint_elimination_io.xda";
        const auto add_system = [](EquationSystems & es) -> LinearImplicitSystem & {
          auto & sys = es.add_system<LinearImplicitSystem>("sys");
          sys.create_constraint_elimination();
          sys.get_dof_map().add_dirichlet_boundary(
              DirichletBoundary({3}, {0}, ConstFunction<Number>(1.)));
          return sys;
        };
        {
          EquationSystems es(mesh);
          auto & sys = add_system(es);
          sys.add_variable("u", FIRST, LAGRANGE);
          sys.add_adjoint_rhs(0);
          sys.add_vector("full", false);
          es.init();

          sys.project_solution(affine_function, nullptr, es.parameters);
          sys.get_vector("full") = *sys.solution;
          const auto & reduced_map = sys.get_dof_map().get_constraint_elimination();
          reduced_map.restrict_vector(*sys.solution, sys.get_adjoint_rhs(0));
          reduced_map.restrict_vector(*sys.solution, *sys.rhs);
          *sys.rhs *= 2.;

          es.write(es_file,
                   EquationSystems::WRITE_DATA | EquationSystems::WRITE_ADDITIONAL_DATA |
                       parallel_files);
        }

        EquationSystems es(mesh);
        // The constraint elimination must exist before the read initializes the system
        auto & sys = add_system(es);
        es.read(es_file,
                EquationSystems::READ_HEADER | EquationSystems::READ_DATA |
                    EquationSystems::READ_ADDITIONAL_DATA);

        const DofMap & dof_map = sys.get_dof_map();
        CPPUNIT_ASSERT(dof_map.n_constrained_dofs() > 0);
        const auto & reduced_map = dof_map.get_constraint_elimination();
        CPPUNIT_ASSERT(dynamic_cast<ReducedVector<Number> *>(sys.rhs));

        // The read gives a vector unknown to this system the full space. Its constrained entries
        // must hold zeros
        const auto read_solution = sys.solution->clone();
        sys.project_solution(affine_function, nullptr, es.parameters);
        const NumericVector<Number> & expected = *sys.solution;
        const NumericVector<Number> & read_adjoint_rhs = sys.get_vector("adjoint_rhs0");
        CPPUNIT_ASSERT_EQUAL(numeric_index_type(dof_map.n_dofs()), read_adjoint_rhs.size());
        for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
          {
            LIBMESH_ASSERT_NUMBERS_EQUAL(expected(i), (*read_solution)(i), TOLERANCE * TOLERANCE);
            LIBMESH_ASSERT_NUMBERS_EQUAL(
                expected(i), sys.get_vector("full")(i), TOLERANCE * TOLERANCE);
            LIBMESH_ASSERT_NUMBERS_EQUAL(dof_map.is_constrained_dof(i) ? Number(0) : expected(i),
                                         read_adjoint_rhs(i),
                                         TOLERANCE * TOLERANCE);
          }

        // Making that vector a dual vector restricts it
        const auto * const adjoint_rhs =
            dynamic_cast<const ReducedVector<Number> *>(&sys.add_adjoint_rhs(0));
        CPPUNIT_ASSERT(adjoint_rhs);
        ReducedVector<Number> expected_reduced(sys.comm(), reduced_map, PARALLEL);
        reduced_map.init_vector(expected_reduced);
        reduced_map.restrict_vector(expected, expected_reduced);
        for (const auto i : make_range(reduced_map.first_dof(), reduced_map.end_dof()))
          {
            LIBMESH_ASSERT_NUMBERS_EQUAL(
                expected_reduced(i), (*adjoint_rhs)(i), TOLERANCE * TOLERANCE);
            LIBMESH_ASSERT_NUMBERS_EQUAL(
                2. * expected_reduced(i), (*sys.rhs)(i), TOLERANCE * TOLERANCE);
          }
      }
  }

#ifdef LIBMESH_ENABLE_EXCEPTIONS
  /**
   * Operations that combine the reduced residual space with unconstrained or full-space data must
   * throw under constraint elimination. Every rank throws, because each condition depends only on
   * the system configuration
   */
  void testUnsupportedOperations()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD4);

    EquationSystems es(mesh);
    auto & linear_sys = es.add_system<LinearImplicitSystem>("linear");
    auto & newmark_sys = es.add_system<NewmarkSystem>("newmark");
    auto & fem_sys = es.add_system<NonlinearDiffusionFEMSystem>("fem");
    for (System * sys : std::initializer_list<System *>{&linear_sys, &newmark_sys, &fem_sys})
      {
        sys->create_constraint_elimination();
        const auto u = sys->add_variable("u", FIRST, LAGRANGE);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(1.)));
      }
    fem_sys.time_solver = std::make_unique<SteadySolver>(fem_sys);
    es.init();

    const QoISet qois;
    ParameterVector parameters, weights;
    SensitivityData sensitivities;
    CPPUNIT_ASSERT_THROW_MESSAGE(
        "Forward sensitivity not rejected",
        linear_sys.forward_qoi_parameter_sensitivity(qois, parameters, sensitivities),
        libMesh::NotImplemented);
    CPPUNIT_ASSERT_THROW_MESSAGE("QoI Hessian not rejected",
                                 linear_sys.qoi_parameter_hessian(qois, parameters, sensitivities),
                                 libMesh::NotImplemented);
    CPPUNIT_ASSERT_THROW_MESSAGE(
        "QoI Hessian-vector product not rejected",
        linear_sys.qoi_parameter_hessian_vector_product(qois, parameters, weights, sensitivities),
        libMesh::NotImplemented);
    CPPUNIT_ASSERT_THROW_MESSAGE(
        "Unconstrained QoI derivative not rejected",
        linear_sys.assemble_qoi_derivative(
            qois, /*include_liftfunc=*/false, /*apply_constraints=*/false),
        libMesh::NotImplemented);
    CPPUNIT_ASSERT_THROW_MESSAGE("NewmarkSystem rhs not rejected",
                                 newmark_sys.update_rhs(),
                                 libMesh::NotImplemented);
    CPPUNIT_ASSERT_THROW_MESSAGE("Unconstrained FEMSystem assembly not rejected",
                                 fem_sys.assembly(/*get_residual=*/true,
                                                  /*get_jacobian=*/false,
                                                  /*apply_heterogeneous_constraints=*/false,
                                                  /*apply_no_constraints=*/true),
                                 libMesh::NotImplemented);
    CPPUNIT_ASSERT_THROW_MESSAGE(
        "Unconstrained FEMSystem QoI derivative not rejected",
        fem_sys.assemble_qoi_derivative(
            qois, /*include_liftfunc=*/false, /*apply_constraints=*/false),
        libMesh::NotImplemented);
  }
#endif

  /**
   * Solves a linear problem and its adjoint on a constrained mesh with and without eliminating the
   * constrained degrees of freedom. Both formulations must give the same primal solution, including
   * a nonzero Dirichlet value, and the same adjoint solution
   */
  void testReducedLinearSolve()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & full_sys = es.add_system<LinearImplicitSystem>("full");
    auto & reduced_sys = es.add_system<LinearImplicitSystem>("reduced_sys");
    reduced_sys.create_constraint_elimination();

    LinearAdvectionDiffusion full_assembly(full_sys), reduced_assembly(reduced_sys);
    for (auto [sys, assembly] : {std::pair{&full_sys, &full_assembly},
                                 std::pair{&reduced_sys, &reduced_assembly}})
      {
        const auto u = sys->add_variable("u", SECOND, LAGRANGE);
        PeriodicBoundary periodic(RealVectorValue(0., 1.));
        periodic.myboundary = 0;
        periodic.pairedboundary = 2;
        sys->get_dof_map().add_periodic_boundary(periodic);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(2.)));
        sys->attach_assemble_object(*assembly);
        sys->attach_QOI_derivative_object(*assembly);
        sys->init_qois(1);
      }

    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);

    es.init();

    const QoISet qois(std::vector<unsigned int>{0});
    for (auto * sys : {&full_sys, &reduced_sys})
      {
        sys->solve();
        sys->adjoint_solve(qois);
      }

    const auto & dof_map = full_sys.get_dof_map();
    CPPUNIT_ASSERT(dof_map.n_constrained_dofs() > 0);
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      {
        LIBMESH_ASSERT_NUMBERS_EQUAL(
            (*full_sys.solution)(i), (*reduced_sys.solution)(i), std::sqrt(TOLERANCE) * TOLERANCE);
        LIBMESH_ASSERT_NUMBERS_EQUAL(full_sys.get_adjoint_solution(0)(i),
                                     reduced_sys.get_adjoint_solution(0)(i),
                                     std::sqrt(TOLERANCE) * TOLERANCE);
      }
  }

  /**
   * Solves a steady FEMSystem problem on a constrained mesh with each DiffSolver, with and without
   * eliminating the constrained degrees of freedom. Every solve must give the same solution,
   * including a nonzero Dirichlet value
   */
  void testReducedDiffSolve() { LOG_UNIT_TEST; this->reduced_diff_solve(/*condense=*/false); }

#ifdef LIBMESH_HAVE_EIGEN
  /**
   * As \p testReducedDiffSolve(), with static condensation nested in the eliminated solves
   */
  void testCondensedReducedDiffSolve()
  {
    LOG_UNIT_TEST;

#if !defined(LIBMESH_PETSC_HAVE_MUMPS) && !defined(LIBMESH_PETSC_HAVE_SUPERLU_DIST)
    // The solves use LU, which needs a parallel direct solver when the matrices are distributed
    if (TestCommWorld->size() > 1)
      return;
#endif

    this->reduced_diff_solve(/*condense=*/true);
  }
#endif

#ifdef LIBMESH_HAVE_EIGEN
  /**
   * A nonlocal Jacobian couples only SCALAR degrees of freedom, which static condensation does
   * not condense. A condensed solve, with and without constraint elimination, must give the
   * solution of the solve without condensation
   */
  void testCondensedNonlocalJacobian()
  {
    LOG_UNIT_TEST;

#if !defined(LIBMESH_PETSC_HAVE_MUMPS) && !defined(LIBMESH_PETSC_HAVE_SUPERLU_DIST)
    // The solves use LU, which needs a parallel direct solver when the matrices are distributed
    if (TestCommWorld->size() > 1)
      return;
#endif

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & full_sys = es.add_system<ScalarSourceFEMSystem>("full");
    auto & sc_sys = es.add_system<ScalarSourceFEMSystem>("sc");
    auto & ce_sys = es.add_system<ScalarSourceFEMSystem>("ce");
    sc_sys.create_static_condensation();
    ce_sys.create_constraint_elimination();
    ce_sys.create_static_condensation();

    for (auto * sys : {&full_sys, &sc_sys, &ce_sys})
      {
        // The QUAD9 interior node holds a SECOND LAGRANGE dof to condense
        const auto u = sys->add_variable("u", SECOND, LAGRANGE);
        sys->add_variable("lambda", FIRST, SCALAR);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(2.)));

        sys->time_solver = std::make_unique<SteadySolver>(*sys);
        sys->time_solver->diff_solver() = std::make_unique<NewtonSolver>(*sys);
        auto & solver = *sys->time_solver->diff_solver();
        solver.relative_residual_tolerance = TOLERANCE * TOLERANCE;
        solver.absolute_residual_tolerance = 0;
        solver.relative_step_tolerance = 0;
        solver.absolute_step_tolerance = 0;
      }

    refine_interior_element(mesh);

    // The condensed problems are solved exactly, so each outer Krylov solve needs one iteration.
    // The solver of a condensed problem appends "condensed_" to the system prefix
    const std::vector<std::pair<const char *, const char *>> options = {
        {"-full_pc_type", "lu"},
        {"-sc_ksp_type", "preonly"},
        {"-sc_condensed_pc_type", "lu"},
        {"-ce_ksp_type", "preonly"},
        {"-ce_condensed_pc_type", "lu"}};
    for (const auto & [name, value] : options)
      LibmeshPetscCall2(mesh.comm(), PetscOptionsSetValue(nullptr, name, value));

    for (auto * sys : {&full_sys, &sc_sys, &ce_sys})
      sys->set_options_prefix(sys->name() + "_");

    es.init();

    for (auto * sys : {&full_sys, &sc_sys, &ce_sys})
      sys->solve();

    // The condensed matrix, solution, and RHS read options with the prefix of their solver, and
    // the condensed vectors have the type of the system vectors
    for (auto * sys : {&sc_sys, &ce_sys})
      {
        const std::string sys_vec_type =
            type_of((PetscObject)cast_ref<PetscVector<Number> &>(*sys->solution).vec());
        auto & sc = cast_ref<StaticCondensation &>(sys->get_system_matrix());
        const std::string condensed_prefix = sys->name() + "_condensed_";
        const KSP ksp = cast_ref<PetscLinearSolver<Number> &>(sc.reduced_system_solver()).ksp();
        Vec rhs, sol;
        LibmeshPetscCall2(mesh.comm(), KSPGetRhs(ksp, &rhs));
        LibmeshPetscCall2(mesh.comm(), KSPGetSolution(ksp, &sol));
        CPPUNIT_ASSERT_EQUAL(condensed_prefix, prefix_of((PetscObject)ksp));
        CPPUNIT_ASSERT_EQUAL(condensed_prefix, prefix_of((PetscObject)rhs));
        CPPUNIT_ASSERT_EQUAL(condensed_prefix, prefix_of((PetscObject)sol));
        for (const Vec vec : {rhs, sol})
          CPPUNIT_ASSERT_EQUAL(sys_vec_type, type_of((PetscObject)vec));
        CPPUNIT_ASSERT_EQUAL(
            condensed_prefix,
            prefix_of((PetscObject)cast_ref<const PetscMatrixBase<Number> &>(sc.get_condensed_mat())
                          .mat()));
      }

    for (const auto & [name, value] : options)
      {
        libmesh_ignore(value);
        LibmeshPetscCall2(mesh.comm(), PetscOptionsClearValue(nullptr, name));
      }

    const auto & dof_map = full_sys.get_dof_map();
    std::vector<dof_id_type> scalar_dofs;
    dof_map.SCALAR_dof_indices(scalar_dofs, 1);
    libmesh_assert_equal_to(scalar_dofs.size(), 1);
    if (dof_map.local_index(scalar_dofs[0]))
      LIBMESH_ASSERT_NUMBERS_EQUAL(
          1., (*full_sys.solution)(scalar_dofs[0]), std::sqrt(TOLERANCE) * TOLERANCE);
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      for (auto * sys : {&sc_sys, &ce_sys})
        LIBMESH_ASSERT_NUMBERS_EQUAL(
            (*full_sys.solution)(i), (*sys->solution)(i), std::sqrt(TOLERANCE) * TOLERANCE);
  }
#endif

  /**
   * See \p testReducedDiffSolve(). With \p condense, the eliminated solves also condense the
   * element interior degrees of freedom
   */
  void reduced_diff_solve(const bool condense)
  {
    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & full_sys = es.add_system<NonlinearDiffusionFEMSystem>("full");
    auto & newton_sys = es.add_system<NonlinearDiffusionFEMSystem>("newton");
    auto & petsc_sys = es.add_system<NonlinearDiffusionFEMSystem>("petsc");
    newton_sys.create_constraint_elimination();
    petsc_sys.create_constraint_elimination();
    if (condense)
      {
        newton_sys.create_static_condensation();
        petsc_sys.create_static_condensation();
      }

    for (auto * sys : {&full_sys, &newton_sys, &petsc_sys})
      {
        // The QUAD9 interior node holds a SECOND LAGRANGE dof to condense
        const auto u = sys->add_variable("u", SECOND, LAGRANGE);
        PeriodicBoundary periodic(RealVectorValue(0., 1.));
        periodic.myboundary = 0;
        periodic.pairedboundary = 2;
        sys->get_dof_map().add_periodic_boundary(periodic);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(2.)));

        sys->time_solver = std::make_unique<SteadySolver>(*sys);
        if (sys == &petsc_sys)
          sys->time_solver->diff_solver() = std::make_unique<PetscDiffSolver>(*sys);
        else
          sys->time_solver->diff_solver() = std::make_unique<NewtonSolver>(*sys);
        auto & solver = *sys->time_solver->diff_solver();
        solver.relative_residual_tolerance = TOLERANCE * TOLERANCE;
        solver.absolute_residual_tolerance = 0;
        solver.relative_step_tolerance = 0;
        solver.absolute_step_tolerance = 0;
      }

    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);

    // The condensed problems are solved exactly, so each outer Krylov solve needs one iteration.
    // The statically condensed operator has no action of its own, which the default SNES line
    // search needs. The solver of a condensed problem appends "condensed_" to the system prefix
    std::vector<std::pair<const char *, const char *>> options;
    if (condense)
      options = {{"-full_pc_type", "lu"},
                 {"-newton_ksp_type", "preonly"},
                 {"-newton_condensed_pc_type", "lu"},
                 {"-petsc_ksp_type", "preonly"},
                 {"-petsc_snes_linesearch_type", "basic"},
                 {"-petsc_condensed_pc_type", "lu"}};
    for (const auto & [name, value] : options)
      LibmeshPetscCall2(mesh.comm(), PetscOptionsSetValue(nullptr, name, value));

    if (condense)
      for (auto * sys : {&full_sys, &newton_sys, &petsc_sys})
        sys->set_options_prefix(sys->name() + "_");

    es.init();

    for (auto * sys : {&full_sys, &newton_sys, &petsc_sys})
      sys->solve();

    for (const auto & [name, value] : options)
      {
        libmesh_ignore(value);
        LibmeshPetscCall2(mesh.comm(), PetscOptionsClearValue(nullptr, name));
      }

    const auto & dof_map = full_sys.get_dof_map();
    CPPUNIT_ASSERT(dof_map.n_constrained_dofs() > 0);
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      for (auto * sys : {&newton_sys, &petsc_sys})
        LIBMESH_ASSERT_NUMBERS_EQUAL(
            (*full_sys.solution)(i), (*sys->solution)(i), std::sqrt(TOLERANCE) * TOLERANCE);
  }

  /**
   * Solves a nonlinear problem on the same constrained mesh with and without eliminating the
   * constrained degrees of freedom. Both must converge to the same solution, and eliminating must
   * keep every iterate on the constraints, including a nonzero Dirichlet value
   */
  void testReducedSolve()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & full_sys = es.add_system<NonlinearImplicitSystem>("full");
    auto & reduced_sys = es.add_system<NonlinearImplicitSystem>("reduced_sys");
    reduced_sys.create_constraint_elimination();

    NonlinearDiffusion assembly;
    for (auto * sys : {&full_sys, &reduced_sys})
      {
        const auto u = sys->add_variable("u", SECOND, LAGRANGE);
        PeriodicBoundary periodic(RealVectorValue(0., 1.));
        periodic.myboundary = 0;
        periodic.pairedboundary = 2;
        sys->get_dof_map().add_periodic_boundary(periodic);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(2.)));
        sys->nonlinear_solver->residual_and_jacobian_object = &assembly;
        sys->nonlinear_solver->relative_residual_tolerance = TOLERANCE * TOLERANCE;
      }

    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);

    es.init();

    for (auto * sys : {&full_sys, &reduced_sys})
      {
        // Start away from the Dirichlet value, so constrained entries must be imposed
        sys->solution->zero();
        sys->solution->close();
        sys->update();
        sys->solve();
        CPPUNIT_ASSERT(sys->nonlinear_solver->converged);
      }

    const auto & dof_map = full_sys.get_dof_map();
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      LIBMESH_ASSERT_NUMBERS_EQUAL(
          (*full_sys.solution)(i), (*reduced_sys.solution)(i), std::sqrt(TOLERANCE) * TOLERANCE);
  }

  /**
   * A variational inequality solve with an active upper bound must give the same solution with
   * and without eliminating constraints, so the bounds a user computes on full vectors must reach
   * the reduced solve as the bounds of the unconstrained degrees of freedom.
   *
   * Elimination bounds only the unconstrained values y. The constrained values C y + h are not
   * bounded, and SNES variational inequalities accept only box bounds, so the general constraint
   * C y + h <= U is out of reach. A SECOND order LAGRANGE hanging node value has negative weights,
   * for example -1/8 on the far edge vertex, so it can exceed the bound when every y it depends
   * on satisfies the bound. A full solve instead bounds the hanging node value directly. The two
   * formulations therefore agree generally only when the bound is inactive at constrained degrees of
   * freedom, and so this test refines away from the bounded region for that reason.
   */
  void testReducedBounds()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & full_sys = es.add_system<NonlinearImplicitSystem>("full");
    auto & reduced_sys = es.add_system<NonlinearImplicitSystem>("reduced_sys");
    reduced_sys.create_constraint_elimination();

    // The unbounded solution peaks near 1.2, above this cap
    const Real cap_value = 1.1;
    NonlinearDiffusion assembly;
    UpperBound cap(cap_value);
    for (auto * sys : {&full_sys, &reduced_sys})
      {
        const auto u = sys->add_variable("u", SECOND, LAGRANGE);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(1.)));
        sys->nonlinear_solver->residual_and_jacobian_object = &assembly;
        sys->nonlinear_solver->bounds_object = &cap;
        sys->nonlinear_solver->relative_residual_tolerance = TOLERANCE * TOLERANCE;
      }

    // Refine at the Dirichlet side, away from where the unbounded solution peaks, so that the
    // bound is inactive at the hanging nodes. Element ids depend on the partitioning of a
    // distributed mesh, so the element is chosen by position
    for (Elem * elem : mesh.active_element_ptr_range())
      if (const Point c = elem->vertex_average(); c(0) < 0.25 && c(1) > 0.5 && c(1) < 0.75)
        elem->set_refinement_flag(Elem::REFINE);
    MeshRefinement(mesh).refine_elements();
    es.init();

    LibmeshPetscCall2(mesh.comm(), PetscOptionsSetValue(nullptr, "-snes_type", "vinewtonrsls"));
    for (auto * sys : {&full_sys, &reduced_sys})
      {
        sys->solution->zero();
        sys->solution->close();
        sys->update();
        sys->solve();
        CPPUNIT_ASSERT(sys->nonlinear_solver->converged);
      }
    LibmeshPetscCall2(mesh.comm(), PetscOptionsClearValue(nullptr, "-snes_type"));

    const auto & dof_map = full_sys.get_dof_map();
    Real max_u = 0;
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      {
        LIBMESH_ASSERT_NUMBERS_EQUAL(
            (*full_sys.solution)(i), (*reduced_sys.solution)(i), std::sqrt(TOLERANCE) * TOLERANCE);
        max_u = std::max(max_u, std::abs((*reduced_sys.solution)(i)));
      }
    mesh.comm().max(max_u);
    // The bound is active
    LIBMESH_ASSERT_FP_EQUAL(cap_value, max_u, TOLERANCE);
  }

  /**
   * A fully periodic Laplacian is singular, with the constants as its null space. A user computes
   * that null space on full vectors; the reduced Jacobian must carry its restriction, which the
   * reduced Jacobian annihilates, and the solve must converge
   */
  void testReducedNullSpace()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & sys = es.add_system<NonlinearImplicitSystem>("sys");
    sys.create_constraint_elimination();
    sys.add_variable("u", SECOND, LAGRANGE);
    for (const auto & [mine, paired, offset] :
         {std::make_tuple(0, 2, RealVectorValue(0., 1.)),
          std::make_tuple(3, 1, RealVectorValue(1., 0.))})
      {
        PeriodicBoundary periodic(offset);
        periodic.myboundary = mine;
        periodic.pairedboundary = paired;
        sys.get_dof_map().add_periodic_boundary(periodic);
      }

    PeriodicPoisson assembly;
    Constants constants;
    sys.nonlinear_solver->residual_and_jacobian_object = &assembly;
    sys.nonlinear_solver->nullspace_object = &constants;
    sys.nonlinear_solver->relative_residual_tolerance = TOLERANCE * TOLERANCE;

    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);
    es.init();

    CPPUNIT_ASSERT(sys.get_dof_map().n_constrained_dofs() > 0);

    sys.solution->zero();
    sys.solution->close();
    sys.update();
    sys.solve();
    CPPUNIT_ASSERT(sys.nonlinear_solver->converged);

    // The solver attaches the null space to the system matrix, which is the reduced Jacobian
    const auto & reduced = cast_ref<ReducedSparseMatrix<Number> &>(*sys.matrix);
    MatNullSpace nullspace;
    LibmeshPetscCall2(mesh.comm(), MatGetNullSpace(reduced.mat(), &nullspace));
    CPPUNIT_ASSERT(nullspace);
    PetscBool is_null;
    LibmeshPetscCall2(mesh.comm(), MatNullSpaceTest(nullspace, reduced.mat(), &is_null));
    CPPUNIT_ASSERT(is_null);
  }

  /**
   * Static condensation nested in constraint elimination: the outer Krylov solve acts on the
   * unconstrained degrees of freedom and the condensed solve on their element boundary subset.
   * Condensing exactly must reproduce the eliminated solve without condensation
   */
  void testCondensedReducedSolve()
  {
    LOG_UNIT_TEST;

#if !defined(LIBMESH_PETSC_HAVE_MUMPS) && !defined(LIBMESH_PETSC_HAVE_SUPERLU_DIST)
    // The solves use LU, which needs a parallel direct solver when the matrices are distributed
    if (TestCommWorld->size() > 1)
      return;
#endif

    Mesh mesh(*TestCommWorld);
    // A distributed mesh keeps periodic neighbors only if it knows the periodic boundaries before
    // it deletes remote elements
    mesh.allow_remote_element_removal(false);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & plain_sys = es.add_system<NonlinearImplicitSystem>("plain");
    auto & condensed_sys = es.add_system<NonlinearImplicitSystem>("sc");
    plain_sys.create_constraint_elimination();
    condensed_sys.create_constraint_elimination();
    condensed_sys.create_static_condensation();

    NonlinearDiffusion assembly;
    for (auto * sys : {&plain_sys, &condensed_sys})
      {
        // Third order hierarchic shape functions have several interior dofs to condense
        const auto u = sys->add_variable("u", THIRD, HIERARCHIC);
        PeriodicBoundary periodic(RealVectorValue(0., 1.));
        periodic.myboundary = 0;
        periodic.pairedboundary = 2;
        sys->get_dof_map().add_periodic_boundary(periodic);
        sys->get_dof_map().add_dirichlet_boundary(
            DirichletBoundary({3}, {u}, ConstFunction<Number>(2.)));
        sys->nonlinear_solver->residual_and_jacobian_object = &assembly;
        sys->nonlinear_solver->relative_residual_tolerance = TOLERANCE * TOLERANCE;
        sys->set_options_prefix(sys->name() + "_");
      }

    mesh.allow_remote_element_removal(true);
    mesh.delete_remote_elements();

    refine_interior_element(mesh);
    es.init();

    // The condensed problem is solved exactly, so the outer Krylov solve needs one iteration. The
    // statically condensed operator has no action of its own, which the default line search needs.
    // The solver of the condensed problem appends "condensed_" to the system prefix "sc_"
    LibmeshPetscCall2(mesh.comm(), PetscOptionsSetValue(nullptr, "-sc_ksp_type", "preonly"));
    LibmeshPetscCall2(mesh.comm(),
                      PetscOptionsSetValue(nullptr, "-sc_snes_linesearch_type", "basic"));
    LibmeshPetscCall2(mesh.comm(), PetscOptionsSetValue(nullptr, "-sc_condensed_pc_type", "lu"));
    LibmeshPetscCall2(mesh.comm(), PetscOptionsSetValue(nullptr, "-plain_pc_type", "lu"));
    for (auto * sys : {&plain_sys, &condensed_sys})
      {
        sys->solution->zero();
        sys->solution->close();
        sys->update();
        sys->solve();
        CPPUNIT_ASSERT(sys->nonlinear_solver->converged);
      }
    for (const char * option : {"-sc_ksp_type",
                                "-sc_snes_linesearch_type",
                                "-sc_condensed_pc_type",
                                "-plain_pc_type"})
      LibmeshPetscCall2(mesh.comm(), PetscOptionsClearValue(nullptr, option));

    const auto & dof_map = plain_sys.get_dof_map();
    CPPUNIT_ASSERT(condensed_sys.get_dof_map().get_static_condensation().n_dofs() <
                   dof_map.get_constraint_elimination().n_dofs());
    for (const auto i : make_range(dof_map.first_dof(), dof_map.end_dof()))
      LIBMESH_ASSERT_NUMBERS_EQUAL(
          (*plain_sys.solution)(i), (*condensed_sys.solution)(i), std::sqrt(TOLERANCE) * TOLERANCE);
  }

#if defined(LIBMESH_HAVE_EIGEN) && defined(LIBMESH_ENABLE_EXCEPTIONS)
  /**
   * Static condensation eliminates each condensed dof within its element, so it must reject a
   * constraint in which a condensed dof constrains another dof
   */
  void testCondensedConstrainingDof()
  {
    LOG_UNIT_TEST;

    // Only the rank that owns the condensed dof detects the error, so throwing on a subset of a
    // communicator would leave the other ranks out of sync. Run on one rank by itself
    if (TestCommWorld->rank() != 0)
      return;
    Parallel::Communicator comm_self;

    Mesh mesh(comm_self);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD9);

    EquationSystems es(mesh);
    auto & sys = es.add_system<LinearImplicitSystem>("sys");
    sys.create_static_condensation();
    // Third order hierarchic shape functions have interior dofs to condense
    sys.add_variable("u", THIRD, HIERARCHIC);
    InteriorConstrainingDofConstraint constraint(sys);
    sys.attach_constraint_object(constraint);

    // Check the message too, so that an unrelated error cannot pass the test
    bool threw_desired_exception = false;
    try
      {
        es.init();
      }
    catch (libMesh::LogicError & e)
      {
        const std::regex msg_regex("condensed \\(element interior\\)");
        CPPUNIT_ASSERT(std::regex_search(e.what(), msg_regex));
        threw_desired_exception = true;
      }
    CPPUNIT_ASSERT(threw_desired_exception);
  }
#endif

  /**
   * The reduced degrees of freedom of a variable on an element must belong to that variable, even
   * when they constrain degrees of freedom of another variable
   */
  void testCrossVariableConstraintDofs()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);
    MeshTools::Generation::build_square(mesh, 4, 4, 0., 1., 0., 1., QUAD4);

    EquationSystems es(mesh);
    auto & sys = es.add_system<NonlinearImplicitSystem>("sys");
    sys.create_constraint_elimination();
    const auto u = sys.add_variable("u", FIRST, LAGRANGE);
    const auto v = sys.add_variable("v", FIRST, LAGRANGE);
    CrossVariableConstraint constraint(sys, 3);
    sys.attach_constraint_object(constraint);
    es.init();

    const DofMap & dof_map = sys.get_dof_map();
    const auto & reduced_map = dof_map.get_constraint_elimination();
    CPPUNIT_ASSERT_EQUAL(2u, reduced_map.n_variables());

    // The reduced degrees of freedom of each variable on the element, from the full numbering
    std::vector<dof_id_type> full_dofs, reduced_dofs;
    for (const Elem * elem : mesh.active_local_element_ptr_range())
      for (const unsigned int var : {u, v})
        {
          dof_map.dof_indices(elem, full_dofs, var);
          std::set<dof_id_type> expected;
          for (const auto dof : full_dofs)
            if (!dof_map.is_constrained_dof(dof))
              expected.insert(reduced_map.reduced_dof(dof));
          reduced_map.dof_indices(elem, reduced_dofs, var);
          CPPUNIT_ASSERT(std::set<dof_id_type>(reduced_dofs.begin(), reduced_dofs.end()) ==
                         expected);
        }
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION(ConstraintEliminationTest);

#endif
