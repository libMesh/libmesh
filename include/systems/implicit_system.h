// The libMesh Finite Element Library.
// Copyright (C) 2002-2026 Benjamin S. Kirk, John W. Peterson, Roy H. Stogner

// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.

// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// Lesser General Public License for more details.

// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA



#ifndef LIBMESH_IMPLICIT_SYSTEM_H
#define LIBMESH_IMPLICIT_SYSTEM_H

// Local Includes
#include "libmesh/explicit_system.h"

// C++ includes
#include <cstddef>
#include <memory>
#include <optional>

namespace libMesh
{

// Forward declarations
template <typename T> class LinearSolver;
class StaticCondensation;

/**
 * \brief Manages consistently variables, degrees of freedom, coefficient
 * vectors, and matrices for implicit systems.
 *
 * Implicit systems are characterized by the need to solve the (non-)linear
 * system Ax=b. This class provides, in addition to the ExplicitSystem class,
 * storage for sparse matrices. Hence this System provides means to manage a
 * right hand side vector and a sparse matrix. In addition, further matrices
 * can be managed using the ImplicitSystem::add_matrix method.
 *
 * This class provieds *no* means to solve the implicit system. This
 * functionality is provided, e.g., by the LinearImplicitSystem or the
 * NonlinearImplicitSystem class.
 *
 * \note Additional vectors/matrices can be added via parent class
 * interfaces.
 *
 * \author Benjamin S. Kirk
 * \date 2004
 */
class ImplicitSystem : public ExplicitSystem
{
public:

  /**
   * Constructor.
   */
  ImplicitSystem (EquationSystems & es,
                  const std::string & name,
                  const unsigned int number);

  /**
   * Special functions.
   * - This class has the same restrictions/defaults as its base class.
   * - The destructor is defaulted out-of-line.
   */
  ImplicitSystem (const ImplicitSystem &) = delete;
  ImplicitSystem & operator= (const ImplicitSystem &) = delete;
  ImplicitSystem (ImplicitSystem &&) = default;
  ImplicitSystem & operator= (ImplicitSystem &&) = delete;
  virtual ~ImplicitSystem ();

  /**
   * The type of system.
   */
  typedef ImplicitSystem sys_type;

  /**
   * \returns A reference to *this.
   */
  sys_type & system () { return *this; }

  /**
   * The type of the parent.
   */
  typedef ExplicitSystem Parent;

  /**
   * Clear all the data structures associated with
   * the system.
   */
  virtual void clear () override;

  /**
   * Prepares \p matrix and \p rhs for system assembly, then calls
   * user assembly function.
   * Can be overridden in derived classes.
   */
  virtual void assemble () override;

  /**
   * Avoids use of any cached data that might affect any solve result.  Should
   * be overridden in derived systems.
   */
  virtual void disable_cache () override;

  /**
   * \returns \p "Implicit".  Helps in identifying
   * the system type in an equation system file.
   */
  virtual std::string system_type () const override { return "Implicit"; }

  /**
   * \returns A dumb pointer to a local std::unique_ptr<LinearSolver>
   * member which can be used in adjoint and/or sensitivity solves.
   *
   * To mimic the previous behavior of this function, if the
   * linear_solver member is already initialized when this function is
   * called, this function first clears it. That is, no attempt is
   * made to reuse an existing LinearSolver object. The user MUST NOT
   * attempt to clean up this pointer, otherwise the std::unique_ptr
   * held by this class will likely become corrupted.
   *
   * This function is virtual so it can be overridden in derived
   * classes if necessary, however most will probably just want to use
   * the base class behavior.
   */
  virtual LinearSolver<Number> * get_linear_solver() const;

  /**
   * \returns An integer corresponding to the upper iteration count
   * limit and a Real corresponding to the convergence tolerance to
   * be used in linear adjoint and/or sensitivity solves
   */
  virtual std::pair<unsigned int, Real>
  get_linear_solve_parameters() const;

  /**
   * Assembles a residual in \p rhs and/or a jacobian in \p matrix,
   * as requested.
   *
   * This is undefined in ImplicitSystem; subclasses each have their
   * own way of handling assembly.
   */
  virtual void assembly (bool /* get_residual */,
                         bool /* get_jacobian */,
                         bool /* apply_heterogeneous_constraints */ = false,
                         bool /* apply_no_constraints */ = false)
  { libmesh_not_implemented(); }

  /**
   * Residual parameter derivative function.
   *
   * Uses finite differences by default.
   *
   * This will assemble the sensitivity rhs vectors to hold
   * -(partial R / partial p_i), making them ready to solve
   * the forward sensitivity equation.
   *
   * Can be overridden in derived classes.
   */
  virtual void assemble_residual_derivatives (const ParameterVector & parameters) override;

  /**
   * For explicit systems, just assemble and solve the system A*x=b.
   * Should be overridden in derived systems to provide a solver for the
   * system.
   */
  virtual void solve () override
  { libmesh_not_implemented(); }

  /**
   * Assembles & solves the linear system(s) (dR/du)*u_p = -dR/dp, for
   * those parameters contained within \p parameters.
   *
   * \returns A pair with the total number of linear iterations
   * performed and the (sum of the) final residual norms
   */
  virtual std::pair<unsigned int, Real>
  sensitivity_solve (const ParameterVector & parameters) override;

  /**
   * Assembles & solves the linear system(s) (dR/du)*u_w = sum(w_p*-dR/dp), for
   * those parameters p contained within \p parameters weighted by the
   * values w_p found within \p weights.
   *
   * \returns A pair with the total number of linear iterations
   * performed and the (sum of the) final residual norms
   */
  virtual std::pair<unsigned int, Real>
  weighted_sensitivity_solve (const ParameterVector & parameters,
                              const ParameterVector & weights) override;

  /**
   * Assembles & solves the linear system (dR/du)^T*z = dq/du, for
   * those quantities of interest q specified by \p qoi_indices.
   *
   * Leave \p qoi_indices empty to solve all adjoint problems.
   *
   * \returns A pair with the total number of linear iterations
   * performed and the (sum of the) final residual norms
   */
  virtual std::pair<unsigned int, Real>
  adjoint_solve (const QoISet & qoi_indices = QoISet()) override;

  /**
   * Assembles & solves the linear system(s)
   * (dR/du)^T*z_w = sum(w_p*(d^2q/dudp - d^2R/dudp*z)), for those
   * parameters p contained within \p parameters, weighted by the
   * values w_p found within \p weights.
   *
   * Assumes that adjoint_solve has already calculated z for each qoi
   * in \p qoi_indices.
   *
   * \returns A pair with the total number of linear iterations
   * performed and the (sum of the) final residual norms
   */
  virtual std::pair<unsigned int, Real>
  weighted_sensitivity_adjoint_solve (const ParameterVector & parameters,
                                      const ParameterVector & weights,
                                      const QoISet & qoi_indices = QoISet()) override;

  /**
   * Solves for the derivative of each of the system's quantities of
   * interest q in \p qoi[qoi_indices] with respect to each parameter in
   * \p parameters, placing the result for qoi \p i and parameter \p j
   * into \p sensitivities[i][j].
   *
   * Uses adjoint_solve() and the adjoint sensitivity method.
   *
   * Currently uses finite differenced derivatives (partial q /
   * partial p) and (partial R / partial p).
   */
  virtual void adjoint_qoi_parameter_sensitivity (const QoISet & qoi_indices,
                                                  const ParameterVector & parameters,
                                                  SensitivityData & sensitivities) override;

  /**
   * Solves for the derivative of each of the system's quantities of
   * interest q in \p qoi[qoi_indices] with respect to each parameter in
   * \p parameters, placing the result for qoi \p i and parameter \p j
   * into \p sensitivities[i][j].
   *
   * Uses the forward sensitivity method.
   *
   * Currently uses finite differenced derivatives (partial q /
   * partial p) and (partial R / partial p).
   */
  virtual void forward_qoi_parameter_sensitivity (const QoISet & qoi_indices,
                                                  const ParameterVector & parameters,
                                                  SensitivityData & sensitivities) override;

  /**
   * For each of the system's quantities of interest q in
   * \p qoi[qoi_indices], and for a vector of parameters p, the
   * parameter sensitivity Hessian H_ij is defined as
   * H_ij = (d^2 q)/(d p_i d p_j)
   * This Hessian is the output of this method, where for each q_i,
   * H_jk is stored in \p hessian.second_derivative(i,j,k).
   *
   * Note that in some cases only
   * \link current_local_solution \endlink is used during assembly,
   * and, therefore, if \link solution \endlink has been altered
   * without \link update() \endlink being called, then the
   * user must call \link update() \endlink before calling
   * this function.
   */
  virtual void qoi_parameter_hessian(const QoISet & qoi_indices,
                                     const ParameterVector & parameters,
                                     SensitivityData & hessian) override;

  /**
   * For each of the system's quantities of interest q in
   * \p qoi[qoi_indices], and for a vector of parameters p, the
   * parameter sensitivity Hessian H_ij is defined as
   * H_ij = (d^2 q)/(d p_i d p_j)
   * The Hessian-vector product, for a vector v_k in parameter space, is
   * S_j = H_jk v_k
   * This product is the output of this method, where for each q_i,
   * S_j is stored in \p sensitivities[i][j].
   */
  virtual void qoi_parameter_hessian_vector_product(const QoISet & qoi_indices,
                                                    const ParameterVector & parameters,
                                                    const ParameterVector & vector,
                                                    SensitivityData & product) override;

  /**
   * \returns A const reference to the system's primary matrix.
   */
  const SparseMatrix<Number> & get_system_matrix() const;

  /**
   * \returns A reference to the system's primary matrix.
   */
  SparseMatrix<Number> & get_system_matrix();

  /**
   * The system matrix.  Implicit systems are characterized by
   * the need to solve the linear system Ax=b.  This is the
   * system matrix A.
   *
   * Public access to this member variable will be deprecated in
   * the future! Use get_system_matrix() instead.
   */
  SparseMatrix<Number> * matrix;

  /**
   * By default, the system will zero out the matrix and the right hand side.
   * If this flag is false, it is the responsibility of the client code
   * to take care of setting these to zero before assembly begins
   */
  bool zero_out_matrix_and_rhs;

  /**
   * This class handles all the details of interfacing with various
   * linear algebra packages like PETSc or LASPACK.  This is a public
   * member for backwards compatibility reasons, but in general it's
   * better to use get_linear_solver() to access this member, since
   * that function will also handle initialization if it hasn't
   * already been taken care of.
   */
  mutable std::unique_ptr<LinearSolver<Number>> linear_solver;

  virtual void create_static_condensation() override;

  virtual void create_constraint_elimination() override;

  /**
   * \returns The static condensation system matrix
   */
  StaticCondensation & get_static_condensation();

  /**
   * The operator of a solve in \p solve_linear_system()
   */
  enum class LinearOperator
  {
    /// Solves with the system \p matrix \f$ A \f$, as forward, sensitivity, and Newton solves do
    PRIMAL,
    /// Solves with \f$ A^T \f$, as adjoint solves do
    ADJOINT
  };

  /**
   * The constraints that the solution of \p solve_linear_system() satisfies. A forward solve finds
   * a solution, which satisfies the generally inhomogeneous constraints \f$ x = C y + h \f$.
   * Sensitivity and Newton-step solves find a difference of solutions, which satisfies the
   * homogeneous constraints \f$ x = C y \f$. An adjoint solve for the quantity of interest of index
   * \f$ q \f$ finds a solution of the adjoint constraints \f$ x = C y + h_q \f$. Each quantity of
   * interest has its own \f$ h_q \f$. So an API that takes this enum must also take a quantity of
   * interest index or a \p QoISet. That index or \p QoISet is valid and relevant only for
   * \p ADJOINT
   */
  enum class SolutionConstraints
  {
    INHOMOGENEOUS,
    HOMOGENEOUS,
    ADJOINT
  };

  /**
   * Solves a linear system with the system \p matrix for the full solution \p x. \p b is on the
   * space that \p matrix acts on, and \p op selects \f$ A \f$ or \f$ A^T \f$. An \p ADJOINT \p op
   * requires \p ADJOINT \p constraints, and \p qoi is the index of their quantity of interest.
   *
   * Under constraint elimination, the matrix/solver/operator space is the reduced unconstrained
   * space, and \p b is a \p ReducedVector. \p solver finds \f$ y \f$ from the initial guess
   * \f$ R x \f$, and then \p x is \f$ C y + h \f$, \f$ C y \f$, or \f$ C y + h_q \f$, as
   * \p constraints specifies.
   *
   * Without constraint elimination, \p solver finds \p x directly, and an iterative solver can
   * leave \p x off the constraints. If \p enforce_exactly is true, \p x then gets the constraints
   * that \p constraints names enforced exactly.
   *
   * \p pc is the optional preconditioning matrix of a \p PRIMAL solve. \p tol and \p m_its
   * default to values from \p get_linear_solve_parameters()
   * \returns The iteration count and final residual norm of \p solver
   */
  std::pair<unsigned int, Real>
  solve_linear_system(LinearSolver<Number> & solver,
                      NumericVector<Number> & x,
                      NumericVector<Number> & b,
                      LinearOperator op,
                      SolutionConstraints constraints,
                      bool enforce_exactly,
                      SparseMatrix<Number> * pc = nullptr,
                      std::optional<double> tol = std::nullopt,
                      std::optional<unsigned int> m_its = std::nullopt,
                      std::optional<unsigned int> qoi = std::nullopt);

protected:
  /**
   * Adds the system matrix
   */
  virtual void add_matrices() override;

  /**
   * Sets up the static condensation preconditioner for the supplied \p solver
   */
  template <typename T>
  void setup_static_condensation_preconditioner(T & solver) const;

  /**
   * A primal vector on the space of the system \p matrix. It refers to a full primal vector if
   * \p DofMap::reduced_space() is null. Otherwise it owns the restriction of one to the reduced
   * space.
   */
  class ReducedSpaceVector
  {
  public:
    /**
     * Refers to \p full, which the matrix acts on directly. \p full must outlive this object
     */
    explicit ReducedSpaceVector(const NumericVector<Number> & full);

    /**
     * Takes ownership of \p restricted, a vector on the reduced space
     */
    explicit ReducedSpaceVector(std::unique_ptr<NumericVector<Number>> restricted);

    ReducedSpaceVector(ReducedSpaceVector &&);

    ~ReducedSpaceVector();

    /**
     * \returns The vector that the system \p matrix acts on
     */
    const NumericVector<Number> & operator*() const { return *_vector; }

  private:
    /// The restricted vector if this object owns it, and null if it refers to a full vector
    std::unique_ptr<NumericVector<Number>> _restricted;

    /// The vector that the system matrix acts on: either the full vector or \p _restricted
    const NumericVector<Number> * _vector;
  };

  /**
   * \returns A primal vector that can serve as an operand to the system \p matrix, e.g. for
   * \p matrix->vector_mult().
   *
   * If \p DofMap::reduced_space() is null, the matrix acts on the full space, and the result
   * refers to \p x. Otherwise the matrix acts on the reduced space only, and the result owns
   * \f$ R x \f$, the retained entries of \p x.
   */
  ReducedSpaceVector reduced_space_vector(const NumericVector<Number> & x) const;

  /**
   * \returns \f$ R x \f$, the retained entries of the primal vector \p x, as a new vector on the
   * reduced space \p DofMap::reduced_space(). Requires a non-null reduced space
   */
  std::unique_ptr<NumericVector<Number>>
  restrict_to_reduced_space(const NumericVector<Number> & x) const;

  /**
   * Attaches the static condensation preconditioner to the solvers of this system. Called when
   * static condensation is created and when \p clear() rebuilds the system matrix. The \p
   * ImplicitSystem constructor can create static condensation before a derived class builds its
   * solvers, so derived constructors call this too
   */
  virtual void attach_static_condensation_preconditioner() {}

private:
  /**
   * Create the static condensation system matrix
   */
   void create_static_condensation_system_matrix();

  /**
   * The system matrix for static condensation problems
   */
   StaticCondensation * _sc_system_matrix = nullptr;
};

inline
StaticCondensation & ImplicitSystem::get_static_condensation()
{
  libmesh_assert(_sc_system_matrix);
  return *_sc_system_matrix;
}

} // namespace libMesh

#endif // LIBMESH_IMPLICIT_SYSTEM_H
