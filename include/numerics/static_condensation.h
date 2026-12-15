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

#ifndef LIBMESH_STATIC_CONDENSATION_H
#define LIBMESH_STATIC_CONDENSATION_H

#include "libmesh/libmesh_config.h"

// Forward declarations
namespace libMesh {
  class Elem;
}

// shell matrices currently only work with petsc,
// and we currently rely on Eigen for local LU factorizations
#if defined(LIBMESH_HAVE_EIGEN) && defined(LIBMESH_HAVE_PETSC)

#include "libmesh/petsc_matrix_shell_matrix.h"
#include "libmesh/id_types.h"
#include "libmesh/libmesh_common.h"
#include "libmesh/dense_matrix.h"
#include "libmesh/variable.h"
#include "libmesh/sparsity_pattern.h"
#include "libmesh/static_condensation_dof_map.h"

#include <unordered_map>
#include <memory>
#include <vector>

// Warnings about stack protection
#include "libmesh/ignore_warnings.h"
#include <Eigen/Dense>
#include "libmesh/restore_warnings.h"

namespace libMesh
{
class MeshBase;
class System;
class DofMap;
class Elem;
template <typename>
class LinearSolver;
template <typename>
class NumericVector;
template <typename>
class Preconditioner;
class StaticCondensationPreconditioner;
class StaticCondensationDofMap;

typedef Eigen::Matrix<Number, Eigen::Dynamic, Eigen::Dynamic> EigenMatrix;
typedef Eigen::Matrix<Number, Eigen::Dynamic, 1> EigenVector;

class StaticCondensation : public PetscMatrixShellMatrix<Number>
{
public:
  StaticCondensation(const MeshBase & mesh,
                     System & system,
                     const DofMap & full_dof_map,
                     StaticCondensationDofMap & reduced_dof_map);
  virtual ~StaticCondensation();

  //
  // SparseMatrix overrides
  //

  virtual SparseMatrix<Number> & operator=(const SparseMatrix<Number> &) override;

  virtual SolverPackage solver_package() override;

  virtual void init(const numeric_index_type m,
                    const numeric_index_type n,
                    const numeric_index_type m_l,
                    const numeric_index_type n_l,
                    const numeric_index_type nnz = 30,
                    const numeric_index_type noz = 10,
                    const numeric_index_type blocksize = 1) override;

  virtual void init(const ParallelType type) override;

  virtual bool initialized() const override;

  virtual void clear() noexcept override;

  virtual void zero() override;

  virtual std::unique_ptr<SparseMatrix<Number>> zero_clone() const override;

  virtual std::unique_ptr<SparseMatrix<Number>> clone() const override;

  virtual void close() override;

  virtual numeric_index_type m() const override;

  virtual numeric_index_type n() const override { return this->m(); }

  virtual numeric_index_type row_start() const override;

  virtual numeric_index_type row_stop() const override;

  virtual numeric_index_type col_start() const override { return this->row_start(); }

  virtual numeric_index_type col_stop() const override { return this->row_stop(); }

  virtual void
  set(const numeric_index_type i, const numeric_index_type j, const Number value) override;

  virtual void
  add(const numeric_index_type i, const numeric_index_type j, const Number value) override;

  virtual void add_matrix(const DenseMatrix<Number> & dm,
                          const std::vector<numeric_index_type> & rows,
                          const std::vector<numeric_index_type> & cols) override;

  virtual void add_matrix(const DenseMatrix<Number> & dm,
                          const std::vector<numeric_index_type> & dof_indices) override;

  virtual void add(const Number a, const SparseMatrix<Number> & X) override;

  virtual Number operator()(const numeric_index_type i, const numeric_index_type j) const override;

  virtual Real l1_norm() const override;

  virtual Real linfty_norm() const override;

  virtual bool closed() const override;

  virtual void print_personal(std::ostream & os = libMesh::out) const override;

  virtual void get_diagonal(NumericVector<Number> & dest) const override;

  virtual void get_transpose(SparseMatrix<Number> & dest) const override;

  virtual void get_row(numeric_index_type i,
                       std::vector<numeric_index_type> & indices,
                       std::vector<Number> & values) const override;

  //
  // Unique methods
  //

  /**
   * Size the element matrices
   */
  void init();

  /**
   * A no-op to be consistent with shimming from the \p StaticCondenstionPreconditioner. "setup"
   * should take place at the end of matrix assembly, e.g. during a call to \p close()
   */
  void setup();

  /**
   * Perform our three stages, \p forward_elimination(), a \p solve() on the condensed system, and
   * finally a \p backwards_substitution()
   */
  void apply(const NumericVector<Number> & parent_rhs, NumericVector<Number> & parent_sol);

  const SparseMatrix<Number> & get_condensed_mat() const;

  /**
   * Set the current element. This enables fast lookups of local indices from global indices.
   * Threaded callers must hold one lock from this call through the last \p add or \p add_matrix
   * call for the element.
   */
  void set_current_elem(const Elem & elem);

  /**
   * Clear the current element. Until the next \p set_current_elem() call, \p add and \p add_matrix
   * add directly to the condensed matrix, so each entry must couple two uncondensed degrees of
   * freedom. Nonlocal terms couple only SCALAR degrees of freedom, which are never condensed
   */
  void clear_current_elem();

  /**
   * Get the preconditioning wrapper
   */
  StaticCondensationPreconditioner & get_preconditioner() { return *_scp; }

  /**
   * @returns The reduced system linear solver
   */
  LinearSolver<Number> & reduced_system_solver();

  virtual bool require_sparsity_pattern() const override { return false; }

  /**
   * Sets whether this matrix represents uncondensed dofs only. In that case when building the Schur
   * complement we won't attempt to invert zero element matrices corresponding to the condensed dofs
   */
  void uncondensed_dofs_only() { _uncondensed_dofs_only = true; }

  /**
   * Add \p vars to the list of variables not to condense. This can be useful when some variable's
   * equation is discretized with a DG method or if including the variable in the condensed block
   * diagonal would result in it being singular
   */
  void dont_condense_vars(const std::unordered_set<unsigned int> & vars);

private:
  /**
   * Retrieves the degree of freedom values from \p global_vector corresponding to \p
   * elem_dof_indices, filling both \p elem_dof_values_vec and \p elem_dof_values
   */
  static void set_local_vectors(const NumericVector<Number> & global_vector,
                                const std::vector<dof_id_type> & elem_dof_indices,
                                std::vector<Number> & elem_dof_values_vec,
                                EigenVector & elem_dof_values);

  /**
   * Whether the parent space eliminates row \p full_i or column \p full_j. Insertion drops such
   * entries because the element matrix should already carry the parent reduction, e.g. \f$ C^T K C
   * \f$ \p via constraint_element_matrix() for eliminated constraints
   */
  bool parent_eliminates(dof_id_type full_i, dof_id_type full_j) const;

  /**
   * Takes an incoming RHS from the solver on the parent space of the static condensation dof map,
   * which holds both uncondensed and condensed dofs, and condenses it down into the condensed \p
   * _reduced_rhs data member using element Schur complements
   */
  void forward_elimination(const NumericVector<Number> & parent_rhs);

  /**
   * After performing the solve with the \p _reduced_rhs and Schur complement matrix (\p
   * _reduced_sys_mat) to determine the \p _reduced_sol, we use the parent-space \p parent_rhs
   * along with the \p _reduced_sol to back substitute into the parent-space \p parent_sol, which
   * is the final output data of the static condensation preconditioner application
   */
  void backwards_substitution(const NumericVector<Number> & parent_rhs,
                              NumericVector<Number> & parent_sol);

  /**
   * Data stored on a per-element basis used to compute element Schur complements and their
   * applications to vectors
   */
  struct MatrixData
  {
    /// condensed-condensed matrix entries
    EigenMatrix Acc;
    /// condensed-uncondensed matrix entries
    EigenMatrix Acu;
    /// uncondensed-condensed matrix entries
    EigenMatrix Auc;
    /// uncondensed-uncondensed matrix entries
    EigenMatrix Auu;

    // Acc LU decompositions
    typename std::remove_const<decltype(Acc.partialPivLu())>::type AccFactor;
  };

  /// A map from element ID to Schur complement data
  std::unordered_map<dof_id_type, MatrixData> _elem_to_matrix_data;

  const MeshBase & _mesh;
  System & _system;
  StaticCondensationDofMap & _reduced_dof_map;

  /// global sparse matrix for the uncondensed degrees of freedom
  std::unique_ptr<SparseMatrix<Number>> _reduced_sys_mat;
  /// solution for the uncondensed degrees of freedom
  std::unique_ptr<NumericVector<Number>> _reduced_sol;
  /// RHS corresponding to the uncondensed degrees of freedom. This is constructed by applying the
  /// element Schur complements to an incoming RHS which contains both condensed and uncondensed
  /// degrees of freedom
  std::unique_ptr<NumericVector<Number>> _reduced_rhs;
  /// The solver for the uncondensed degrees of freedom
  std::unique_ptr<LinearSolver<Number>> _reduced_solver;
  /// This is a ghosted representation of the solution on the parent space, uncondensed and
  // condensed dofs together. Note that this is, in general, *not equal* to the system solution,
  // e.g. this may correspond to the solution for the Newton *update*
  std::unique_ptr<NumericVector<Number>> _ghosted_parent_sol;

  /// Adds \p value to the entry of global indices \p global_i and \p global_j in the block data of
  /// the current element
  void add_to_current_elem(dof_id_type global_i, dof_id_type global_j, Number value);

  /// Adds \p value to the condensed matrix entry of global indices \p full_i and \p full_j,
  /// neither of which may be condensed. As in \p add_to_current_elem(), an entry of a degree of
  /// freedom that the parent space eliminates is dropped
  void add_to_condensed_mat(dof_id_type full_i, dof_id_type full_j, Number value);

  /// The matrix data of the current element
  MatrixData * _current_matrix_data;

  /// The degree of freedom data of the current element
  const StaticCondensationDofMap::DofData * _current_dof_data;

  /// Preconditioner object which will call back to us for the preconditioning action
  std::unique_ptr<StaticCondensationPreconditioner> _scp;

  /// Whether our object has been initialized
  bool _sc_is_initialized;

  /// Whether we have cached values via add_XXX()
  bool _have_cached_values;

  /// The parallel type to use for the reduced matrix
  ParallelType _parallel_type;

  /// whether this matrix represents uncondensed dofs only. In that case when building the Schur
  /// complement we won't attempt to invert zero element matrices corresponding to the condensed
  /// dofs
  bool _uncondensed_dofs_only;
};

inline const SparseMatrix<Number> & StaticCondensation::get_condensed_mat() const
{
  libmesh_assert(_reduced_sys_mat);
  return *_reduced_sys_mat;
}

inline LinearSolver<Number> & StaticCondensation::reduced_system_solver()
{
  libmesh_assert_msg(_reduced_solver, "Reduced system solver not built yet");
  return *_reduced_solver;
}

}

#else

#include "libmesh/sparse_matrix.h"
#include <unordered_set>

namespace libMesh
{
class MeshBase;
class System;
class DofMap;
class StaticCondensationPreconditioner;
class StaticCondensationDofMap;

class StaticCondensation : public SparseMatrix<Number>
{
public:
  StaticCondensation(const MeshBase &,
                     const System &,
                     const DofMap & full_dof_map,
                     StaticCondensationDofMap & reduced_dof_map);

  const std::unordered_set<unsigned int> & uncondensed_vars() const { libmesh_not_implemented(); }
  StaticCondensationPreconditioner & get_preconditioner() { libmesh_not_implemented(); }
  virtual SparseMatrix<Number> & operator=(const SparseMatrix<Number> &) override
  {
    libmesh_not_implemented();
  }
  virtual SolverPackage solver_package() override { libmesh_not_implemented(); }
  virtual void init(const numeric_index_type,
                    const numeric_index_type,
                    const numeric_index_type,
                    const numeric_index_type,
                    const numeric_index_type = 30,
                    const numeric_index_type = 10,
                    const numeric_index_type = 1) override
  {
    libmesh_not_implemented();
  }
  virtual void init(ParallelType) override { libmesh_not_implemented(); }
  virtual void clear() override { libmesh_not_implemented(); }
  virtual void zero() override { libmesh_not_implemented(); }
  virtual std::unique_ptr<SparseMatrix<Number>> zero_clone() const override
  {
    libmesh_not_implemented();
  }
  virtual std::unique_ptr<SparseMatrix<Number>> clone() const override
  {
    libmesh_not_implemented();
  }
  virtual void close() override { libmesh_not_implemented(); }
  virtual numeric_index_type m() const override { libmesh_not_implemented(); }
  virtual numeric_index_type n() const override { libmesh_not_implemented(); }
  virtual numeric_index_type row_start() const override { libmesh_not_implemented(); }
  virtual numeric_index_type row_stop() const override { libmesh_not_implemented(); }
  virtual numeric_index_type col_start() const override { libmesh_not_implemented(); }
  virtual numeric_index_type col_stop() const override { libmesh_not_implemented(); }
  virtual void set(const numeric_index_type, const numeric_index_type, const Number) override
  {
    libmesh_not_implemented();
  }
  virtual void add(const numeric_index_type, const numeric_index_type, const Number) override
  {
    libmesh_not_implemented();
  }
  virtual void add_matrix(const DenseMatrix<Number> &,
                          const std::vector<numeric_index_type> &,
                          const std::vector<numeric_index_type> &) override
  {
    libmesh_not_implemented();
  }
  virtual void add_matrix(const DenseMatrix<Number> &,
                          const std::vector<numeric_index_type> &) override
  {
    libmesh_not_implemented();
  }
  virtual void add(const Number, const SparseMatrix<Number> &) override
  {
    libmesh_not_implemented();
  }
  virtual Number operator()(const numeric_index_type, const numeric_index_type) const override
  {
    libmesh_not_implemented();
  }
  virtual Real l1_norm() const override { libmesh_not_implemented(); }
  virtual Real linfty_norm() const override { libmesh_not_implemented(); }
  virtual bool closed() const override { libmesh_not_implemented(); }
  virtual void print_personal(std::ostream & = libMesh::out) const override
  {
    libmesh_not_implemented();
  }
  virtual void get_diagonal(NumericVector<Number> &) const override { libmesh_not_implemented(); }
  virtual void get_transpose(SparseMatrix<Number> &) const override { libmesh_not_implemented(); }
  virtual void get_row(numeric_index_type,
                       std::vector<numeric_index_type> &,
                       std::vector<Number> &) const override
  {
    libmesh_not_implemented();
  }
  void init() { libmesh_not_implemented(); }
  void setup() { libmesh_not_implemented(); }
  void apply(const NumericVector<Number> &, NumericVector<Number> &) { libmesh_not_implemented(); }

  void set_current_elem(const Elem &) {}
  void clear_current_elem() {}
  void dont_condense_vars(const std::unordered_set<unsigned int> &) {}
};
}

#endif // LIBMESH_HAVE_EIGEN && LIBMESH_HAVE_PETSC
#endif // LIBMESH_STATIC_CONDENSATION_H
