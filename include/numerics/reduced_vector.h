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

#ifndef LIBMESH_REDUCED_VECTOR_H
#define LIBMESH_REDUCED_VECTOR_H

#include "libmesh/libmesh_config.h"

#ifdef LIBMESH_HAVE_PETSC

#include "libmesh/petsc_vector.h"

#include <memory>
#include <vector>

namespace libMesh
{
class ReducedDofMap;

/**
 * A vector on the reduced space of a \p ReducedDofMap, assembled with full degree of freedom
 * indices.
 *
 * Insertion (\p set(), \p add(), \p add_vector(), and \p insert() with indices) takes indices of
 * the full \p DofMap because users typically assemble in the full degree of freedom space. Each
 * full index is mapped to its reduced index, and entries of degrees of freedom that the \p
 * ReducedDofMap does not retain are dropped. Dropping is exact when the element contributions
 * already carry the reduction, e.g. \f$ C^T F \f$ for eliminated constraints, so users should call
 * \p DofMap::constrain_element_vector() or an equivalent before assembling into this vector. Every
 * other operation uses reduced indices: sizes, the local range, entry access, and the PETSc \p Vec
 * returned by \p vec(), which is what solvers see. This matches \p ReducedSparseMatrix.
 *
 * Generic code builds, sizes, and transfers these vectors through \p ReducedDofMap::build_vector(),
 * \p ReducedDofMap::init_vector(), \p ReducedDofMap::restrict_vector(), and \p
 * ReducedDofMap::prolong_retained().
 */
template <typename T>
class ReducedVector : public PetscVector<T>
{
public:
  ReducedVector(const Parallel::Communicator & comm_in,
                const ReducedDofMap & reduced_dof_map,
                ParallelType type = AUTOMATIC);

  /**
   * Wraps the PETSc vector \p v, which must have the layout of \p reduced_dof_map. As for the
   * corresponding \p PetscVector constructor, \p v is not destroyed with this object
   */
  ReducedVector(Vec v, const Parallel::Communicator & comm_in, const ReducedDofMap & reduced_dof_map);

  ReducedVector(ReducedVector &&) = delete;
  ReducedVector(const ReducedVector &) = delete;
  ReducedVector & operator=(ReducedVector &&) = delete;

  /**
   * Copies the values of \p v, which must be on the same \p ReducedDofMap
   */
  ReducedVector & operator=(const ReducedVector & v);

  using PetscVector<T>::operator=;

  virtual ~ReducedVector();

  /**
   * Arguments are reduced sizes
   */
  virtual void init(const numeric_index_type N,
                    const numeric_index_type n_local,
                    const bool fast = false,
                    const ParallelType type = AUTOMATIC) override;

  /**
   * Arguments are reduced sizes and reduced ghost indices
   */
  virtual void init(const numeric_index_type N,
                    const numeric_index_type n_local,
                    const std::vector<numeric_index_type> & ghost,
                    const bool fast = false,
                    const ParallelType type = AUTOMATIC) override;

  /**
   * \p other must be a vector on the same reduced space
   */
  virtual void init(const NumericVector<T> & other, const bool fast = false) override;

  using PetscVector<T>::init;

  virtual std::unique_ptr<NumericVector<T>> zero_clone() const override;

  virtual std::unique_ptr<NumericVector<T>> clone() const override;

  /**
   * \p i is a full index
   */
  virtual void set(const numeric_index_type i, const T value) override;

  /**
   * \p i is a full index
   */
  virtual void add(const numeric_index_type i, const T value) override;

  using PetscVector<T>::add;

  /**
   * \p dof_indices are full indices
   */
  virtual void add_vector(const T * v, const std::vector<numeric_index_type> & dof_indices) override;

  using PetscVector<T>::add_vector;

  /**
   * \p dof_indices are full indices
   */
  virtual void insert(const T * v, const std::vector<numeric_index_type> & dof_indices) override;

  using PetscVector<T>::insert;

  /**
   * \returns The reduced degree of freedom map
   */
  const ReducedDofMap & reduced_dof_map() const { return _reduced_dof_map; }

private:
  /**
   * Fills \p indices and \p values with the entries of \p v whose full indices \p full_dof_indices
   * are retained, mapped to reduced indices
   */
  void to_reduced(const T * v,
                  const std::vector<numeric_index_type> & full_dof_indices,
                  std::vector<numeric_index_type> & indices,
                  std::vector<T> & values) const;

  const ReducedDofMap & _reduced_dof_map;
};

} // namespace libMesh

#endif // LIBMESH_HAVE_PETSC
#endif // LIBMESH_REDUCED_VECTOR_H
