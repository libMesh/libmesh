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

#ifndef LIBMESH_REDUCED_DOF_MAP_H
#define LIBMESH_REDUCED_DOF_MAP_H

#include "libmesh/libmesh_common.h"
#include "libmesh/dof_map_base.h"
#include "libmesh/variable.h"
#include "libmesh/sparsity_pattern.h"
#include "libmesh/enum_parallel_type.h"

#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace libMesh
{
class MeshBase;
class System;
class DofMap;
class Elem;
class Node;
template <typename T>
class NumericVector;
template <typename T>
class SparseMatrix;

/**
 * A degree of freedom map for a reduced space: a subset of the degrees of freedom of a full \p
 * DofMap, renumbered contiguously. Each retained degree of freedom keeps the rank that owns it in
 * the full space, so the reduced numbering on each rank preserves the full rank-major numbering
 * order.
 *
 * Subclasses select the retained degrees of freedom through \p accepts_field_dof() and \p
 * accepts_scalar_dof(). Static condensation, for instance, retains the degrees of freedom on
 * element boundaries, and constraint elimination retains the unconstrained degrees of freedom.
 *
 * This class provides the reduced numbering (\p reduced_dof()), the reduced degrees of freedom of
 * each local element and variable (\p dof_indices()), the variables present in the reduced space
 * along with a \p System for them, and the sparsity pattern of matrices in the reduced space. This
 * is the information needed to assemble reduced matrices and to build field splits of the reduced
 * space.
 */
class ReducedDofMap : public DofMapBase
{
public:
  virtual ~ReducedDofMap();

  /**
   * Build the reduced space from the current state of the full degree of freedom map
   */
  virtual void reinit();

  virtual void clear() override;

  /**
   * Whether \p reinit() has built the reduced space
   */
  bool initialized() const { return _initialized; }

  virtual unsigned int n_variables() const override;

  virtual const Variable & variable(const unsigned int c) const override;

  /**
   * Fills \p di with the reduced degree of freedom indices of variable \p vn on the active local
   * element \p elem. These include the retained constraining degrees of freedom of variable \p vn
   * that the element's constrained degrees of freedom of any variable depend on
   */
  virtual void dof_indices(const Elem * const elem,
                           std::vector<dof_id_type> & di,
                           const unsigned int vn,
                           int p_level = -12345) const override;

  /**
   * Reduced degree of freedom map queries are currently only supported for elements; this overload
   * errors.
   */
  virtual void dof_indices(const Node * const node,
                           std::vector<dof_id_type> & di,
                           const unsigned int vn) const override;

  /**
   * \returns The reduced index of \p full_dof. \p full_dof must be retained and must be either
   * local or used by a local element
   */
  dof_id_type reduced_dof(dof_id_type full_dof) const;

  /**
   * \returns The local retained degrees of freedom in the full numbering, sorted. The reduced index
   * of entry \p i is <tt>first_dof() + i</tt>
   */
  const std::vector<dof_id_type> & local_retained_dofs() const { return _local_retained_dofs; }

  /**
   * Nests this reduced space in \p parent's, or in the full space if \p parent is null. Only
   * degrees of freedom that \p parent retains can be retained, and the parent space is the space
   * this one reduces, e.g. \p this space prolongs to and restricts from the parent space. \p
   * reinit() on \p this object should follow a call to \p set_parent() as well as the parent's \p
   * reinit() call.
   */
  void set_parent(const ReducedDofMap * parent) { _parent = parent; }

  /**
   * \returns The index of \p full_dof in the parent space, or \p DofObject::invalid_id if the
   * parent does not retain it. \p full_dof must be local or used by an active local element
   */
  dof_id_type parent_dof(dof_id_type full_dof) const;

  /**
   * \returns The degree of freedom map of the parent space: this can be a reduced space itself
   * or the full degree of freedom map
   */
  const DofMapBase & parent() const;

  /**
   * \returns The local retained degrees of freedom in the parent numbering, sorted. Entry \p i is
   * the parent index of reduced index <tt>first_dof() + i</tt>
   */
  const std::vector<dof_id_type> & local_retained_parent_dofs() const
  { return _local_retained_parent_dofs; }

  /**
   * \returns A new vector on this space, of parallel type \p type. Insertion into the vector takes
   * full degree of freedom indices and drops unretained ones. Every other operation uses reduced
   * indices. \p init_vector() sizes the vector
   */
  std::unique_ptr<NumericVector<Number>> build_vector(ParallelType type = PARALLEL) const;

  /**
   * Sizes \p vec, a vector from \p build_vector(), to this space, keeping its parallel type. A \p
   * GHOSTED vector ghosts the reduced send list
   */
  void init_vector(NumericVector<Number> & vec) const;

  /**
   * Sets \p vec, a vector on this space, to \f$ R x \f$, the retained entries of \p parent, a
   * vector on the parent space. Collective, because \p vec is closed at the end of the method
   */
  void restrict_vector(const NumericVector<Number> & parent, NumericVector<Number> & vec) const;

  /**
   * Writes \p vec, a vector on this space, into the retained entries of \p parent, a vector
   * on the parent space. The other entries of \p parent are unchanged. Collective, because \p
   * parent is closed at the end of the method
   */
  void prolong_retained(const NumericVector<Number> & vec, NumericVector<Number> & parent) const;

  /**
   * \returns The reduced degree of freedom map of \p vec if \p vec is a vector on a reduced space,
   * or null if \p vec is on the full space
   */
  static const ReducedDofMap * reduced_map_of(const NumericVector<Number> & vec);

  /**
   * \returns A new matrix on this space. Insertion into the matrix takes full degree of freedom
   * indices and drops unretained rows and columns
   */
  std::unique_ptr<SparseMatrix<Number>> build_matrix() const;

  /**
   * Whether field degree of freedom \p field_dof is retained: requires that both the parent retains
   * it (if non-null) and that we accept it via the \p accepts_field_dof() implementation
   */
  bool retains_field_dof(const Elem & elem,
                         unsigned int node_num,
                         unsigned int var_num,
                         dof_id_type field_dof) const;

  /**
   * Whether SCALAR degree of freedom \p scalar_dof is retained: requires that both the parent
   * retains it (if non-null) and that we accept it via the \p accepts_scalar_dof() implementation
   */
  bool retains_scalar_dof(dof_id_type scalar_dof) const;

  /**
   * \returns The system that holds the variables of the reduced space
   */
  const System & reduced_system() const;

  /**
   * \returns The mesh
   */
  const MeshBase & mesh() const { return _mesh; }

  /**
   * \returns The sparsity pattern of matrices in the reduced space, in the full numbering: its rows
   * and columns are full degree of freedom indices, and the rows of unretained degrees of freedom
   * are empty. The pattern classifies on- and off-processor entries correctly because each degree
   * of freedom retained in the reduced space uses the same processor ID as the corresponding dof in
   * the full space. Use \p reduced_n_nz() and \p reduced_n_oz() to preallocate reduced-space
   * matrices; they hold the row counts by local reduced index
   */
  const SparsityPattern::Build & reduced_sparsity() const;

  /**
   * \returns The number of on-processor nonzeros in each local row of the reduced space
   */
  const std::vector<dof_id_type> & reduced_n_nz() const { return _reduced_nnz; }

  /**
   * \returns The number of off-processor nonzeros in each local row of the reduced space
   */
  const std::vector<dof_id_type> & reduced_n_oz() const { return _reduced_noz; }

  /**
   * \returns The reduced index of \p full_dof, or \p DofObject::invalid_id if \p full_dof is not
   * retained. \p full_dof must be local or used by an active local element
   */
  dof_id_type find_reduced_dof(dof_id_type full_dof) const;

  /**
   * This space's rule for retaining field degree of freedom \p field_dof of variable \p var_num on
   * \p elem. \p node_num is the element-local node holding the degree of freedom or \p invalid_uint
   * for an element degree of freedom
   */
  virtual bool accepts_field_dof(const Elem & elem,
                                 unsigned int node_num,
                                 unsigned int var_num,
                                 dof_id_type field_dof) const = 0;

  /**
   * This space's rule for retaining degree of freedom \p scalar_dof of a SCALAR variable
   */
  virtual bool accepts_scalar_dof(dof_id_type /*scalar_dof*/) const { return true; }

protected:
  /**
   * @param mesh The mesh
   * @param system The system for the full degree-of-freedom space
   * @param dof_map The map for the full degree-of-freedom space
   * @param reduced_system_name The name of the system holding the reduced variables
   */
  ReducedDofMap(MeshBase & mesh,
                System & system,
                const DofMap & dof_map,
                std::string reduced_system_name);

  /**
   * Called by \p reinit() each time \p full_dof is first retained on \p elem. \p full_dof is a
   * retained field or SCALAR degree of freedom of \p elem, or a retained constraining degree of
   * freedom of one of them, which may belong to a different variable
   */
  virtual void retained_dof_added(const Elem & elem, dof_id_type full_dof);

  /**
   * Called by \p reinit() for each field degree of freedom on \p elem that the parent retains and
   * \p accepts_field_dof() rejects
   */
  virtual void unretained_dof_found(const Elem & elem, dof_id_type full_dof);

  MeshBase & _mesh;
  /// The full-space system
  System & _system;
  /// The full-space degree of freedom map
  const DofMap & _dof_map;

private:
  /**
   * Retain \p full_dof on \p elem, along with its constraining degrees of freedom, recursively
   * @param dofs_seen_on_elem The full degrees of freedom already visited on \p elem
   * @param elem_retained_dofs The retained full degrees of freedom on \p elem, of all variables
   */
  void retain_dof_and_constraining_dofs(const Elem * elem,
                                        dof_id_type full_dof,
                                        std::unordered_set<dof_id_type> & dofs_seen_on_elem,
                                        std::vector<dof_id_type> & elem_retained_dofs);

  /**
   * Retain on \p elem the constraining degrees of freedom of \p full_dof, if it is constrained
   */
  void retain_constraining_dofs(const Elem * elem,
                                dof_id_type full_dof,
                                std::unordered_set<dof_id_type> & dofs_seen_on_elem,
                                std::vector<dof_id_type> & elem_retained_dofs);

  /**
   * Record that \p full_dof is retained
   */
  void record_retained_dof(dof_id_type full_dof);

  /**
   * Asserts that \p vec has the local layout of this space and that \p parent has the local layout
   * of the parent space. Copies between the two spaces require these layouts
   */
  void assert_layouts_match(const NumericVector<Number> & vec,
                            const NumericVector<Number> & parent) const;

  /// The name that will be assigned to the reduced system when it's created in \p reinit()
  const std::string _reduced_system_name;

  /// The reduced space this one is nested in, or null for the full space
  const ReducedDofMap * _parent;

  /// The local retained degrees of freedom in the parent numbering, sorted
  std::vector<dof_id_type> _local_retained_parent_dofs;

  /**
   * The parallel index set of \p _local_retained_parent_dofs, which copies between vectors on this
   * space and on the parent space use. Its definition depends on the linear algebra package
   */
  struct RetainedParentIS;

  /// The index set of \p _local_retained_parent_dofs, built by \p reinit()
  std::unique_ptr<RetainedParentIS> _retained_parent_is;

  /// Whether \p reinit() has built the reduced space
  bool _initialized;

  /// The local retained degrees of freedom in the full numbering, sorted
  std::vector<dof_id_type> _local_retained_dofs;

  /// Entry \p i is the reduced index of full degree of freedom <tt>_dof_map.first_dof() + i</tt>,
  /// or \p DofObject::invalid_id if that degree of freedom is not retained
  std::vector<dof_id_type> _local_full_to_reduced;

  /// The reduced indices of the nonlocal degrees of freedom on local elements, \p
  /// DofObject::invalid_id for unretained ones
  std::unordered_map<dof_id_type, dof_id_type> _nonlocal_full_to_reduced;

  /// Local retained degrees of freedom, nonlocal retained ones by owner, and nonlocal unretained
  /// ones on local elements. Only used during \p reinit()
  std::unordered_set<dof_id_type> _local_retained_set;
  std::unordered_map<processor_id_type, std::unordered_set<dof_id_type>> _nonlocal_retained;
  std::unordered_set<dof_id_type> _nonlocal_unretained;

  /// The reduced degrees of freedom of each active local element, by reduced variable number
  std::unordered_map<dof_id_type, std::vector<std::vector<dof_id_type>>> _elem_reduced_dofs;

  /// The variables in the reduced space
  std::vector<Variable> _reduced_vars;

  /// A system giving reduced variables a valid system number
  System * _reduced_system;

  /// The reduced space sparsity pattern
  std::unique_ptr<SparsityPattern::Build> _reduced_sp;

  /// Number of on-processor nonzeros in each local row of the reduced space
  std::vector<dof_id_type> _reduced_nnz;

  /// Number of off-processor nonzeros in each local row of the reduced space
  std::vector<dof_id_type> _reduced_noz;
};

inline dof_id_type ReducedDofMap::parent_dof(const dof_id_type full_dof) const
{
  return _parent ? _parent->find_reduced_dof(full_dof) : full_dof;
}

inline const System & ReducedDofMap::reduced_system() const
{
  libmesh_assert(_reduced_system);
  return *_reduced_system;
}

inline const SparsityPattern::Build & ReducedDofMap::reduced_sparsity() const
{
  libmesh_assert(_reduced_sp);
  return *_reduced_sp;
}

}

#endif // LIBMESH_REDUCED_DOF_MAP_H
