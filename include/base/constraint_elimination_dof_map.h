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

#ifndef LIBMESH_CONSTRAINT_ELIMINATION_DOF_MAP_H
#define LIBMESH_CONSTRAINT_ELIMINATION_DOF_MAP_H

#include "libmesh/reduced_dof_map.h"

namespace libMesh
{

/**
 * The reduced space of the unconstrained degrees of freedom of a \p DofMap.
 *
 * Every \p DofMap constraint is affine: the full solution is \f$ x = C y + h \f$, where \f$ y \f$
 * holds the unconstrained degrees of freedom and \f$ h \f$ holds the constraint values. Index both
 * the rows and the columns of \f$ C \f$ by full degree of freedom. The row for an unconstrained
 * degree of freedom is then a unit row whose only nonzero is the diagonal entry. The row for a
 * constrained degree of freedom holds its constraint coefficients, and the column for a
 * constrained degree of freedom is zero. The reduced residual and Jacobian are
 * \f$ C^T F(C y + h) \f$ and \f$ C^T J C \f$.
 *
 * \p DofMap::constrain_element_matrix() and its relatives transform an element matrix \f$ K_e \f$
 * and vector \f$ F_e \f$ to \f$ C_e^T K_e C_e \f$ and \f$ C_e^T F_e \f$. \f$ C_e \f$ is the block
 * of \f$ C \f$ for the element's degrees of freedom and their constraining degrees of freedom.
 * These functions then overwrite each constrained row with its constraint equation, which leaves
 * the unconstrained rows unchanged. The constrained columns of \f$ C_e \f$ are zero, so the
 * unconstrained rows and columns of the result are the element contribution to the reduced
 * system. Insertion that drops the constrained rows and columns therefore assembles the reduced
 * system exactly.
 */
class ConstraintEliminationDofMap : public ReducedDofMap
{
public:
  ConstraintEliminationDofMap(MeshBase & mesh, System & system, const DofMap & dof_map);
  virtual ~ConstraintEliminationDofMap();

  virtual bool accepts_field_dof(const Elem & elem,
                                 unsigned int node_num,
                                 unsigned int var_num,
                                 dof_id_type field_dof) const override;

  virtual bool accepts_scalar_dof(dof_id_type scalar_dof) const override;

  /**
   * Sets the full vector \p x to \f$ C y + h \f$, or to \f$ C y \f$ if \p homogeneous is true. \p y
   * is a closed vector on this space
   */
  void prolong(const NumericVector<Number> & y, NumericVector<Number> & x, bool homogeneous) const;

private:
  bool is_unconstrained(dof_id_type dof) const;
};

}

#endif // LIBMESH_CONSTRAINT_ELIMINATION_DOF_MAP_H
