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

#ifndef LIBMESH_DISJOINT_NEIGHBOR_BOUNDARY_H
#define LIBMESH_DISJOINT_NEIGHBOR_BOUNDARY_H

// Local Includes
#include "libmesh/libmesh_config.h"

#ifdef LIBMESH_ENABLE_PERIODIC

// Local Includes
#include "libmesh/periodic_boundary_base.h"

namespace libMesh
{

/**
 * A disjoint neighbor boundary pair with no geometric mapping between
 * its boundaries. MeshBase::find_neighbors() matches its sides only by
 * disjoint neighbor node keys, so get_corresponding_pos() is an error.
 *
 * \brief Pairs disjoint neighbor boundaries by topology alone.
 */
class DisjointNeighborBoundary : public PeriodicBoundaryBase
{
public:
  /**
   * Constructor
   */
  DisjointNeighborBoundary() = default;

  /**
   * Copy constructor, with option for the copy to represent the
   * inverse pairing.
   */
  DisjointNeighborBoundary(const DisjointNeighborBoundary & o,
                           TransformationType t = FORWARD);

  /**
   * Throws an error, because this pairing has no geometric mapping.
   */
  virtual Point get_corresponding_pos(const Point & pt) const override final;

  virtual std::unique_ptr<PeriodicBoundaryBase> clone(TransformationType t = FORWARD) const override;
};

} // namespace libMesh

#endif // LIBMESH_ENABLE_PERIODIC

#endif // LIBMESH_DISJOINT_NEIGHBOR_BOUNDARY_H
