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

// Local Includes
#include "libmesh/libmesh_config.h"

#ifdef LIBMESH_ENABLE_PERIODIC

#include "libmesh/disjoint_neighbor_boundary.h"
#include "libmesh/libmesh_common.h"
#include "libmesh/point.h"

// C++ Includes
#include <memory>
#include <utility>


namespace libMesh
{

DisjointNeighborBoundary::DisjointNeighborBoundary(const DisjointNeighborBoundary & o,
                                                   TransformationType t) :
  PeriodicBoundaryBase(o)
{
  if (t == INVERSE)
    std::swap(myboundary, pairedboundary);
}



Point DisjointNeighborBoundary::get_corresponding_pos(const Point &) const
{
  libmesh_error_msg("Disjoint neighbor boundaries " << myboundary << " and "
                    << pairedboundary << " have no geometric mapping");
}



std::unique_ptr<PeriodicBoundaryBase> DisjointNeighborBoundary::clone(TransformationType t) const
{
  return std::make_unique<DisjointNeighborBoundary>(*this, t);
}

} // namespace libMesh


#endif // LIBMESH_ENABLE_PERIODIC
