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



#ifndef LIBMESH_GHOST_POINT_NEIGHBORS_H
#define LIBMESH_GHOST_POINT_NEIGHBORS_H

// Local Includes
#include "libmesh/ghosting_functor.h"
#include "libmesh/threads.h"

// C++ Includes
#include <memory>
#include <unordered_map>

namespace libMesh
{
#ifdef LIBMESH_ENABLE_PERIODIC
class PeriodicBoundaries;
#endif

/**
 * This class implements the original default geometry ghosting
 * requirements in libMesh: point neighbors on the same manifold,
 * including across periodic boundaries, and interior_parent elements.
 * On meshes with elements of more than one dimension, it also ghosts
 * every element which shares a node of a lower-dimensional element
 * with an element in the range.
 *
 * \author Roy H. Stogner
 * \date 2016
 */
class GhostPointNeighbors : public GhostingFunctor
{
public:

  /**
   * Constructor.
   */
  GhostPointNeighbors(const MeshBase & mesh) :
      GhostingFunctor(mesh)
    {}

  /**
   * Constructor.
   */
  GhostPointNeighbors(const GhostPointNeighbors & other) :
      GhostingFunctor(other)
    {}

  /**
   * A clone() is needed because GhostingFunctor can not be shared between
   * different meshes. The operations in  GhostingFunctor are mesh dependent.
   */
  virtual std::unique_ptr<GhostingFunctor> clone () const override
  { return std::make_unique<GhostPointNeighbors>(*this); }

  /**
   * If we have periodic boundaries, then we'll need the mesh to have
   * an updated point locator whenever we're about to query them.
   *
   * We also forget the elements we found at each node of a
   * lower-dimensional element, since the mesh may have changed.
   */
  virtual void mesh_reinit () override;

  virtual void redistribute () override
  { this->mesh_reinit(); }

  virtual void delete_remote_elements() override
  { this->mesh_reinit(); }

  /**
   * For the specified range of active elements, find their point
   * neighbors, their interior_parent elements, and the active elements
   * sharing their nodes which are nodes of lower-dimensional
   * elements, ignoring those on processor p.
   */
  virtual void operator() (const MeshBase::const_element_iterator & range_begin,
                           const MeshBase::const_element_iterator & range_end,
                           processor_id_type p,
                           map_type & coupled_elements) override;

private:

  /**
   * The ids of the elements touching each node of a
   * lower-dimensional element, keyed by the id of that node.  Point
   * neighbors don't include elements of other dimensions, so we find
   * those here.  operator() builds this when it is first needed after
   * construction or mesh_reinit(), and checks each entry it uses in
   * case the mesh has changed since.
   */
  std::unordered_multimap<dof_id_type, dof_id_type> _mixed_dim_node_elems;

  /**
   * Whether _mixed_dim_node_elems has been built since construction or
   * the last mesh_reinit().
   */
  bool _have_mixed_dim_node_elems = false;

  /**
   * Serializes the building of _mixed_dim_node_elems in operator(),
   * which may be called from several threads at once when we are used
   * as a coupling functor.
   */
  Threads::spin_mutex _mixed_dim_node_elems_mutex;
};

} // namespace libMesh

#endif // LIBMESH_GHOST_POINT_NEIGHBORS_H
