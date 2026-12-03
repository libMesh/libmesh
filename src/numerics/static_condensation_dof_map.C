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

#include "libmesh/static_condensation_dof_map.h"

#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"

namespace libMesh
{
StaticCondensationDofMap::StaticCondensationDofMap(MeshBase & mesh,
                                                   System & system,
                                                   const DofMap & dof_map)
  : ReducedDofMap(mesh, system, dof_map, "reduced")
{
  libmesh_experimental();
}

StaticCondensationDofMap::~StaticCondensationDofMap() = default;

bool StaticCondensationDofMap::accepts_field_dof(const Elem & elem,
                                                 const unsigned int node_num,
                                                 const unsigned int var_num,
                                                 dof_id_type /*field_dof*/) const
{
  if (_uncondensed_vars.count(var_num))
    {
      libmesh_assert_msg(
          node_num == invalid_uint,
          "Users should not be providing continuous FEM variables to the uncondensed vars API");
      return true;
    }

  return node_num != invalid_uint && !elem.is_internal(node_num);
}

void StaticCondensationDofMap::retained_dof_added(const Elem & elem, const dof_id_type full_dof)
{
  auto & dof_data = _elem_to_dof_data[elem.id()];
  auto & map = dof_data.uncondensed_global_to_local_map;
  const auto local_number = cast_int<dof_id_type>(map.size());
  map.emplace(full_dof, local_number);
  dof_data.uncondensed_parent_dofs.push_back(this->parent_dof(full_dof));
}

void StaticCondensationDofMap::unretained_dof_found(const Elem & elem, const dof_id_type full_dof)
{
  auto & dof_data = _elem_to_dof_data[elem.id()];
  auto & map = dof_data.condensed_global_to_local_map;
  const auto local_number = cast_int<dof_id_type>(map.size());
  map.emplace(full_dof, local_number);
  dof_data.condensed_parent_dofs.push_back(this->parent_dof(full_dof));
}

void StaticCondensationDofMap::reinit()
{
  ReducedDofMap::reinit();

  // StaticCondensation expects an entry for every active local element, including those without
  // any degrees of freedom
  for (const auto * const elem : _mesh.active_local_element_ptr_range())
    _elem_to_dof_data[elem->id()];

  for (auto & [elem_id, dof_data] : _elem_to_dof_data)
    {
      libmesh_ignore(elem_id);
      const auto & map = dof_data.uncondensed_global_to_local_map;
      dof_data.uncondensed_reduced_dofs.resize(map.size());
      for (const auto & [full_dof, local_number] : map)
        dof_data.uncondensed_reduced_dofs[local_number] = this->reduced_dof(full_dof);
    }

  // Check whether a constraint retained an interior degree of freedom that we
  // assumed we could condense. This cannot happen for hanging node, Dirichlet,
  // or periodic boundary constraints all of whom operate on degrees of freedom
  // on the mesh skeleton. However, in theory a user constraint could make an
  // interior dof a constraining dof. We don't currently support that case, so
  // here we detect it and error
  bool condensed_dof_retained_by_constraints = false;
  for (const auto & [elem_id, dof_data] : _elem_to_dof_data)
    {
      libmesh_ignore(elem_id);
      for (const auto & [full_dof, local_number] : dof_data.condensed_global_to_local_map)
        {
          libmesh_ignore(local_number);
          if (this->find_reduced_dof(full_dof) != DofObject::invalid_id)
            condensed_dof_retained_by_constraints = true;
        }
    }
  libmesh_error_msg_if(condensed_dof_retained_by_constraints,
                       "Static condensation does not support constraints in which a condensed "
                       "(element interior) degree of freedom constrains another degree of freedom");
}

void StaticCondensationDofMap::clear()
{
  ReducedDofMap::clear();
  _elem_to_dof_data.clear();
  _uncondensed_vars.clear();
}
}
