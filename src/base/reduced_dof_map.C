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

#include "libmesh/reduced_dof_map.h"

#include "libmesh/dof_map.h"
#include "libmesh/elem.h"
#include "libmesh/equation_systems.h"
#include "libmesh/int_range.h"
#include "libmesh/mesh_base.h"
#include "libmesh/system.h"
#include "libmesh/numeric_vector.h"
#include "libmesh/sparse_matrix.h"
#include "timpi/parallel_sync.h"

#ifdef LIBMESH_HAVE_PETSC
#include "libmesh/petsc_solver_exception.h"
#include "libmesh/reduced_sparse_matrix.h"
#include "libmesh/reduced_vector.h"
#include "libmesh/wrapped_petsc.h"
#endif

#include <algorithm>
#include <set>

namespace libMesh
{
#ifdef LIBMESH_HAVE_PETSC
struct ReducedDofMap::RetainedParentIS
{
  WrappedPetsc<IS> is;
};
#else
struct ReducedDofMap::RetainedParentIS
{
};
#endif

ReducedDofMap::ReducedDofMap(MeshBase & mesh,
                             System & system,
                             const DofMap & dof_map,
                             std::string reduced_system_name)
  : DofMapBase(dof_map.comm()),
    _mesh(mesh),
    _system(system),
    _dof_map(dof_map),
    _reduced_system_name(std::move(reduced_system_name)),
    _parent(nullptr),
    _initialized(false),
    _reduced_system(nullptr)
{
}

ReducedDofMap::~ReducedDofMap() = default;

void ReducedDofMap::retained_dof_added(const Elem &, dof_id_type) {}

void ReducedDofMap::unretained_dof_found(const Elem &, dof_id_type) {}

bool ReducedDofMap::retains_field_dof(const Elem & elem,
                                      const unsigned int node_num,
                                      const unsigned int var_num,
                                      const dof_id_type field_dof) const
{
  return (!_parent || _parent->retains_field_dof(elem, node_num, var_num, field_dof)) &&
         this->accepts_field_dof(elem, node_num, var_num, field_dof);
}

bool ReducedDofMap::retains_scalar_dof(const dof_id_type scalar_dof) const
{
  return (!_parent || _parent->retains_scalar_dof(scalar_dof)) &&
         this->accepts_scalar_dof(scalar_dof);
}

void ReducedDofMap::record_retained_dof(const dof_id_type full_dof)
{
  if (_dof_map.local_index(full_dof))
    _local_retained_set.insert(full_dof);
  else
    _nonlocal_retained[_dof_map.dof_owner(full_dof)].insert(full_dof);
}

void ReducedDofMap::retain_dof_and_constraining_dofs(
    const Elem * const elem,
    const dof_id_type full_dof,
    std::unordered_set<dof_id_type> & dofs_seen_on_elem,
    std::vector<dof_id_type> & elem_retained_dofs)
{
  if (!dofs_seen_on_elem.insert(full_dof).second)
    return;

  // A constraining dof belongs to this space only if it belongs to the parent space; one the
  // parent eliminates still passes its own constraining dofs on through the recursion (where
  // they may still be later cut from retention)
  if (_parent && _parent->find_reduced_dof(full_dof) == DofObject::invalid_id)
    {
      this->retain_constraining_dofs(elem, full_dof, dofs_seen_on_elem, elem_retained_dofs);
      return;
    }

  this->record_retained_dof(full_dof);
  elem_retained_dofs.push_back(full_dof);
  this->retained_dof_added(*elem, full_dof);

  this->retain_constraining_dofs(elem, full_dof, dofs_seen_on_elem, elem_retained_dofs);
}

void ReducedDofMap::retain_constraining_dofs(const Elem * const elem,
                                             const dof_id_type full_dof,
                                             std::unordered_set<dof_id_type> & dofs_seen_on_elem,
                                             std::vector<dof_id_type> & elem_retained_dofs)
{
#ifdef LIBMESH_ENABLE_CONSTRAINTS
  const auto & constraints = _dof_map.get_dof_constraints();
  if (const auto it = constraints.find(full_dof); it != constraints.end())
    for (const auto & [constraining_dof, weight] : it->second)
      {
        libmesh_ignore(weight);
        // Constraining dofs may themselves be constrained
        this->retain_dof_and_constraining_dofs(
            elem, constraining_dof, dofs_seen_on_elem, elem_retained_dofs);
      }
#else
  libmesh_ignore(elem, full_dof, dofs_seen_on_elem, elem_retained_dofs);
#endif
}

void ReducedDofMap::reinit()
{
  if (this->initialized())
    this->clear();

  for (const auto vg : make_range(_dof_map.n_variable_groups()))
    if (const auto & vg_description = _dof_map.variable_group(vg);
        vg_description.type().family == SCALAR)
      {
        std::vector<dof_id_type> scalar_dof_indices;
        for (const auto vg_vn : make_range(vg_description.n_variables()))
          {
            _dof_map.SCALAR_dof_indices(scalar_dof_indices, vg_description.number(vg_vn));
            for (const auto dof : scalar_dof_indices)
              if (this->retains_scalar_dof(dof))
                this->record_retained_dof(dof);
          }
      }

  std::vector<dof_id_type> elem_dofs; // only used to satisfy the dof_indices API
  std::vector<dof_id_type> * elem_retained_dofs = nullptr;
  std::unordered_set<dof_id_type> dofs_seen_on_elem;

  // The retained full dofs of each active local element, in the order of the retained_dof_added()
  // calls. A constraining dof can belong to a variable other than the one whose dofs led to it, so
  // the dofs are sorted by variable only once the variable corresponding to each dof is known
  std::unordered_map<dof_id_type, std::vector<dof_id_type>> retained_dofs_by_elem;

  auto scalar_dofs_functor = [this, &dofs_seen_on_elem, &elem_retained_dofs](
                                 const Elem & elem,
                                 std::vector<dof_id_type> & dof_indices,
                                 const std::vector<dof_id_type> & scalar_dof_indices) {
    dof_indices.insert(dof_indices.end(), scalar_dof_indices.begin(), scalar_dof_indices.end());
    for (const auto dof : scalar_dof_indices)
      if (this->retains_scalar_dof(dof))
        this->retain_dof_and_constraining_dofs(&elem, dof, dofs_seen_on_elem, *elem_retained_dofs);
      else
        {
          if (!_dof_map.local_index(dof))
            _nonlocal_unretained.insert(dof);
          this->retain_constraining_dofs(&elem, dof, dofs_seen_on_elem, *elem_retained_dofs);
        }
  };

  auto field_dofs_functor = [this, &dofs_seen_on_elem, &elem_retained_dofs](
                                const Elem & elem,
                                const unsigned int node_num,
                                const unsigned int var_num,
                                std::vector<dof_id_type> & dof_indices,
                                const dof_id_type field_dof) {
    dof_indices.push_back(field_dof);
    if (this->retains_field_dof(elem, node_num, var_num, field_dof))
      this->retain_dof_and_constraining_dofs(
          &elem, field_dof, dofs_seen_on_elem, *elem_retained_dofs);
    else
      {
        // Record a degree of freedom that the parent accepted but that we reject
        if (!_parent || _parent->retains_field_dof(elem, node_num, var_num, field_dof))
          this->unretained_dof_found(elem, field_dof);
        // On the other hand, regardless of whether we or the parent rejected
        // it, find_reduced_dof() should find an invalid dof ID for nonlocal
        // full dofs in the _nonlocal_full_to_reduced container. We temporarily
        // record such unretained nonlocal full dofs here in _nonlocal_unretained
        //  for later translation into _nonlocal_full_to_reduced
        if (!_dof_map.local_index(field_dof))
          _nonlocal_unretained.insert(field_dof);
        this->retain_constraining_dofs(&elem, field_dof, dofs_seen_on_elem, *elem_retained_dofs);
      }
  };

  for (const auto * const elem : _mesh.active_local_element_ptr_range())
    {
      elem_retained_dofs = &retained_dofs_by_elem[elem->id()];
      dofs_seen_on_elem.clear();

      const auto sub_id = elem->subdomain_id();
      for (const auto vg : make_range(_dof_map.n_variable_groups()))
        {
          const auto & var_group = _dof_map.variable_group(vg);
          if (!var_group.active_on_subdomain(sub_id))
            continue;
          for (const auto v : make_range(var_group.n_variables()))
            {
              const auto var_num = var_group.number(v);
              _dof_map.dof_indices(
                  elem, elem_dofs, var_num, scalar_dofs_functor, field_dofs_functor, elem->p_level());
            }
        }
    }

  //
  // A rank may own a retained dof that none of its local elements use. We have to make sure
  // to notify said ranks that their dofs are retained using the push below. An example
  // of when a rank may not know a dof is retained is for nodes sitting along subdomain
  // interfaces. A variable may only be active on subdomain 1 whose elements are owned by
  // rank foo while the node owning the variable's dofs and the elements of subdomain 2
  // are owned by rank bar. In such a scenario the local element loop on bar would never
  // note that the dofs owned by the on-interface node should be retained.
  //
  std::unordered_map<processor_id_type, std::vector<dof_id_type>> nonlocal_retained;
  for (const auto & [pid, set] : _nonlocal_retained)
    nonlocal_retained[pid].assign(set.begin(), set.end());
  _nonlocal_retained.clear();

  TIMPI::push_parallel_vector_data(
      this->comm(),
      nonlocal_retained,
      [this](processor_id_type, const std::vector<dof_id_type> & dofs) {
        _local_retained_set.insert(dofs.begin(), dofs.end());
      });

  _local_retained_dofs.assign(_local_retained_set.begin(), _local_retained_set.end());
  _local_retained_set.clear();
  std::sort(_local_retained_dofs.begin(), _local_retained_dofs.end());

  //
  // Number the reduced space
  //
  this->compute_dof_info(_local_retained_dofs.size());

  const auto full_first = _dof_map.first_dof();
  _local_full_to_reduced.assign(_dof_map.n_local_dofs(), DofObject::invalid_id);
  for (const auto i : index_range(_local_retained_dofs))
    _local_full_to_reduced[_local_retained_dofs[i] - full_first] = this->first_dof() + i;

  // The variable of each local full dof. This information is necessary for handling inter-variable
  // constraints
  std::vector<unsigned int> local_full_var(_dof_map.n_local_dofs(), invalid_uint);
  const auto sys_num = _dof_map.sys_number();
  auto record_local_vars = [this, sys_num, full_first, &local_full_var](const DofObject & obj) {
    for (const auto var : make_range(obj.n_vars(sys_num)))
      for (const auto comp : make_range(obj.n_comp(sys_num, var)))
        if (const auto dof = obj.dof_number(sys_num, var, comp); _dof_map.local_index(dof))
          local_full_var[dof - full_first] = var;
  };
  for (const auto * const node : _mesh.local_node_ptr_range())
    record_local_vars(*node);
  for (const auto * const elem : _mesh.active_local_element_ptr_range())
    record_local_vars(*elem);
  std::vector<dof_id_type> scalar_dof_indices;
  for (const auto var : make_range(_dof_map.n_variables()))
    if (_dof_map.variable_type(var).family == SCALAR)
      {
        _dof_map.SCALAR_dof_indices(scalar_dof_indices, var);
        for (const auto dof : scalar_dof_indices)
          if (_dof_map.local_index(dof))
            local_full_var[dof - full_first] = var;
      }

  // Ask the owner of every nonlocal dof on a local element for the dof's reduced index. The
  // retained dofs are already in nonlocal_dofs. Add the unretained ones, whose reduced index is
  // invalid_id. Then find_reduced_dof() can tell unretained dofs from dofs that no local element
  // uses
  auto nonlocal_dofs = std::move(nonlocal_retained);
  for (const auto dof : _nonlocal_unretained)
    nonlocal_dofs[_dof_map.dof_owner(dof)].push_back(dof);
  _nonlocal_unretained.clear();

  // The owner of each nonlocal dof also supplies the dof's variable
  typedef std::pair<dof_id_type, unsigned int> ReducedDofAndVar;
  std::unordered_map<dof_id_type, unsigned int> nonlocal_full_var;
  auto gather_reduced = [this, full_first, &local_full_var](
                            processor_id_type,
                            const std::vector<dof_id_type> & full_dofs,
                            std::vector<ReducedDofAndVar> & reduced_dofs_and_vars) {
    reduced_dofs_and_vars.resize(full_dofs.size());
    for (const auto i : index_range(full_dofs))
      {
        reduced_dofs_and_vars[i] = {this->find_reduced_dof(full_dofs[i]),
                                    local_full_var[full_dofs[i] - full_first]};
        libmesh_assert_not_equal_to(reduced_dofs_and_vars[i].second, invalid_uint);
      }
  };
  auto store_reduced = [this, &nonlocal_full_var](
                           processor_id_type,
                           const std::vector<dof_id_type> & full_dofs,
                           const std::vector<ReducedDofAndVar> & reduced_dofs_and_vars) {
    for (const auto i : index_range(full_dofs))
      {
        const auto & [reduced, var] = reduced_dofs_and_vars[i];
        _nonlocal_full_to_reduced[full_dofs[i]] = reduced;
        nonlocal_full_var[full_dofs[i]] = var;
      }
  };
  const ReducedDofAndVar * const ex = nullptr;
  TIMPI::pull_parallel_vector_data(
      this->comm(), nonlocal_dofs, gather_reduced, store_reduced, ex);

  // The parent indices of the local retained dofs, and the ghosts of a vector on this space
  _local_retained_parent_dofs.resize(_local_retained_dofs.size());
  for (const auto i : index_range(_local_retained_dofs))
    _local_retained_parent_dofs[i] = this->parent_dof(_local_retained_dofs[i]);
#ifdef LIBMESH_HAVE_PETSC
  {
    const std::vector<PetscInt> parent_dofs(_local_retained_parent_dofs.begin(),
                                            _local_retained_parent_dofs.end());
    _retained_parent_is = std::make_unique<RetainedParentIS>();
    LibmeshPetscCall2(this->comm(),
                      ISCreateGeneral(this->comm().get(),
                                      cast_int<PetscInt>(parent_dofs.size()),
                                      parent_dofs.data(),
                                      PETSC_COPY_VALUES,
                                      _retained_parent_is->is.get()));
  }
#endif
  for (const auto & [full_dof, reduced] : _nonlocal_full_to_reduced)
    {
      libmesh_ignore(full_dof);
      if (reduced != DofObject::invalid_id)
        _send_list.push_back(reduced);
    }
  std::sort(_send_list.begin(), _send_list.end());

  //
  // Sort the retained dofs of each element by variable, and determine the variables with any dofs
  // in the reduced space
  //
  std::set<unsigned int> full_vars_present;
  for (auto & [elem_id, retained_dofs] : retained_dofs_by_elem)
    {
      auto & elem_dofs_by_var = _elem_reduced_dofs[elem_id];
      elem_dofs_by_var.resize(_dof_map.n_variables());
      for (const auto dof : retained_dofs)
        {
          const auto var = _dof_map.local_index(dof) ? local_full_var[dof - full_first]
                                                     : libmesh_map_find(nonlocal_full_var, dof);
          libmesh_assert_less(var, elem_dofs_by_var.size());
          elem_dofs_by_var[var].push_back(dof);
          full_vars_present.insert(var);
        }
    }
  retained_dofs_by_elem.clear();
  this->comm().set_union(full_vars_present);
  _reduced_vars.reserve(full_vars_present.size());
  unsigned int first_local_number = 0;
  for (const auto full_var_num : full_vars_present)
    {
      const auto & full_var = _dof_map.variable(full_var_num);
      _reduced_vars.push_back(Variable{nullptr,
                                       full_var.name(),
                                       cast_int<unsigned int>(_reduced_vars.size()),
                                       first_local_number,
                                       full_var.type()});
      first_local_number += _reduced_vars.back().n_components(_mesh);
    }

  // Renumber the element dofs, keeping only the variables in the reduced space
  for (auto & [elem_id, elem_dofs_by_var] : _elem_reduced_dofs)
    {
      libmesh_ignore(elem_id);
      std::vector<std::vector<dof_id_type>> reduced_dofs_by_var;
      reduced_dofs_by_var.reserve(full_vars_present.size());
      for (const auto full_var_num : full_vars_present)
        {
          auto & var_dofs = reduced_dofs_by_var.emplace_back(
              std::move(elem_dofs_by_var[full_var_num]));
          for (auto & dof : var_dofs)
            dof = this->reduced_dof(dof);
        }
      elem_dofs_by_var = std::move(reduced_dofs_by_var);
    }

  // The sparsity pattern of the reduced space, with rows indexed by the local full dofs
  _reduced_sp = _dof_map.build_sparsity(_mesh, /*calculate_constrained=*/false, this);
  const auto & nnz = _reduced_sp->get_n_nz();
  const auto & noz = _reduced_sp->get_n_oz();
  libmesh_assert_equal_to(nnz.size(), noz.size());

  // Exact per-row preallocation counts. These are critical when SCALAR dofs introduce dense rows,
  // since the maximum row count would then allocate a dense matrix
  _reduced_nnz.resize(_local_retained_dofs.size());
  _reduced_noz.resize(_local_retained_dofs.size());
  for (const auto i : index_range(_local_retained_dofs))
    {
      const dof_id_type local_full_i = _local_retained_dofs[i] - full_first;
      libmesh_assert_less(local_full_i, nnz.size());
      _reduced_nnz[i] = nnz[local_full_i];
      _reduced_noz[i] = noz[local_full_i];
    }

  //
  // The stand-in system gives the reduced variables a system number. In the current implementation,
  // Nodes hold no reduced dofs.
  //
  const std::vector<unsigned int> nvpg(_reduced_vars.size(), 1);

  // add_system returns the existing system if there is one, so this is safe on every reinit
  _reduced_system = &_system.get_equation_systems().add_system("Basic", _reduced_system_name);
  if (!_reduced_system->is_initialized())
    {
      _reduced_system->init();
      for (auto * const nd : _mesh.active_node_ptr_range())
        {
          nd->set_n_vars_per_group(_reduced_system->number(), nvpg);
          for (const auto g : index_range(nvpg))
            nd->set_n_comp_group(_reduced_system->number(), g, 0);
        }
    }

  // The stand-in system holds no solution data worth writing
  _reduced_system->hide_output() = true;

  _initialized = true;
}

dof_id_type ReducedDofMap::find_reduced_dof(const dof_id_type full_dof) const
{
  if (_dof_map.local_index(full_dof))
    return _local_full_to_reduced[full_dof - _dof_map.first_dof()];
  return libmesh_map_find(_nonlocal_full_to_reduced, full_dof);
}

const DofMapBase & ReducedDofMap::parent() const
{
  if (_parent)
    return *_parent;
  return _dof_map;
}

dof_id_type ReducedDofMap::reduced_dof(const dof_id_type full_dof) const
{
  const auto reduced = this->find_reduced_dof(full_dof);
  libmesh_assert_msg(reduced != DofObject::invalid_id,
                     "Full dof " << full_dof << " is not retained in the reduced space");
  return reduced;
}

unsigned int ReducedDofMap::n_variables() const { return _reduced_vars.size(); }

const Variable & ReducedDofMap::variable(const unsigned int c) const
{
  libmesh_assert_less(c, _reduced_vars.size());
  return _reduced_vars[c];
}

void ReducedDofMap::dof_indices(const Elem * const elem,
                                std::vector<dof_id_type> & di,
                                const unsigned int vn,
                                int /*p_level*/) const
{
  di = libmesh_map_find(_elem_reduced_dofs, elem->id())[vn];
}

void ReducedDofMap::dof_indices(const Node * const, std::vector<dof_id_type> &, const unsigned int) const
{
  libmesh_error_msg("ReducedDofMap dof indices are only meant to be queried with elements, not "
                    "nodes");
}

void ReducedDofMap::clear()
{
  DofMapBase::clear();
  _local_retained_dofs.clear();
  _local_retained_parent_dofs.clear();
  _retained_parent_is.reset();
  _send_list.clear();
  _local_full_to_reduced.clear();
  _nonlocal_full_to_reduced.clear();
  _local_retained_set.clear();
  _nonlocal_retained.clear();
  _nonlocal_unretained.clear();
  _elem_reduced_dofs.clear();
  _reduced_vars.clear();
  _reduced_sp = nullptr;
  _reduced_nnz.clear();
  _reduced_noz.clear();
  _initialized = false;
}

void ReducedDofMap::assert_layouts_match(const NumericVector<Number> & vec,
                                         const NumericVector<Number> & parent) const
{
  libmesh_assert(reduced_map_of(vec) == this);
  const DofMapBase & parent_map = this->parent();
  libmesh_assert_equal_to(parent.size(), parent_map.n_dofs());
  libmesh_assert_equal_to(parent.first_local_index(), parent_map.first_dof());
  libmesh_assert_equal_to(parent.local_size(), parent_map.n_local_dofs());
  libmesh_assert_equal_to(vec.first_local_index(), this->first_dof());
  libmesh_assert_equal_to(vec.local_size(), this->n_local_dofs());
  libmesh_ignore(vec, parent, parent_map);
}

#ifdef LIBMESH_HAVE_PETSC
std::unique_ptr<NumericVector<Number>> ReducedDofMap::build_vector(const ParallelType type) const
{
  return std::make_unique<ReducedVector<Number>>(this->comm(), *this, type);
}

void ReducedDofMap::init_vector(NumericVector<Number> & vec) const
{
  libmesh_assert(_initialized);
  libmesh_assert(reduced_map_of(vec) == this);
  const ParallelType type = vec.type();
  if (type == GHOSTED)
    vec.init(this->n_dofs(), this->n_local_dofs(), _send_list, false, GHOSTED);
  else
    vec.init(this->n_dofs(), this->n_local_dofs(), false, type);
}

void ReducedDofMap::restrict_vector(const NumericVector<Number> & parent,
                                    NumericVector<Number> & vec) const
{
  parallel_object_only();
  libmesh_assert(parent.closed());
  this->assert_layouts_match(vec, parent);

  // Closing first restores any array vec has checked out and applies pending insertions that
  // might otherwise later overwrite the VecISCopy()
  vec.close();
  LibmeshPetscCall2(this->comm(),
                    VecISCopy(cast_ref<const PetscVector<Number> &>(parent).vec(),
                              _retained_parent_is->is,
                              SCATTER_REVERSE,
                              cast_ref<PetscVector<Number> &>(vec).vec()));
  // Potentially update ghost entries
  vec.close();
}

void ReducedDofMap::prolong_retained(const NumericVector<Number> & vec,
                                     NumericVector<Number> & parent) const
{
  parallel_object_only();
  libmesh_assert(vec.closed());
  this->assert_layouts_match(vec, parent);

  // Closing first restores any array the parent has checked out and applies pending insertions
  // that might otherwise later overwrite the VecISCopy()
  parent.close();
  LibmeshPetscCall2(this->comm(),
                    VecISCopy(cast_ref<PetscVector<Number> &>(parent).vec(),
                              _retained_parent_is->is,
                              SCATTER_FORWARD,
                              cast_ref<const PetscVector<Number> &>(vec).vec()));
  // Potentially update ghost entries
  parent.close();
}

const ReducedDofMap * ReducedDofMap::reduced_map_of(const NumericVector<Number> & vec)
{
  const auto * const reduced = dynamic_cast<const ReducedVector<Number> *>(&vec);
  return reduced ? &reduced->reduced_dof_map() : nullptr;
}

std::unique_ptr<SparseMatrix<Number>> ReducedDofMap::build_matrix() const
{
  return std::make_unique<ReducedSparseMatrix<Number>>(this->comm(), *this);
}
#else
std::unique_ptr<NumericVector<Number>> ReducedDofMap::build_vector(ParallelType) const
{
  libmesh_not_implemented_msg(
      "Vectors and matrices on a reduced degree of freedom space currently require PETSc");
}

void ReducedDofMap::init_vector(NumericVector<Number> &) const
{
  libmesh_not_implemented_msg(
      "Vectors and matrices on a reduced degree of freedom space currently require PETSc");
}

void ReducedDofMap::restrict_vector(const NumericVector<Number> &, NumericVector<Number> &) const
{
  libmesh_not_implemented_msg(
      "Vectors and matrices on a reduced degree of freedom space currently require PETSc");
}

void ReducedDofMap::prolong_retained(const NumericVector<Number> &, NumericVector<Number> &) const
{
  libmesh_not_implemented_msg(
      "Vectors and matrices on a reduced degree of freedom space currently require PETSc");
}

const ReducedDofMap * ReducedDofMap::reduced_map_of(const NumericVector<Number> &)
{
  // Vectors on a reduced space require PETSc
  return nullptr;
}

std::unique_ptr<SparseMatrix<Number>> ReducedDofMap::build_matrix() const
{
  libmesh_not_implemented_msg(
      "Vectors and matrices on a reduced degree of freedom space currently require PETSc");
}
#endif
}
