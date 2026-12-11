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

#include "libmesh/reduced_vector.h"

#ifdef LIBMESH_HAVE_PETSC

#include "libmesh/reduced_dof_map.h"
#include "libmesh/dof_object.h"
#include "libmesh/int_range.h"

namespace libMesh
{

template <typename T>
ReducedVector<T>::ReducedVector(const Parallel::Communicator & comm_in,
                                const ReducedDofMap & reduced_dof_map,
                                const ParallelType type)
  : PetscVector<T>(comm_in, type), _reduced_dof_map(reduced_dof_map)
{
}

template <typename T>
ReducedVector<T>::ReducedVector(Vec v,
                                const Parallel::Communicator & comm_in,
                                const ReducedDofMap & reduced_dof_map)
  : PetscVector<T>(v, comm_in), _reduced_dof_map(reduced_dof_map)
{
  libmesh_assert_equal_to(this->size(), _reduced_dof_map.n_dofs());
  libmesh_assert_equal_to(this->local_size(), _reduced_dof_map.n_local_dofs());
}

template <typename T>
ReducedVector<T>::~ReducedVector() = default;

template <typename T>
ReducedVector<T> & ReducedVector<T>::operator=(const ReducedVector<T> & v)
{
  libmesh_assert(&v._reduced_dof_map == &_reduced_dof_map);
  PetscVector<T>::operator=(v);
  return *this;
}

template <typename T>
void ReducedVector<T>::init(const numeric_index_type N,
                            const numeric_index_type n_local,
                            const bool fast,
                            const ParallelType type)
{
  libmesh_assert_equal_to(N, _reduced_dof_map.n_dofs());
  libmesh_assert_equal_to(n_local, _reduced_dof_map.n_local_dofs());
  PetscVector<T>::init(N, n_local, fast, type);
}

template <typename T>
void ReducedVector<T>::init(const numeric_index_type N,
                            const numeric_index_type n_local,
                            const std::vector<numeric_index_type> & ghost,
                            const bool fast,
                            const ParallelType type)
{
  libmesh_assert_equal_to(N, _reduced_dof_map.n_dofs());
  libmesh_assert_equal_to(n_local, _reduced_dof_map.n_local_dofs());
  PetscVector<T>::init(N, n_local, ghost, fast, type);
}

template <typename T>
void ReducedVector<T>::init(const NumericVector<T> & other, const bool fast)
{
  libmesh_assert_equal_to(other.size(), _reduced_dof_map.n_dofs());
  libmesh_assert_equal_to(other.local_size(), _reduced_dof_map.n_local_dofs());
  PetscVector<T>::init(other, fast);
}

template <typename T>
std::unique_ptr<NumericVector<T>> ReducedVector<T>::zero_clone() const
{
  auto cloned_vector =
      std::make_unique<ReducedVector<T>>(this->comm(), _reduced_dof_map, this->type());
  // init() with fast == false zeros the entries
  cloned_vector->init(*this, /*fast=*/false);
  return cloned_vector;
}

template <typename T>
std::unique_ptr<NumericVector<T>> ReducedVector<T>::clone() const
{
  auto cloned_vector =
      std::make_unique<ReducedVector<T>>(this->comm(), _reduced_dof_map, this->type());
  // init() copies only the layout. The entries come from the assignment, so they need no zeroing
  cloned_vector->init(*this, /*fast=*/true);
  *cloned_vector = *this;
  return cloned_vector;
}

template <typename T>
void ReducedVector<T>::set(const numeric_index_type i, const T value)
{
  const dof_id_type r = _reduced_dof_map.find_reduced_dof(i);
  if (r != DofObject::invalid_id)
    PetscVector<T>::set(r, value);
}

template <typename T>
void ReducedVector<T>::add(const numeric_index_type i, const T value)
{
  const dof_id_type r = _reduced_dof_map.find_reduced_dof(i);
  if (r != DofObject::invalid_id)
    PetscVector<T>::add(r, value);
}

template <typename T>
void ReducedVector<T>::to_reduced(const T * v,
                                  const std::vector<numeric_index_type> & full_dof_indices,
                                  std::vector<numeric_index_type> & indices,
                                  std::vector<T> & values) const
{
  indices.clear();
  values.clear();
  for (const auto i : index_range(full_dof_indices))
    {
      const dof_id_type r = _reduced_dof_map.find_reduced_dof(full_dof_indices[i]);
      if (r != DofObject::invalid_id)
        {
          indices.push_back(r);
          values.push_back(v[i]);
        }
    }
}

template <typename T>
void ReducedVector<T>::add_vector(const T * v, const std::vector<numeric_index_type> & dof_indices)
{
  // Per thread, because threaded assembly adds concurrently
  static thread_local std::vector<numeric_index_type> indices;
  static thread_local std::vector<T> values;
  this->to_reduced(v, dof_indices, indices, values);
  PetscVector<T>::add_vector(values.data(), indices);
}

template <typename T>
void ReducedVector<T>::insert(const T * v, const std::vector<numeric_index_type> & dof_indices)
{
  // Per thread, because threaded assembly inserts concurrently
  static thread_local std::vector<numeric_index_type> indices;
  static thread_local std::vector<T> values;
  this->to_reduced(v, dof_indices, indices, values);
  PetscVector<T>::insert(values.data(), indices);
}

template class LIBMESH_EXPORT ReducedVector<Number>;

} // namespace libMesh

#endif // LIBMESH_HAVE_PETSC
