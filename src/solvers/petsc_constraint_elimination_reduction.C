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

#include "libmesh/libmesh_common.h"

#ifdef LIBMESH_HAVE_PETSC

#include "libmesh/petsc_constraint_elimination_reduction.h"
#include "libmesh/constraint_elimination_dof_map.h"
#include "libmesh/dof_map.h"
#include "libmesh/implicit_system.h"
#include "libmesh/petsc_vector.h"
#include "libmesh/reduced_vector.h"

namespace libMesh
{

//------------------------------------------------------------------
// PetscConstraintEliminationReduction

template <typename T>
PetscConstraintEliminationReduction<T>::PetscConstraintEliminationReduction(
    ImplicitSystem & sys)
  : PetscSolveReduction<T>(sys), _dof_map(sys.get_dof_map().get_constraint_elimination())
{
}

template <typename T>
numeric_index_type PetscConstraintEliminationReduction<T>::n_local_dofs() const
{
  return _dof_map.n_local_dofs();
}

template <typename T>
numeric_index_type PetscConstraintEliminationReduction<T>::n_dofs() const
{
  return _dof_map.n_dofs();
}

template <typename T>
Vec PetscConstraintEliminationReduction<T>::create_vector() const
{
  const auto & comm = this->_sys.comm();
  VecType vec_type;
  LibmeshPetscCall2(
      comm, VecGetType(cast_ref<PetscVector<T> &>(*this->_sys.solution).vec(), &vec_type));

  Vec v;
  LibmeshPetscCall2(comm, VecCreate(comm.get(), &v));
  LibmeshPetscCall2(comm,
                    VecSetSizes(v,
                                cast_int<PetscInt>(this->n_local_dofs()),
                                cast_int<PetscInt>(this->n_dofs())));
  LibmeshPetscCall2(comm, VecSetType(v, vec_type));
  LibmeshPetscCall2(comm, VecSetUp(v));
  return v;
}

template <typename T>
void PetscConstraintEliminationReduction<T>::begin_solve(PetscVector<T> & x, PetscVector<T> &)
{
  this->_solution = &x;
  _y.reset_to_zero();
  _r.reset_to_zero();
  *_y.get() = this->create_vector();
  *_r.get() = this->create_vector();
  this->_snes_solution = _y;
  this->_snes_residual = _r;

  // The initial guess is the unconstrained part of the current solution
  x.close();
  this->inject(x, _y);
}

template <typename T>
void PetscConstraintEliminationReduction<T>::end_solve()
{
  libmesh_assert(this->_solution);
  this->prolong_into(_y, *this->_solution, /*step=*/false);
}

template <typename T>
void PetscConstraintEliminationReduction<T>::prolong_into(Vec y,
                                                          NumericVector<T> & x,
                                                          const bool step) const
{
  libmesh_assert_equal_to(x.type(), PARALLEL);
  const ReducedVector<T> reduced_y(y, this->_sys.comm(), _dof_map);
  _dof_map.prolong(reduced_y, x, /*homogeneous=*/step);
}

template <typename T>
void PetscConstraintEliminationReduction<T>::prolong(Vec y)
{
  this->prolong_into(y, *this->_sys.solution, /*step=*/false);
  this->_sys.update();
}

template <typename T>
std::unique_ptr<NumericVector<T>> PetscConstraintEliminationReduction<T>::prolong_iterate(Vec y) const
{
  auto x = this->_sys.solution->zero_clone();
  this->prolong_into(y, *x, /*step=*/false);
  return x;
}

template <typename T>
std::unique_ptr<NumericVector<T>> PetscConstraintEliminationReduction<T>::prolong_step(Vec dy) const
{
  auto x = this->_sys.solution->zero_clone();
  this->prolong_into(dy, *x, /*step=*/true);
  return x;
}

template <typename T>
void PetscConstraintEliminationReduction<T>::inject(const NumericVector<T> & x, Vec y) const
{
  ReducedVector<T> reduced_y(y, this->_sys.comm(), _dof_map);
  _dof_map.restrict_vector(x, reduced_y);
}

template <typename T>
void PetscConstraintEliminationReduction<T>::residual(
    Vec y, Vec r, const typename PetscSolveReduction<T>::AssembleResidual & assemble)
{
  this->prolong(y);
  // The system's rhs is a dual vector, so it is already on the reduced space
  auto & F = cast_ref<ReducedVector<T> &>(*this->_sys.rhs);
  assemble(F);
  F.close();
  LibmeshPetscCall2(this->_sys.comm(), VecCopy(F.vec(), r));
}

//------------------------------------------------------------------
// Explicit instantiations
template class LIBMESH_EXPORT PetscConstraintEliminationReduction<Number>;

} // namespace libMesh

#endif // LIBMESH_HAVE_PETSC
