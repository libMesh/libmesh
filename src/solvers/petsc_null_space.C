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

#include "libmesh/petsc_null_space.h"

#ifdef LIBMESH_HAVE_PETSC

#include "libmesh/int_range.h"

namespace libMesh
{

PetscErrorCode create_petsc_null_space(const MPI_Comm comm,
                                       std::vector<Vec> & vecs,
                                       MatNullSpace * const null_space)
{
  PetscFunctionBegin;

  std::vector<Vec> basis;
  std::vector<PetscScalar> dots(vecs.size());

  for (auto & vec : vecs)
    {
      PetscReal norm_before, norm_after;
      LibmeshPetscCallQ(VecNorm(vec, NORM_2, &norm_before));

      // Each pass leaves a component along the basis of order eps times
      // the norm of its input. After the first pass, this component is
      // of order eps * norm_before. Relative to the remainder norm, it is
      // eps * norm_before / norm_after, which is much larger than eps
      // for a nearly dependent vector. The second pass removes this small
      // component and leaves one of order eps * norm_after, so the
      // remainder is orthogonal to the basis to order eps.
      const PetscInt n_basis = cast_int<PetscInt>(basis.size());
      if (n_basis)
        for (unsigned int pass = 0; pass < 2; ++pass)
          {
            LibmeshPetscCallQ(VecMDot(vec, n_basis, basis.data(), dots.data()));

            for (auto j : make_range(n_basis))
              dots[j] *= -1.;

            LibmeshPetscCallQ(VecMAXPY(vec, n_basis, dots.data(), basis.data()));
          }

      LibmeshPetscCallQ(VecNormalize(vec, &norm_after));

      // After two passes, the remainder is orthogonal to the basis to
      // order eps relative to its own norm. This holds only if the
      // remainder is well above the first-pass rounding error, of order
      // eps * norm_before. A remainder below sqrt(eps) * norm_before is
      // too close to that rounding error to trust, so the vector counts
      // as dependent.
      if (norm_after > PETSC_SQRT_MACHINE_EPSILON * norm_before)
        basis.push_back(vec);
      else
        LibmeshPetscCallQ(VecDestroy(&vec));
    }
  vecs.clear();

  *null_space = LIBMESH_PETSC_NULLPTR;
  if (!basis.empty())
    LibmeshPetscCallQ(MatNullSpaceCreate(comm, PETSC_FALSE,
                                         cast_int<PetscInt>(basis.size()),
                                         basis.data(), null_space));

  for (auto & vec : basis)
    LibmeshPetscCallQ(VecDestroy(&vec));

  PetscFunctionReturn(LIBMESH_PETSC_SUCCESS);
}

} // namespace libMesh

#endif // #ifdef LIBMESH_HAVE_PETSC
