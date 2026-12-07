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


#ifndef LIBMESH_PETSC_NULL_SPACE_H
#define LIBMESH_PETSC_NULL_SPACE_H

#include "libmesh/libmesh_config.h"

#ifdef LIBMESH_HAVE_PETSC

#include "libmesh/petsc_solver_exception.h"

#ifdef I
# define LIBMESH_SAW_I
#endif
#include <petscmat.h>
#ifndef LIBMESH_SAW_I
# undef I // Avoid complex.h contamination
#endif

// C++ includes
#include <vector>

namespace libMesh
{

/**
 * Create a MatNullSpace from an orthonormal basis of the span of \p vecs.
 *
 * The vectors are orthonormalized in order with classical Gram-Schmidt
 * and reorthogonalization (CGS2). A vector that depends on the vectors
 * before it is dropped. A vector counts as dependent if its remainder
 * is below sqrt(eps) of its original norm. A smaller remainder is too
 * close to rounding error to give a reliable basis vector.
 *
 * \param comm The communicator of the vectors.
 * \param vecs The vectors. This function takes ownership of them,
 * reuses or destroys each one, and empties \p vecs.
 * \param null_space The null space, or nullptr if no vector is
 * independent.
 */
PetscErrorCode create_petsc_null_space(MPI_Comm comm,
                                       std::vector<Vec> & vecs,
                                       MatNullSpace * null_space);

} // namespace libMesh

#endif // #ifdef LIBMESH_HAVE_PETSC
#endif // LIBMESH_PETSC_NULL_SPACE_H
