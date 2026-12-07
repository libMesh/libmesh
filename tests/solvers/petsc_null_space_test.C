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

#include <libmesh/libmesh_config.h>

#ifdef LIBMESH_HAVE_PETSC

#include <libmesh/petsc_null_space.h>
#include <libmesh/petsc_vector.h>

#include "test_comm.h"
#include "libmesh_cppunit.h"

#include <cmath>
#include <functional>

using namespace libMesh;

class PetscNullSpaceTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE(PetscNullSpaceTest);

  CPPUNIT_TEST(testAllDependent);
  CPPUNIT_TEST(testNearlyDependent);

  CPPUNIT_TEST_SUITE_END();

private:
  static constexpr numeric_index_type n = 200;

  // A vector with entries f(x) at n points x evenly spaced in [0, 1]
  Vec build_vec(const std::function<Real(Real)> & f)
  {
    PetscVector<Number> v(*TestCommWorld, n);
    for (const auto i : make_range(v.first_local_index(), v.last_local_index()))
      v.set(i, f(Real(i) / (n - 1)));
    v.close();

    Vec vec;
    LibmeshPetscCall2((*TestCommWorld), VecDuplicate(v.vec(), &vec));
    LibmeshPetscCall2((*TestCommWorld), VecCopy(v.vec(), vec));
    return vec;
  }

public:
  // A set without an independent vector gives no null space
  void testAllDependent()
  {
    LOG_UNIT_TEST;

    std::vector<Vec> vecs = {build_vec([](Real) { return 0; })};
    MatNullSpace sp;
    LibmeshPetscCall2((*TestCommWorld), create_petsc_null_space(TestCommWorld->get(), vecs, &sp));
    CPPUNIT_ASSERT(vecs.empty());
    CPPUNIT_ASSERT(!sp);
  }

  // The remainder of 1 + delta * x against the constant is about
  // 3 * sqrt(eps) relative to its norm. This is above the drop
  // threshold, so the vector stays in the basis. The first pass leaves
  // an inner product with the constant of order sqrt(eps). The second
  // pass must reduce it to order eps.
  void testNearlyDependent()
  {
    LOG_UNIT_TEST;

    const Real delta = 10 * PETSC_SQRT_MACHINE_EPSILON;
    std::vector<Vec> vecs = {
      build_vec([](Real) { return 1; }),
      build_vec([delta](Real x) { return 1 + delta * x; }),
      build_vec([](Real) { return 2; })};
    MatNullSpace sp;
    LibmeshPetscCall2((*TestCommWorld), create_petsc_null_space(TestCommWorld->get(), vecs, &sp));
    CPPUNIT_ASSERT(sp);

    PetscBool has_const;
    PetscInt n_vecs;
    const Vec * basis;
    LibmeshPetscCall2((*TestCommWorld), MatNullSpaceGetVecs(sp, &has_const, &n_vecs, &basis));
    CPPUNIT_ASSERT_EQUAL(PetscInt(2), n_vecs);

    PetscScalar dot;
    LibmeshPetscCall2((*TestCommWorld), VecDot(basis[0], basis[1], &dot));
    // A single pass leaves an inner product of order sqrt(eps), far
    // above this tolerance
    LIBMESH_ASSERT_FP_EQUAL(0, std::abs(dot), 10 * PETSC_MACHINE_EPSILON);

    LibmeshPetscCall2((*TestCommWorld), MatNullSpaceDestroy(&sp));
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION(PetscNullSpaceTest);

#endif // LIBMESH_HAVE_PETSC
