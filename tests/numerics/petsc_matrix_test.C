#include <libmesh/libmesh_config.h>

#ifdef LIBMESH_HAVE_PETSC

#include <libmesh/petsc_matrix.h>

#include "sparse_matrix_test.h"

using namespace libMesh;

class PetscMatrixTest : public SparseMatrixTest<PetscMatrix<Number>>
{
public:
  PetscMatrixTest() :
    SparseMatrixTest<PetscMatrix<Number>>() {
    if (unitlog->summarized_logs_enabled())
      this->libmesh_suite_name = "SparseMatrixTest";
    else
      this->libmesh_suite_name = "PetscMatrixTest";
  }

  CPPUNIT_TEST_SUITE(PetscMatrixTest);

  SPARSEMATRIXTEST

  // Our repo's test files use PetscScalar==double
#ifndef LIBMESH_USE_COMPLEX_NUMBERS
#ifdef LIBMESH_DEFAULT_DOUBLE_PRECISION
  CPPUNIT_TEST(testPetscBinaryRead);
#endif
#endif

  CPPUNIT_TEST(testPetscBinaryWrite);
#if PETSC_RELEASE_GREATER_EQUALS(3, 23, 0)
  CPPUNIT_TEST(testPetscCopyFromHash);
#endif
  CPPUNIT_TEST(testPetscBlockedInit);
  CPPUNIT_TEST(testPetscBlockedInitArrays);
  // CPPUNIT_TEST(testPetscHDF5Read);
  // CPPUNIT_TEST(testPetscHDF5Write);

  CPPUNIT_TEST_SUITE_END();

  void testPetscBinaryRead()
  {
    auto mat_to_read = std::make_unique<PetscMatrix<Number>>(*my_comm);

    // Petsc binary formats depend on sizeof(PetscInt) and
    // sizeof(PetscScalar)
#if LIBMESH_DOF_ID_BYTES == 4 && LIBMESH_DEFAULT_DOUBLE_PRECISION
    mat_to_read->read("matrices/geom_1_extraction_op.petsc32");
#elif LIBMESH_DOF_ID_BYTES == 8 && LIBMESH_DEFAULT_DOUBLE_PRECISION
    mat_to_read->read("matrices/geom_1_extraction_op.petsc64");
#else
    return;
#endif

    CPPUNIT_ASSERT_EQUAL(mat_to_read->m(), dof_id_type(27));
    CPPUNIT_ASSERT_EQUAL(mat_to_read->n(), dof_id_type(27));

    // Our read_matlab partitioning doesn't necessarily match PETSc's
    // MatLoad partitioning, so we'll partition a matrix to compare
    // against manually.  These particular files have bandwidth 8,
    // so we'll ask for sufficient n_nz and n_oz to handle that
    // regardless of partitioning.
    auto mat_ascii_format = std::make_unique<PetscMatrix<Number>>(*my_comm);
    mat_ascii_format->init(mat_to_read->m(), mat_to_read->n(),
                           mat_to_read->local_m(), mat_to_read->local_n(),
                           8, 7);

    mat_ascii_format->read_matlab("matrices/geom_1_extraction_op.m");

    mat_ascii_format->add(-1, *mat_to_read);
    CPPUNIT_ASSERT_LESS(TOLERANCE, mat_ascii_format->l1_norm());
  }


  void testPetscBinaryWrite()
  {
    auto mat_to_read = std::make_unique<PetscMatrix<Number>>(*my_comm);
    mat_to_read->read_matlab("matrices/geom_1_extraction_op.m");
    mat_to_read->print_petsc_binary("geom_1_extraction_op.petsc");

    // Our read_matlab partitioning doesn't necessarily match PETSc's
    // MatLoad partitioning, so we'll partition a matrix to compare
    // against manually.  These particular files have bandwidth 8,
    // so we'll ask for sufficient n_nz and n_oz to handle that
    // regardless of partitioning.
    auto mat_reread = std::make_unique<PetscMatrix<Number>>(*my_comm);
    mat_reread->init(mat_to_read->m(), mat_to_read->n(),
                     mat_to_read->local_m(), mat_to_read->local_n(),
                     8, 7);

    mat_reread->read_petsc_binary("geom_1_extraction_op.petsc");

    mat_to_read->add(-1, *mat_reread);
    CPPUNIT_ASSERT_LESS(TOLERANCE, mat_to_read->l1_norm());
  }


  void testPetscHDF5Write()
  {
    auto mat_to_read = std::make_unique<PetscMatrix<Number>>(*my_comm);
    mat_to_read->read_matlab("matrices/geom_1_extraction_op.m");
    mat_to_read->print_petsc_hdf5("geom_1_extraction_op.hdf5");

    auto mat_reread = std::make_unique<PetscMatrix<Number>>(*my_comm);
    mat_reread->read_petsc_hdf5("geom_1_extraction_op.hdf5");

    mat_to_read->add(-1, *mat_reread);
    CPPUNIT_ASSERT_LESS(TOLERANCE, mat_to_read->l1_norm());
  }

  void testPetscBlockedInit()
  {
    const numeric_index_type m = blocksize, M = m * my_comm->size();

    // One block on the diagonal, one coupling to the next processor
    PetscMatrix<Number> mat(*my_comm);
    mat.init(M, M, m, m, /*nnz=*/blocksize, /*noz=*/blocksize, blocksize);
    checkBlocked(mat);
  }


  void testPetscBlockedInitArrays()
  {
    const numeric_index_type m = blocksize, M = m * my_comm->size();

    // The same pattern, given as scalar entries per row
    const std::vector<numeric_index_type> n_nz(m, blocksize), n_oz(m, blocksize);

    PetscMatrix<Number> mat(*my_comm);
    mat.init(M, M, m, m, n_nz, n_oz, blocksize);
    checkBlocked(mat);
  }

#if PETSC_RELEASE_GREATER_EQUALS(3, 23, 0)
  void testPetscCopyFromHash()
  {
    PetscMatrix<Number> mat(*my_comm);
    const numeric_index_type M = my_comm->size();
    const numeric_index_type m = 1;
    const numeric_index_type blocksize = 1;
    mat.use_hash_table(true);
    mat.init_without_preallocation(M, M, m, m, blocksize);
    mat.finish_initialization();

    // We'll just write a dense row
    for (const auto j : make_range(my_comm->size()))
      mat.add(my_comm->rank(), j, my_comm->rank() * j);

    auto copy = mat.copy_from_hash();
    for (const auto j : make_range(my_comm->size()))
      CPPUNIT_ASSERT_EQUAL((*copy)(my_comm->rank(), j), static_cast<Number>(my_comm->rank() * j));
  }
#endif

private:

  static constexpr numeric_index_type blocksize = 2;

  void checkBlocked(PetscMatrix<Number> & mat);
};

void PetscMatrixTest::checkBlocked(PetscMatrix<Number> & mat)
{
  PetscInt petsc_blocksize;
  LibmeshPetscCall2(mat.comm(), MatGetBlockSize(mat.mat(), &petsc_blocksize));
  CPPUNIT_ASSERT_EQUAL(static_cast<PetscInt>(blocksize), petsc_blocksize);

#ifdef LIBMESH_ENABLE_BLOCKED_STORAGE
  PetscBool is_baij;
  LibmeshPetscCall2(mat.comm(), PetscObjectTypeCompareAny((PetscObject)mat.mat(), &is_baij,
                                                        MATSEQBAIJ, MATMPIBAIJ, ""));
  CPPUNIT_ASSERT(is_baij);
#endif

  // Fill our diagonal block and the block coupling us to the next
  // processor.  With one processor these are the same block.
  const auto rank = my_comm->rank();
  const auto next = (rank + 1) % my_comm->size();
  auto value = [](numeric_index_type i, numeric_index_type j)
    { return static_cast<Number>(10. * i + j + 1.); };

  for (const auto block : {rank, next})
    for (const auto i : make_range(rank * blocksize, (rank + 1) * blocksize))
      for (const auto j : make_range(block * blocksize, (block + 1) * blocksize))
        mat.set(i, j, value(i, j));
  mat.close();

  for (const auto block : {rank, next})
    for (const auto i : make_range(rank * blocksize, (rank + 1) * blocksize))
      for (const auto j : make_range(block * blocksize, (block + 1) * blocksize))
        LIBMESH_ASSERT_NUMBERS_EQUAL(value(i, j), mat(i, j), TOLERANCE);
}

CPPUNIT_TEST_SUITE_REGISTRATION(PetscMatrixTest);

#endif
