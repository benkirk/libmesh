#include <libmesh/libmesh_config.h>

#ifdef LIBMESH_HAVE_PETSC

#include <libmesh/dof_map.h>
#include <libmesh/petsc_matrix.h>

#include "sparse_matrix_test.h"

#include <set>
#include <string>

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
  CPPUNIT_TEST(testPetscBlockedSubmatrix);
  CPPUNIT_TEST(testPetscBlockedRestore);
  CPPUNIT_TEST(testPetscBlockedRestoreUnclosed);
  CPPUNIT_TEST(testPetscBlockedRestoreUnclosedOnOneRank);
  CPPUNIT_TEST(testPetscBlockedRestoreAssigned);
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

  void testPetscBlockedSubmatrix()
  {
    const auto rank = my_comm->rank();

    // Whole blocks, half blocks, two halves of two blocks, and whole
    // blocks everywhere but on one processor
    const std::vector<std::vector<numeric_index_type>> picks
      {{0,1,4,5}, {0,2,3,5}, {1,2}, rank ? std::vector<numeric_index_type>{0,1,4,5} :
                                           std::vector<numeric_index_type>{0,3}};

    for (const std::string type : {"aij", "baij"})
      {
        PetscMatrix<Number> mat(*my_comm);
        initCoupled(mat, type);
        fillCoupled(mat);

        for (auto pick : picks)
          {
            for (auto & i : pick)
              i += rank * n_local;

            PetscMatrix<Number> sub(*my_comm);
            mat.create_submatrix(sub, pick, pick);
            checkSubmatrix(sub, pick, 1.);

            mat.scale(2.);
            mat.reinit_submatrix(sub, pick, pick);
            checkSubmatrix(sub, pick, 2.);
            mat.scale(0.5);
          }
      }
  }


  void testPetscBlockedRestore()
  {
    for (const std::string type : {"aij", "baij"})
      for (const bool arrays : {false, true})
        {
          PetscMatrix<Number> mat(*my_comm);
          initCoupled(mat, type, arrays);

          // PETSc drops the entries we do not use here...
          for (const auto i : make_range(mat.row_start(), mat.row_stop()))
            mat.set(i, i, 1.);
          mat.close();

          std::unique_ptr<SparseMatrix<Number>> clone = mat.clone();

          // ... so we need them back to fill the matrix
          mat.restore_original_nonzero_pattern();
          fillCoupled(mat);
          checkCoupled(mat);

          if (type == "baij")
            {
              clone->restore_original_nonzero_pattern();
              fillCoupled(*clone);
              checkCoupled(*clone);
            }
        }
  }


  void testPetscBlockedRestoreUnclosed()
  {
    PetscMatrix<Number> mat(*my_comm);
    initCoupled(mat, "baij");

    // A matrix nobody has used yet
    mat.restore_original_nonzero_pattern();

    // A value here, and one which belongs on the next processor
    const numeric_index_type next = mat.row_stop() % mat.m();
    mat.set(mat.row_start(), mat.row_start(), 1.);
    mat.set(next, next, 1.);

    // Neither should be left, or show up later
    mat.restore_original_nonzero_pattern();
    mat.close();
    LIBMESH_ASSERT_FP_EQUAL(Real(0), mat.l1_norm(), Real(0));

    mat.restore_original_nonzero_pattern();
    fillCoupled(mat);
    checkCoupled(mat);
  }


  // Only the processors which set a value see that the matrix is not closed
  void testPetscBlockedRestoreUnclosedOnOneRank()
  {
    PetscMatrix<Number> mat(*my_comm);
    initCoupled(mat, "baij");
    fillCoupled(mat);

    if (my_comm->rank() == 0)
      {
        const numeric_index_type next = mat.row_stop() % mat.m();
        mat.set(mat.row_start(), mat.row_start(), 1.);
        mat.set(next, next, 1.);
      }
    CPPUNIT_ASSERT_EQUAL(my_comm->rank() != 0, mat.closed());

    mat.restore_original_nonzero_pattern();
    mat.close();
    LIBMESH_ASSERT_FP_EQUAL(Real(0), mat.l1_norm(), Real(0));

    mat.restore_original_nonzero_pattern();
    fillCoupled(mat);
    checkCoupled(mat);
  }


  void testPetscBlockedRestoreAssigned()
  {
    PetscMatrix<Number> mat(*my_comm);
    initCoupled(mat, "baij");
    fillCoupled(mat);

    PetscMatrix<Number> assigned(*my_comm);
    assigned = mat;
    checkCoupled(assigned);

    assigned.restore_original_nonzero_pattern();
    fillCoupled(assigned);
    checkCoupled(assigned);
  }

private:

  static constexpr numeric_index_type blocksize = 2;

  // For matrices with three blocks per processor, each coupled to all
  // the blocks of its own processor and of the next one
  static constexpr numeric_index_type n_local = 3 * blocksize;

  static Number coupledValue(numeric_index_type i, numeric_index_type j)
  { return static_cast<Number>(10. * i + j + 1.); }

  std::set<processor_id_type> coupledProcessors()
  {
    const processor_id_type rank = my_comm->rank();
    return {rank, cast_int<processor_id_type>((rank + 1) % my_comm->size())};
  }

  void initCoupled(PetscMatrix<Number> & mat,
                   const std::string & type,
                   const bool arrays = false)
  {
    const numeric_index_type M = n_local * my_comm->size();
    const std::vector<numeric_index_type> counts(n_local, n_local);

    mat.set_options_prefix("blocked_test_");
    LibmeshPetscCall2((*my_comm), PetscOptionsSetValue
                      (LIBMESH_PETSC_NULLPTR, "-blocked_test_mat_type", type.c_str()));
    if (arrays)
      mat.init(M, M, n_local, n_local, counts, counts, blocksize);
    else
      mat.init(M, M, n_local, n_local, n_local, n_local, blocksize);
    LibmeshPetscCall2((*my_comm), PetscOptionsClearValue
                      (LIBMESH_PETSC_NULLPTR, "-blocked_test_mat_type"));

    CPPUNIT_ASSERT_EQUAL(type == "baij", mat.is_blocked(mat.mat(), *my_comm));
  }

  void fillCoupled(SparseMatrix<Number> & mat)
  {
    for (const auto p : coupledProcessors())
      for (const auto i : make_range(mat.row_start(), mat.row_stop()))
        for (const auto j : make_range(p * n_local, (p + 1) * n_local))
          mat.set(i, j, coupledValue(i, j));
    mat.close();
  }

  void checkCoupled(const SparseMatrix<Number> & mat)
  {
    for (const auto p : coupledProcessors())
      for (const auto i : make_range(mat.row_start(), mat.row_stop()))
        for (const auto j : make_range(p * n_local, (p + 1) * n_local))
          LIBMESH_ASSERT_NUMBERS_EQUAL(coupledValue(i, j), mat(i, j), TOLERANCE);
  }

  void checkSubmatrix(const SparseMatrix<Number> & sub,
                      const std::vector<numeric_index_type> & pick,
                      const Real scale)
  {
    std::vector<numeric_index_type> all = pick;
    my_comm->allgather(all);

    CPPUNIT_ASSERT_EQUAL(numeric_index_type(all.size()), sub.m());
    CPPUNIT_ASSERT_EQUAL(numeric_index_type(all.size()), sub.n());
    CPPUNIT_ASSERT_EQUAL(numeric_index_type(pick.size()), sub.local_m());

    const auto coupled = coupledProcessors();
    for (const auto r : index_range(pick))
      for (const auto c : index_range(all))
        {
          const Number expected =
            coupled.count(cast_int<processor_id_type>(all[c] / n_local)) ?
            scale * coupledValue(pick[r], all[c]) : Number(0);
          LIBMESH_ASSERT_NUMBERS_EQUAL(expected, sub(sub.row_start() + r, c), TOLERANCE);
        }
  }

  void checkBlocked(PetscMatrix<Number> & mat);
};

void PetscMatrixTest::checkBlocked(PetscMatrix<Number> & mat)
{
  PetscInt petsc_blocksize;
  LibmeshPetscCall2(mat.comm(), MatGetBlockSize(mat.mat(), &petsc_blocksize));
  CPPUNIT_ASSERT_EQUAL(static_cast<PetscInt>(blocksize), petsc_blocksize);

  // With no DofMap to say otherwise
  CPPUNIT_ASSERT_EQUAL(DofMap::default_blocked_matrix_storage(),
                       mat.is_blocked(mat.mat(), mat.comm()));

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
