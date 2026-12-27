/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Blas.h
 * @brief Advice about the library that multiplies the dense blocks of a factorization.
 */
#ifndef COPOS_RUN_BLAS_H
#define COPOS_RUN_BLAS_H

#include <string>

#if defined(__linux__)
#include <dlfcn.h>
#include <filesystem>
#include <system_error>
#endif

#include <mpi.h>
#include <petscsys.h>

#include <Rodin/Alert.h>

namespace Copos::Run
{
  /**
   * @brief Tells whether a file is the reference BLAS, which is not optimized.
   *
   * Debian and Ubuntu install it as `blas/libblas.so`, next to the directories of the
   * optimized ones. PETSc puts it inside its own library when it downloads it.
   *
   * @param[in] path Library that holds the product of two matrices, without links.
   */
  inline bool isReferenceBlas(const std::string& path)
  {
    for (const char* name : {"/blas/libblas.so", "/librefblas", "/libfblas", "/libpetsc"})
    {
      if (path.find(name) != std::string::npos)
        return true;
    }
    return false;
  }

  /// @brief Returns the library that multiplies matrices, or nothing if it is unknown.
  inline std::string getBlasPath()
  {
#if defined(__linux__)
    Dl_info info;
    void* const product = dlsym(RTLD_DEFAULT, "dgemm_");
    if (product && dladdr(product, &info) != 0 && info.dli_fname)
    {
      std::error_code error;
      const auto path = std::filesystem::canonical(info.dli_fname, error);
      return error ? std::string(info.dli_fname) : path.string();
    }
#endif
    return {};
  }

  /**
   * @brief Warns once if the factorizations run on the reference BLAS.
   *
   * MUMPS spends most of its time in that library, and an optimized one is several
   * times faster. The results are the same.
   */
  inline void warnAboutReferenceBlas()
  {
    static bool isDone = false;
    if (isDone)
      return;
    isDone = true;
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    const std::string path = getBlasPath();
    if (rank != 0 || !isReferenceBlas(path))
      return;
    Rodin::Alert::Warning()
      << "The direct solver uses the reference BLAS (" << path
      << "), which is slow. OpenBLAS makes it several times faster: install "
         "libopenblas0-pthread and set OPENBLAS_NUM_THREADS=1."
      << Rodin::Alert::Raise;
  }
}

#endif
