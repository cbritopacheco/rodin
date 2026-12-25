/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Check.h
 * @brief Checks of the test programs of this folder, which use no test library.
 */
#ifndef COPOS_SOLVERS_ATRIUM_GPU_CHECK_H
#define COPOS_SOLVERS_ATRIUM_GPU_CHECK_H

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace Copos::Check
{
  /// Checks that failed.
  inline int failures = 0;

  /**
   * @brief Prints the result of a check and counts it when it fails.
   * @param[in] ok Result.
   * @param[in] what What is checked.
   * @param[in] got Value found.
   * @param[in] want Value expected, printed when the check fails.
   */
  inline void check(bool ok, const char* what, double got = 0, double want = 0)
  {
    if (ok)
    {
      std::printf("  ok   %-58s %.8g\n", what, got);
      return;
    }
    ++failures;
    std::printf("  FAIL %-58s got %.8g want %.8g\n", what, got, want);
  }

  /**
   * @brief Larger of two values, or the one that is not a number.
   *
   * With std::max the largest error of a computation that fails is that of the
   * values before the failure, and the check passes.
   *
   * @param[in] a First value.
   * @param[in] b Second value.
   * @return The larger one, not a number when one of them is not.
   */
  inline double larger(double a, double b)
  {
    return a > b || std::isnan(a) ? a : b;
  }

  /**
   * @brief Smaller of two values, or the one that is not a number.
   * @param[in] a First value.
   * @param[in] b Second value.
   * @return The smaller one, not a number when one of them is not.
   */
  inline double smaller(double a, double b)
  {
    return a < b || std::isnan(a) ? a : b;
  }

  /// @brief Prints the number of failures. @return Exit code of the program.
  inline int finish()
  {
    std::printf("%s (%d failures)\n",
      failures ? "SOME CHECKS FAILED" : "all checks passed", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
  }
}

#endif
