/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TestRun.h
 * @brief What the checks of the device program share: the start of Kokkos and PETSc,
 *        the case of a check and a few reductions of the fields on the host.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_GPU_TESTRUN_H
#define COPOS_SOLVERS_ANEURYSM_GPU_TESTRUN_H

#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include "../../atrium/gpu/Check.h"
#include "Copos/Run/Program.h"
#include "Simulation.h"

namespace Copos::Aneurysm::Device::Test
{
  /// Reference pressure of the checks (Pa): about 90 mmHg.
  inline constexpr Real ReferencePressure = 12000.0;

  /**
   * @brief Removes the states of the wall that an earlier run of a check has left, so
   *        that the check computes them with the code at hand.
   * @param[in] results Folder of the results of the check.
   */
  inline void forgetPreloads(const std::filesystem::path& results)
  {
    std::vector<std::filesystem::path> states;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(results))
    {
      const std::string name = entry.path().filename().string();
      if (entry.is_regular_file() && name.starts_with("preload_") &&
        name.ends_with(".bin"))
        states.push_back(entry.path());
    }
    for (const auto& state : states)
      std::filesystem::remove(state);
  }

  /**
   * @brief Runs the body of a check between the start and the end of Kokkos and PETSc.
   * @tparam Body Callable that takes the mesh and the folder of the results.
   * @param[in] argc Number of arguments of `main`.
   * @param[in] argv Arguments: the mesh and the folder of the results.
   * @param[in] title What the check is.
   * @param[in] body Body of the check.
   * @return Exit code: failure when a check failed or the body threw.
   */
  template <class Body>
  int runChecks(int argc, char** argv, const char* title, const Body& body)
  {
    const ::Kokkos::ScopeGuard kokkos(argc, argv);
    return Run::program(argc, argv, [&] {
      if (argc < 3)
        throw std::invalid_argument("Give the mesh and the folder of the results.");
      std::printf("%s (Kokkos %s)\n", title, Exec::name());
      std::filesystem::create_directories(argv[2]);
      forgetPreloads(argv[2]);
      body(std::string(argv[1]), std::string(argv[2]));
      return Check::finish();
    });
  }

  /**
   * @brief Case of a check: the data of the program with a fixed reference pressure.
   * @param[in] mesh MEDIT file of the blood.
   * @param[in] results Folder of the results.
   * @param[in] outlets Number of outlets of the mesh.
   * @return Data of the run, sac `S` and Newtonian blood.
   */
  inline Case makeCase(
    const std::string& mesh, const std::string& results, int outlets = 2)
  {
    Case data;
    data.mesh = mesh;
    data.results = results;
    data.labels.outlets.resize(static_cast<std::size_t>(outlets));
    data.sac = "S";
    data.wall.sac = makeSac(data.sac);
    data.referencePressure = ReferencePressure;
    data.warmUpBeats = 2;
    return data;
  }

  /**
   * @brief Largest absolute value of a view.
   * @param[in] view Values on the device.
   * @return Largest absolute value, not a number if one of them is not.
   */
  inline Real getLargest(const RealView& view)
  {
    Real largest = 0;
    for (const Real value : fetchToHost(view))
      largest = Check::larger(largest, std::abs(value));
    return largest;
  }

  /**
   * @brief Largest distance of a view to a value.
   * @param[in] view Values on the device.
   * @param[in] value Value.
   * @return Largest absolute difference.
   */
  inline Real getLargestDistance(const RealView& view, Real value)
  {
    Real largest = 0;
    for (const Real entry : fetchToHost(view))
      largest = Check::larger(largest, std::abs(entry - value));
    return largest;
  }
}

#endif
