/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_fsi.cpp
 * @brief Checks of the CPU program of the artery with an aneurysm: one per name.
 *
 *   TestAneurysmFSI <check> <folder of the meshes> <folder of the results> [tube]
 *
 * The last argument is the mesh of the checks of the straight tube, `tube_h080` when
 * absent; the studies of convergence give `tube_h050`.
 */
#include <map>

#include "Copos/Run/Program.h"
#include "TestCase.h"

int main(int argc, char** argv)
{
  using namespace Copos::Aneurysm::Test;
  static constexpr int Arguments = 4;
  const std::map<std::string, int (*)(const Folders&)> checks{{"rest", checkRest},
    {"motion", checkMotion}, {"energy", checkEnergy}, {"coupling", checkCoupling},
    {"wave", checkWave}, {"robin", checkRobin}, {"tube", checkTube}, {"laws", checkLaws},
    {"elastic", checkElastic}, {"owens", checkOwens}, {"limit", checkLimit}};
  if (argc < Arguments || !checks.contains(argv[1]))
  {
    std::printf("Usage: %s <check> <meshes> <results>, with the check one of", argv[0]);
    for (const auto& [name, check] : checks)
      std::printf(" %s", name.c_str());
    std::printf("\n");
    return EXIT_FAILURE;
  }
  const std::string name = argv[1];
  Folders folders{argv[2], std::string(argv[3]) + "/" + name};
  // A fifth argument that is not an option of PETSc is another mesh of the tube.
  if (argc > Arguments && argv[Arguments][0] != '-')
    folders.tube = argv[Arguments];
  // A check starts from nothing: the states of the preload are part of what it checks.
  std::filesystem::create_directories(folders.results);
  for (const auto& entry : std::filesystem::recursive_directory_iterator(folders.results))
  {
    if (entry.path().filename().string().starts_with("preload_"))
      std::filesystem::remove(entry.path());
  }
  return Copos::Run::program(argc, argv, [&] {
    checks.at(name)(folders);
    return Copos::Check::finish();
  });
}
