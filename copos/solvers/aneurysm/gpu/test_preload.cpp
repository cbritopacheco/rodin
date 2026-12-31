/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_preload.cpp
 * @brief The three laws of the blood start from the same preload of their sac: the
 *        first run computes it and writes it, the other two read that file.
 *
 * The first run of a folder recovers the unloaded shape of the wall and writes
 * `preload_<sac>.bin`. The runs of the other laws must read it, leave it byte for byte
 * as it was and start from the same wall: the same positions and the same elastic
 * energy, so that the reference pressure is in the wall once and in no run twice.
 *
 * A state is accepted by the two goals of the protocol and not by the tolerance of the
 * search of the unloaded shape: a search cut at two corrections must start the run.
 *
 * Controls: a run that asks for another reference pressure in the same folder would
 * start from a wall that balances the wrong pressure; the program must refuse. And a
 * search without corrections misses the goals: the program must stop and write no state.
 */
#include <fstream>
#include <iterator>

#include "TestRun.h"

using namespace Copos::Aneurysm;
using namespace Copos::Aneurysm::Device;
using Copos::Check::check;

namespace
{
  /// @brief Bytes of a file. @param[in] path File. @return Its content.
  std::string readBytes(const std::string& path)
  {
    std::ifstream file(path, std::ios::binary);
    return std::string(
      std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
  }

  /// @brief Start of a run, to compare with that of another law.
  struct Start
  {
    bool reads = false; ///< Whether the state of the wall was read.
    int corrections = 0; ///< Corrections of the shape that the preload did.
    PreloadReport preload; ///< Report of the preload.
    Real energy = 0; ///< Elastic energy of the wall at the start (J).
    std::vector<Vector3> lumen; ///< Positions of the wall at the start (m).
    Real speed = 0; ///< Largest velocity after two steps of the beat (m/s).
  };

  /**
   * @brief Starts a run of a law and advances it two steps.
   * @param[in] data Data of the run.
   * @param[in] law Law of the blood.
   * @return Start of the run.
   */
  Start start(Case data, Rheology law)
  {
    data.rheology = law;
    RunControls controls;
    controls.isQuiet = true;
    Simulation simulation(data, BloodOptions(), controls);
    Start result;
    result.reads = simulation.readsPreload();
    result.corrections = simulation.getPreload().iterations;
    result.preload = simulation.getPreload();
    result.energy = simulation.getCoupling().getWall().getElasticEnergy();
    result.lumen = simulation.getCoupling().getWall().getLumen();
    simulation.advance();
    simulation.advance();
    result.speed = simulation.getSums().largestSpeed;
    return result;
  }

  /// @brief Largest distance between two walls. @return Distance (m).
  Real getDistance(const std::vector<Vector3>& a, const std::vector<Vector3>& b)
  {
    Real distance = a.size() == b.size() ? 0.0 : 1.0;
    for (std::size_t v = 0; v < a.size() && v < b.size(); ++v)
      distance = Copos::Check::larger(distance, (a[v] - b[v]).norm());
    return distance;
  }
}

int main(int argc, char** argv)
{
  return Test::runChecks(argc, argv,
    "One preload per sac for the three laws of the blood",
    [](const std::string& mesh, const std::string& results) {
      Case data = Test::makeCase(mesh, results);
      data.steps = 2;
      const std::string file = results + "/preload_" + data.sac + ".bin";
      std::filesystem::remove(file);

      const Start newtonian = start(data, Rheology::Newtonian);
      check(!newtonian.reads, "the first run of the folder computes the preload",
        newtonian.reads);
      check(newtonian.corrections > 0, "corrections of the shape of that run",
        newtonian.corrections, 1);
      check(std::filesystem::exists(file), "it writes preload_S.bin",
        std::filesystem::exists(file), 1);
      const std::string written = readBytes(file);

      const Rheology laws[2] = {Rheology::CarreauYasuda, Rheology::Viscoelastic};
      for (const Rheology law : laws)
      {
        const std::string name = getName(law);
        const Start other = start(data, law);
        check(
          other.reads, (name + ": reads the preload of the sac").c_str(), other.reads, 1);
        check(other.corrections == 0, (name + ": corrections of the shape").c_str(),
          other.corrections, 0);
        check(readBytes(file) == written,
          (name + ": the file is byte for byte the same").c_str(),
          static_cast<double>(readBytes(file).size()),
          static_cast<double>(written.size()));
        const Real distance = getDistance(other.lumen, newtonian.lumen);
        check(
          distance == 0, (name + ": same wall at the start (m)").c_str(), distance, 0);
        check(other.energy == newtonian.energy,
          (name + ": same elastic energy of the wall (J)").c_str(), other.energy,
          newtonian.energy);
        check(other.speed > 0 && std::isfinite(other.speed),
          (name + ": the run advances (m/s)").c_str(), other.speed, 1);
      }

      // Control: another reference pressure in the same folder must be refused.
      bool isRefused = false;
      try
      {
        Case other = data;
        other.referencePressure = 1.1 * Test::ReferencePressure;
        start(other, Rheology::Newtonian);
      }
      catch (const std::runtime_error& e)
      {
        isRefused = std::string(e.what()).find("balances") != std::string::npos;
      }
      check(isRefused, "control, another reference pressure: the run is refused",
        isRefused, 1);

      // The goals of the protocol accept a state, and not the tolerance of the search:
      // a search of two corrections ends above it and within them, and the run starts.
      static constexpr int ShortSearch = 2;
      Case cut = data;
      cut.results = results + "/cut";
      cut.preloadCorrections = ShortSearch;
      const Start shortened = start(cut, Rheology::Newtonian);
      check(!shortened.preload.isConverged && shortened.corrections == ShortSearch &&
          shortened.preload.rootMeanSquare > cut.preloadTolerance,
        "a search of two corrections ends above its tolerance (D)",
        shortened.preload.rootMeanSquare, cut.preloadTolerance);
      check(shortened.preload.isAccepted() && shortened.speed > 0 &&
          std::filesystem::exists(cut.results + "/preload_" + data.sac + ".bin"),
        "within the goals of the protocol: the run starts and writes the state (D)",
        shortened.preload.rootMeanSquare, PreloadReport::DistanceGoal);

      // Control: without corrections the observed shape is taken as the unloaded one.
      // The run must stop, name the goal and the search, and write no state.
      Case none = data;
      none.results = results + "/uncorrected";
      none.preloadCorrections = 0;
      std::string refusal;
      try
      {
        start(none, Rheology::Newtonian);
      }
      catch (const std::runtime_error& e)
      {
        refusal = e.what();
        std::printf(" control: %s\n", e.what());
      }
      const bool isNamed = refusal.find("misses its") != std::string::npos &&
        refusal.find("did not reach its tolerance") != std::string::npos &&
        !std::filesystem::exists(none.results + "/preload_" + data.sac + ".bin");
      check(isNamed, "control, no correction: the goals are missed, no state is written",
        isNamed, 1);
    });
}
