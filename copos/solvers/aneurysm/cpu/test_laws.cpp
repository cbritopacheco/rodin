/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_laws.cpp
 * @brief The three laws of the blood start from the same preloaded wall of their sac,
 *        and the two sacs move differently.
 *
 * The first run of a sac recovers its unloaded shape and writes the state; the runs of
 * the other two laws must read that file, not compute it again, and start from the
 * same wall. The run of the other sac has its own file. The control gives a run
 * another reference pressure with the file there: it must refuse to start, because
 * the state read balances a pressure that is not the one of the run.
 *
 * A state is accepted by the two goals of the protocol and not by the tolerance of the
 * search of the unloaded shape: a search cut at two corrections must start the run.
 * Its control is a search without corrections, which must stop the run and write no
 * state.
 */
#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;

    constexpr std::size_t Steps = 16; ///< Steps of each run.

    /**
     * @brief Runs the start of a beat.
     * @param[in] folders Folders of the check.
     * @param[in] sac `H` or `S`.
     * @param[in] rheology Law of the blood.
     * @return Result of the run.
     */
    RunResult runLaw(const Folders& folders, const std::string& sac, Rheology rheology)
    {
      Case data = makeCase(folders, "bif_h090", sac, "laws");
      data.rheology = rheology;
      data.steps = Steps;
      const RunResult result = run(data, BloodOptions(), makeQuiet());
      const StepRecord& last = result.history.back();
      std::printf(" %s: preload %s (%d corrections), elastic energy of the start %.12g "
                  "J; last step: inlet %.5g m^3/s, displacement of the sac %.5g m, of "
                  "the wall %.5g m, viscous power %.4g W\n",
        data.getName().c_str(), result.readsPreload ? "read" : "computed",
        result.preload.iterations, result.energy.front().wallElastic, last.inletFlow,
        last.sacDisplacement, last.largestDisplacement, last.viscousPower);
      return result;
    }
  }

  int checkLaws(const Folders& folders)
  {
    std::printf("Three laws of the blood on one preload, and two sacs\n");
    static constexpr Real Same = 1.0e-12;
    static constexpr Real Different = 0.05;
    static constexpr Real LargestTrace = 1.0e3;
    const std::string file = folders.results + "/laws/preload_S.bin";
    const RunResult newtonian = runLaw(folders, "S", Rheology::Newtonian);
    check(!newtonian.readsPreload && newtonian.preload.iterations > 0,
      "G1 the first run of the sac computes the preload", newtonian.preload.iterations,
      1.0);
    check(std::filesystem::exists(file), "G2 and writes its state");
    const auto written = std::filesystem::last_write_time(file);

    const RunResult carreau = runLaw(folders, "S", Rheology::CarreauYasuda);
    const RunResult elastic = runLaw(folders, "S", Rheology::Viscoelastic);
    check(carreau.readsPreload && carreau.preload.iterations == 0,
      "G3 the run of Carreau-Yasuda reads it", carreau.preload.iterations, 0.0);
    check(elastic.readsPreload && elastic.preload.iterations == 0,
      "G4 the viscoelastic run reads it", elastic.preload.iterations, 0.0);
    check(std::filesystem::last_write_time(file) == written,
      "G5 the file of the state is not written again");
    const Real start = newtonian.energy.front().wallElastic;
    check(std::abs(carreau.energy.front().wallElastic / start - 1) < Same &&
        std::abs(elastic.energy.front().wallElastic / start - 1) < Same,
      "G6 the three walls start with the same elastic energy",
      elastic.energy.front().wallElastic / start - 1, 0.0);
    check(carreau.history.back().viscousPower > newtonian.history.back().viscousPower,
      "G7 Carreau-Yasuda dissipates more than its plateau",
      carreau.history.back().viscousPower / newtonian.history.back().viscousPower, 1.0);
    std::printf(" conformation of the viscoelastic run: largest trace %.6g, smallest "
                "eigenvalue %.6g\n",
      elastic.largestTrace, elastic.smallestEigenvalue);
    check(elastic.smallestEigenvalue > 0 && elastic.largestTrace < LargestTrace,
      "G8 the conformation stays positive definite and bounded",
      elastic.smallestEigenvalue, 1.0);

    const RunResult stiff = runLaw(folders, "H", Rheology::Newtonian);
    check(!stiff.readsPreload, "G9 the other sac computes its own preload");
    const Real soft = newtonian.history.back().sacDisplacement;
    const Real hard = stiff.history.back().sacDisplacement;
    // The displacement of the start is the error of the preload: take it out.
    const Real softGrowth =
      newtonian.history.back().sacVolume / newtonian.history.front().sacVolume - 1;
    const Real hardGrowth =
      stiff.history.back().sacVolume / stiff.history.front().sacVolume - 1;
    std::printf(" sac S: displacement %.5g m, growth of the volume %.5g; sac H: %.5g m "
                "and %.5g\n",
      soft, softGrowth, hard, hardGrowth);
    check(std::abs(soft / hard - 1) > Different,
      "G10 the two sacs have different displacements", soft / hard, 1.0);
    check(softGrowth > (1 + Different) * hardGrowth,
      "G11 the volume of the flexible sac grows more", softGrowth / hardGrowth, 1.0);

    // Control: the state of another pressure must be refused.
    bool isRefused = false;
    try
    {
      Case data = makeCase(folders, "bif_h090", "S", "laws");
      data.referencePressure = 0.9 * ReferencePressure;
      data.steps = 1;
      run(data, BloodOptions(), makeQuiet());
    }
    catch (const std::runtime_error& error)
    {
      std::printf(" control: %s\n", error.what());
      isRefused = true;
    }
    check(
      isRefused, "G12 control: a run of another reference pressure refuses the state");

    // The goals of the protocol accept a state, and not the tolerance of the search: a
    // search of two corrections ends above it and within them, and the run starts.
    static constexpr int ShortSearch = 2;
    Case cut = makeCase(folders, "bif_h090", "S", "cut");
    cut.steps = 1;
    cut.preloadCorrections = ShortSearch;
    const RunResult started = run(cut, BloodOptions(), makeQuiet());
    std::printf(" search of %d corrections: %.5g D from the observed lumen\n",
      started.preload.iterations, started.preload.rootMeanSquare);
    check(!started.preload.isConverged && started.preload.iterations == ShortSearch &&
        started.preload.rootMeanSquare > cut.preloadTolerance,
      "G13 a search of two corrections ends above its tolerance",
      started.preload.rootMeanSquare, cut.preloadTolerance);
    check(started.preload.isAccepted() && !started.history.empty() &&
        std::filesystem::exists(cut.results + "/preload_S.bin"),
      "G14 within the goals of the protocol: the run starts and writes the state",
      started.preload.rootMeanSquare, PreloadReport::DistanceGoal);

    // Control: without corrections the observed shape is taken as the unloaded one.
    // The run must stop, name the goal and the search, and write no state.
    Case none = makeCase(folders, "bif_h090", "S", "uncorrected");
    none.steps = 1;
    none.preloadCorrections = 0;
    std::string refusal;
    try
    {
      run(none, BloodOptions(), makeQuiet());
    }
    catch (const std::runtime_error& error)
    {
      refusal = error.what();
      std::printf(" control: %s\n", error.what());
    }
    check(refusal.find("misses its") != std::string::npos &&
        refusal.find("did not reach its tolerance") != std::string::npos &&
        !std::filesystem::exists(none.results + "/preload_S.bin"),
      "G15 control: no correction misses the goals, and the state is not written");
    return Check::failures;
  }
}
