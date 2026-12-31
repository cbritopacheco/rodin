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
#include <limits>

#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;

    constexpr std::size_t Steps = 16; ///< Steps of each run.

    /**
     * @brief Distance of the outputs of the wall shear of the last step of a run to
     *        those of the fields that the run has at the end of that step.
     */
    struct TimeLevel
    {
      /**
       * With the velocity and the elastic stress of the end of the step, over the
       * largest shear stress of the wall: zero.
       */
      Real present = 0;

      /// With the velocity of the start of the step: the control.
      Real old = 0;

      /// Relative distance of the mean shear rate of the blood, with those of the end.
      Real shearRate = 0;
    };

    /**
     * @brief Runs the start of a beat.
     * @param[in] folders Folders of the check.
     * @param[in] sac `H` or `S`.
     * @param[in] rheology Law of the blood.
     * @param[out] level Time level of the outputs of the wall shear, when asked for.
     * @return Result of the run.
     */
    RunResult runLaw(const Folders& folders, const std::string& sac, Rheology rheology,
      TimeLevel* level = nullptr)
    {
      Case data = makeCase(folders, "bif_h090", sac, "laws");
      data.rheology = rheology;
      data.steps = Steps;
      RunControls controls = makeQuiet();
      // The observer sees the fields after the corrector of the elastic stress and
      // before the step is closed: the shear of the run must be that of those fields.
      controls.observe = [&](const StepView& view) {
        if (!level || view.step != Steps)
          return;
        const auto& stress = view.shear.getWall().getStress();
        BloodShear again(view.shear.getLaw(), view.blood.getMesh(), view.lumen.surface);
        const auto getDistance = [&](const BloodMesh::Field& velocity) {
          again.update(view.record.time, velocity, view.elasticity);
          Real distance = 0;
          Real largest = 0;
          for (std::size_t v = 0; v < stress.size(); ++v)
          {
            distance = Check::larger(
              distance, (again.getWall().getStress()[v] - stress[v]).norm());
            largest = Check::larger(largest, stress[v].norm());
          }
          return distance / largest;
        };
        level->old = getDistance(view.blood.getOldVelocity());
        level->present = getDistance(view.blood.getVelocity());
        level->shearRate =
          std::abs(again.getRecord().shearRate / view.shear.getRecord().shearRate - 1) +
          std::abs(
            again.getRecord().elasticEnergy - view.shear.getRecord().elasticEnergy) /
            std::max(
              view.shear.getRecord().elasticEnergy, std::numeric_limits<Real>::min());
      };
      const RunResult result = run(data, BloodOptions(), controls);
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
    // Least distance of the shear stress of the wall of two steps that follow, over
    // the largest one.
    static constexpr Real OtherStep = 0.01;
    const std::string file = folders.results + "/laws/preload_S.bin";
    TimeLevel newtonianLevel, carreauLevel, elasticLevel;
    const RunResult newtonian =
      runLaw(folders, "S", Rheology::Newtonian, &newtonianLevel);
    check(!newtonian.readsPreload && newtonian.preload.iterations > 0,
      "G1 the first run of the sac computes the preload", newtonian.preload.iterations,
      1.0);
    check(std::filesystem::exists(file), "G2 and writes its state");
    const auto written = std::filesystem::last_write_time(file);

    const RunResult carreau =
      runLaw(folders, "S", Rheology::CarreauYasuda, &carreauLevel);
    const RunResult elastic = runLaw(folders, "S", Rheology::Viscoelastic, &elasticLevel);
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

    // The shear stress of the wall that a step leaves is that of its end. The flow
    // grows from step to step here, so the velocity of the start of the step, or an
    // elastic stress that the corrector has not touched, gives another one.
    std::printf(" shear stress of the wall of the last step against that of the fields "
                "of its end: N %.3g, CY %.3g, VE %.3g; with the velocity of its start: "
                "%.4g, %.4g, %.4g\n",
      newtonianLevel.present, carreauLevel.present, elasticLevel.present,
      newtonianLevel.old, carreauLevel.old, elasticLevel.old);
    check(newtonianLevel.present < Same && carreauLevel.present < Same &&
        elasticLevel.present < Same,
      "G16 the shear stress of the wall is that of the end of the step",
      elasticLevel.present, 0.0);
    check(newtonianLevel.shearRate < Same && carreauLevel.shearRate < Same &&
        elasticLevel.shearRate < Same,
      "G16 and so are the shear rate and the elastic energy of the blood",
      elasticLevel.shearRate, 0.0);
    check(!(newtonianLevel.old < OtherStep) && !(carreauLevel.old < OtherStep) &&
        !(elasticLevel.old < OtherStep),
      "G17 control: with the velocity of the start of the step it fails",
      newtonianLevel.old);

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
