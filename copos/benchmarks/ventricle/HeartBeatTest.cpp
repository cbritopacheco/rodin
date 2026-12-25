/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file
 * @brief Three beats of the 0D ventricles with the data of the coronary programs.
 *
 * Every step must converge, the aortic valve must open in every beat, and the
 * third beat must be nearer to the second one than the second to the first. In the
 * control Newton has one iteration, and the first steps must fail.
 */

#include <algorithm>
#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include "Copos/Coronary/Ventricle.h"

using Rodin::Real;
using namespace Rodin::Examples::Heart;
using Rheology = Rodin::Heart::CCMLC2014::Model::WindkesselRheology;

namespace
{
  constexpr Real Period = 0.85;
  constexpr int StepsPerBeat = 850;
  constexpr int Beats = 3;

  /// @brief Aortic pressures of the beats. They end at the first step that fails.
  template <class Ventricle>
  std::vector<Real> advanceBeats(Ventricle& ventricle)
  {
    std::vector<Real> aorta;
    for (int beat = 0; beat < Beats; ++beat)
    {
      bool ejects = false;
      for (int i = 0; i < StepsPerBeat; ++i)
      {
        if (!ventricle.step(Period / StepsPerBeat).converged)
          return aorta;
        ejects = ejects || ventricle.getState().pv > ventricle.getState().par;
        aorta.push_back(ventricle.getState().par);
      }
      EXPECT_TRUE(ejects) << "beat " << beat;
    }
    return aorta;
  }

  /// @brief Greatest difference between a beat and the next one.
  Real distanceToNext(const std::vector<Real>& aorta, int beat)
  {
    Real distance = 0;
    for (int i = beat * StepsPerBeat; i < (beat + 1) * StepsPerBeat; ++i)
      distance = std::max(distance, std::abs(aorta[i + StepsPerBeat] - aorta[i]));
    return distance;
  }

  /// @brief Checks the beats of a ventricle, and the control.
  template <class Ventricle>
  void expectBeats(Ventricle& ventricle, const typename Ventricle::State& start)
  {
    const std::vector<Real> aorta = advanceBeats(ventricle);
    ASSERT_EQ(aorta.size(), Beats * StepsPerBeat);
    EXPECT_LT(distanceToNext(aorta, 1), distanceToNext(aorta, 0));

    ventricle.setMaxIterations(1);
    ventricle.initialize(start);
    EXPECT_FALSE(ventricle.step(Period / StepsPerBeat).converged);
  }

  TEST(Copos_HeartBeat, SphereWithTheBloodLawsOfTheFlowPrograms)
  {
    for (const Rheology law : {Rheology::Quemada, Rheology::Cross})
    {
      const auto input = Copos::Coronary::makeVentricleInput(law);
      Copos::Coronary::Ventricle ventricle(input);
      Copos::Coronary::initializeVentricle(ventricle, input);
      const auto start = ventricle.getState();
      expectBeats(ventricle, start);
    }
  }

  TEST(Copos_HeartBeat, PoroelasticSphereInEveryScenario)
  {
    constexpr Real Supply = 2e-10;
    for (const char* name : {"healthy", "aortic_stenosis", "hyperviscosity", "lvh"})
    {
      SCOPED_TRACE(name);
      const auto input = makePoroelasticLVInput(Scenario::make(name), Supply);
      PoroelasticLV ventricle(input);
      ventricle.setMaxIterations(200)
        .setAbsoluteTolerance(1e-8)
        .setRelativeTolerance(1e-8)
        .setStepTolerance(1e-10);
      const auto start = makePoroelasticLVInitialState(input);
      ventricle.initialize(start);
      expectBeats(ventricle, start);
    }
  }
}
