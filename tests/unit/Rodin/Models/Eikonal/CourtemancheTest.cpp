/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <algorithm>
#include <cmath>
#include <limits>
#include <gtest/gtest.h>

#include "../../../../../examples/Models/Eikonal/Courtemanche1998.h"
#include "CourtemancheReference.h"

using namespace Rodin;
using Rodin::Examples::Courtemanche1998;

/**
 * @brief The split ionic step approaches an independently integrated CellML trajectory.
 *
 * The reference is generated from source MathML by validate_courtemanche.py,
 * with adaptive BDF and no use of the C++ equations. A resting cell receives
 * 20 pA/pF for two milliseconds. Peak voltage and all 21 terminal states are
 * compared after 300 ms. Error envelopes describe this regression experiment.
 */
TEST(Courtemanche, SourceTrajectoryRefinement)
{
  Real previousStateError = std::numeric_limits<Real>::infinity();
  Real previousPeakError = std::numeric_limits<Real>::infinity();
  for (Real dt : {Real(0.02), Real(0.01), Real(0.005)})
  {
    SCOPED_TRACE(dt);
    auto state = Courtemanche1998::initialState();
    Real peak = state[Courtemanche1998::V];
    const size_t steps = static_cast<size_t>(std::llround(300 / dt));
    for (size_t step = 0; step < steps; ++step)
    {
      const Real time = step * dt;
      const Real stimulus = 20 * std::clamp((2 - time) / dt, Real(0), Real(1));
      state = Courtemanche1998::step(state, dt, stimulus);
      peak = std::max(peak, state[Courtemanche1998::V]);
      for (size_t component = 0; component < state.size(); ++component)
      {
        ASSERT_TRUE(std::isfinite(state[component]));
        if (component >= Courtemanche1998::Na_i)
          ASSERT_GT(state[component], 0);
        else if (component != Courtemanche1998::V)
        {
          ASSERT_GE(state[component], 0);
          ASSERT_LE(state[component], 1);
        }
      }
    }
    Real stateError = 0;
    for (size_t component = 0; component < state.size(); ++component)
    {
      const Real reference = CourtemancheReference::TerminalState[component];
      // The floor avoids dividing by practically closed gates while retaining
      // sensitivity to calcium concentrations of order 1e-4 mM.
      constexpr Real stateScaleFloor = Real(1e-5);
      const Real scale = std::max(stateScaleFloor, std::abs(reference));
      stateError = std::max(stateError, std::abs(state[component] - reference) / scale);
    }
    const Real peakError = std::abs(peak - CourtemancheReference::PeakVoltage);
    EXPECT_LT(stateError, Real(0.1));
    EXPECT_LT(peakError, Real(2));
    EXPECT_LT(stateError, previousStateError);
    EXPECT_LT(peakError, previousPeakError);
    previousStateError = stateError;
    previousPeakError = peakError;
    RecordProperty("state_error_dt_" + std::to_string(dt), stateError);
    RecordProperty("peak_error_dt_" + std::to_string(dt), peakError);
  }
  EXPECT_LT(previousStateError, Real(0.025));
  EXPECT_LT(previousPeakError, Real(0.5));
}
