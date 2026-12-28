/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PulsatileInflowTest.cpp
 * @brief Developed pulsatile flow that the lesion solvers impose at the inlet.
 *
 * The flow is exact when it vanishes at the wall, carries the prescribed flow rate
 * and solves the momentum equation: then rho dU/dt - div(tau) is the pressure
 * gradient, the same at every point of the section. The control takes that
 * quantity with another viscosity. The conformation of the polymer has to solve the
 * equations of Oldroyd-B with the shear rate of that flow, and its control has another
 * relaxation time.
 */
#include <cmath>
#include <complex>
#include <fstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../Maximum.h"
#include "Copos/Flow/PulsatileInflow.h"

namespace
{
  using Rodin::Real;
  using Copos::Flow::PulsatileChannelInflow;
  using Copos::Flow::PulsatileInflow;
  using Copos::Flow::PulsatilePipeInflow;

  constexpr Real Omega = 2.0;
  constexpr Real Period = 2.0 * M_PI / Omega;
  constexpr Real Radius = 1.5;
  constexpr Real Amplitude = 0.5;

  /// @brief Fluid of density one.
  struct Fluid
  {
    Real etaS;   ///< Viscosity of the solvent.
    Real etaP;   ///< Viscosity of the polymer.
    Real lambda; ///< Relaxation time.
  };

  /// @brief Womersley numbers 3 and 50, and an elastic fluid.
  const std::vector<Fluid> Fluids = {
    {0.5, 0.0, 0.0}, {0.0018, 0.0, 0.0}, {0.05, 0.5, 2.0}};

  /// @brief Times of a period at which a flow is checked.
  const std::vector<Real> Times = {0.0, 0.7, 1.9, 2.6};

  /// @brief Dimension minus one of the space in which r is the radius: a channel
  ///        gives 0 and a pipe gives 1.
  int getExponent(const PulsatileInflow& flow)
  {
    return dynamic_cast<const PulsatilePipeInflow*>(&flow) ? 1 : 0;
  }

  /// @brief Mean of the velocity over the section, by the midpoint rule.
  Real getMean(const PulsatileInflow& flow, Real t)
  {
    constexpr int Points = 20000;
    const int m = getExponent(flow);
    Real sum = 0.0;
    for (int i = 0; i < Points; ++i)
    {
      const Real s = (i + 0.5) / Points;
      sum += flow.velocity(s * Radius, t) * std::pow(s, m) * (m + 1) / Points;
    }
    return sum;
  }

  /**
   * @brief How much the pressure gradient changes over the section.
   *
   * The harmonic is W(t) = (U(t) - U(t + T/2))/2, and a quarter of a period turns
   * its phase by 90 degrees. With the complex viscosity eta and the Laplacian L,
   * the pressure gradient is omega W(t + T/4) - Re(eta) L W(t) - Im(eta) L W(t + T/4).
   *
   * @param flow Flow with a single harmonic.
   * @param fluid Fluid that gives the stress.
   * @return Largest difference with the axis, relative to the pressure gradient.
   */
  Real getMomentumError(const PulsatileInflow& flow, const Fluid& fluid)
  {
    constexpr Real Step = 1.0e-3;
    const std::complex<Real> eta =
      fluid.etaS + fluid.etaP / std::complex<Real>(1.0, Omega * fluid.lambda);
    const auto harmonic = [&](Real r, Real t) {
      return 0.5 * (flow.velocity(r, t) - flow.velocity(r, t + 0.5 * Period));
    };
    const auto laplacian = [&](Real r, Real t) {
      const Real up = harmonic(r + Step, t);
      const Real down = harmonic(r - Step, t);
      return (up - 2.0 * harmonic(r, t) + down) / (Step * Step) +
        getExponent(flow) * (up - down) / (2.0 * Step * r);
    };
    const auto gradient = [&](Real r, Real t) {
      const Real turned = t + 0.25 * Period;
      return Omega * harmonic(r, turned) - eta.real() * laplacian(r, t) -
        eta.imag() * laplacian(r, turned);
    };
    const Copos::Benchmarks::Maximum maximum;
    Real difference = 0.0;
    Real size = 0.0;
    for (const Real t : Times)
    {
      const Real reference = gradient(0.1 * Radius, t);
      size = maximum(size, std::abs(reference));
      for (const Real s : {0.3, 0.5, 0.7, 0.9, 0.98})
        difference = maximum(difference, std::abs(gradient(s * Radius, t) - reference));
    }
    return difference / size;
  }

  /**
   * @brief How far the conformation is from the equations of Oldroyd-B.
   *
   * The shear rate is a finite difference of the velocity, so the profile and its slope
   * check each other.
   *
   * @param flow Flow, with a mean velocity of one.
   * @param lambda Relaxation time of the equations.
   * @return Largest residual of the two components, each one relative to its size.
   */
  Real getConformationError(const PulsatileInflow& flow, Real lambda)
  {
    constexpr Real Step = 1.0e-4;
    const Copos::Benchmarks::Maximum maximum;
    Real shear = 0.0, normal = 0.0, shearSize = 0.0, normalSize = 0.0;
    for (const Real t : Times)
      for (const Real s : {0.1, 0.5, 0.9})
      {
        const Real r = s * Radius;
        const Real g =
          (flow.velocity(r + Step, t) - flow.velocity(r - Step, t)) / (2.0 * Step);
        const auto now = flow.getConformation(r, t, 1.0);
        const auto next = flow.getConformation(r, t + Step, 1.0);
        const auto last = flow.getConformation(r, t - Step, 1.0);
        const auto getRate = [](Real a, Real b) { return (a - b) / (2.0 * Step); };
        shear = maximum(
          shear, std::abs(now.shear + lambda * (getRate(next.shear, last.shear) - g)));
        normal = maximum(normal,
          std::abs(now.normal +
            lambda * (getRate(next.normal, last.normal) - 2.0 * g * now.shear)));
        shearSize = maximum(shearSize, std::abs(now.shear));
        normalSize = maximum(normalSize, std::abs(now.normal));
      }
    return maximum(shear / shearSize, normal / normalSize);
  }

  /// @brief Writes a flow rate 7 (1 + A sin(theta) + B cos(2 theta)), from the time 3 to 8.
  ///        Its mean and its period do not count.
  /// @return Path of the file.
  std::string writeFlowRate(Real second)
  {
    const std::string path = testing::TempDir() + "pulsatile_inflow.dat";
    std::ofstream file(path);
    file.precision(16);
    file << "# time flow\n\n";
    constexpr int Samples = 200;
    for (int i = 0; i <= Samples; ++i)
    {
      const Real s = static_cast<Real>(i) / Samples;
      const Real theta = 2.0 * M_PI * s;
      file << 3.0 + 5.0 * s << ' '
           << 7.0 * (1.0 + Amplitude * std::sin(theta) + second * std::cos(2.0 * theta))
           << '\n';
    }
    return path;
  }

  template <class Section>
  class PulsatileInflowTest : public testing::Test
  {
    protected:
      Section m_flow;
  };

  using Sections = testing::Types<PulsatileChannelInflow, PulsatilePipeInflow>;
  TYPED_TEST_SUITE(PulsatileInflowTest, Sections);

  TYPED_TEST(PulsatileInflowTest, SolvesMomentumWithItsFlowRate)
  {
    auto& flow = this->m_flow;
    for (const auto& fluid : Fluids)
    {
      flow.setSinusoidal(Amplitude);
      flow.setFluid(1.0, fluid.etaS, fluid.etaP, fluid.lambda, Omega, Radius);
      EXPECT_LT(getMomentumError(flow, fluid), 1.0e-3);
      Fluid thicker = fluid;
      thicker.etaS *= 1.1;
      EXPECT_GT(getMomentumError(flow, thicker), 1.0e-2) << "control";
      for (const Real t : Times)
      {
        EXPECT_NEAR(flow.velocity(Radius, t), 0.0, 1.0e-12);
        EXPECT_NEAR(flow.flowRate(t), 1.0 + Amplitude * std::sin(Omega * t), 1.0e-12);
        EXPECT_NEAR(getMean(flow, t), flow.flowRate(t), 1.0e-5);
      }
      EXPECT_NEAR(flow.getPeak(), 1.0 + Amplitude, 1.0e-5);
    }
  }

  TYPED_TEST(PulsatileInflowTest, IsPoiseuilleAtLowFrequency)
  {
    auto& flow = this->m_flow;
    flow.setSinusoidal(Amplitude);
    const Real top = getExponent(flow) ? 2.0 : 1.5;
    // The modulus of k R is 4e-4 and 4e-3, on both sides of the switch.
    for (const Real eta : {3.0e7, 3.0e5})
    {
      flow.setFluid(1.0, eta, 0.0, 0.0, Omega, Radius);
      for (const Real t : Times)
        EXPECT_NEAR(
          flow.velocity(0.3 * Radius, t), top * 0.91 * flow.flowRate(t), 1.0e-5);
    }
  }

  TYPED_TEST(PulsatileInflowTest, ReadsTheShapeOfAFile)
  {
    auto& flow = this->m_flow;
    flow.load(writeFlowRate(0.0), 4);
    flow.setFluid(1.0, 0.5, 0.0, 0.0, Omega, Radius);
    for (const Real t : Times)
      EXPECT_NEAR(flow.flowRate(t), 1.0 + Amplitude * std::sin(Omega * t), 1.0e-12);
  }

  TYPED_TEST(PulsatileInflowTest, HasTheConformationOfOldroydB)
  {
    auto& flow = this->m_flow;
    flow.load(writeFlowRate(0.3), 3);
    // Weissenberg numbers of the wall of order 1 and 10, at the Womersley number 3 and
    // at one so small that the profiles are parabolas.
    for (const Real lambda : {0.5, 5.0})
      for (const Real rho : {1.0, 1.0e-8})
      {
        flow.setFluid(rho, 0.05, 0.45, lambda, Omega, Radius);
        EXPECT_LT(getConformationError(flow, lambda), 1.0e-5);
        EXPECT_GT(getConformationError(flow, 1.1 * lambda), 1.0e-2) << "control";
      }
  }

  TEST(PulsatilePipeInflowTest, TakesTheMeanFlowFromATable)
  {
    PulsatilePipeInflow flow;
    flow.setFluid(1.0, 0.5, 0.0, 0.0, Omega, Radius);
    flow.setMeanProfile({0.0, 0.5 * Radius, Radius}, {1.5, 1.25, 0.0});
    EXPECT_DOUBLE_EQ(flow.velocity(0.25 * Radius, 0.0), 1.375);
    EXPECT_DOUBLE_EQ(flow.velocity(0.75 * Radius, 0.0), 0.625);
    EXPECT_DOUBLE_EQ(flow.velocity(Radius, 0.0), 0.0);
  }
}
