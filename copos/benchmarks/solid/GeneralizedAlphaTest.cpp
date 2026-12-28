/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file GeneralizedAlphaTest.cpp
 * @brief Order, damping and energy of the generalized alpha method of the wall.
 *
 * The first tests use independent oscillators, one per coefficient of a field, so they
 * run the class of the programs without a mesh behind it:
 *
 * - The displacement and the velocity have order two for every radius. The control is
 *   Newmark with gamma = 0.6, that of the coronary wall, whose order is one.
 * - The three by three matrix that takes a step has no eigenvalue over one, for steps of
 *   any size, and for a fast vibration its largest one is the radius that was asked. The
 *   control is Newmark with beta = 0.15, which grows.
 * - That bound is for many steps. The energy of a linear vibration that starts with a
 *   velocity does not grow either. The control is one let go from a displacement: with
 *   a radius below one, the first steps of a fast vibration give it energy.
 *
 * The others use the incompressible solid of the walls, P2/P1, with large displacements:
 *
 * - The order in time is two.
 * - The energy of a block that is let loose does not grow. This is measured, not proven:
 *   the bound on the eigenvalues is for a linear wall. The control is the method with
 *   beta = 0.15. DISABLED_EnergyStudy has more radii, steps and speeds.
 *
 * J. Chung and G. M. Hulbert, J. Appl. Mech. 60 (1993) 371-375.
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <Eigen/Eigenvalues>

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Solid.h>
#include <Rodin/Variational.h>

#include "../Box.h"
#include "Copos/Coronary/GeneralizedAlpha.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"
#include "StaticSolid.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;
using namespace Copos::Coronary;
using namespace Copos::Benchmarks;
using Copos::Solid::IncompressibleParameters;

namespace
{
  using Vector = Math::SpatialVector<Real>;
  constexpr std::array Radii{0.0, 0.2, 0.5, 0.8, 1.0};
  constexpr Real CoronaryGamma = 0.6;

  /// @brief Newmark as a case of the method.
  GeneralizedAlphaParameters getNewmark(Real gamma)
  {
    return {getNewmarkParameters(gamma), 0, 0};
  }

  /// @brief Changes the coefficients of a field.
  template <class Field, class Function>
  void setCoefficients(Field& field, const Function& f)
  {
    PetscScalar* values = nullptr;
    PetscInt size = 0;
    Copos::Run::checkPETSc(VecGetLocalSize(field.getData(), &size));
    Copos::Run::checkPETSc(VecGetArray(field.getData(), &values));
    for (PetscInt i = 0; i < size; ++i)
      values[i] = f(size_t(i));
    Copos::Run::checkPETSc(VecRestoreArray(field.getData(), &values));
  }

  /// @brief Copies the coefficients of a field.
  template <class Field>
  std::vector<Real> getCoefficients(const Field& field)
  {
    const PetscScalar* values = nullptr;
    PetscInt size = 0;
    ::Vec data = field.getData();
    Copos::Run::checkPETSc(VecGetLocalSize(data, &size));
    Copos::Run::checkPETSc(VecGetArrayRead(data, &values));
    std::vector<Real> copy(values, values + size);
    Copos::Run::checkPETSc(VecRestoreArrayRead(data, &values));
    return copy;
  }

  /**
   * @brief Field whose coefficients are the oscillators d'' + c d' + k d = f, and a step.
   */
  struct Oscillators
  {
    MeshType mesh = makeUnitBox<2>(2);
    H1<1, Math::SpatialVector<Real>, MeshType> space{
      std::integral_constant<size_t, 1>{}, mesh, 2};
    PETSc::Variational::GridFunction<H1<1, Math::SpatialVector<Real>, MeshType>> stage{
      space};

    /**
     * @brief Takes a step of all the oscillators.
     * @param[in,out] time Method.
     * @param[in] damping Coefficient c.
     * @param[in] stiffness Coefficient k of each oscillator.
     * @param[in] load Load at the stage of each oscillator.
     */
    template <class Method, class Stiffness, class Load>
    void step(Method& time, Real damping, const Stiffness& stiffness, const Load& load)
    {
      time.predict();
      const Real mass = time.getMass(1), drag = time.getDamping(damping);
      const auto inertia = getCoefficients(time.getInertiaPredictor());
      const auto displacement = getCoefficients(time.getDisplacementPredictor());
      const auto velocity = getCoefficients(time.getVelocityPredictor());
      setCoefficients(stage, [&](size_t i) {
        return (mass * inertia[i] + drag * displacement[i] - damping * velocity[i] +
                 load(i)) /
          (mass + drag + stiffness(i));
      });
      time.advance(stage);
    }
  };

  /// @brief Orders of the displacement, the velocity and the acceleration.
  std::array<Real, 3> getOscillatorOrders(
    const std::string& name, const GeneralizedAlphaParameters& parameters)
  {
    constexpr Real Damping = 0.7, End = 2.0;
    const auto stiffness = [](size_t i) { return 1.0 + i; };
    // d = sin^3 t starts with no velocity and no acceleration.
    const auto exact = [](Real t) {
      const Real s = std::sin(t), c = std::cos(t);
      return std::array{s * s * s, 3 * s * s * c, 6 * s * c * c - 3 * s * s * s};
    };
    std::array<std::vector<Real>, 3> errors;
    for (size_t steps : {80, 160, 320})
    {
      Oscillators oscillators;
      const Real dt = End / steps;
      oscillators.stage = VectorFunction(2, [](const Point&) { return Vector{{0, 0}}; });
      GeneralizedAlpha time(oscillators.stage, dt, parameters);
      const auto getLoad = [&](Real t, size_t i) {
        const auto [d, v, a] = exact(t);
        return a + Damping * v + stiffness(i) * d;
      };
      for (size_t n = 0; n < steps; ++n)
      {
        oscillators.step(time, Damping, stiffness, [&](size_t i) {
          return time.getStage(getLoad(n * dt, i), getLoad((n + 1) * dt, i));
        });
      }
      const std::array values{getCoefficients(time.getDisplacement()),
        getCoefficients(time.getVelocity()), getCoefficients(time.getAcceleration())};
      for (size_t field = 0; field < 3; ++field)
      {
        Real error = 0;
        for (const Real value : values[field])
          error = std::max(error, std::abs(value - exact(End)[field]));
        errors[field].push_back(error);
      }
    }
    return {getOrders(name + " d", errors[0]).back(),
      getOrders(name + " v", errors[1]).back(), getOrders(name + " a", errors[2]).back()};
  }

  TEST(Copos_GeneralizedAlpha, HasOrderTwo)
  {
    constexpr Real Slack = 0.05;
    for (const Real radius : Radii)
    {
      const auto orders =
        getOscillatorOrders("radius " + std::to_string(radius).substr(0, 3),
          getGeneralizedAlphaParameters(radius));
      EXPECT_NEAR(orders[0], 2, Slack) << radius;
      EXPECT_NEAR(orders[1], 2, Slack) << radius;
    }
    const auto control = getOscillatorOrders("Newmark 0.6", getNewmark(CoronaryGamma));
    EXPECT_NEAR(control[0], 1, 2 * Slack);
  }

  /**
   * @brief Largest eigenvalue, in modulus, of the matrix that takes a step.
   * @param[in] parameters Parameters.
   * @param[in] frequency Angle of the vibration in a step.
   */
  Real getSpectralRadius(const GeneralizedAlphaParameters& parameters, Real frequency)
  {
    Oscillators oscillators;
    oscillators.stage = VectorFunction(2, [](const Point&) { return Vector{{0, 0}}; });
    GeneralizedAlpha time(oscillators.stage, 1, parameters);
    // The first three oscillators start from the three unit states, in the scale of the
    // displacement.
    const Real stiffness = frequency * frequency;
    const auto unit = [](size_t which, Real scale) {
      return [which, scale](size_t i) { return i == which ? scale : 0.0; };
    };
    setCoefficients(time.getDisplacement(), unit(0, 1));
    setCoefficients(time.getVelocity(), unit(1, frequency));
    setCoefficients(time.getAcceleration(), unit(2, stiffness));
    oscillators.step(
      time, 0, [&](size_t) { return stiffness; }, [](size_t) { return 0.0; });
    const auto d = getCoefficients(time.getDisplacement());
    const auto v = getCoefficients(time.getVelocity());
    const auto a = getCoefficients(time.getAcceleration());
    Eigen::Matrix3d step;
    for (int i = 0; i < 3; ++i)
      step.col(i) << d[i], v[i] / frequency, a[i] / stiffness;
    return step.eigenvalues().cwiseAbs().maxCoeff();
  }

  TEST(Copos_GeneralizedAlpha, DampsFastVibrationsAndNoneGrows)
  {
    constexpr Real Fast = 1e6; // angle in a step
    // At infinity the eigenvalues coincide. For radius zero they are three, which
    // separate with the cube root of the square of one over the angle.
    const Real tolerance = 2 * std::pow(Fast, -2.0 / 3);
    constexpr Real Rounding = 1e-9;
    for (const Real radius : Radii)
    {
      const auto parameters = getGeneralizedAlphaParameters(radius);
      Real largest = 0;
      for (Real frequency = 1e-2; frequency < Fast; frequency *= 1.2)
        largest = std::max(largest, getSpectralRadius(parameters, frequency));
      const Real fast = getSpectralRadius(parameters, Fast);
      std::cout << "radius " << radius << ": largest eigenvalue " << largest
                << ", of a fast vibration " << fast << ", of 0.1 per step 1 - "
                << 1 - getSpectralRadius(parameters, 0.1) << '\n';
      EXPECT_LE(largest, 1 + Rounding);
      EXPECT_NEAR(fast, radius, tolerance);
    }
    const Real coronary = getSpectralRadius(getNewmark(CoronaryGamma), Fast);
    std::cout << "Newmark 0.6: of a fast vibration " << coronary
              << ", of 0.1 per step 1 - "
              << 1 - getSpectralRadius(getNewmark(CoronaryGamma), 0.1) << '\n';
    // Control: less than a quarter in beta makes fast vibrations grow.
    auto unstable = getNewmark(0.5);
    unstable.newmark.beta = 0.15;
    EXPECT_GT(getSpectralRadius(unstable, Fast), 1.1);
  }

  /**
   * @brief Largest energy of linear vibrations let loose, over the initial one.
   * @param[in] parameters Parameters.
   * @param[in] stretched True to start from a displacement, false from a velocity.
   */
  Real getLargestLinearEnergy(
    const GeneralizedAlphaParameters& parameters, bool stretched)
  {
    constexpr size_t Steps = 100;
    Oscillators oscillators;
    oscillators.stage = VectorFunction(2, [](const Point&) { return Vector{{0, 0}}; });
    GeneralizedAlpha time(oscillators.stage, 1, parameters);
    // Angles in a step from 0.01 to 5000, three per decade.
    const auto stiffness = [](size_t i) { return std::pow(10.0, 2 * (i / 3.0 - 2)); };
    if (stretched)
    {
      setCoefficients(time.getDisplacement(), [](size_t) { return 1.0; });
      setCoefficients(time.getAcceleration(), [&](size_t i) { return -stiffness(i); });
    }
    else
      setCoefficients(
        time.getVelocity(), [&](size_t i) { return std::sqrt(stiffness(i)); });
    Real largest = 0;
    for (size_t n = 0; n < Steps; ++n)
    {
      oscillators.step(time, 0, stiffness, [](size_t) { return 0.0; });
      const auto d = getCoefficients(time.getDisplacement());
      const auto v = getCoefficients(time.getVelocity());
      for (size_t i = 0; i < d.size(); ++i)
        largest = std::max(largest, d[i] * d[i] + v[i] * v[i] / stiffness(i));
    }
    return largest;
  }

  TEST(Copos_GeneralizedAlpha, LinearEnergyFromAVelocityDoesNotGrow)
  {
    constexpr Real Rounding = 1e-6;
    for (const Real radius : Radii)
    {
      const auto parameters = getGeneralizedAlphaParameters(radius);
      const Real released = getLargestLinearEnergy(parameters, true);
      std::cout << "radius " << radius << ": largest linear energy from a displacement "
                << released << '\n';
      EXPECT_LE(getLargestLinearEnergy(parameters, false), 1 + Rounding) << radius;
      // Control: a stretched fast vibration gains energy, unless the radius is one.
      if (radius < 1)
        EXPECT_GT(released, 2) << radius;
      else
        EXPECT_NEAR(released, 1, Rounding);
    }
  }

  /**
   * @brief Block of 1 x 1 clamped on the left, incompressible, with its time steps.
   * @tparam K Degree of the displacement.
   * @tparam L Degree of the pressure.
   */
  template <size_t K, size_t L>
  class Block
  {
    public:
      static constexpr Real Mu = 1, Density = 1;

      /**
       * @brief Prepares a block at rest.
       * @param[in] n Cells along each side.
       * @param[in] dt Time step.
       * @param[in] parameters Parameters of the method.
       */
      Block(size_t n, Real dt, const GeneralizedAlphaParameters& parameters)
        : m_mesh(makeUnitBox<2>(n)),
          m_equation(L < K ? 0 : 0.1 / (Mu * n * n)),
          m_solid(m_mesh, Rodin::Solid::NeoHookean(0.0, Mu), {m_equation, 0, 0}),
          m_time(m_solid.getDisplacement(), dt, parameters)
      {
        auto& newton = m_solid.getProblem();
        auto& w = m_solid.getTest();
        Copos::Solid::addInertia(newton, m_time.getMass(Density), m_solid.getCorrection(),
          w, m_solid.getDisplacement(), m_time.getInertiaPredictor());
        const VectorFunction shear(
          2, [this](const Point&) { return Vector{{0, m_load}}; });
        auto load = BoundaryIntegral(shear, w);
        load.over(getFace(0, true)).setOrder(K);
        newton -= load;
        const VectorFunction zero(2, [](const Point&) { return Vector{{0, 0}}; });
        newton += DirichletBC(m_solid.getCorrection(), zero).on(getFace(0, false));
      }

      /**
       * @brief Takes a step.
       * @param[in] last Shear stress on the right face at the start of the step.
       * @param[in] next The same at the end.
       */
      void step(Real last, Real next)
      {
        m_load = m_time.getStage(last, next);
        m_time.predict();
        m_solid.getSolver().solve();
        m_time.advance(m_solid.getDisplacement());
      }

      /// @brief Kinetic and elastic energy at the end of the step.
      Real getEnergy()
      {
        const auto& u = m_time.getDisplacement();
        const auto& v = m_time.getVelocity();
        const auto gradient = Jacobian(u);
        const auto slope = Grad(m_solid.getPressure());
        return integrate(m_mesh, 2 * K, [&](const IntegrationPoint& ip) {
          Math::SpatialMatrix<Real> F = gradient.getValue(ip);
          for (std::uint8_t i = 0; i < 2; ++i)
            F(i, i) += 1;
          const Real elastic = 0.5 * Mu * (F.dot(F) - 2 - 2 * std::log(F.determinant()));
          return 0.5 * Density * v.getValue(ip).squaredNorm() + elastic +
            0.5 * m_equation * slope.getValue(ip).squaredNorm();
        });
      }

      auto& getTime()
      {
        return m_time;
      }
      const auto& getMesh() const
      {
        return m_mesh;
      }

    private:
      using Solid = StaticSolid<K, L>;
      using Field =
        std::remove_reference_t<decltype(std::declval<Solid&>().getDisplacement())>;

      MeshType m_mesh;
      Real m_equation;
      Solid m_solid;
      GeneralizedAlpha<Field> m_time;
      Real m_load = 0;
  };

  /// @brief Order of the displacement and the velocity of the block under a load.
  std::array<Real, 2> getBlockOrders(const std::string& name,
    const GeneralizedAlphaParameters& parameters, const std::vector<size_t>& runs)
  {
    constexpr Real End = 4, Peak = 0.12;
    const auto load = [](Real t) { return Peak * std::pow(std::sin(t), 3); };
    std::vector<std::array<std::vector<Real>, 2>> ends;
    Real largest = 0;
    for (const size_t steps : runs)
    {
      const Real dt = End / steps;
      Block<2, 1> block(3, dt, parameters);
      for (size_t n = 0; n < steps; ++n)
      {
        block.step(load(n * dt), load((n + 1) * dt));
        for (const Real value : getCoefficients(block.getTime().getDisplacement()))
          largest = std::max(largest, std::abs(value));
      }
      ends.push_back({getCoefficients(block.getTime().getDisplacement()),
        getCoefficients(block.getTime().getVelocity())});
    }
    std::cout << name << ": largest displacement " << largest << '\n';
    std::array<Real, 2> orders{};
    for (size_t field = 0; field < 2; ++field)
    {
      std::vector<Real> changes;
      for (size_t run = 1; run < runs.size(); ++run)
      {
        Real change = 0;
        for (size_t i = 0; i < ends[run][field].size(); ++i)
        {
          change =
            std::max(change, std::abs(ends[run][field][i] - ends[run - 1][field][i]));
        }
        changes.push_back(change);
      }
      orders[field] = getOrders(
        name + (field == 0 ? " u, change with dt" : " v, change with dt"), changes)
                        .back();
    }
    return orders;
  }

  TEST(Copos_GeneralizedAlpha, HasOrderTwoInALargeIncompressibleMotion)
  {
    constexpr Real Slack = 0.2;
    const std::vector<size_t> runs{40, 80, 160};
    const auto orders =
      getBlockOrders("block, radius 0.5", getGeneralizedAlphaParameters(0.5), runs);
    EXPECT_NEAR(orders[0], 2, Slack);
    EXPECT_NEAR(orders[1], 2, Slack);
    const auto control =
      getBlockOrders("block, Newmark 0.6", getNewmark(CoronaryGamma), runs);
    EXPECT_LT(control[0], 1.5);
  }

  TEST(Copos_GeneralizedAlpha, DISABLED_OrderWithShortSteps)
  {
    const std::vector<size_t> runs{80, 160, 320, 640};
    getBlockOrders("block, radius 0.5", getGeneralizedAlphaParameters(0.5), runs);
    getBlockOrders("block, Newmark 0.6", getNewmark(CoronaryGamma), runs);
  }

  /// @brief Energy of a block that is let loose with a velocity, over the initial one.
  struct Energies
  {
    Real largest = 0, last = 0;
    size_t steps = 0; ///< Steps before Newton stops converging, or all.
  };

  /**
   * @brief Lets the block vibrate.
   * @param[in] parameters Parameters.
   * @param[in] dt Time step. A shear wave crosses the block in one.
   * @param[in] steps Number of steps.
   * @param[in] speed Largest velocity at the start.
   */
  template <size_t K, size_t L>
  Energies vibrate(
    const GeneralizedAlphaParameters& parameters, Real dt, size_t steps, Real speed)
  {
    Block<K, L> block(4, dt, parameters);
    // A motion that keeps the volume, still on the clamped side.
    block.getTime().getVelocity() = VectorFunction(2, [speed](const Point& r) {
      return Vector{{0, speed * std::sin(0.5 * std::numbers::pi * r.x())}};
    });
    const Real start = block.getEnergy();
    Energies energies;
    for (size_t n = 0; n < steps; ++n)
    {
      try
      {
        block.step(0, 0);
      }
      catch (const std::runtime_error&)
      {
        break;
      }
      ++energies.steps;
      energies.last = block.getEnergy() / start;
      energies.largest = std::max(energies.largest, energies.last);
    }
    return energies;
  }

  /// @brief Prints and returns the energy of a run.
  template <size_t K, size_t L>
  Energies report(const std::string& name, const GeneralizedAlphaParameters& parameters,
    Real dt, size_t steps, Real speed)
  {
    const Energies energies = vibrate<K, L>(parameters, dt, steps, speed);
    std::cout << name << ", dt " << dt << ", " << steps << " steps: energy at most "
              << energies.largest << ", at the end " << energies.last;
    if (energies.steps < steps)
      std::cout << ", stops after " << energies.steps << " steps";
    std::cout << std::endl;
    return energies;
  }

  TEST(Copos_GeneralizedAlpha, EnergyOfALooseBlockDoesNotGrow)
  {
    constexpr Real Step = 0.1, Speed = 0.4;
    constexpr size_t Steps = 200;
    const Energies damped =
      report<2, 1>("radius 0.5", getGeneralizedAlphaParameters(0.5), Step, Steps, Speed);
    const Energies coronary =
      report<2, 1>("Newmark 0.6", getNewmark(CoronaryGamma), Step, Steps, Speed);
    EXPECT_LT(damped.largest, 1.01);
    EXPECT_LT(damped.last, 1);
    // The method of order two spares the slow motion that Newmark 0.6 damps.
    EXPECT_LT(1 - damped.last, 0.1 * (1 - coronary.last));

    // Control: the unstable method of the test above also makes this block explode.
    auto unstable = getNewmark(0.5);
    unstable.newmark.beta = 0.15;
    const Energies exploded = report<2, 1>("beta 0.15", unstable, Step, Steps, Speed);
    EXPECT_GT(exploded.largest, 2);
    EXPECT_LT(exploded.steps, Steps);
    EXPECT_EQ(damped.steps, Steps);
  }

  TEST(Copos_GeneralizedAlpha, DISABLED_EnergyStudy)
  {
    for (const Real dt : {0.2, 0.1})
    {
      const size_t steps = std::lround(100 / dt);
      for (const Real speed : {0.4, 1.0})
      {
        std::cout << "speed " << speed << '\n';
        for (const Real radius : Radii)
        {
          report<2, 1>("  radius " + std::to_string(radius).substr(0, 3),
            getGeneralizedAlphaParameters(radius), dt, steps, speed);
        }
        report<2, 1>("  Newmark 0.5", getNewmark(0.5), dt, steps, speed);
        report<1, 1>("  Newmark 0.5, P1/P1", getNewmark(0.5), dt, steps, speed);
        report<2, 1>("  Newmark 0.6", getNewmark(CoronaryGamma), dt, steps, speed);
      }
    }
  }
}

int main(int argc, char** argv)
{
  testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] {
    Copos::Run::setDirectSolver();
    return RUN_ALL_TESTS();
  });
}
