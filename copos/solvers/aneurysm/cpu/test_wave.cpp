/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file test_wave.cpp
 * @brief Pressure wave in the elastic tube against the speed of Moens and Korteweg,
 *        and the same wave with three Robin coefficients.
 *
 * A short pulse of the pressure of the inlet travels along the straight tube, whose
 * outlet has the resistance of the wave so that little comes back. The speed is the
 * distance of two sections over the time between the arrivals of the pulse, taken
 * where the mean radius of each section crosses half of its largest growth.
 *
 * Speed of reference. With the distensibility of the lumen the speed of Bramwell and
 * Hill is @f$ c^2 = A / (\rho \, dA/dp) = R_i \, p / (2 \rho u_i) @f$, with @f$ u_i @f$
 * the radial displacement of the lumen under the pressure @f$ p @f$. Three walls:
 *
 *  - thin and free to shorten, Moens and Korteweg: @f$ u_i = p R_i^2 / (E e) @f$ and
 *    @f$ c_0^2 = E e / (2 \rho R_i) @f$;
 *  - thick and free to shorten (no axial stress), Lame:
 *    @f$ u_i = \frac{p R_i}{E}
 *    \left( \frac{R_o^2 + R_i^2}{R_o^2 - R_i^2} + \nu \right) @f$;
 *  - thick and held along the axis (no axial strain), Lame:
 *    @f$ u_i = \frac{p R_i (1 + \nu)}{E}
 *    \frac{(1 - 2 \nu) R_i^2 + R_o^2}{R_o^2 - R_i^2} @f$, which for a thin wall is the
 *    first one over @f$ 1 - \nu^2 @f$.
 *
 * The wall is not thin, @f$ e / R_i = 0.3 @f$, and only its two ends are held along the
 * axis: under a pulse much shorter than the tube it shortens almost freely.
 *
 * The speed alone is not the check: the blood sticks to the wall, so the flow of a mesh
 * with few cells across starts more slowly than a flat profile, and the pulse is slower
 * than the reference by an amount that falls with the mesh and not with the time step.
 * The pressure of the inlet over its flow, while the pulse enters, is the impedance
 * @f$ Z @f$, and with the speed it gives the two elements of the line apart: the
 * compliance @f$ 1 / (Z c) @f$, which belongs to the wall and has to be between those of
 * the wall held and free, and the inertance @f$ Z / c @f$, which belongs to the blood.
 */
#include <chrono>

#include "TestCase.h"

namespace Copos::Aneurysm::Test
{
  namespace
  {
    using Check::check;

    constexpr Real PoissonRatio = 0.49; ///< Of the parent artery (WallLaw.h).
    constexpr Real YoungModulus = 3.0e6; ///< Of the parent artery (Pa).
    constexpr Real PulsePressure = 100.0; ///< Height of the pulse (Pa).
    constexpr Real InnerRadius = 0.002; ///< Radius of the lumen of the tube (m).
    constexpr Real AbsorbingCompliance = 1.0e-4; ///< Holds the pressure (m^3/Pa).
    constexpr Real AbsorbingDistal = 1.0e15; ///< No flow leaves the store (Pa s/m^3).

    /// @brief Data of a run of the wave.
    struct Setup
    {
      std::string name = "wall"; ///< Folder of the run.
      Real stiffness = 1.0; ///< Factor of the moduli of the wall.
      Real robinScale = 1.0; ///< Robin coefficient over the impedance of the wave.
      std::size_t iterations = 3; ///< Coupling iterations of a step.
      bool isAccelerated = true; ///< Whether they have the quasi-Newton step.

      /**
       * Length of the pulse (s) for the wall of the artery. A stiffer wall takes it,
       * and the time step, shorter by the root of the factor of its moduli, so that
       * the wave is the same in space.
       */
      Real pulseTime = 1.0e-3;
      Real timeStep = 2.5e-5; ///< Time step for the wall of the artery (s).
      std::size_t steps = 108; ///< Steps of the run.
      Real first = 0.008; ///< First section along the axis (m).
      Real second = 0.024; ///< Second section (m).
      Real width = 0.0012; ///< Half width of a section (m).
    };

    /// @brief What a run of the wave gives.
    struct Wave
    {
      Real speed = 0; ///< Speed between the two sections (m/s).
      Real reference = 0; ///< Speed of Lame's tube without axial stress (m/s).
      Real held = 0; ///< Speed of Lame's tube without axial strain (m/s).
      Real thin = 0; ///< Speed of Moens and Korteweg of a thin free wall (m/s).

      /// Compliance of the wave over that of Lame's tube without axial stress.
      Real compliance = 0;

      /// Inertance of the wave over that of a flat profile, @f$ \rho / A @f$.
      Real inertance = 0;
      Real slip = 0; ///< Largest slip of the run (m/s).
      Real wallSpeed = 0; ///< Largest velocity of the wall of the run (m/s).
      Real iterations = 0; ///< Mean coupling iterations of a step.
      Real growth[2] = {0, 0}; ///< Largest growth of the radius of each section (m).
      Real robin = 0; ///< Robin coefficient (Pa s/m).
      Real seconds = 0; ///< Time of the run (s).
      Real wallSeconds = 0; ///< Of it, in the solves of the wall (s).
      Real meshSeconds = 0; ///< In the motion of the mesh (s).
      Real bloodSeconds = 0; ///< In the solves of the blood (s).
    };

    /**
     * @brief Runs the pulse in the tube.
     * @param[in] folders Folders of the check.
     * @param[in] setup Data of the run.
     * @return Speed, slip and iterations.
     */
    Wave runWave(const Folders& folders, const Setup& setup)
    {
      const auto begin = std::chrono::steady_clock::now();
      Case data = makeTube(folders, setup.name);
      WallMaterial& artery = data.wall.artery;
      artery.c10 *= setup.stiffness;
      artery.c01 *= setup.stiffness;
      artery.c11 *= setup.stiffness;
      artery.bulk *= setup.stiffness;
      const Real scale = 1 / std::sqrt(setup.stiffness);
      data.dt = setup.timeStep * scale;
      data.steps = setup.steps;
      data.coupling.scale = setup.robinScale;
      data.coupling.iterations = setup.iterations;
      data.coupling.tolerance = 0;
      BloodOptions options;
      data.acceleration.isOn = setup.isAccelerated ? 1 : 0;

      Wave wave;
      const Real inner = InnerRadius;
      const Real outer = inner + data.wall.arteryThickness;
      const Real young = setup.stiffness * YoungModulus;
      wave.thin =
        std::sqrt(young * data.wall.arteryThickness / (data.density * 2 * inner));
      const Real ratio =
        (outer * outer + inner * inner) / (outer * outer - inner * inner);
      wave.reference = std::sqrt(young / (2 * data.density * (ratio + PoissonRatio)));
      wave.held = std::sqrt(young / (2 * data.density * (1 + PoissonRatio)) *
        (outer * outer - inner * inner) /
        ((1 - 2 * PoissonRatio) * inner * inner + outer * outer));
      // The outlet takes the wave: its resistance is the impedance of the tube.
      const Real area = std::numbers::pi * inner * inner;
      data.outlets[0] = {.proximal = data.density * wave.reference / area,
        .distal = AbsorbingDistal,
        .compliance = AbsorbingCompliance,
        .venous = ReferencePressure};

      RunControls controls = makeQuiet();
      const Real pulse = setup.pulseTime * scale;
      controls.inletPressure = [pulse](Real time) {
        if (time >= pulse)
          return ReferencePressure;
        const Real s = std::sin(std::numbers::pi * time / pulse);
        return ReferencePressure + PulsePressure * s * s;
      };
      std::vector<int> sections[2];
      std::vector<Real> radius[2];
      Real first[2] = {0, 0};
      controls.observe = [&](const StepView& view) {
        const ShellWall& wall = view.coupling.getWall();
        if (view.step == 1)
        {
          const Vector3 origin = view.lumen.openingCentre[0];
          for (int v = 0; v < wall.getVertexCount(); ++v)
          {
            const Real along = std::abs(
              (view.lumen.surface.points[v] - origin).dot(view.lumen.surface.axes[0]));
            for (int k = 0; k < 2; ++k)
            {
              if (std::abs(along - (k == 0 ? setup.first : setup.second)) < setup.width)
                sections[k].push_back(v);
            }
          }
        }
        for (int k = 0; k < 2; ++k)
        {
          // Mean displacement of the section from the observed lumen, across the axis.
          Real sum = 0;
          for (const int v : sections[k])
          {
            Vector3 radial = view.lumen.surface.points[v] - view.lumen.openingCentre[0];
            radial -= radial.dot(view.lumen.surface.axes[0]) * view.lumen.surface.axes[0];
            sum += view.coupling.getMeshDisplacement(v).dot(radial.normalized());
          }
          const Real mean = sum / sections[k].size();
          if (view.step == 1)
            first[k] = mean;
          radius[k].push_back(mean - first[k]);
        }
        wave.slip = std::max(wave.slip, view.record.slip);
        for (int v = 0; v < wall.getVertexCount(); ++v)
        {
          wave.wallSpeed =
            std::max(wave.wallSpeed, view.coupling.getWallVelocity(v).norm());
        }
        wave.iterations += static_cast<Real>(view.record.iterations) / setup.steps;
      };
      const RunResult result = run(data, options, controls);
      wave.wallSeconds = result.wallSeconds;
      wave.meshSeconds = result.meshSeconds;
      wave.bloodSeconds = result.bloodSeconds;
      wave.robin = result.robin;
      {
        std::ofstream file(data.results + "/wave_radius.csv");
        file << "t,first,second,inlet_flow,outlet_flow\n" << std::setprecision(10);
        for (std::size_t n = 0; n < radius[0].size(); ++n)
        {
          file << (n + 1) * data.dt << ',' << radius[0][n] << ',' << radius[1][n] << ','
               << result.history[n].inletFlow << ',' << result.history[n].outletFlow[0]
               << '\n';
        }
      }

      // Arrival of the pulse at each section: half of the largest growth, going up.
      Real arrival[2] = {0, 0};
      for (int k = 0; k < 2; ++k)
      {
        const auto top = std::max_element(radius[k].begin(), radius[k].end());
        wave.growth[k] = *top;
        const std::size_t last = top - radius[k].begin();
        static constexpr Real Half = 0.5;
        std::size_t n = 0;
        while (n < last && radius[k][n + 1] < Half * *top)
          ++n;
        const Real fraction =
          (Half * *top - radius[k][n]) / (radius[k][n + 1] - radius[k][n]);
        arrival[k] = (n + 1 + fraction) * data.dt;
        // A top at the last step is not a top: the pulse has not passed yet.
        if (last + 1 >= radius[k].size())
          arrival[k] = std::numeric_limits<Real>::quiet_NaN();
      }
      wave.speed = (setup.second - setup.first) / (arrival[1] - arrival[0]);
      // At the top of the pulse nothing has come back from the outlet yet.
      const auto top = static_cast<std::size_t>(std::llround(pulse / (2 * data.dt)));
      const StepRecord& record = result.history.at(top - 1);
      const Real impedance =
        (record.inletPressure - ReferencePressure) / record.inletFlow;
      wave.compliance =
        data.density * wave.reference * wave.reference / (area * impedance * wave.speed);
      wave.inertance = impedance / wave.speed * area / data.density;
      wave.seconds =
        std::chrono::duration<Real>(std::chrono::steady_clock::now() - begin).count();
      return wave;
    }

    /// @brief Prints a wave. @param[in] name Name. @param[in] wave Wave.
    void print(const char* name, const Wave& wave)
    {
      std::printf(
        " %s: alpha %.4g Pa s/m, speed %.4g m/s (Lame free %.4g and held "
        "%.4g, thin free %.4g), "
        "compliance %.4g of that of the free wall, inertance %.4g of that of a flat "
        "profile, growth of the radius %.3g and %.3g m, slip %.3g m/s against a wall "
        "at %.3g m/s, %.3g iterations, %.3g s (wall %.3g, mesh %.3g, blood %.3g)\n",
        name, wave.robin, wave.speed, wave.reference, wave.held, wave.thin,
        wave.compliance, wave.inertance, wave.growth[0], wave.growth[1], wave.slip,
        wave.wallSpeed, wave.iterations, wave.seconds, wave.wallSeconds, wave.meshSeconds,
        wave.bloodSeconds);
    }
  }

  int checkWave(const Folders& folders)
  {
    std::printf("Pressure wave in the elastic tube\n");
    static constexpr Real Stiffer = 10.0;
    static constexpr Real ComplianceTolerance = 0.05;
    static constexpr Real LargestInertance = 1.4;
    static constexpr Real RatioTolerance = 0.05;
    static constexpr Real LowestThin = 0.8;
    static constexpr Real LowestGrowth = 0.5;
    static constexpr Real LargestGrowth = 1.1;
    const Wave base = runWave(folders, Setup());
    print("wall", base);
    // The compliance goes with the inverse of the square of the speed of each wall.
    const Real held = std::pow(base.reference / base.held, 2);
    const auto isOfTheWall = [held](Real compliance) {
      return compliance > (1 - ComplianceTolerance) * held &&
        compliance < 1 + ComplianceTolerance;
    };
    check(isOfTheWall(base.compliance),
      "W1 compliance of the wave between the wall held and free, over the free one",
      base.compliance, 1.0);
    check(base.inertance > 1 && base.inertance < LargestInertance,
      "W2 inertance of the wave over that of a flat profile", base.inertance, 1.0);
    check(base.speed > LowestThin * base.thin && base.speed < base.thin &&
        base.speed < base.held,
      "W6 speed below those of the thin wall and of the wall held along the axis",
      base.speed / base.thin, 1.0);
    check(base.growth[1] > LowestGrowth * base.growth[0] &&
        base.growth[1] < LargestGrowth * base.growth[0],
      "W3 the pulse reaches the second section", base.growth[1] / base.growth[0], 1.0);

    // Control: a wall ten times stiffer carries the pulse faster by the root of ten,
    // and its compliance is ten times smaller.
    const Wave stiff = runWave(folders, Setup{.name = "stiffer", .stiffness = Stiffer});
    print("wall ten times stiffer", stiff);
    const Real ratio = stiff.speed / base.speed;
    check(std::abs(ratio / std::sqrt(Stiffer) - 1) < RatioTolerance,
      "W4 ratio of the speeds of the two walls over the root of ten",
      ratio / std::sqrt(Stiffer), 1.0);
    const Real unscaled = stiff.compliance / Stiffer;
    check(!isOfTheWall(unscaled),
      "W5 control: the compliance of the stiffer wall is not that of the softer one",
      unscaled);
    return Check::failures;
  }

  int checkRobin(const Folders& folders)
  {
    std::printf("Pressure wave in the elastic tube: Robin coefficient, time step and "
                "length of the pulse\n");
    const auto study = [&](const std::string& name, const Setup& setup) {
      const Wave wave = runWave(folders, setup);
      print(name.c_str(), wave);
      if (!std::isfinite(wave.speed))
        std::printf("  the pulse did not pass the second section in the run\n");
    };
    static constexpr std::size_t Many = 10;
    study(
      "gamma 1, quasi-Newton, 10 iterations", Setup{.name = "robin", .iterations = Many});
    for (const Real scale : {0.1, 1.0, 10.0})
    {
      const std::string name = "gamma " + std::to_string(scale);
      study(name + ", plain, 3 iterations",
        Setup{.name = "robin", .robinScale = scale, .isAccelerated = false});
      study(name + ", quasi-Newton, 3 iterations",
        Setup{.name = "robin", .robinScale = scale});
    }
    study("twice the time step", Setup{.name = "robin", .timeStep = 5.0e-5, .steps = 54});
    study(
      "half the time step", Setup{.name = "robin", .timeStep = 1.25e-5, .steps = 216});
    study("pulse of 0.8 ms",
      Setup{.name = "robin", .pulseTime = 8.0e-4, .timeStep = 4.0e-5, .steps = 60});
    study("pulse of 1.6 ms",
      Setup{.name = "robin", .pulseTime = 1.6e-3, .timeStep = 4.0e-5, .steps = 80});
    return Check::failures;
  }
}
