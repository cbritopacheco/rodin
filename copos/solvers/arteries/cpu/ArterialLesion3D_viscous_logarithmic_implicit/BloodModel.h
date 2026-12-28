/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodModel.h
 * @brief The fluids of the lesion in space in steady shear, and their developed flow in
 *        a pipe.
 */
#ifndef COPOS_ARTERIALLESION3D_BLOODMODEL_H
#define COPOS_ARTERIALLESION3D_BLOODMODEL_H

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <Rodin/Alert.h>
#include <Rodin/Types.h>

namespace Rodin::Examples::ViscoelasticFluids
{
  /// @brief sPTT/Oldroyd-B blood, as in the 2D driver.
  struct OldroydB
  {
    Real etaS = 3.19e-3; ///< solvent viscosity eta_s (Pa s)
    Real etaP = 4.0e-4;  ///< polymeric viscosity eta_p (Pa s)
    Real lambda = 0.1;   ///< relaxation time lambda (s)

    /// @brief lambda0 = max(k lambda, lambda0_min).
    Real lambda0Factor = 1.0;
    Real lambda0Min = 0.0;

    /// @brief Linear sPTT extensibility parameter; 0 recovers Oldroyd-B.
    Real pttEpsilon = 0.1;
  };

  /// @brief Carreau-Yasuda viscosity of whole blood (Cho & Kensey 1991).
  struct CarreauYasuda
  {
    Real etaZero = 0.056;  ///< zero-shear viscosity (Pa s)
    Real etaInf = 0.00345; ///< infinite-shear viscosity (Pa s)
    Real lambda = 1.902;   ///< time constant (s)
    Real n = 0.22;
    Real a = 1.25;
  };

  /**
   * @brief Owens (2006) blood model, JNNFM 140:57-70, single mode: red
   *        cells aggregate into rouleaux of mean size n (Hookean
   *        dumbbells, friction proportional to the size). Eqs. (23), (24),
   *        (10), (27), (28) of the paper:
   *          tau + mu tau^nabla = G mu gd,  G = N0 kB T = eta_p,inf/lambda_H,
   *          mu(n, gd) = n lambda_H / (1 + (b n (n - 1)/2 + aN0) lambda_H),
   *          D n/Dt = -(1/2) b (n - n_st)(n + n_st - 1),
   *          n_st = (eta(gd) - eta_s)/eta_p,inf (1 + (3/2) aN0 lambda_H),
   *          b = aN0/(n_st (n_st - 1)),
   *        so that G mu(n_st) = eta(gd) - eta_s exactly. eta(gd) is the
   *        Carreau-Yasuda of "cy" (Owens fits a Cross model: any steady
   *        fit will do, Eq. (29)); the plasma is the solvent, as in Fang &
   *        Owens (2006) and Moyers-Gonzalez et al. (JFM 2008), and eta_p,inf
   *        = eta_CY(inf) - eta_plasma.
   *        Aggregation rate aN0(gd): Moyers-Gonzalez, Owens & Fang (JFM
   *        2008, Part I, Appendix A, Eq. A1), the C1 cubics with zero slope
   *        at 0, gd_c = 5.78 1/s (Murata & Secomb) and gd_max = 900 1/s:
   *          aN0 = a0 + (ac - a0)(3 s^2 - 2 s^3),  s = gd/gd_c,          gd <= gd_c
   *          aN0 = ac (1 - 3 s^2 + 2 s^3),  s = (gd - gd_c)/(gd_max - gd_c), gd <= gd_max
   *          aN0 = 0,                                                     gd > gd_max,
   *        with a0 = a_{1,0} = 1 1/s and ac = 2 a0 (their coefficients
   *        a_{1,k}, a_{2,k} expand exactly to this). b -> 0 with aN0 near
   *        gd_max, which would freeze n in the jet; bFloor keeps b at its
   *        maximum above the shear rate where it peaks (steady viscosity
   *        changed by < 0.2 %, printed at start).
   */
  struct Owens
  {
    Real lambdaH = 0.005;    ///< single-cell relaxation time (s)
    Real etaPlasma = 1.2e-3; ///< plasma (solvent) viscosity (Pa s)
    Real a0 = 1.0;           ///< aN0 at rest, a_{1,0} (1/s)
    Real aCrit = -1.0;       ///< aN0 at gd_c (1/s); < 0: 2 a0 (JFM 2008)
    Real gdCrit = 5.78;      ///< shear rate of the aggregation peak (1/s)
    Real gdMax = 900.0;      ///< aN0 = 0 above it (1/s)
    bool bFloor = true;

    /// @brief sPTT epsilon of the dumbbells (0: Hookean, Owens' model).
    Real epsilon = 0.0;

    /// @brief Initial aggregate size: < 0 the rest value n_st(0), 0 the
    ///        developed-profile value n_st(gd(r)), > 0 that value.
    Real nInitial = -1.0;

    /// @brief Inlet aggregate size: < 0 n_st(gd(r)) of the developed
    ///        profile (equilibrium); > 0 that value (blood that left the
    ///        heart ~1 s ago: n ~ 1 + aN0 t/2 ~ 1.5, aggregation being
    ///        ~10 s slower than the transit).
    Real nInlet = -1.0;
  };

  /**
   * @brief The chosen fluid (see the header of the program), in steady simple shear.
   *
   * The functions take the shear rate gd (1/s). prepare() goes first.
   */
  class BloodModel
  {
    public:
      std::string fluid = "sptt"; ///< sptt, gsptt, cy, newtonian or owens.
      OldroydB oldroydB;
      CarreauYasuda carreauYasuda;
      Owens owens;

      bool isOwens() const
      {
        return fluid == "owens";
      }

      /// @brief Without a polymer: cy and newtonian.
      bool isGeneralizedNewtonian() const
      {
        return fluid == "cy" || fluid == "newtonian";
      }

      /// @brief The solvent viscosity does not depend on the shear rate.
      bool hasConstantSolvent() const
      {
        return fluid == "sptt" || isOwens() || fluid == "newtonian";
      }

      /// @brief The steady viscosity is that of Carreau and Yasuda: gsptt, cy and owens.
      bool isShearThinning() const
      {
        return fluid != "sptt" && fluid != "newtonian";
      }

      /**
       * @brief Sets the parameters that the fluid fixes, and checks the others.
       * @param[in] viscosity Viscosity of "newtonian" (Pa s); 0 is eta_inf.
       */
      void prepare(Real viscosity)
      {
        constexpr std::array<const char*, 5> Fluids{
          "sptt", "gsptt", "cy", "newtonian", "owens"};
        if (std::ranges::find(Fluids, fluid) == Fluids.end())
          throw std::runtime_error("fluid must be sptt, cy, gsptt, newtonian or owens.");
        if (isOwens())
          prepareOwens();
        if (!isGeneralizedNewtonian())
          return;
        // Without Config::twoField, "gsptt" with a vanishing polymer, which must stay
        // passive: epsilon = 0.5 bounds psi (see PassiveDeborah).
        if (fluid == "newtonian")
          oldroydB.etaS = viscosity > 0.0 ? viscosity : carreauYasuda.etaInf;
        oldroydB.etaP =
          1.0e-6 * (fluid == "newtonian" ? oldroydB.etaS : carreauYasuda.etaInf);
        oldroydB.pttEpsilon = 0.5;
        oldroydB.lambda0Factor = 1.0;
        oldroydB.lambda0Min = 0.0;
      }

      /// @brief lambda/T of the passive polymer of "cy" and "newtonian". With 1e-3
      ///        (lambda ~ 1 ms) and epsilon = 0 it is an Oldroyd-B fluid with
      ///        lambda eps_dot > 1/2 in the throat at peak systole, and psi grows without
      ///        bound. 1e-5 keeps lambda gd < 0.1 up to gd = 1e4 1/s.
      static constexpr Real PassiveDeborah = 1.0e-5;

      /// @brief Viscosity that defines Re and Wo by default.
      Real getReferenceViscosity() const
      {
        if (fluid == "sptt")
          return oldroydB.etaS + oldroydB.etaP;
        return fluid == "newtonian" ? oldroydB.etaS : carreauYasuda.etaInf;
      }

      /// @brief lambda0 = max(k lambda, lambda0_min).
      Real getModulusTime() const
      {
        const Real lambda0 =
          std::max(oldroydB.lambda0Factor * oldroydB.lambda, oldroydB.lambda0Min);
        if (!(lambda0 > 0.0))
          throw std::runtime_error(
            "lambda0 = max(k lambda, lambda0_min) must be positive.");
        return lambda0;
      }

      /// @brief The Carreau-Yasuda viscosity (Pa s).
      Real getCarreauYasuda(Real gd) const
      {
        const auto& [zero, infinite, lambda, n, a] = carreauYasuda;
        return infinite +
          (zero - infinite) * std::pow(1.0 + std::pow(lambda * gd, a), (n - 1.0) / a);
      }

      /// @brief eta_s: constant, eta_CY ("cy") or eta_CY - eta_p/f ("gsptt").
      Real getSolventViscosity(Real gd) const
      {
        if (hasConstantSolvent())
          return oldroydB.etaS;
        const Real blood = getCarreauYasuda(gd);
        return fluid == "cy" ? blood : blood - oldroydB.etaP / getPTTFactor(gd);
      }

      /// @brief The sPTT factor, the root f >= 1 of f^3 - f^2 = 2 epsilon (lambda gd)^2.
      Real getPTTFactor(Real gd) const
      {
        const Real lambda = getRelaxationTime(gd);
        const Real c = 2.0 * oldroydB.pttEpsilon * lambda * lambda * gd * gd;
        if (c <= 0.0)
          return 1.0;
        // Newton from above converges monotonically.
        constexpr int MaxIterations = 50;
        constexpr Real Tolerance = 1.0e-13;
        Real f = 1.0 + std::cbrt(c);
        for (int i = 0; i < MaxIterations; ++i)
        {
          const Real step = (f * f * f - f * f - c) / (3.0 * f * f - 2.0 * f);
          f -= step;
          if (std::abs(step) < Tolerance * f)
            break;
        }
        return std::max<Real>(f, 1.0);
      }

      /// @brief lambda, or (eta_CY - eta_plasma)/G for Owens: the steady viscosity of a
      ///        Hookean mode is G lambda whatever the rate.
      Real getRelaxationTime(Real gd) const
      {
        if (!isOwens())
          return oldroydB.lambda;
        return std::max<Real>(
                 getCarreauYasuda(gd) - oldroydB.etaS, 1.0e-12 * oldroydB.etaP) /
          getModulus();
      }

      /**
       * @brief log c of the steady shear of the sPTT mode (lambda0 = lambda), in the
       *        plane of the flow and its gradient.
       *
       * c = [[1 + 2 a^2, a], [a, 1]] with a = lambda g/f.
       *
       * @param[in] g Derivative of the velocity, with its sign (1/s).
       * @param[in] lambda Relaxation time (s).
       */
      Eigen::Matrix2d getSteadyLogConformation(Real g, Real lambda) const
      {
        const Real a = lambda * g / getPTTFactor(std::abs(g));
        return getLogConformation(a, 2.0 * a * a);
      }

      /// @brief log c in the plane (flow, gradient) of a shear flow, in which c = I but for
      ///        the shear component and the first normal difference.
      static Eigen::Matrix2d getLogConformation(Real shear, Real normal)
      {
        Eigen::Matrix2d c;
        c << 1.0 + normal, shear, shear, 1.0;
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eigen(c);
        return eigen.eigenvectors() *
          eigen.eigenvalues().array().log().matrix().asDiagonal() *
          eigen.eigenvectors().transpose();
      }

      // ---- Owens ------------------------------------------------------------

      /// @brief G = eta_p,inf/lambda_H (Pa).
      Real getModulus() const
      {
        return oldroydB.etaP / oldroydB.lambda;
      }

      /// @brief Aggregation rate aN0 (1/s), the cubics of Owens.
      Real getAggregationRate(Real gd) const
      {
        const Real g = std::abs(gd);
        const Real critical = owens.aCrit >= 0.0 ? owens.aCrit : 2.0 * owens.a0;
        const auto h = [](Real s) { return s * s * (3.0 - 2.0 * s); };
        if (g <= owens.gdCrit)
          return owens.a0 + (critical - owens.a0) * h(g / owens.gdCrit);
        if (g <= owens.gdMax)
          return critical * (1.0 - h((g - owens.gdCrit) / (owens.gdMax - owens.gdCrit)));
        return 0.0;
      }

      /// @brief Steady aggregate size n_st >= 1, Eq. (27) with eta(gd) - eta_s for the
      ///        polymer.
      Real getSteadySize(Real gd) const
      {
        const Real ratio =
          std::max<Real>((getCarreauYasuda(gd) - oldroydB.etaS) / oldroydB.etaP, 1.0);
        return ratio * (1.0 + 1.5 * getAggregationRate(gd) * owens.lambdaH);
      }

      /// @brief Fragmentation rate b (1/s), Eq. (28) with Owens::bFloor.
      Real getFragmentationRate(Real gd) const
      {
        const Real a = getAggregationRate(gd);
        const Real n = getSteadySize(gd);
        const Real b = (a > 0.0 && n > 1.0) ? a / (n * (n - 1.0)) : 0.0;
        return owens.bFloor && std::abs(gd) >= m_peakRate ? std::max(b, m_peak) : b;
      }

      /// @brief Relaxation time mu(n, gd) of aggregates of size n (s), Eq. (23).
      Real getAggregateTime(Real size, Real gd) const
      {
        const Real n = std::max<Real>(size, 1.0);
        const Real rate =
          0.5 * getFragmentationRate(gd) * n * (n - 1.0) + getAggregationRate(gd);
        return n * owens.lambdaH / (1.0 + rate * owens.lambdaH);
      }

      /**
       * @brief Checks that "gsptt" gives a well-posed momentum equation.
       *
       * The solvent must be positive and its shear stress eta_s(gd) gd increasing: the
       * solvent carries the instantaneous response, and a falling solvent stress is a
       * negative differential viscosity, a Hadamard-unstable equation whose blow-up is
       * faster on finer meshes (eta_p 0.0104, lambda 0.1 s: eta_s down to 1.6e-5 Pa s
       * and falling stress for 1.75 < gd < 16 1/s).
       */
      void checkSolvent() const
      {
        Real lastRate = 0.0;
        Real lastStress = 0.0;
        for (Real gd = 1.0e-3; gd < 1.0e5; gd *= 1.02)
        {
          const Real viscosity = getSolventViscosity(gd);
          if (!(viscosity > 0.0))
            throw std::runtime_error("gsptt: eta_CY(gd) - eta_p/f(gd) <= 0 at gd = " +
              std::to_string(gd) + " 1/s; lower eta_p or epsilon.");
          if (lastRate > 0.0 && !(viscosity * gd > lastStress))
            throw std::runtime_error(
              "gsptt: the solvent shear stress (eta_CY - eta_p/f) gd decreases between "
              "gd = " +
              std::to_string(lastRate) + " and " + std::to_string(gd) +
              " 1/s (negative differential viscosity, ill-posed); lower eta_p (at lambda "
              "0.1 s, epsilon 0.2: eta_p <= 7.2e-3 Pa s).");
          lastRate = gd;
          lastStress = viscosity * gd;
        }
      }

      /// @brief Prints the parameters of a shear-thinning fluid. The root calls it.
      void report() const
      {
        const auto& cy = carreauYasuda;
        Alert::Info() << "[fluid] Carreau-Yasuda eta_0=" << cy.etaZero
                      << " eta_inf=" << cy.etaInf << " lambda=" << cy.lambda
                      << " n=" << cy.n << " a=" << cy.a << "  eta_p=" << oldroydB.etaP
                      << "  solvent eta_s(gd) at 1, 10, 100, 1000 1/s = "
                      << getSolventViscosity(1.0) << ", " << getSolventViscosity(10.0)
                      << ", " << getSolventViscosity(100.0) << ", "
                      << getSolventViscosity(1000.0) << " Pa s" << Alert::Raise;
        if (!isOwens())
          return;
        const bool isDeveloped = owens.nInitial == 0.0;
        const Real initial = owens.nInitial > 0.0 ? owens.nInitial
          : isDeveloped                           ? -1.0
                                                  : getSteadySize(0.0);
        Alert::Info() << "[fluid] Owens: lambda_H=" << owens.lambdaH
                      << " s  eta_plasma=" << oldroydB.etaS
                      << "  eta_p,inf=" << oldroydB.etaP << " Pa s  G=" << getModulus()
                      << " Pa  epsilon=" << oldroydB.pttEpsilon
                      << "  aN0: a0=" << owens.a0
                      << " ac=" << getAggregationRate(owens.gdCrit)
                      << " 1/s at gd_c=" << owens.gdCrit
                      << ", 0 above gd_max=" << owens.gdMax
                      << " 1/s  b floor=" << (owens.bFloor ? m_peak : 0.0)
                      << " 1/s above " << m_peakRate << " 1/s  n(t=0)=" << initial
                      << (isDeveloped ? " (developed profile)" : "") << Alert::Raise;
        std::ostringstream table;
        table << "[fluid] Owens steady shear, gd: n_st  mu_st (s)  G mu_st/(eta_CY - "
                 "eta_s)  relaxation time of n 2/(b (2 n_st - 1)) (s) |";
        for (const Real gd : {0.0, 1.0, 10.0, 100.0, 300.0, 1000.0, 5000.0})
        {
          const Real n = getSteadySize(gd);
          const Real mu = getAggregateTime(n, gd);
          const Real b = getFragmentationRate(gd);
          const Real viscosity =
            std::max<Real>(getCarreauYasuda(gd) - oldroydB.etaS, 1.0e-300);
          table << "  " << gd << ": " << n << "  " << mu << "  "
                << (getModulus() * mu / viscosity) << "  "
                << (b > 0.0 ? 2.0 / (b * (2.0 * n - 1.0))
                            : std::numeric_limits<Real>::infinity())
                << " |";
        }
        Alert::Info() << table.str() << Alert::Raise;
      }

    private:
      /// @brief Owens: a plasma solvent, and the polymer at infinite shear, eta_p,inf =
      ///        eta_CY(inf) - eta_plasma, relaxes in lambda_H. The modulus G is constant,
      ///        so sigma = G (exp(psi) - I) as for gsptt and only lambda varies, by cell.
      void prepareOwens()
      {
        if (!(owens.lambdaH > 0.0))
          throw std::runtime_error("owens: lambda_H must be positive.");
        oldroydB = {owens.etaPlasma, carreauYasuda.etaInf - owens.etaPlasma,
          owens.lambdaH, 1.0, 0.0, owens.epsilon};
        if (!(oldroydB.etaP > 0.0))
          throw std::runtime_error("owens: eta_CY(inf) - eta_plasma must be positive.");
        if (!(owens.gdCrit > 0.0 && owens.gdMax > owens.gdCrit && owens.a0 >= 0.0))
          throw std::runtime_error("owens: need 0 < gd_crit < gd_max and a0 >= 0.");
        // The peak of b(gd), on a log grid.
        Real peakRate = m_peakRate;
        for (Real gd = 1.0e-2; gd <= owens.gdMax; gd *= 1.02)
        {
          const Real b = getFragmentationRate(gd);
          if (b > m_peak)
          {
            m_peak = b;
            peakRate = gd;
          }
        }
        m_peakRate = peakRate;
      }

      Real m_peak = 0.0; ///< Owens: the maximum of b(gd), and where it is.
      Real m_peakRate = std::numeric_limits<Real>::infinity();
  };

  /**
   * @brief Finds the root of an increasing function by bisection.
   * @param[in] f Function, negative at low and positive at high.
   * @param[in] low Lower end.
   * @param[in] high Upper end.
   * @param[in] isClose Whether an interval, given by its ends, is small enough.
   * @return Middle of the last interval.
   */
  template <class Function, class IsClose>
  Real bisect(const Function& f, Real low, Real high, const IsClose& isClose)
  {
    constexpr int MaxIterations = 200;
    for (int i = 0; i < MaxIterations && !isClose(low, high); ++i)
    {
      const Real middle = 0.5 * (low + high);
      (f(middle) < 0.0 ? low : high) = middle;
    }
    return 0.5 * (low + high);
  }

  /// @brief Developed steady flow of the Carreau-Yasuda fluid in a pipe.
  struct DevelopedFlow
  {
    static constexpr size_t Points = 801;

    std::vector<Real> r; ///< Distance to the axis (m).
    std::vector<Real> velocity; ///< Over its mean.
    std::vector<Real> shear; ///< Shear rate, not negative (1/s).
    Real pressureGradient = 0.0;

    DevelopedFlow() = default;

    /**
     * @brief Computes the flow.
     * @param[in] blood Fluid.
     * @param[in] radius Radius of the pipe (m).
     * @param[in] meanVelocity Mean velocity (m/s).
     */
    DevelopedFlow(const BloodModel& blood, Real radius, Real meanVelocity)
      : r(Points),
        velocity(Points),
        shear(Points)
    {
      for (size_t i = 0; i < Points; ++i)
        r[i] = radius * static_cast<Real>(i) / static_cast<Real>(Points - 1);

      // The stress eta(g) g grows with g, and eta >= eta_inf bounds g.
      const auto getShearRate = [&blood](Real stress) {
        return bisect([&](Real g) { return blood.getCarreauYasuda(g) * g - stress; },
          0.0, stress / blood.carreauYasuda.etaInf,
          [](Real low, Real high) { return high - low <= 1.0e-14 * high; });
      };
      const auto getMeanVelocity = [&](Real G) {
        for (size_t i = 0; i < Points; ++i)
          shear[i] = getShearRate(0.5 * G * r[i]);
        velocity.back() = 0.0;
        for (size_t i = Points - 1; i-- > 0;)
          velocity[i] =
            velocity[i + 1] + 0.5 * (shear[i] + shear[i + 1]) * (r[i + 1] - r[i]);
        Real flowRate = 0.0; // int u r dr
        for (size_t i = 0; i + 1 < Points; ++i)
          flowRate +=
            0.5 * (velocity[i] * r[i] + velocity[i + 1] * r[i + 1]) * (r[i + 1] - r[i]);
        return 2.0 * flowRate / (radius * radius);
      };

      // The gradients of the Newtonian fluids with the two viscosities bracket G.
      const auto getNewtonian = [&](Real eta) {
        return std::log(8.0 * eta * meanVelocity / (radius * radius));
      };
      pressureGradient = std::exp(bisect(
        [&](Real logG) { return getMeanVelocity(std::exp(logG)) - meanVelocity; },
        getNewtonian(blood.carreauYasuda.etaInf),
        getNewtonian(blood.carreauYasuda.etaZero) + 1.0,
        [](Real low, Real high) { return high - low < 1.0e-13; }));
      const Real mean = getMeanVelocity(pressureGradient);
      for (Real& u : velocity)
        u /= mean;
    }

    /// @brief The shear rate at a distance to the axis, linear between the points.
    Real getShearRate(Real distance) const
    {
      const Real x = std::clamp<Real>(std::abs(distance), r.front(), r.back());
      const auto next = std::upper_bound(r.begin() + 1, r.end() - 1, x) - r.begin();
      const Real w = (x - r[next - 1]) / (r[next] - r[next - 1]);
      return (1.0 - w) * shear[next - 1] + w * shear[next];
    }
  };
}

#endif
