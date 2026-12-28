/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PulsatileInflow.h
 * @brief Developed pulsatile flow of a Maxwell or Oldroyd-B fluid in a channel or
 *        in a pipe, under a prescribed flow rate.
 */
#ifndef COPOS_FLOW_PULSATILEINFLOW_H
#define COPOS_FLOW_PULSATILEINFLOW_H

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Rodin/Types.h>

#include "Copos/Run/TimeSeries.h"

namespace Copos::Flow
{
  /**
   * @brief Developed pulsatile flow through a section of half width or radius R.
   *
   * The flow rate, divided by its mean, is a truncated Fourier series,
   * @f[
   *   q(t) = \sum_n c_n e^{i n \omega t}, \qquad c_0 = 1, \quad
   *   c_{-n} = \overline{c_n},
   * @f]
   * and the velocity, divided by the mean velocity of the section, is
   * @f$\sum_n c_n \phi_n(r) e^{i n \omega t}@f$. The profile @f$\phi_n@f$ solves
   * the momentum equation of its harmonic, with
   * @f$k_n^2 = i n \omega \rho / \eta^*(n \omega)@f$, vanishes at the wall and has
   * mean one, so the flow rate is exact. The section gives the profiles.
   */
  class PulsatileInflow
  {
    public:
      using Real = Rodin::Real;
      using Complex = std::complex<Real>;

      virtual ~PulsatileInflow() = default;

      /// @brief Takes @f$q(t) = 1 + A \sin(\omega t)@f$.
      /// @param[in] amplitude Amplitude A.
      void setSinusoidal(Real amplitude)
      {
        // A sin(w t) = 2 Re[(-i A/2) e^{i w t}].
        m_c = {Complex(1.0, 0.0), Complex(0.0, -0.5 * amplitude)};
      }

      /**
       * @brief Takes the shape of a measured flow rate.
       *
       * The mean of the file and its period do not count: the run has its own.
       *
       * @param[in] path File with two columns, time and flow rate.
       * @param[in] harmonics Number of harmonics kept.
       */
      void load(const std::string& path, std::size_t harmonics)
      {
        const auto series = Copos::Run::readTimeSeries(path);
        const auto& t = series.time;
        const auto& q = series.value;
        const Real period = series.getPeriod();
        const Real mean = series.getMean();
        if (!(mean > 0.0))
          throw std::runtime_error("The flow rate in " + path + " has no positive mean.");

        // Trapezoidal rule for the Fourier coefficients.
        m_c.assign(harmonics + 1, Complex(1.0, 0.0));
        for (std::size_t n = 1; n <= harmonics; ++n)
        {
          const auto term = [&](std::size_t j) {
            const Real theta =
              -2.0 * M_PI * static_cast<Real>(n) * (t[j] - t.front()) / period;
            return (q[j] / mean) * Complex(std::cos(theta), std::sin(theta));
          };
          Complex c(0.0, 0.0);
          for (std::size_t i = 0; i + 1 < t.size(); ++i)
            c += 0.5 * (term(i) + term(i + 1)) * (t[i + 1] - t[i]);
          m_c[n] = c / period;
        }
      }

      /**
       * @brief Fixes the fluid and the section, after the flow rate.
       * @param[in] rho Density.
       * @param[in] etaS Viscosity of the solvent.
       * @param[in] etaP Viscosity of the polymer, zero for a Newtonian fluid.
       * @param[in] lambda Relaxation time of the polymer.
       * @param[in] omega Angular frequency of the flow rate.
       * @param[in] radius Radius of the pipe, or half width of the channel.
       */
      void setFluid(Real rho, Real etaS, Real etaP, Real lambda, Real omega, Real radius)
      {
        m_omega = omega;
        m_radius = radius;
        m_lambda = lambda;
        m_k.assign(m_c.size(), Complex(0.0, 0.0));
        for (std::size_t n = 1; n < m_c.size(); ++n)
        {
          // Maxwell complex viscosity of the polymer plus the solvent.
          const Real w = static_cast<Real>(n) * omega;
          const Complex eta = etaS + etaP / Complex(1.0, w * lambda);
          m_k[n] = std::sqrt(Complex(0.0, w * rho) / eta);
        }
      }

      /// @brief Flow rate divided by its mean.
      /// @param[in] t Time.
      /// @return @f$q(t)@f$.
      Real flowRate(Real t) const
      {
        Real out = m_c[0].real();
        for (std::size_t n = 1; n < m_c.size(); ++n)
          out += 2.0 * (m_c[n] * rotation(n, t)).real();
        return out;
      }

      /// @brief Velocity divided by the mean velocity of the section.
      /// @param[in] r Distance to the axis or to the middle plane.
      /// @param[in] t Time.
      /// @return @f$\sum_n c_n \phi_n(r) e^{i n \omega t}@f$.
      Real velocity(Real r, Real t) const
      {
        assert(m_k.size() == m_c.size());
        r = std::min(std::abs(r), m_radius);
        Real out = m_c[0].real() * meanProfile(r);
        for (std::size_t n = 1; n < m_c.size(); ++n)
        {
          const Complex phi =
            isQuasiSteady(n) ? Complex(parabola(r), 0.0) : profile(m_k[n], r);
          out += 2.0 * (m_c[n] * phi * rotation(n, t)).real();
        }
        return out;
      }

      /// @brief Conformation of the polymer, the identity at rest.
      struct Conformation
      {
        Real shear;  ///< Component of the direction of the flow and of r.
        Real normal; ///< Component of the direction of the flow, minus one.
      };

      /**
       * @brief Conformation of an Oldroyd-B fluid once the flow is periodic.
       *
       * With the shear rate @f$g = \bar u\, \partial_r \sum_n c_n \phi_n e^{i n \omega
       * t}@f$ the two components that are not those of the identity solve
       * @f[
       *   a_{xr} + \lambda \partial_t a_{xr} = \lambda g, \qquad
       *   a_{xx} + \lambda \partial_t a_{xx} = 1 + 2 \lambda g a_{xr},
       * @f]
       * one linear equation per harmonic. The mean flow is the parabola, that of a fluid
       * of constant viscosity.
       *
       * @param[in] r Distance to the axis or to the middle plane.
       * @param[in] t Time.
       * @param[in] meanVelocity Mean velocity @f$\bar u@f$ of the section.
       * @return The conformation.
       */
      Conformation getConformation(Real r, Real t, Real meanVelocity) const
      {
        assert(m_k.size() == m_c.size());
        r = std::min(std::abs(r), m_radius);
        const std::size_t size = m_c.size();
        const auto relax = [this](std::size_t n) {
          return m_lambda / Complex(1.0, static_cast<Real>(n) * m_omega * m_lambda);
        };
        std::vector<Complex> g(size), a(size);
        for (std::size_t n = 0; n < size; ++n)
        {
          g[n] = meanVelocity * m_c[n] *
            (isQuasiSteady(n) ? Complex(parabolaSlope(r), 0.0) : slope(m_k[n], r));
          a[n] = relax(n) * g[n];
        }
        // Harmonic m of the product of two real series: sum_j g_j a_{m-j} over the
        // harmonics of both signs, with a_{-n} the conjugate of a_n.
        const int last = static_cast<int>(size) - 1;
        const auto at = [](const std::vector<Complex>& x, int n) {
          return n < 0 ? std::conj(x[static_cast<std::size_t>(-n)])
                       : x[static_cast<std::size_t>(n)];
        };
        Conformation out{a[0].real(), 0.0};
        for (std::size_t n = 1; n < size; ++n)
          out.shear += 2.0 * (a[n] * rotation(n, t)).real();
        for (int m = 0; m <= 2 * last; ++m)
        {
          Complex product(0.0, 0.0);
          for (int j = m - last; j <= last; ++j)
            product += at(g, j) * at(a, m - j);
          const auto n = static_cast<std::size_t>(m);
          out.normal +=
            (m > 0 ? 2.0 : 1.0) * (2.0 * relax(n) * product * rotation(n, t)).real();
        }
        return out;
      }

      /// @brief Largest flow rate over a period, by sampling.
      /// @return @f$\max_t q(t)@f$.
      Real getPeak() const
      {
        constexpr int Samples = 2000;
        Real peak = flowRate(0.0);
        for (int i = 1; i < Samples; ++i)
          peak = std::max(
            peak, flowRate(2.0 * M_PI * static_cast<Real>(i) / (Samples * m_omega)));
        return peak;
      }

    protected:
      /// @brief Profile of the steady flow of a Newtonian fluid.
      /// @param[in] r Distance to the axis or to the middle plane.
      /// @return Velocity, with mean one.
      virtual Real parabola(Real r) const = 0;

      /// @brief Profile of the mean flow.
      /// @param[in] r Distance to the axis or to the middle plane.
      /// @return Velocity, with mean one.
      virtual Real meanProfile(Real r) const
      {
        return parabola(r);
      }

      /// @brief Profile of a harmonic.
      /// @param[in] k Its wave number @f$k_n@f$.
      /// @param[in] r Distance to the axis or to the middle plane.
      /// @return Complex velocity @f$\phi_n(r)@f$, with mean one.
      virtual Complex profile(Complex k, Real r) const = 0;

      /// @brief Derivative of parabola().
      /// @param[in] r Distance to the axis or to the middle plane.
      /// @return Derivative along r.
      virtual Real parabolaSlope(Real r) const = 0;

      /// @brief Derivative of profile().
      /// @param[in] k Its wave number @f$k_n@f$.
      /// @param[in] r Distance to the axis or to the middle plane.
      /// @return @f$\phi_n'(r)@f$.
      virtual Complex slope(Complex k, Real r) const = 0;

      Real m_radius = 1.0; ///< Radius of the pipe, or half width of the channel.

    private:
      /// @brief Whether a harmonic has the parabola of a steady flow.
      /// @param[in] n Number of the harmonic.
      /// @return True at a very low frequency, where the ratios of its profile are 0/0.
      bool isQuasiSteady(std::size_t n) const
      {
        constexpr Real Smallest = 1.0e-3;
        return std::abs(m_k[n] * m_radius) < Smallest;
      }

      /// @brief Phase of a harmonic.
      /// @param[in] n Number of the harmonic.
      /// @param[in] t Time.
      /// @return @f$e^{i n \omega t}@f$.
      Complex rotation(std::size_t n, Real t) const
      {
        const Real theta = static_cast<Real>(n) * m_omega * t;
        return Complex(std::cos(theta), std::sin(theta));
      }

      std::vector<Complex> m_c{Complex(1.0)}; ///< Coefficients of the flow rate.
      std::vector<Complex> m_k; ///< Wave number of each harmonic.
      Real m_omega = 0.0; ///< Angular frequency.
      Real m_lambda = 0.0; ///< Relaxation time of the polymer.
  };

  /**
   * @brief Pulsatile flow between two parallel plates:
   * @f[
   *   \phi_0 = \tfrac{3}{2}\left(1 - \frac{y^2}{R^2}\right), \qquad
   *   \phi_n = \frac{1 - \cosh(k_n y)/\cosh(k_n R)}{1 - \tanh(k_n R)/(k_n R)}.
   * @f]
   */
  class PulsatileChannelInflow final : public PulsatileInflow
  {
    protected:
      Real parabola(Real y) const override
      {
        return 1.5 * (1.0 - y * y / (m_radius * m_radius));
      }

      Real parabolaSlope(Real y) const override
      {
        return -3.0 * y / (m_radius * m_radius);
      }

      Complex profile(Complex k, Real y) const override
      {
        // Decaying exponentials only (Re k > 0, 0 <= y <= R): nothing overflows at
        // a high Womersley number.
        const Complex kR = k * m_radius;
        const Complex e2 = std::exp(-2.0 * kR);
        const Complex ratio =
          (std::exp(k * (y - m_radius)) + std::exp(-k * (y + m_radius))) / (1.0 + e2);
        const Complex tanhKR = (1.0 - e2) / (1.0 + e2);
        return (1.0 - ratio) / (1.0 - tanhKR / kR);
      }

      Complex slope(Complex k, Real y) const override
      {
        const Complex kR = k * m_radius;
        const Complex e2 = std::exp(-2.0 * kR);
        const Complex ratio =
          (std::exp(k * (y - m_radius)) - std::exp(-k * (y + m_radius))) / (1.0 + e2);
        const Complex tanhKR = (1.0 - e2) / (1.0 + e2);
        return -k * ratio / (1.0 - tanhKR / kR);
      }
  };

  /**
   * @brief Pulsatile flow in a pipe:
   * @f[
   *   \phi_0 = 2\left(1 - \frac{r^2}{R^2}\right), \qquad
   *   \phi_n = \frac{1 - I_0(k_n r)/I_0(k_n R)}
   *                 {1 - 2 I_1(k_n R)/(k_n R\, I_0(k_n R))}.
   * @f]
   */
  class PulsatilePipeInflow final : public PulsatileInflow
  {
    public:
      /**
       * @brief Replaces the parabola of the mean flow by a table, such as the
       *        developed profile of a shear-thinning fluid.
       * @param[in] r Distances to the axis, increasing from 0 to R.
       * @param[in] phi Velocity at each distance, with mean one over the section.
       */
      void setMeanProfile(std::vector<Real> r, std::vector<Real> phi)
      {
        assert(r.size() == phi.size() && r.size() >= 2);
        m_meanR = std::move(r);
        m_meanPhi = std::move(phi);
      }

      /**
       * @brief Modified Bessel function without its growth, @f$e^{-z} I_\nu(z)@f$.
       * @param[in] nu Order, 0 or 1.
       * @param[in] z Argument, with a real part that is not negative.
       * @return The scaled function.
       */
      static Complex besselIScaled(int nu, Complex z)
      {
        assert(nu == 0 || nu == 1);
        // Above this modulus the asymptotic series reaches double precision, and
        // below it the terms of the power series still do not cancel.
        constexpr Real SeriesLimit = 17.0;
        constexpr Real Rounding = 1.0e-17;
        if (std::abs(z) <= SeriesLimit)
        {
          // sum_m (z/2)^{2m+nu}/(m! (m+nu)!), times e^{-z}.
          const Complex q = 0.25 * z * z;
          Complex term = (nu == 0) ? Complex(1.0) : 0.5 * z;
          Complex sum = term;
          for (int m = 1; m < 200; ++m)
          {
            term *= q / (static_cast<Real>(m) * static_cast<Real>(m + nu));
            sum += term;
            if (std::abs(term) < Rounding * std::abs(sum))
              break;
          }
          return sum * std::exp(-z);
        }
        // Hankel expansion, -pi/2 < arg z < 3pi/2, both exponentials kept since
        // arg k -> pi/2 as the fluid becomes elastic:
        //   I_nu(z) ~ e^z/sqrt(2 pi z) sum_k (-1)^k a_k/z^k
        //           + e^{-z + i pi (nu + 1/2)}/sqrt(2 pi z) sum_k a_k/z^k.
        const Real mu = 4.0 * nu * nu;
        Complex a(1.0), s1(1.0), s2(1.0);
        for (int k = 1; k < 40; ++k)
        {
          const Complex next = a * (mu - static_cast<Real>((2 * k - 1) * (2 * k - 1))) /
            (static_cast<Real>(8 * k) * z);
          if (std::abs(next) > std::abs(a))
            break; // asymptotic series: stop at the smallest term
          a = next;
          s1 += ((k % 2) ? -1.0 : 1.0) * a;
          s2 += a;
          if (std::abs(a) < Rounding)
            break;
        }
        const Complex phase = std::exp(Complex(0.0, M_PI * (nu + 0.5)));
        return (s1 + std::exp(-2.0 * z) * phase * s2) / std::sqrt(2.0 * M_PI * z);
      }

    protected:
      Real parabola(Real r) const override
      {
        return 2.0 * (1.0 - r * r / (m_radius * m_radius));
      }

      Real parabolaSlope(Real r) const override
      {
        return -4.0 * r / (m_radius * m_radius);
      }

      Real meanProfile(Real r) const override
      {
        if (m_meanR.empty())
          return parabola(r);
        const auto it = std::upper_bound(m_meanR.begin(), m_meanR.end(), r);
        const std::size_t j = std::min<std::size_t>(
          std::max<std::ptrdiff_t>(it - m_meanR.begin(), 1), m_meanR.size() - 1);
        const Real w = (r - m_meanR[j - 1]) / (m_meanR[j] - m_meanR[j - 1]);
        return (1.0 - w) * m_meanPhi[j - 1] + w * m_meanPhi[j];
      }

      Complex profile(Complex k, Real r) const override
      {
        // I_0(kr)/I_0(kR) = e^{k(r - R)} Ihat_0(kr)/Ihat_0(kR), Ihat = e^{-z} I:
        // nothing overflows at a high Womersley number (Re k > 0, r <= R).
        const Complex kR = k * m_radius;
        const Complex i0R = besselIScaled(0, kR);
        const Complex ratio =
          std::exp(k * (r - m_radius)) * besselIScaled(0, k * r) / i0R;
        const Complex i1Ratio = besselIScaled(1, kR) / i0R;
        return (1.0 - ratio) / (1.0 - 2.0 * i1Ratio / kR);
      }

      Complex slope(Complex k, Real r) const override
      {
        const Complex kR = k * m_radius;
        const Complex i0R = besselIScaled(0, kR);
        const Complex ratio =
          std::exp(k * (r - m_radius)) * besselIScaled(1, k * r) / i0R;
        return -k * ratio / (1.0 - 2.0 * besselIScaled(1, kR) / i0R / kR);
      }

    private:
      std::vector<Real> m_meanR; ///< Distances of the table of the mean flow.
      std::vector<Real> m_meanPhi; ///< Velocities of that table.
  };
}

#endif
