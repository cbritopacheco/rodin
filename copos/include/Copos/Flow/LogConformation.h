/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LogConformation.h
 * @brief The pointwise algebra of the log-conformation equation and its exact
 *        derivatives, free of meshes and forms so that it is tested on its own
 *        (copos/benchmarks/arteries/LogConformationTest.cpp).
 *
 * With E = exp(psi), L = grad u (L_ij = d u_i/d x_j), S and W its symmetric
 * and skew parts, the psi equation d_t psi + (u.grad) psi + N(psi, L) = 0 has
 *
 *   N = -Dexp^{-1}[L E + E L^T - c S] + (f/lambda)(I - exp(-psi)),
 *   c = 2 (1 - lambda0/lambda),  f = 1 + epsilon (lambda/lambda0)(tr E - 3).
 *
 * In the eigenbasis of psi, with eigenvalues l_i, the first term is
 *
 *   Dexp^{-1}[L E + E L^T] = W psi - psi W + h o S,
 *   (h o S)_ij = h(l_i - l_j) S_ij,  h(x) = x coth(x/2),
 *
 * the decomposition of Fattal and Kupferman (2004) in closed form. No
 * exponential of psi appears in it: |h'| <= 1, so N and its derivatives keep
 * their accuracy at any spread of the eigenvalues, where forming L E + E L^T
 * and applying Dexp^{-1} loses a factor exp(l_max - l_min).
 *
 * Derivatives in psi of a map (phi o S)_ij = phi(l_i, l_j) S_ij (phi
 * symmetric) are the double operator integrals of Daleckii and Krein,
 *
 *   d(phi o S)[H]_ij = sum_k ( phi[l_i, l_k; l_j] H_ik S_kj
 *                            + phi[l_j, l_k; l_i] S_ik H_kj ),
 *
 * phi[x, x'; y] the divided difference of phi(., y) at x, x'.
 *
 * Plane and axisymmetric flows are the block-diagonal case, psi = diag(P, t)
 * and L = diag(G, L_t): P and G act in the plane, t is the hoop component, and
 * L_t = u_r/r. In the plane t = L_t = 0, and tr E - 3 = tr exp(P) - 2. Every
 * map above keeps the blocks, so PlanarLogPoint reads them from the 3x3 kernel.
 * The hoop equation is split as
 *
 *   N_t = a(t) L_t + g(P, t),  a = c e^{-t} - 2,  g = (f/lambda)(1 - e^{-t}),
 *
 * because its form is weighted by r, and r L_t = u_r needs no division by r.
 */
#ifndef COPOS_FLOW_LOGCONFORMATION_H
#define COPOS_FLOW_LOGCONFORMATION_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include <Eigen/Dense>

namespace Copos::Flow
{
  /// @brief E_0..2 = e_i e_i; E_3 = e_x e_y + e_y e_x, E_4 = e_x e_z + e_z
  ///        e_x, E_5 = e_y e_z + e_z e_y.
  inline const std::array<Eigen::Matrix3d, 6>& voigtBasisEigen()
  {
    static const std::array<Eigen::Matrix3d, 6> B = [] {
      std::array<Eigen::Matrix3d, 6> b;
      for (auto& m : b)
        m.setZero();
      b[0](0, 0) = 1;
      b[1](1, 1) = 1;
      b[2](2, 2) = 1;
      b[3](0, 1) = b[3](1, 0) = 1;
      b[4](0, 2) = b[4](2, 0) = 1;
      b[5](1, 2) = b[5](2, 1) = 1;
      return b;
    }();
    return B;
  }

  /// @brief The constants of the psi equation.
  struct LogModel
  {
      double lambda = 0.0;
      double lambda0 = 0.0;
      double epsilon = 0.0;   ///< sPTT
      double c = 0.0;         ///< 2 (1 - lambda0/lambda), on eps(u)

    /// @brief Exp form (Config::formulation "exp"): the BDF history of the
    ///        conformation, E_hist = bdfA exp(psi^n) + bdfB exp(psi^{n-1}),
    ///        and the mass step, d/dt E ~ (E - E_hist)/dtM.
      double bdfA = 1.0;
      double bdfB = 0.0;
      double dtM = 1.0;
  };

  /// @brief Second divided difference exp[x, y, z], symmetric.
  inline double expDividedDifference(double x, double y, double z)
  {
    // Sorted, x <= y <= z.
    if (x > y)
      std::swap(x, y);
    if (y > z)
      std::swap(y, z);
    if (x > y)
      std::swap(x, y);
    const double a = y - x, b = z - x;
    // Below this spread the difference quotient of the two first differences
    // loses digits; the series sum_n h_n(0, a, b)/(n + 2)! then reaches
    // roundoff within SeriesTerms terms (0.5^14/16! ~ 3e-18).
    constexpr double SeriesSpread = 0.5;
    constexpr int SeriesTerms = 14;
    if (b < SeriesSpread)
    {
      // h_n(0, a, b) = b h_{n-1} + a^n, the complete homogeneous polynomials.
      double h = 1.0, power = 1.0, factorial = 0.5, sum = 0.5;
      for (int n = 1; n <= SeriesTerms; ++n)
      {
        power *= a;
        h = b * h + power;
        factorial /= n + 2;
        sum += factorial * h;
      }
      return std::exp(x) * sum;
    }
    const auto first = [](double p, double q) {
      const double d = q - p;
      return d == 0.0 ? std::exp(p) : std::exp(p) * std::expm1(d) / d;
    };
    return (first(y, z) - first(x, y)) / b;
  }

  /// @brief h(x) = x coth(x/2), h(0) = 2.
  inline double logStretch(double x)
  {
    // h = 2 + x^2/6 + O(x^4/360): exact to roundoff below this argument.
    constexpr double Small = 1.0e-4;
    if (std::abs(x) < Small)
      return 2.0 + x * x / 6.0;
    return x / std::tanh(0.5 * x);
  }

  /// @brief h[x, y] = (h(x) - h(y))/(x - y), h as in logStretch.
  inline double logStretchDividedDifference(double x, double y)
  {
    const double d = x - y;
    // Separated arguments: the plain quotient loses no digits.
    constexpr double Separated = 0.5;
    if (std::abs(d) > Separated)
      return (logStretch(x) - logStretch(y)) / d;
    // Both small: h(x) = sum_n 2 B_2n x^2n/(2n)!, of radius 2 pi; at |x| <= 1
    // the terms fall by 1/(4 pi^2), so ten of them reach roundoff.
    constexpr double SeriesRadius = 1.0;
    if (std::max(std::abs(x), std::abs(y)) <= SeriesRadius)
    {
      constexpr std::array<double, 10> C{1.0 / 6.0, -1.0 / 360.0, 1.0 / 15120.0,
        -1.0 / 604800.0, 1.0 / 23950080.0, -691.0 / 653837184000.0, 1.0 / 37362124800.0,
        -3617.0 / 5335311421440000.0, 43867.0 / 2554547108585472000.0,
        -174611.0 / 401428831349145600000.0};
      // (x^2n - y^2n)/(x - y) = (x + y) sum_{i < n} x^2i y^2(n-1-i).
      const double x2 = x * x, y2 = y * y;
      double g = 1.0, power = 1.0, sum = C[0];
      for (std::size_t n = 1; n < C.size(); ++n)
      {
        power *= x2;
        g = y2 * g + power;
        sum += C[n] * g;
      }
      return (x + y) * sum;
    }
    // Close and away from zero, hence of the same sign: coth a - coth b =
    // -sinh(a - b)/(sinh a sinh b), and sinh(d/2)/d -> 1/2. The product of
    // the sinh is written with the exponentials taken out.
    const double ax = 0.5 * std::abs(x), ay = 0.5 * std::abs(y);
    const double sinhs = 0.25 * std::expm1(-2.0 * ax) * std::expm1(-2.0 * ay);
    const double ratio = d == 0.0 ? 0.5 : std::sinh(0.5 * d) / d;
    return 1.0 / std::tanh(0.5 * x) - y * ratio * std::exp(-ax - ay) / sinhs;
  }

  /// @brief Eigen-decomposition of a symmetric 3x3 psi, with exp, Dexp,
  ///        Dexp^{-1} and D2exp by Daleckii-Krein: in the eigenbasis R, R^T
  ///        Dexp[H] R = F o (R^T H R), F_ij = (e^li - e^lj)/(li - lj), F_ii =
  ///        e^li; F > 0, so Dexp^{-1} needs no special case for equal
  ///        eigenvalues.
  struct LogEig
  {
      Eigen::Matrix3d R;
      Eigen::Vector3d l;
      Eigen::Matrix3d F;

      Eigen::Matrix3d exp() const
      {
        return R * l.array().exp().matrix().asDiagonal() * R.transpose();
      }

      Eigen::Matrix3d expMinus() const
      {
        return R * (-l).array().exp().matrix().asDiagonal() * R.transpose();
      }

      Eigen::Matrix3d dexp(const Eigen::Matrix3d& H) const
      {
        return R * F.cwiseProduct(R.transpose() * H * R) * R.transpose();
      }

      Eigen::Matrix3d dexpInverse(const Eigen::Matrix3d& H) const
      {
        return R * (R.transpose() * H * R).cwiseQuotient(F) * R.transpose();
      }
  };

  inline LogEig logEig(const Eigen::Matrix3d& psi)
  {
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(psi);
    LogEig out;
    out.R = eig.eigenvectors();
    out.l = eig.eigenvalues();
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
      {
        const double ei = std::exp(out.l(i)), d = out.l(j) - out.l(i);
        out.F(i, j) = (i == j)
          ? ei
          : (std::abs(d) > 1e-12 ? ei * std::expm1(d) / d : ei * (1.0 + 0.5 * d));
      }
    return out;
  }

  /// @brief D2exp_psi[A, B] = d/dt Dexp_{psi + t A}[B] at t = 0, for symmetric
  ///        A, B: in the eigenbasis, sum_k exp[li, lk, lj] (A_ik B_kj + B_ik A_kj).
  class LogSecondDerivative
  {
    public:
      explicit LogSecondDerivative(const LogEig& e)
        : m_e(e)
      {
        for (int i = 0; i < 3; ++i)
          for (int k = i; k < 3; ++k)
            for (int j = k; j < 3; ++j)
            {
              const double v = expDividedDifference(e.l(i), e.l(k), e.l(j));
              m_g[i][k][j] = m_g[i][j][k] = m_g[k][i][j] = v;
              m_g[k][j][i] = m_g[j][i][k] = m_g[j][k][i] = v;
            }
      }

      /// @brief An argument in the eigenbasis, for operator().
      Eigen::Matrix3d rotate(const Eigen::Matrix3d& A) const
      {
        return m_e.R.transpose() * A * m_e.R;
      }

      /// @brief D2exp[A, B] from the rotated arguments, in the original basis.
      Eigen::Matrix3d operator()(const Eigen::Matrix3d& a, const Eigen::Matrix3d& b) const
      {
        Eigen::Matrix3d out;
        for (int i = 0; i < 3; ++i)
          for (int j = i; j < 3; ++j)
          {
            double v = 0.0;
            for (int k = 0; k < 3; ++k)
              v += m_g[i][k][j] * (a(i, k) * b(k, j) + b(i, k) * a(k, j));
            out(i, j) = out(j, i) = v;
          }
        return m_e.R * out * m_e.R.transpose();
      }

      /// @brief exp[li, lk, lj].
      double coefficient(int i, int k, int j) const
      {
        return m_g[i][k][j];
      }

    private:
      const LogEig& m_e;
      double m_g[3][3][3];
  };

  /// @brief The PTT factor f(tr exp(psi)).
  inline double logPTTFactor(const LogModel& m, double traceExp)
  {
    return 1.0 + m.epsilon * (m.lambda / m.lambda0) * (traceExp - 3.0);
  }

  /// @brief N(psi, L), from the eigen-decomposition of psi.
  inline Eigen::Matrix3d logNonlinearMap(const LogEig& e, const Eigen::Matrix3d& psi,
    const Eigen::Matrix3d& L, const LogModel& m)
  {
    const Eigen::Matrix3d S = 0.5 * (L + L.transpose());
    const Eigen::Matrix3d W = L - S;
    Eigen::Matrix3d x = e.R.transpose() * S * e.R;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        x(i, j) *= m.c / e.F(i, j) - logStretch(e.l(i) - e.l(j));
    const double f = logPTTFactor(m, e.l.array().exp().sum());
    for (int i = 0; i < 3; ++i)
      x(i, i) -= (f / m.lambda) * std::expm1(-e.l(i));
    return psi * W - W * psi + e.R * x * e.R.transpose();
  }

  /// @brief N and its exact derivatives: JN[m] = dN/dpsi_m along E_m, m =
  ///        0..5, and Q[a][b] = dN/dL_ab (N is linear in L).
  struct LogDerivatives
  {
      Eigen::Matrix3d N;
      std::array<Eigen::Matrix3d, 6> JN;
      std::array<std::array<Eigen::Matrix3d, 3>, 3> Q;
  };

  inline LogDerivatives logDerivatives(const LogEig& e, const Eigen::Matrix3d& psi,
    const Eigen::Matrix3d& L, const LogModel& m)
  {
    const auto& B = voigtBasisEigen();
    const Eigen::Matrix3d S = 0.5 * (L + L.transpose());
    const Eigen::Matrix3d W = L - S;
    const Eigen::Matrix3d s = e.R.transpose() * S * e.R;
    const Eigen::Vector3d ex = e.l.array().exp();
    const double ptt = m.epsilon * (m.lambda / m.lambda0);
    const double f = logPTTFactor(m, ex.sum());

    // phi(x, y) = c/exp[x, y] - h(x - y), and its divided differences g[i][k][j]
    // = phi[l_i, l_k; l_j]; that of 1/exp[., y] is -exp[x, x', y]/(exp[x, y]
    // exp[x', y]).
    Eigen::Matrix3d phi, relax;
    double g[3][3][3];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
      {
        phi(i, j) = m.c / e.F(i, j) - logStretch(e.l(i) - e.l(j));
        // D(-exp(-psi)): exp[-l_i, -l_j] = exp[l_i, l_j] e^{-l_i - l_j}.
        relax(i, j) = (f / m.lambda) * e.F(i, j) / (ex(i) * ex(j));
        for (int k = 0; k < 3; ++k)
          g[i][k][j] = -logStretchDividedDifference(e.l(i) - e.l(j), e.l(k) - e.l(j));
      }
    if (m.c != 0.0)
    {
      const LogSecondDerivative d2(e);
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          for (int k = 0; k < 3; ++k)
            g[i][k][j] -= m.c * d2.coefficient(i, k, j) / (e.F(i, j) * e.F(k, j));
    }

    LogDerivatives out;
    out.N = logNonlinearMap(e, psi, L, m);
    std::array<Eigen::Matrix3d, 6> G;   // R (phi o R^T E_m R) R^T
    for (std::size_t q = 0; q < 6; ++q)
    {
      const Eigen::Matrix3d H = e.R.transpose() * B[q] * e.R;
      G[q] = e.R * phi.cwiseProduct(H) * e.R.transpose();
      Eigen::Matrix3d x = relax.cwiseProduct(H);
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          for (int k = 0; k < 3; ++k)
          {
            const double t = g[i][k][j] * H(i, k) * s(k, j);
            x(i, j) += t;
            x(j, i) += t;
          }
      // (df/lambda)(I - exp(-psi)), df = ptt tr(E E_m).
      const double df = ptt * ex.dot(H.diagonal());
      for (int i = 0; i < 3; ++i)
        x(i, i) -= (df / m.lambda) * std::expm1(-e.l(i));
      out.JN[q] = B[q] * W - W * B[q] + e.R * x * e.R.transpose();
    }
    // Voigt index of (a, b).
    constexpr std::size_t V[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
      {
        out.Q[a][b] = (a == b ? 1.0 : 0.5) * G[V[a][b]];
        if (a == b)
          continue;
        // psi K - K psi, K = (e_a e_b^T - e_b e_a^T)/2.
        Eigen::Matrix3d K = Eigen::Matrix3d::Zero();
        K(a, b) = 0.5;
        K(b, a) = -0.5;
        out.Q[a][b] += psi * K - K * psi;
      }
    return out;
  }

  /// @brief diag(P, t).
  inline Eigen::Matrix3d planarTensor(const Eigen::Matrix2d& P, double t = 0.0)
  {
    Eigen::Matrix3d out = Eigen::Matrix3d::Zero();
    out.topLeftCorner<2, 2>() = P;
    out(2, 2) = t;
    return out;
  }

  /// @brief exp(P) for a symmetric 2x2 P.
  inline Eigen::Matrix2d planarExp(const Eigen::Matrix2d& P)
  {
    return logEig(planarTensor(P)).exp().topLeftCorner<2, 2>();
  }

  /**
   * @brief What the forms of a plane or axisymmetric flow read at one point,
   * P in Voigt order (xx, xy, yy). Each part is set by its function.
   */
  struct PlanarLogPoint
  {
      /// @brief Position of (xx, xy, yy) in voigtBasisEigen().
      static constexpr std::array<std::size_t, 3> Voigt{0, 3, 1};

      /// @brief Position of the hoop component in voigtBasisEigen().
      static constexpr std::size_t Hoop = 2;

      // Hoop scalars, setHoop: t, e^t, a and a'.
      double psiT = 0.0;
      double expT = 1.0;
      double a = 0.0;
      double da = 0.0;

      // setDexp: exp(P) and Dexp_P[E_j].
      Eigen::Matrix2d exp;
      std::array<Eigen::Matrix2d, 3> D;

      // setNewton: N_P and its derivatives in P_j, t and G_ab; g and its
      // derivatives in P_j and t.
      Eigen::Matrix2d N;
      std::array<Eigen::Matrix2d, 3> JN;
      Eigen::Matrix2d JNT;
      std::array<std::array<Eigen::Matrix2d, 2>, 2> Q;
      double g = 0.0;
      double gT = 0.0;
      std::array<double, 3> gP;

      /**
       * @brief setD2: V_m = sum_j D2exp_P[d_j P, E_m] e_j, the derivative of
       * div exp(P) = sum_j Dexp_P[d_j P] e_j in P_m beyond the one
       * carried by d_j P; Vk = sum_m V_m P_m.
       */
      std::array<Eigen::Vector2d, 3> V;
      Eigen::Vector2d Vk;

      void setHoop(double t, const LogModel& m)
      {
        psiT = t;
        expT = std::exp(t);
        a = m.c / expT - 2.0;
        da = -m.c / expT;
      }

      /// @param[in] e logEig(diag(P, t)).
      void setDexp(const LogEig& e)
      {
        const auto& B = voigtBasisEigen();
        exp = e.exp().topLeftCorner<2, 2>();
        for (std::size_t j = 0; j < 3; ++j)
          D[j] = e.dexp(B[Voigt[j]]).topLeftCorner<2, 2>();
      }

      void setNewton(const LogEig& e, const Eigen::Matrix3d& psi, const Eigen::Matrix2d& G,
        const LogModel& m)
      {
        const LogDerivatives d = logDerivatives(e, psi, planarTensor(G), m);
        N = d.N.topLeftCorner<2, 2>();
        g = d.N(2, 2);
        for (std::size_t j = 0; j < 3; ++j)
        {
          JN[j] = d.JN[Voigt[j]].topLeftCorner<2, 2>();
          gP[j] = d.JN[Voigt[j]](2, 2);
        }
        JNT = d.JN[Hoop].topLeftCorner<2, 2>();
        gT = d.JN[Hoop](2, 2);
        for (std::size_t i = 0; i < 2; ++i)
        {
          for (std::size_t j = 0; j < 2; ++j)
            Q[i][j] = d.Q[i][j].topLeftCorner<2, 2>();
        }
      }

      /// @param[in] dP The derivatives d_x P and d_y P.
      void setD2(const LogEig& e, const Eigen::Matrix2d& P,
        const std::array<Eigen::Matrix2d, 2>& dP)
      {
        const LogSecondDerivative d2(e);
        const std::array<Eigen::Matrix3d, 2> x{
          d2.rotate(planarTensor(dP[0])), d2.rotate(planarTensor(dP[1]))};
        const std::array<double, 3> p{P(0, 0), P(0, 1), P(1, 1)};
        Vk.setZero();
        for (std::size_t m = 0; m < 3; ++m)
        {
          const Eigen::Matrix3d y = d2.rotate(voigtBasisEigen()[Voigt[m]]);
          V[m] = d2(x[0], y).col(0).head<2>() + d2(x[1], y).col(1).head<2>();
          Vk += p[m] * V[m];
        }
      }
  };
}

#endif
