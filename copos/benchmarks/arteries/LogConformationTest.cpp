/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LogConformationTest.cpp
 * @brief The derivatives of LogConformation.h against central differences of
 *        the definitions in 60-digit arithmetic.
 *
 * The reference uses the definitions, N = -Dexp^{-1}[L E + E L^T - c eps] +
 * (f/lambda)(I - exp(-psi)) and Dexp by Daleckii-Krein, never the closed forms
 * under test. In 60 digits the difference step 1e-20 leaves a truncation error
 * of 1e-40, so the printed errors are those of the double kernel.
 *
 * The second table is the block-diagonal case of plane (t = 0) and axisymmetric
 * flows, PlanarLogPoint, against the 2x2 definitions of the in-plane block and
 * the scalar equation of the hoop component t.
 *
 * The control differentiates the definitions in double precision with step
 * 1e-6, as the plane and axisymmetric solvers did. At spread eigenvalues
 * L E + E L^T loses exp(l_max - l_min), so without the PTT factor, whose growth
 * hides the loss in a relative error, it must miss the derivative by far.
 *
 * An error that is not a number fails its row, and the last check proves it with
 * a derivative that holds one.
 *
 * It needs Eigen and Boost only:
 *   g++ -std=c++20 -O2 -I/usr/include/eigen3 -Icopos/include \
 *     copos/benchmarks/arteries/LogConformationTest.cpp -o t && ./t
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/eigen.hpp>

#include "Copos/Flow/LogConformation.h"

namespace
{
  using namespace Copos::Flow;
  using Mp = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<60>,
    boost::multiprecision::et_off>;

  /// @brief The definitions for a D x D psi, in the arithmetic of Scalar.
  template <int D, class Scalar = Mp>
  struct Reference
  {
    using Matrix = Eigen::Matrix<Scalar, D, D>;

    Matrix R, F;
    Eigen::Matrix<Scalar, D, 1> l;

    explicit Reference(const Matrix& psi)
    {
      const Eigen::SelfAdjointEigenSolver<Matrix> eig(psi);
      R = eig.eigenvectors();
      l = eig.eigenvalues();
      for (int i = 0; i < D; ++i)
      {
        for (int j = 0; j < D; ++j)
        {
          using std::abs, std::exp, std::expm1;
          const Scalar d = l(i) - l(j);
          F(i, j) =
            exp(l(j)) * (abs(d) < Scalar(1e-28) ? Scalar(1) : Scalar(expm1(d) / d));
        }
      }
    }

    Matrix function(int sign) const
    {
      using std::exp;
      Matrix E = Matrix::Zero();
      for (int i = 0; i < D; ++i)
        E(i, i) = exp(sign * l(i));
      return R * E * R.transpose();
    }

    Matrix dexp(const Matrix& H) const
    {
      return R * F.cwiseProduct(R.transpose() * H * R) * R.transpose();
    }

    /// @param[in] rest tr E - I over the directions left out of a D x D psi.
    Scalar ptt(const LogModel& m, const Scalar& rest) const
    {
      return 1 +
        Scalar(m.epsilon) * (Scalar(m.lambda) / Scalar(m.lambda0)) *
        (function(1).trace() - D + rest);
    }

    Matrix map(const Matrix& L, const LogModel& m, const Scalar& rest = 0) const
    {
      const Matrix E = function(1);
      const Matrix H =
        L * E + E * L.transpose() - Scalar(m.c) / 2 * (L + L.transpose());
      const Matrix X = (R.transpose() * H * R).cwiseQuotient(F);
      return -R * X * R.transpose() +
        ptt(m, rest) / Scalar(m.lambda) * (Matrix::Identity() - function(-1));
    }
  };

  template <int D>
  double error(const Eigen::Matrix<double, D, D>& a, const Eigen::Matrix<Mp, D, D>& b)
  {
    const Mp scale = b.norm();
    return static_cast<double>(
      (a.template cast<Mp>() - b).norm() / (scale > 0 ? scale : Mp(1)));
  }

  /**
   * @brief The larger of two errors, or the one that is not a number, which
   * std::max(a, b) loses when it is b.
   */
  double largest(double a, double b)
  {
    return a > b || std::isnan(a) ? a : b;
  }

  /// @brief Error of a scalar whose terms are of size `scale`.
  double error(double a, const Mp& b, double scale)
  {
    return static_cast<double>(abs(Mp(a) - b) / std::max(Mp(abs(b)), Mp(scale)));
  }

  // (lambda, lambda0, epsilon): sPTT blood, Oldroyd-B, and lambda0 != lambda.
  const std::array<Eigen::Vector3d, 3> Models{Eigen::Vector3d(0.114, 0.114, 0.5),
    Eigen::Vector3d(0.114, 0.114, 0.0), Eigen::Vector3d(0.1, 0.03, 0.2)};

  // Shear rate of a stenosis throat (1/s).
  constexpr double GradientScale = 1.0e3;
  constexpr int Samples = 4;
  constexpr double Tolerance = 1.0e-9;

  LogModel makeModel(const Eigen::Vector3d& v)
  {
    return LogModel{v(0), v(1), v(2), 2.0 * (1.0 - v(1) / v(0))};
  }

  int testTensor();
  int testPlanar();
  int testNotANumber();
}

int main()
{
  const int failures = testTensor() + testPlanar() + testNotANumber();
  std::printf("%s\n",
    failures ? "LogConformation: FAILED" : "LogConformation: all derivatives agree");
  return failures ? 1 : 0;
}

namespace
{
  /**
   * @brief A derivative that is not a number must fail, whatever its place among
   * the errors of a row.
   */
  int testNotANumber()
  {
    Eigen::Matrix2d derivative = Eigen::Matrix2d::Identity();
    derivative(1, 0) = std::numeric_limits<double>::quiet_NaN();
    const double lost = error<2>(derivative, Eigen::Matrix<Mp, 2, 2>::Identity());
    const bool ok =
      !(largest(0.0, lost) < Tolerance) && !(largest(lost, 0.0) < Tolerance);
    std::printf(
      "\nA derivative that is not a number %s\n", ok ? "fails" : "passes: FAIL");
    return ok ? 0 : 1;
  }

  int testTensor()
  {
    using MatrixMp = Eigen::Matrix<Mp, 3, 3>;
    std::mt19937 generator(1);
    std::normal_distribution<double> normal;
    const auto random = [&] {
      Eigen::Matrix3d m;
      for (int i = 0; i < 9; ++i)
        m(i) = normal(generator);
      return m;
    };
    const auto& B = voigtBasisEigen();
    const Mp h("1e-20");

    // Eigenvalues of psi: rest, equal and nearly equal pairs, the ranges seen in
    // S75 (psi_max 9.9, psi_min -6.6) and beyond.
    const std::array<Eigen::Vector3d, 9> spectra{Eigen::Vector3d(0, 0, 0),
      Eigen::Vector3d(1e-9, 0, -1e-9), Eigen::Vector3d(0.3, 0.1, -0.2),
      Eigen::Vector3d(2, 2, -1), Eigen::Vector3d(2, 2 + 1e-7, -1),
      Eigen::Vector3d(4, 0, -3), Eigen::Vector3d(10, -2, -6.6),
      Eigen::Vector3d(15, -6, -12), Eigen::Vector3d(27, -9, -9.3)};

    int failures = 0;
    std::printf("%-22s %-20s %9s %9s %9s %9s %9s\n", "eigenvalues of psi",
      "lambda lambda0 eps", "N", "dN/dpsi", "dN/dL", "D2exp", "r(Newton)");
    for (const auto& model : Models)
    {
      for (const auto& l : spectra)
      {
        const LogModel m = makeModel(model);
        double eN = 0.0, eJ = 0.0, eQ = 0.0, eD = 0.0, eR = 0.0;
        for (int sample = 0; sample < Samples; ++sample)
        {
          const Eigen::Matrix3d O =
            Eigen::HouseholderQR<Eigen::Matrix3d>(random()).householderQ();
          Eigen::Matrix3d psi = O * l.asDiagonal() * O.transpose();
          psi = 0.5 * (psi + psi.transpose()).eval();
          const Eigen::Matrix3d L = GradientScale * random();
          const MatrixMp P = psi.cast<Mp>(), G = L.cast<Mp>();

          const LogEig e = logEig(psi);
          const LogDerivatives d = logDerivatives(e, psi, L, m);
          const LogSecondDerivative d2(e);
          eN = largest(eN, error<3>(d.N, Reference<3>(P).map(G, m)));

          const Eigen::Matrix3d H = random();
          const Eigen::Matrix3d A = 0.5 * (H + H.transpose());
          for (int q = 0; q < 6; ++q)
          {
            const MatrixMp D = h * B[q].cast<Mp>();
            const Reference<3> plus(P + D), minus(P - D);
            eJ = largest(
              eJ, error<3>(d.JN[q], (plus.map(G, m) - minus.map(G, m)) / (2 * h)));
            eD = largest(eD,
              error<3>(d2(d2.rotate(B[q]), d2.rotate(A)),
                (plus.dexp(A.cast<Mp>()) - minus.dexp(A.cast<Mp>())) / (2 * h)));
          }
          Eigen::Matrix3d linear = Eigen::Matrix3d::Zero();
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
            {
              MatrixMp U = MatrixMp::Zero();
              U(a, b) = 1;
              const Reference<3> r(P);
              eQ = largest(
                eQ, error<3>(d.Q[a][b], r.map(U, m) - r.map(MatrixMp::Zero(), m)));
              linear += L(a, b) * d.Q[a][b];
            }
          }
          // N(psi, L) - N(psi, 0) = sum_ab L_ab Q_ab, the identity the known part
          // of the Newton system rests on.
          const Eigen::Matrix3d rest =
            logNonlinearMap(e, psi, Eigen::Matrix3d::Zero(), m);
          eR = largest(eR, (d.N - rest - linear).norm() / std::max(d.N.norm(), 1.0e-300));
        }
        // The relaxation of an eigenvalue l is e^{-l}: its conditioning in l is
        // that of the data, eps |l|, well inside Tolerance.
        const bool ok = eN < Tolerance && eJ < Tolerance && eQ < Tolerance &&
          eD < Tolerance && eR < Tolerance;
        failures += ok ? 0 : 1;
        std::printf(
          "(%5.3g,%5.3g,%5.3g)  %5.3g %5.3g %5.3g  %9.1e %9.1e %9.1e %9.1e %9.1e %s\n",
          l(0), l(1), l(2), model(0), model(1), model(2), eN, eJ, eQ, eD, eR,
          ok ? "" : "FAIL");
      }
    }
    return failures;
  }

  /**
   * @brief dN_P/dP_j as the solvers had it: the definitions in double
   * precision, central differences of step 1e-6 max(1, |psi|).
   */
  double differenceError(const Eigen::Matrix2d& P, double t, const Eigen::Matrix2d& G,
    const LogModel& m, int j, const Eigen::Matrix<Mp, 2, 2>& exact)
  {
    const Eigen::Matrix2d E =
      voigtBasisEigen()[PlanarLogPoint::Voigt[j]].topLeftCorner<2, 2>();
    const double h = 1.0e-6 * std::max({1.0, P.cwiseAbs().maxCoeff(), std::abs(t)});
    const auto N = [&](const Eigen::Matrix2d& x) {
      return Reference<2, double>(x).map(G, m, std::expm1(t));
    };
    const Eigen::Matrix2d J = (N(P + h * E) - N(P - h * E)) / (2.0 * h);
    return error<2>(J, exact);
  }

  int testPlanar()
  {
    std::mt19937 generator(2);
    std::normal_distribution<double> normal;
    const auto random = [&] {
      Eigen::Matrix2d m;
      for (int i = 0; i < 4; ++i)
        m(i) = normal(generator);
      return m;
    };
    const Mp h("1e-20");

    // Eigenvalues of P, and t: rest, a plane flow, t equal to one of them, and
    // the spreads of the first table.
    const std::array<Eigen::Vector3d, 7> spectra{Eigen::Vector3d(0, 0, 0),
      Eigen::Vector3d(0.3, -0.2, 0), Eigen::Vector3d(2, 2 + 1e-7, 2),
      Eigen::Vector3d(4, -3, 0), Eigen::Vector3d(10, -6.6, -2),
      Eigen::Vector3d(15, -12, -6), Eigen::Vector3d(27, -9.3, -9)};
    // From this spread the differences of the control must have lost all but a
    // few digits; at rest they keep eight.
    constexpr double Spread = 20.0;
    constexpr double Loss = 1.0e-3;

    int failures = 0;
    std::printf("\n%-22s %-20s %9s %9s %9s %9s %9s %9s\n", "eigenvalues of P; t",
      "lambda lambda0 eps", "N_P", "dN_P/dpsi", "dN_P/dG", "N_t", "V", "control");
    for (const auto& model : Models)
    {
      for (const auto& l : spectra)
      {
        const LogModel m = makeModel(model);
        double eN = 0.0, eJ = 0.0, eQ = 0.0, eT = 0.0, eV = 0.0, control = 0.0;
        for (int sample = 0; sample < Samples; ++sample)
        {
          using Matrix = Eigen::Matrix<Mp, 2, 2>;
          const Eigen::Matrix2d O =
            Eigen::HouseholderQR<Eigen::Matrix2d>(random()).householderQ();
          Eigen::Matrix2d P = O * l.head<2>().asDiagonal() * O.transpose();
          P = 0.5 * (P + P.transpose()).eval();
          const double t = l(2);
          const Eigen::Matrix2d G = GradientScale * random();
          std::array<Eigen::Matrix2d, 2> dP{random(), random()};
          for (auto& x : dP)
            x = 0.5 * (x + x.transpose()).eval();

          const Eigen::Matrix3d psi = planarTensor(P, t);
          const LogEig e = logEig(psi);
          PlanarLogPoint q;
          q.setHoop(t, m);
          q.setDexp(e);
          q.setNewton(e, psi, G, m);
          q.setD2(e, P, dP);

          // The equation of the hoop component, without the term in L_t.
          const Matrix p = P.cast<Mp>(), g = G.cast<Mp>();
          const auto rest = [](const Mp& s) { return Mp(exp(s) - 1); };
          const auto hoop = [&](const Matrix& x, const Mp& s) {
            return Mp(Reference<2>(x).ptt(m, rest(s)) / Mp(m.lambda) * (1 - exp(-s)));
          };
          const Mp T(t);
          const Reference<2> r(p);
          eN = largest(eN, error<2>(q.N, r.map(g, m, rest(T))));
          eN = largest(eN, error<2>(q.exp, r.function(1)));
          eJ = largest(eJ,
            error<2>(
              q.JNT, (r.map(g, m, rest(T + h)) - r.map(g, m, rest(T - h))) / (2 * h)));

          // N_t = -(2 L_t e^t - c L_t) e^{-t} + g. The factor a holds the
          // constant 2, and g and its derivatives are rates over lambda.
          const auto a = [&](
                           const Mp& s) { return Mp(-(2 * exp(s) - Mp(m.c)) * exp(-s)); };
          const double rate = 1.0 / m.lambda;
          eT = largest(eT, error(q.a, a(T), 2.0));
          eT = largest(eT, error(q.g, hoop(p, T), rate));
          eT = largest(eT, error(q.da, (a(T + h) - a(T - h)) / (2 * h), 2.0));
          eT =
            largest(eT, error(q.gT, (hoop(p, T + h) - hoop(p, T - h)) / (2 * h), rate));

          Eigen::Vector2d Vk = Eigen::Vector2d::Zero();
          for (int j = 0; j < 3; ++j)
          {
            const Matrix E = voigtBasisEigen()[PlanarLogPoint::Voigt[j]]
                               .topLeftCorner<2, 2>()
                               .cast<Mp>();
            const Reference<2> plus(p + h * E), minus(p - h * E);
            const Matrix JN =
              (plus.map(g, m, rest(T)) - minus.map(g, m, rest(T))) / (2 * h);
            eN = largest(eN, error<2>(q.D[j], r.dexp(E)));
            eJ = largest(eJ, error<2>(q.JN[j], JN));
            eT = largest(eT,
              error(q.gP[j], (hoop(p + h * E, T) - hoop(p - h * E, T)) / (2 * h), rate));
            Eigen::Matrix<Mp, 2, 1> V = Eigen::Matrix<Mp, 2, 1>::Zero();
            for (int k = 0; k < 2; ++k)
            {
              V += (plus.dexp(dP[k].cast<Mp>()) - minus.dexp(dP[k].cast<Mp>())).col(k) /
                (2 * h);
            }
            eV =
              largest(eV, static_cast<double>((q.V[j].cast<Mp>() - V).norm() / V.norm()));
            Vk += P(j == 2, j > 0) * q.V[j];
            control = largest(control, differenceError(P, t, G, m, j, JN));
          }
          eV = largest(eV, (q.Vk - Vk).norm() / std::max(Vk.norm(), 1.0));
          for (int i = 0; i < 2; ++i)
          {
            for (int j = 0; j < 2; ++j)
            {
              Matrix U = Matrix::Zero();
              U(i, j) = 1;
              eQ =
                largest(eQ, error<2>(q.Q[i][j], r.map(U, m) - r.map(Matrix::Zero(), m)));
            }
          }
        }
        const bool lossy = m.epsilon == 0.0 && std::abs(l(0) - l(1)) > Spread;
        const bool ok = eN < Tolerance && eJ < Tolerance && eQ < Tolerance &&
          eT < Tolerance && eV < Tolerance && (!lossy || control > Loss);
        failures += ok ? 0 : 1;
        std::printf("(%5.3g,%5.3g);%5.3g  %5.3g %5.3g %5.3g  %9.1e %9.1e %9.1e %9.1e "
                    "%9.1e %9.1e %s\n",
          l(0), l(1), l(2), model(0), model(1), model(2), eN, eJ, eQ, eT, eV, control,
          ok ? "" : "FAIL");
      }
    }
    return failures;
  }
}
