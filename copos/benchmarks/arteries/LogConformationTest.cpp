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
 * It needs Eigen and Boost only:
 *   g++ -std=c++20 -O2 -I/usr/include/eigen3 -Icopos/include \
 *     copos/benchmarks/arteries/LogConformationTest.cpp -o t && ./t
 */
#include <cstdio>
#include <random>

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/eigen.hpp>

#include "Copos/Flow/LogConformation.h"

namespace
{
  using namespace Rodin::Examples::ViscoelasticFluids;
  using Mp = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<60>,
    boost::multiprecision::et_off>;
  using MatrixMp = Eigen::Matrix<Mp, 3, 3>;

  /// @brief The definitions, in 60 digits.
  struct Reference
  {
      MatrixMp R, F;
      Eigen::Matrix<Mp, 3, 1> l;

      explicit Reference(const MatrixMp& psi)
      {
        const Eigen::SelfAdjointEigenSolver<MatrixMp> eig(psi);
        R = eig.eigenvectors();
        l = eig.eigenvalues();
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j)
          {
            const Mp d = l(i) - l(j);
            F(i, j) = abs(d) < Mp("1e-28") ? Mp(exp((l(i) + l(j)) / 2))
                                           : Mp((exp(l(i)) - exp(l(j))) / d);
          }
      }

      MatrixMp function(int sign) const
      {
        MatrixMp D = MatrixMp::Zero();
        for (int i = 0; i < 3; ++i)
          D(i, i) = exp(sign * l(i));
        return R * D * R.transpose();
      }

      MatrixMp dexp(const MatrixMp& H) const
      {
        return R * F.cwiseProduct(R.transpose() * H * R) * R.transpose();
      }

      MatrixMp map(const MatrixMp& L, const LogModel& m) const
      {
        const MatrixMp E = function(1);
        const MatrixMp H = L * E + E * L.transpose() - Mp(m.c) / 2 * (L + L.transpose());
        const Mp f = 1 + Mp(m.epsilon) * (Mp(m.lambda) / Mp(m.lambda0)) * (E.trace() - 3);
        const MatrixMp X = (R.transpose() * H * R).cwiseQuotient(F);
        return -R * X * R.transpose() +
          f / Mp(m.lambda) * (MatrixMp::Identity() - function(-1));
      }
  };

  double error(const Eigen::Matrix3d& a, const MatrixMp& b)
  {
    const Mp scale = b.norm();
    return static_cast<double>((a.cast<Mp>() - b).norm() / (scale > 0 ? scale : Mp(1)));
  }
}

int main()
{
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
  // (lambda, lambda0, epsilon): sPTT blood, Oldroyd-B, and lambda0 != lambda.
  const std::array<Eigen::Vector3d, 3> models{Eigen::Vector3d(0.114, 0.114, 0.5),
    Eigen::Vector3d(0.114, 0.114, 0.0), Eigen::Vector3d(0.1, 0.03, 0.2)};
  // Shear rate of a stenosis throat (1/s).
  constexpr double GradientScale = 1.0e3;
  constexpr int Samples = 4;
  constexpr double Tolerance = 1.0e-9;

  int failures = 0;
  std::printf("%-22s %-20s %9s %9s %9s %9s %9s\n", "eigenvalues of psi",
    "lambda lambda0 eps", "N", "dN/dpsi", "dN/dL", "D2exp", "r(Newton)");
  for (const auto& model : models)
    for (const auto& l : spectra)
    {
      const LogModel m{model(0), model(1), model(2), 2.0 * (1.0 - model(1) / model(0))};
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
        eN = std::max(eN, error(d.N, Reference(P).map(G, m)));

        const Eigen::Matrix3d H = random();
        const Eigen::Matrix3d A = 0.5 * (H + H.transpose());
        for (int q = 0; q < 6; ++q)
        {
          const MatrixMp D = h * B[q].cast<Mp>();
          const Reference plus(P + D), minus(P - D);
          eJ = std::max(eJ, error(d.JN[q], (plus.map(G, m) - minus.map(G, m)) / (2 * h)));
          eD = std::max(eD,
            error(d2(d2.rotate(B[q]), d2.rotate(A)),
              (plus.dexp(A.cast<Mp>()) - minus.dexp(A.cast<Mp>())) / (2 * h)));
        }
        Eigen::Matrix3d linear = Eigen::Matrix3d::Zero();
        for (int a = 0; a < 3; ++a)
          for (int b = 0; b < 3; ++b)
          {
            MatrixMp U = MatrixMp::Zero();
            U(a, b) = 1;
            const Reference r(P);
            eQ = std::max(eQ, error(d.Q[a][b], r.map(U, m) - r.map(MatrixMp::Zero(), m)));
            linear += L(a, b) * d.Q[a][b];
          }
        // N(psi, L) - N(psi, 0) = sum_ab L_ab Q_ab, the identity the known part
        // of the Newton system rests on.
        const Eigen::Matrix3d rest = logNonlinearMap(e, psi, Eigen::Matrix3d::Zero(), m);
        eR = std::max(eR, (d.N - rest - linear).norm() / std::max(d.N.norm(), 1.0e-300));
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
  std::printf("%s\n",
    failures ? "LogConformation: FAILED" : "LogConformation: all derivatives agree");
  return failures ? 1 : 0;
}
