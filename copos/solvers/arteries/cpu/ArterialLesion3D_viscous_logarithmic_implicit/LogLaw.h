/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file LogLaw.h
 * @brief Coefficients of the log-conformation equations in space, at the points of
 *        quadrature. The plane counterpart is Copos/Flow/PlanarLogConformation.h.
 */
#ifndef COPOS_ARTERIALLESION3D_LOGLAW_H
#define COPOS_ARTERIALLESION3D_LOGLAW_H

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <memory>

#include "Copos/Flow/Combination.h"
#include "Copos/Flow/LogConformation.h"

#include "Fields.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using Copos::Flow::LogEig;
  using Copos::Flow::LogModel;

  /// @brief psi_m, with psi = sum_m psi_m E_m.
  inline std::array<Real, 6> getCoefficients(const Eigen::Matrix3d& psi)
  {
    return {psi(0, 0), psi(1, 1), psi(2, 2), psi(0, 1), psi(0, 2), psi(1, 2)};
  }

  /// @brief sum_m psi_m T_m: the value along psi of a linear map with values T_m.
  template <class Value>
  Value applyTo(const Eigen::Matrix3d& psi, const std::array<Value, 6>& T)
  {
    const std::array<Real, 6> c = getCoefficients(psi);
    Value sum = Value::Zero();
    for (size_t m = 0; m < 6; ++m)
      sum += c[m] * T[m];
    return sum;
  }

  /// @brief The same with one block of psi.
  inline Eigen::Matrix3d applyTo(
    const Eigen::Vector3d& psi, const std::array<Eigen::Matrix3d, 6>& T, Block block)
  {
    Eigen::Matrix3d sum = Eigen::Matrix3d::Zero();
    for (size_t c = 0; c < 3; ++c)
      sum += psi(c) * T[voigtIndex(block, c)];
    return sum;
  }

  /// @brief sum_j a_j T_j: with a velocity and the derivatives of a tensor, its advection.
  inline Eigen::Matrix3d contract(
    const Eigen::Vector3d& a, const std::array<Eigen::Matrix3d, 3>& T)
  {
    Eigen::Matrix3d sum = Eigen::Matrix3d::Zero();
    for (int j = 0; j < 3; ++j)
      sum += a(j) * T[j];
    return sum;
  }

  /// @brief T : E_m.
  inline Real pair(const Eigen::Matrix3d& T, size_t m)
  {
    switch (m)
    {
      case 3:
        return T(1, 0) + T(0, 1);
      case 4:
        return T(2, 0) + T(0, 2);
      case 5:
        return T(2, 1) + T(1, 2);
      default:
        return T(m, m);
    }
  }

  /**
   * @brief No-slip kinematics of the first layer of cells (Config::wallKinematics).
   *
   * At a no-slip wall grad u = a n^T with a . n = 0. The psi equation reads
   *
   *   L' = (1 - w) L + w (I - n n^T) L n n^T,
   *
   * with w the P1 function that is 1 at the nodes of the wall and n the normal of the
   * wall. L' is linear in L, so Newton stays exact.
   */
  struct WallKinematics
  {
      explicit WallKinematics(const ScalarSpace& space)
        : flag(space),
          normal{{ScalarField(space), ScalarField(space), ScalarField(space)}}
      {}

      ScalarField flag; ///< 1 at the nodes of the wall, 0 at the others.
      std::array<ScalarField, 3> normal; ///< Normal of the wall times an area.
  };

  /**
   * @brief The coefficients of the exp form at one point.
   *
   * With E = exp(psi) and k = lambda/(2 lambda0), the residual of the sigma equation over
   * 2 eta_p (Moreno et al. 2019, eq. 2.10) is
   *
   *   R = f (E - I)/(2 lambda0) - eps(u)
   *       + k [(E - E_hist)/dtM + (u.grad) E - (L E + E L^T) + 2 eps(u)],
   *
   * and Newton writes it as R = M[psi] + k (u.grad) Dexp[psi] + R_u[u] + K, with
   *
   *   M_m = (f D_m + (df/dpsi_m)(E - I))/(2 lambda0)
   *         + k (D_m/dtM + sum_j u_j D2exp[d_j psi, E_m] - (L D_m + D_m L^T)),
   *   R_u[u] = (2 k - 1) eps(u) + k (sum_j u_j d_j E - (grad u E + E grad u^T)).
   */
  struct ExpForm
  {
      std::array<Eigen::Matrix3d, 6> M;
      Eigen::Matrix3d K; ///< The part of R that is not linear in (psi, u).
      Eigen::Matrix3d R;
      Eigen::Matrix3d rate; ///< k (E - E_hist)/dtM, see Config::subscaleTimeResidual.
      Eigen::Matrix3d Kt; ///< The part of rate that is not linear in psi.
  };

  /// @brief The parts of a LogPoint, each one computed when an integral asks for it.
  enum LogPart : std::uint16_t
  {
    LogDexp = 1, ///< exp and D.
    LogKinematics = 2, ///< u, L, dpsi, wall and normal.
    LogMap = 4, ///< N.
    LogNewton = 8, ///< A, P and r.
    LogStretch = 16, ///< G.
    LogStress = 32, ///< DJ.
    LogD2 = 64, ///< V and Vk.
    LogExpForm = 128, ///< expForm.
    LogSubscale = 256 ///< U and Uk.
  };

  /**
   * @brief What the forms read at one point, from (psi^k, L^k = grad u^k).
   *
   * All of it comes from one eigenproblem; the derivatives are those of
   * LogConformation.h, exact.
   */
  struct LogPoint
  {
      using Tensor = Eigen::Matrix3d;
      using Vector = Eigen::Vector3d;

      Tensor psi;
      LogEig eig;
      LogModel model;
      Tensor exp; ///< exp(psi)
      std::array<Tensor, 6> D; ///< Dexp[E_m]

      Vector u;
      Tensor L; ///< grad u
      std::array<Tensor, 3> dpsi; ///< d_j psi
      Real wall = 0.0; ///< w of WallKinematics, 0 off the wall.
      Vector normal = Vector::Zero(); ///< Unit normal of the wall.

      /// @brief N(psi, L') = -Dexp^{-1}[L' T + T L'^T - c eps] + (f/lambda)(I - exp(-psi)).
      Tensor N;

      /// @brief The Newton data of the psi equation, paired against the test blocks: with
      ///        JN_m = dN/dpsi_m, Q_ab = dN/dL_ab (N is linear in L) and
      ///        R = N - JN[psi] - sum_ab L_ab Q_ab,
      ///          A[C][B](k, c) = JN_{B,c} : E_{C,k},
      ///          P[C][b](k, a) = Q_ab : E_{C,k},
      ///          r[C](k) = R : E_{C,k}.
      std::array<std::array<Tensor, 2>, 2> A;
      std::array<std::array<Tensor, 3>, 2> P;
      std::array<Vector, 2> r;

      std::array<Tensor, 3> G; ///< d_j exp(psi) = Dexp[d_j psi]

      /// @brief Dexp[JN_m]: the derivative of the stress s Dexp[psi~] that N(psi) carries.
      std::array<Tensor, 6> DJ;

      /// @brief V_m = sum_j D2exp[d_j psi, E_m] e_j, the derivative of div exp(psi) =
      ///        sum_j Dexp[d_j psi] e_j beyond the one that d_j psi carries; Vk = V[psi].
      std::array<Vector, 6> V;
      Vector Vk;

      /// @brief U_m = D2exp[E_m, psi~], psi~ the subscale at the iterate: the derivative of
      ///        s Dexp[psi~] beyond the one that psi~ carries; Uk = U[psi].
      std::array<Tensor, 6> U;
      Tensor Uk;

      std::unique_ptr<ExpForm> expForm; ///< Only the exp formulation has it.

      /// @brief L' of WallKinematics.
      Tensor getWallGradient() const
      {
        if (wall <= 0.0)
          return L;
        const Tensor P = Tensor::Identity() - normal * normal.transpose();
        return (1.0 - wall) * L + wall * (P * L * normal) * normal.transpose();
      }

      void setDexp()
      {
        exp = eig.exp();
        for (size_t m = 0; m < 6; ++m)
          D[m] = eig.dexp(Copos::Flow::voigtBasisEigen()[m]);
      }

      void setNewton()
      {
        auto [value, JN, Q] =
          Copos::Flow::logDerivatives(eig, psi, getWallGradient(), model);
        N = value;
        if (wall > 0.0)
        {
          // dL'_cd/dL_ab = (1 - w) d_ca d_db + w P_ca n_b n_d, P = I - n n^T, so
          // Q'_ab = (1 - w) Q_ab + w n_b sum_c P_ca (sum_d Q_cd n_d).
          const Tensor projector = Tensor::Identity() - normal * normal.transpose();
          std::array<Tensor, 3> Qn;
          for (size_t c = 0; c < 3; ++c)
            Qn[c] = contract(normal, Q[c]);
          for (size_t a = 0; a < 3; ++a)
          {
            const Tensor tangent = contract(projector.col(a), Qn);
            for (size_t b = 0; b < 3; ++b)
              Q[a][b] = (1.0 - wall) * Q[a][b] + wall * normal(b) * tangent;
          }
        }

        const std::array<Real, 6> c = getCoefficients(psi);
        Tensor rest = N;
        for (size_t m = 0; m < 6; ++m)
          rest -= c[m] * JN[m];
        for (size_t a = 0; a < 3; ++a)
          for (size_t b = 0; b < 3; ++b)
            rest -= L(a, b) * Q[a][b];

        for (size_t C = 0; C < 2; ++C)
          for (size_t k = 0; k < 3; ++k)
          {
            const size_t test = 3 * C + k;
            r[C](k) = pair(rest, test);
            for (size_t m = 0; m < 6; ++m)
              A[C][m / 3](k, m % 3) = pair(JN[m], test);
            for (size_t a = 0; a < 3; ++a)
              for (size_t b = 0; b < 3; ++b)
                P[C][b](k, a) = pair(Q[a][b], test);
          }
      }

      void setStretch()
      {
        for (size_t j = 0; j < 3; ++j)
          G[j] = eig.dexp(dpsi[j]);
      }

      void setStress()
      {
        // JN_m from its pairings: |E_m|^2 is 1 in the block D and 2 in O.
        for (size_t B = 0; B < 2; ++B)
          for (size_t c = 0; c < 3; ++c)
          {
            const Vector d = A[0][B].col(c);
            const Vector o = 0.5 * A[1][B].col(c);
            DJ[3 * B + c] = eig.dexp(unpack(d, o));
          }
      }

      void setD2()
      {
        const Copos::Flow::LogSecondDerivative d2(eig);
        std::array<Tensor, 3> g;
        for (size_t j = 0; j < 3; ++j)
          g[j] = d2.rotate(dpsi[j]);
        for (size_t m = 0; m < 6; ++m)
        {
          const Tensor E = d2.rotate(Copos::Flow::voigtBasisEigen()[m]);
          V[m].setZero();
          for (size_t j = 0; j < 3; ++j)
            V[m] += d2(g[j], E).col(j);
        }
        Vk = applyTo(psi, V);
      }

      /// @param[in] subscale psi~ at the point.
      void setSubscale(const Tensor& subscale)
      {
        const Copos::Flow::LogSecondDerivative d2(eig);
        const Tensor y = d2.rotate(subscale);
        for (size_t m = 0; m < 6; ++m)
          U[m] = d2(d2.rotate(Copos::Flow::voigtBasisEigen()[m]), y);
        Uk = applyTo(psi, U);
      }

      /// @param[in] history E_hist at the point.
      void setExpForm(const Tensor& history)
      {
        if (!expForm)
          expForm = std::make_unique<ExpForm>();
        auto& [M, K, R, rate, Kt] = *expForm;
        const Tensor I = Tensor::Identity();
        const Real relaxation = 2.0 * model.lambda0;
        const Real k = model.lambda / relaxation;
        const Real ptt = model.epsilon * (model.lambda / model.lambda0);
        const Real f = Copos::Flow::logPTTFactor(model, exp.trace());

        const Copos::Flow::LogSecondDerivative d2(eig);
        const Tensor stream = d2.rotate(contract(u, dpsi));
        for (size_t m = 0; m < 6; ++m)
        {
          const Tensor W = d2(stream, d2.rotate(Copos::Flow::voigtBasisEigen()[m]));
          // df/dpsi_m = ptt tr(Dexp[E_m]).
          M[m] = (f * D[m] + ptt * D[m].trace() * (exp - I)) / relaxation +
            k * (D[m] / model.dtM + W - (L * D[m] + D[m] * L.transpose()));
        }
        const Tensor elastic = f * (exp - I) / relaxation;
        const Tensor strain = 0.5 * (L + L.transpose());
        const Tensor advection = contract(u, G);
        rate = k * (exp - history) / model.dtM;
        R = elastic - strain + rate +
          k * (advection - (L * exp + exp * L.transpose()) + 2.0 * strain);
        K = elastic + rate - applyTo(psi, M) - k * advection;
        const std::array<Real, 6> c = getCoefficients(psi);
        Kt = rate;
        for (size_t m = 0; m < 6; ++m)
          Kt -= (k / model.dtM) * c[m] * D[m];
      }
  };

  /**
   * @brief The coefficients of the equation of psi at the fields (psi, u), for the forms.
   *
   * An object refers to its fields and it outlives the forms, which are assembled at
   * the current values. The points of a state are kept, because the assembly goes over
   * the mesh once per integral, so the driver calls update() each time a field changes.
   *
   * The equation is tested with each block chi_C as a vector: for a tensor Y,
   * Y : tensor(C, chi_C) = y . chi_C with y_k = Y : E_{C,k}. This product is in the
   * data, so that the test side has no coefficient.
   */
  class LogLaw
  {
    public:
      LogLaw(const SymmetricTensor<VectorField>& psi, const VectorField& u)
        : m_psi(&psi),
          m_u(&u)
      {}

      LogLaw(const LogLaw&) = delete;
      LogLaw& operator=(const LogLaw&) = delete;

      LogModel model; ///< Constants, and the step of the exp form.

      /// @brief Relaxation time of each cell, or null if it is that of the model.
      const CellField* relaxationTime = nullptr;

      const WallKinematics* wall = nullptr; ///< Null without the correction.

      /// @brief E_hist of the exp form at a point.
      std::function<Eigen::Matrix3d(const Point&)> history;

      /// @brief psi~ at a point, from its LogMap and LogKinematics. Empty if the forms do
      ///        not read U.
      std::function<Eigen::Matrix3d(const Point&, const LogPoint&)> subscale;

      /// @brief The fields have changed.
      void update()
      {
        ++m_revision;
      }

      /// @brief Frees the memory of the points.
      void release()
      {
        m_points.clear();
      }

      /// @brief The coefficients at a point, with at least the parts in `need`.
      const LogPoint& at(const Point& p, unsigned need) const
      {
        Entry& entry = m_points[p];
        LogPoint& q = entry.value;
        if (entry.revision != m_revision)
        {
          entry.revision = m_revision;
          entry.have = 0;
          q.psi = m_psi->getValue(p);
          q.eig = Copos::Flow::logEig(q.psi);
          q.model = model;
          if (relaxationTime)
            q.model.lambda = q.model.lambda0 = relaxationTime->getValue(p);
        }
        if (!(need & ~entry.have))
          return q;

        // What each part reads.
        if (need & (LogStress | LogSubscale))
          need |= LogNewton;
        if (need & LogExpForm)
          need |= LogDexp | LogStretch;
        if (need & ~LogDexp)
          need |= LogKinematics;

        const unsigned missing = need & ~entry.have;
        if (missing & LogDexp)
          q.setDexp();
        if (missing & LogKinematics)
        {
          q.u = toEigen(m_u->getValue(p));
          q.L = getGradient(*m_u, p);
          q.dpsi = m_psi->getGradient(p);
          if (!entry.hasWall)
            setWall(p, q);
          entry.hasWall = true;
        }
        if (missing & LogMap)
          q.N = Copos::Flow::logNonlinearMap(q.eig, q.psi, q.getWallGradient(), q.model);
        if (missing & LogNewton)
          q.setNewton();
        if (missing & LogStretch)
          q.setStretch();
        if (missing & LogStress)
          q.setStress();
        if (missing & LogD2)
          q.setD2();
        if (missing & LogExpForm)
          q.setExpForm(history(p));
        if (missing & LogSubscale)
          q.setSubscale(subscale(p, q));
        entry.have |= need;
        return q;
      }

      /// @brief A tensor coefficient picked from the points.
      template <class Pick>
      auto tensorAt(unsigned need, Pick pick) const
      {
        return PointwiseTensor([this, need, pick](const Point& p) -> Eigen::Matrix3d {
          return pick(at(p, need));
        });
      }

      /// @brief A vector coefficient picked from the points.
      template <class Pick>
      auto vectorAt(unsigned need, Pick pick) const
      {
        return pointwiseVector([this, need, pick](const Point& p) -> Eigen::Vector3d {
          return pick(at(p, need));
        });
      }

      /// @brief exp(psi).
      auto exp() const
      {
        return tensorAt(LogDexp, [](const LogPoint& q) { return q.exp; });
      }

      /// @brief exp(psi) - Dexp[psi], what a linearised exponential has known.
      auto knownExp() const
      {
        return tensorAt(LogDexp, [](const LogPoint& q) -> Eigen::Matrix3d {
          return q.exp - applyTo(pack(Block::D, q.psi), q.D, Block::D) -
            applyTo(pack(Block::O, q.psi), q.D, Block::O);
        });
      }

      /// @brief Dexp[E_{B,c}], for combine().
      auto getDexp(Block B) const
      {
        return [this, B](size_t c) {
          const size_t m = voigtIndex(B, c);
          return tensorAt(LogDexp, [m](const LogPoint& q) { return q.D[m]; });
        };
      }

      /// @brief The part of Dexp[w] of the block w = psi_B, or a derivative of it.
      template <class W>
      auto dexp(Block B, const W& w) const
      {
        return Copos::Flow::combine(w, getDexp(B));
      }

      /// @brief The part of div exp(psi) = sum_j Dexp[d_j psi] e_j of a field psi_B.
      auto divExp(Block B, const VectorField& psi) const
      {
        const auto derivative = [&](Real x, Real y, Real z) {
          const VectorFunction e{x, y, z};
          return Mult(dexp(B, Mult(Jacobian(psi), e)), e);
        };
        return derivative(1, 0, 0) + derivative(0, 1, 0) + derivative(0, 0, 1);
      }

      /// @brief divExp of an unknown psi_B, as sum_c Dexp[E_{B,c}] grad psi_c: a basis
      ///        function has one component, so three products do the work of nine.
      template <class Psi>
      auto divExpTrial(Block B, const Psi& psi) const
      {
        return Copos::Flow::combine(Transpose(Jacobian(psi)), getDexp(B));
      }

      /// @brief The change of div exp(psi) that Dexp has with psi_B. Without it Newton
      ///        converges linearly once psi is large.
      template <class Psi>
      auto divExpSecond(Block B, const Psi& psi) const
      {
        return Copos::Flow::combine(psi, [this, B](size_t c) {
          const size_t m = voigtIndex(B, c);
          return vectorAt(LogD2, [m](const LogPoint& q) { return q.V[m]; });
        });
      }

      /// @brief divExpSecond at psi itself, which the known part subtracts.
      auto divExpKnown() const
      {
        return vectorAt(LogD2, [](const LogPoint& q) { return q.Vk; });
      }

      /// @brief Row C of mass w + dN/dpsi[w], for w = psi_B.
      template <class W>
      auto jacobianN(Block C, Block B, Real mass, const W& w) const
      {
        const auto c = static_cast<size_t>(C);
        const auto b = static_cast<size_t>(B);
        return Mult(tensorAt(LogNewton,
                      [c, b, mass](const LogPoint& q) -> Eigen::Matrix3d {
                        return q.A[c][b] + mass * Eigen::Matrix3d::Identity();
                      }),
          w);
      }

      /// @brief Row C of N(psi, grad v) - N(psi, 0), the exact dependence on the velocity.
      template <class V>
      auto velocityMap(Block C, const V& v) const
      {
        return Copos::Flow::combine(Jacobian(v), [this, C](size_t b) {
          const auto c = static_cast<size_t>(C);
          return tensorAt(LogNewton, [c, b](const LogPoint& q) { return q.P[c][b]; });
        });
      }

      /// @brief Row C of the part of N that is not linear in (psi, u).
      auto knownN(Block C) const
      {
        const auto c = static_cast<size_t>(C);
        return vectorAt(LogNewton, [c](const LogPoint& q) { return q.r[c]; });
      }

    private:
      /// @brief A point and the parts that it has.
      struct Entry
      {
          LogPoint value;
          unsigned have = 0;
          std::uint64_t revision = 0;
          bool hasWall = false; ///< The mesh does not move: it is computed once.
      };

      void setWall(const Point& p, LogPoint& q) const
      {
        if (!wall)
          return;
        // The interpolation of zeros leaves rounding errors.
        constexpr Real Rounding = 1.0e-12;
        const Real w = wall->flag.getValue(p);
        if (!(w > Rounding))
          return;
        const auto& [x, y, z] = wall->normal;
        const Eigen::Vector3d n(x.getValue(p), y.getValue(p), z.getValue(p));
        const Real norm = n.norm();
        if (!(norm > 0.0))
          return;
        q.normal = n / norm;
        q.wall = std::min<Real>(w, 1.0);
      }

      const SymmetricTensor<VectorField>* m_psi;
      const VectorField* m_u;
      std::uint64_t m_revision = 1;
      mutable PointTable<Entry> m_points;
  };
}

#endif
