/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PlanarLogConformation.h
 * @brief The log-conformation equation of a plane or axisymmetric flow in the
 *        form language: symmetric 2x2 tensors in Voigt order (xx, xy, yy) and
 *        the pointwise coefficients of LogConformation.h.
 *
 * The planar arteries, the axisymmetric ones, the 2D atrium and the
 * convergence programs of copos/benchmarks/arteries write their forms with
 * these operators. They take trial functions, test functions and fields alike,
 * so a term and its projection share one definition.
 */
#ifndef COPOS_FLOW_PLANARLOGCONFORMATION_H
#define COPOS_FLOW_PLANARLOGCONFORMATION_H

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>

#include <Rodin/Variational.h>

#include "Copos/Flow/LogConformation.h"

namespace Copos::Flow::Planar
{
  /**
   * @brief Quadrature order of a pointwise coefficient that multiplies a P1
   * value. It is not a polynomial; quadratic is enough.
   */
  inline constexpr std::size_t PointwiseOrder = 2;

  /**
   * @brief Quadrature order of every term of the linearised law. A term
   * without a P1 value declares it itself: the known part must meet
   * the part it cancels at convergence at the same points.
   */
  inline constexpr std::size_t LawOrder = PointwiseOrder + 1;

  /// @brief A scalar field given by a callable.
  template <class F>
  class PointwiseScalar final
    : public Rodin::Variational::RealFunctionBase<PointwiseScalar<F>>
  {
    public:
      using Parent = Rodin::Variational::RealFunctionBase<PointwiseScalar<F>>;

      explicit PointwiseScalar(F f, std::size_t order = PointwiseOrder)
        : m_f(std::move(f)),
          m_order(order)
      {}

      PointwiseScalar(const PointwiseScalar& other)
        : Parent(other),
          m_f(other.m_f),
          m_order(other.m_order)
      {}

      PointwiseScalar(PointwiseScalar&& other)
        : Parent(std::move(other)),
          m_f(std::move(other.m_f)),
          m_order(other.m_order)
      {}

      Rodin::Real getValue(const Rodin::Geometry::Point& p) const
      {
        return m_f(p);
      }

      Rodin::Optional<std::size_t> getOrder(
        const Rodin::Geometry::Polytope&) const noexcept
      {
        return m_order;
      }

      PointwiseScalar* copy() const noexcept override
      {
        return new PointwiseScalar(*this);
      }

    private:
      F m_f;
      std::size_t m_order;
  };

  /// @brief A 2-vector field given by a callable.
  template <class F>
  class PointwiseVector final
    : public Rodin::Variational::VectorFunctionBase<Rodin::Real, PointwiseVector<F>>
  {
    public:
      using Parent =
        Rodin::Variational::VectorFunctionBase<Rodin::Real, PointwiseVector<F>>;

      explicit PointwiseVector(F f, std::size_t order = PointwiseOrder)
        : m_f(std::move(f)),
          m_order(order)
      {}

      PointwiseVector(const PointwiseVector& other)
        : Parent(other),
          m_f(other.m_f),
          m_order(other.m_order)
      {}

      PointwiseVector(PointwiseVector&& other)
        : Parent(std::move(other)),
          m_f(std::move(other.m_f)),
          m_order(other.m_order)
      {}

      Rodin::Math::SpatialVector<Rodin::Real> getValue(
        const Rodin::Geometry::Point& p) const
      {
        const Eigen::Vector2d v = m_f(p);
        return Rodin::Math::SpatialVector<Rodin::Real>{{v(0), v(1)}};
      }

      std::size_t getDimension() const
      {
        return 2;
      }

      Rodin::Optional<std::size_t> getOrder(
        const Rodin::Geometry::Polytope&) const noexcept
      {
        return m_order;
      }

      PointwiseVector* copy() const noexcept override
      {
        return new PointwiseVector(*this);
      }

    private:
      F m_f;
      std::size_t m_order;
  };

  /// @brief A 2x2 tensor field given by a callable.
  template <class F>
  class PointwiseTensor final
    : public Rodin::Variational::MatrixFunctionBase<Rodin::Real, PointwiseTensor<F>>
  {
    public:
      using Parent =
        Rodin::Variational::MatrixFunctionBase<Rodin::Real, PointwiseTensor<F>>;

      explicit PointwiseTensor(F f, std::size_t order = PointwiseOrder)
        : m_f(std::move(f)),
          m_order(order)
      {}

      PointwiseTensor(const PointwiseTensor& other)
        : Parent(other),
          m_f(other.m_f),
          m_order(other.m_order)
      {}

      PointwiseTensor(PointwiseTensor&& other)
        : Parent(std::move(other)),
          m_f(std::move(other.m_f)),
          m_order(other.m_order)
      {}

      Rodin::Math::SpatialMatrix<Rodin::Real> getValue(
        const Rodin::Geometry::Point& p) const
      {
        return Rodin::Math::SpatialMatrix<Rodin::Real>(m_f(p));
      }

      std::size_t getRows() const
      {
        return 2;
      }

      std::size_t getColumns() const
      {
        return 2;
      }

      Rodin::Optional<std::size_t> getOrder(
        const Rodin::Geometry::Polytope&) const noexcept
      {
        return m_order;
      }

      PointwiseTensor* copy() const noexcept override
      {
        return new PointwiseTensor(*this);
      }

    private:
      F m_f;
      std::size_t m_order;
  };

  // ---- Symmetric tensors in Voigt order (xx, xy, yy) -----------------------

  /// @brief The 2x2 tensor of a Voigt vector.
  template <class Voigt>
  Eigen::Matrix2d unpack(const Voigt& v)
  {
    Eigen::Matrix2d m;
    m << v(0), v(1), v(1), v(2);
    return m;
  }

  /// @brief The Voigt vector of a symmetric 2x2 tensor.
  inline Rodin::Math::SpatialVector<Rodin::Real> pack(const Eigen::Matrix2d& m)
  {
    return Rodin::Math::SpatialVector<Rodin::Real>{{m(0, 0), m(0, 1), m(1, 1)}};
  }

  /// @brief E_0 = e_x e_x, E_1 = e_x e_y + e_y e_x, E_2 = e_y e_y.
  inline auto voigtBasis(std::size_t k)
  {
    const Eigen::Matrix2d E =
      voigtBasisEigen()[PlanarLogPoint::Voigt[k]].topLeftCorner<2, 2>();
    return PointwiseTensor([E](const Rodin::Geometry::Point&) { return E; }, 0);
  }

  /// @brief e_j.
  inline auto unit(std::size_t j)
  {
    return Rodin::Variational::VectorFunction{j == 0 ? 1.0 : 0.0, j == 1 ? 1.0 : 0.0};
  }

  /// @brief sigma = E_0 s_xx + E_1 s_xy + E_2 s_yy.
  template <class S>
  auto tensor(const S& s)
  {
    using namespace Rodin::Variational;
    return voigtBasis(0) * Component(s, 0) + voigtBasis(1) * Component(s, 1) +
      voigtBasis(2) * Component(s, 2);
  }

  /// @brief The Voigt vector of a symmetric tensor function, for projections.
  template <class M>
  auto voigt(const M& m)
  {
    using namespace Rodin::Variational;
    return VectorFunction{Component(m, 0, 0), Component(m, 0, 1), Component(m, 1, 1)};
  }

  /// @brief (u . grad) sigma, componentwise.
  template <class S, class U>
  auto advection(const S& s, const U& u)
  {
    using namespace Rodin::Variational;
    return tensor(Mult(Jacobian(s), u));
  }

  /// @brief L t + t L^T, with L = grad u: the stretch of a tensor by the velocity.
  template <class T, class U>
  auto stretch(const T& t, const U& u)
  {
    using namespace Rodin::Variational;
    return Mult(Jacobian(u), t) + Mult(t, Transpose(Jacobian(u)));
  }

  /// @brief t L + L^T t: stretch(s, u) : t = s : adjointStretch(t, u).
  template <class T, class U>
  auto adjointStretch(const T& t, const U& u)
  {
    using namespace Rodin::Variational;
    return Mult(t, Jacobian(u)) + Mult(Transpose(Jacobian(u)), t);
  }

  /// @brief In-plane (div sigma)_i = d sigma_ij / d x_j.
  template <class S>
  auto divergence(const S& s)
  {
    using namespace Rodin::Variational;
    const auto dx = Mult(Jacobian(s), unit(0));
    const auto dy = Mult(Jacobian(s), unit(1));
    return unit(0) * (Component(dx, 0) + Component(dy, 1)) +
      unit(1) * (Component(dx, 1) + Component(dy, 2));
  }

  // ---- The equation ---------------------------------------------------------

  /// @brief The parts of a PlanarLogPoint. The hoop scalars are always set.
  enum LogPart : std::uint8_t
  {
    LogHoop = 0,
    LogDexp = 1,
    LogNewton = 2,
    LogD2 = 4
  };

  /**
   * @brief Names a state of the fields of the law.
   *
   * A value never repeats in the process, not even in another object, so what
   * was stored for one state is never taken for another.
   */
  class LogRevision
  {
    public:
      /// @brief A new state.
      LogRevision()
        : m_value(next())
      {}

      /// @brief The fields have changed.
      /// @return This object, with the name of the new state.
      LogRevision& operator++()
      {
        m_value = next();
        return *this;
      }

      /// @return True if both name the same state.
      bool operator==(const LogRevision&) const = default;

    private:
      static std::uint64_t next()
      {
        static std::atomic<std::uint64_t> last{0};
        return ++last;
      }

      std::uint64_t m_value;
  };

  /**
   * @brief Coefficients of the psi equation at the fields (psi, t, u).
   *
   * An object refers to the fields, so a form built with it is assembled at
   * their current values. The caller advances `revision` each time one of them
   * changes, since the coefficients of a state are kept. They are told apart by
   * psi and its revision alone: objects on both share t, u and the model.
   *
   * @tparam Psi In-plane log-conformation, in Voigt order.
   * @tparam Velocity Type of the velocity.
   * @tparam Hoop Type of the hoop component t, void in the plane.
   */
  template <class Psi, class Velocity, class Hoop = void>
  class LogConformation
  {
    public:
      LogConformation(const Psi& psi, const Velocity& u, const LogModel& model,
        const LogRevision& revision, const Hoop* hoop = nullptr)
        : m_psi(&psi),
          m_u(&u),
          m_hoop(hoop),
          m_model(model),
          m_revision(&revision)
      {}

      /**
       * @brief The coefficients at a point, with at least the parts in `need`.
       *
       * An assembly goes over the mesh once per term, and over the points of a
       * cell once per basis function. The points of the whole mesh are kept,
       * about 1 kB each, so that a state is evaluated once and not once per
       * term.
       */
      const PlanarLogPoint& at(const Rodin::Geometry::Point& p, std::uint8_t need) const
      {
        struct Entry
        {
          double r0 = 0.0;
          double r1 = 0.0;
          std::uint8_t have = 0;
          Eigen::Matrix2d P;
          LogEig eig;
          PlanarLogPoint value;
        };

        struct Polytope
        {
          const void* field = nullptr;
          LogRevision revision;
          std::vector<Entry> points;
        };

        // By dimension and index: a face and a cell can share the index.
        thread_local std::array<std::vector<Polytope>, 3> polytopes;

        const auto& rc = p.getReferenceCoordinates();
        const double r0 = rc(0);
        const double r1 = rc.size() > 1 ? rc(1) : 0.0;
        auto& row = polytopes[p.getPolytope().getDimension()];
        const Rodin::Index index = p.getPolytope().getIndex();
        if (index >= row.size())
          row.resize(index + 1);
        auto& [field, revision, points] = row[index];
        if (field != m_psi || revision != *m_revision)
        {
          field = m_psi;
          revision = *m_revision;
          points.clear();
        }

        auto entry = std::ranges::find_if(
          points, [r0, r1](const Entry& e) { return e.r0 == r0 && e.r1 == r1; });
        if (entry == points.end())
        {
          entry = points.emplace(points.end());
          entry->r0 = r0;
          entry->r1 = r1;
          entry->P = unpack(m_psi->getValue(p));
          entry->value.setHoop(hoop(p), m_model);
        }
        assert(entry->P == unpack(m_psi->getValue(p)));

        const std::uint8_t missing = need & ~entry->have;
        if (!missing)
          return entry->value;

        const Eigen::Matrix3d psi = planarTensor(entry->P, entry->value.psiT);
        if (!entry->have)
          entry->eig = logEig(psi);
        if (missing & LogDexp)
          entry->value.setDexp(entry->eig);
        if (missing & LogNewton)
        {
          const auto J = Rodin::Variational::Jacobian(*m_u).getValue(p);
          Eigen::Matrix2d G;
          G << J(0, 0), J(0, 1), J(1, 0), J(1, 1);
          entry->value.setNewton(entry->eig, psi, G, m_model);
        }
        if (missing & LogD2)
        {
          const auto J = Rodin::Variational::Jacobian(*m_psi).getValue(p);
          const auto derivative = [&J](int j) {
            return unpack(Eigen::Vector3d(J(0, j), J(1, j), J(2, j)));
          };
          entry->value.setD2(entry->eig, entry->P, {derivative(0), derivative(1)});
        }
        entry->have |= need;
        return entry->value;
      }

      /// @brief A 2x2 coefficient picked from the points.
      template <class Pick>
      auto tensorAt(
        std::uint8_t need, Pick pick, std::size_t order = PointwiseOrder) const
      {
        return PointwiseTensor(
          [law = *this, need, pick](const Rodin::Geometry::Point& p) -> Eigen::Matrix2d {
            return pick(law.at(p, need));
          },
          order);
      }

      /// @brief A 2-vector coefficient picked from the points.
      template <class Pick>
      auto vectorAt(
        std::uint8_t need, Pick pick, std::size_t order = PointwiseOrder) const
      {
        return PointwiseVector(
          [law = *this, need, pick](const Rodin::Geometry::Point& p) -> Eigen::Vector2d {
            return pick(law.at(p, need));
          },
          order);
      }

      /// @brief A scalar coefficient picked from the points.
      template <class Pick>
      auto scalarAt(
        std::uint8_t need, Pick pick, std::size_t order = PointwiseOrder) const
      {
        return PointwiseScalar(
          [law = *this, need, pick](
            const Rodin::Geometry::Point& p) -> double { return pick(law.at(p, need)); },
          order);
      }

      /// @brief exp(psi).
      auto exp() const
      {
        return tensorAt(LogDexp, [](const PlanarLogPoint& q) { return q.exp; }, LawOrder);
      }

      /// @brief Dexp_psi[w], w in Voigt order: psi or a derivative of it.
      template <class W>
      auto dexp(const W& w) const
      {
        return combine(w, [this](std::size_t j) {
          return tensorAt(LogDexp, [j](const PlanarLogPoint& q) { return q.D[j]; });
        });
      }

      /// @brief N(psi, grad u).
      auto N() const
      {
        return tensorAt(LogNewton, [](const PlanarLogPoint& q) { return q.N; }, LawOrder);
      }

      /// @brief dN/dpsi[w], w in Voigt order.
      template <class W>
      auto jacobianN(const W& w) const
      {
        return combine(w, [this](std::size_t j) {
          return tensorAt(LogNewton, [j](const PlanarLogPoint& q) { return q.JN[j]; });
        });
      }

      /// @brief N(psi, grad v) - N(psi, 0), the exact dependence on the velocity.
      template <class V>
      auto velocityMap(const V& v) const
      {
        using namespace Rodin::Variational;
        const auto Q = [this](std::size_t i, std::size_t j) {
          return tensorAt(
            LogNewton, [i, j](const PlanarLogPoint& q) { return q.Q[i][j]; }, LawOrder);
        };
        const auto dx = Mult(Jacobian(v), unit(0));
        const auto dy = Mult(Jacobian(v), unit(1));
        return Q(0, 0) * Component(dx, 0) + Q(1, 0) * Component(dx, 1) +
          Q(0, 1) * Component(dy, 0) + Q(1, 1) * Component(dy, 1);
      }

      /// @brief sum_j Dexp_psi[d_j s] e_j, which is div exp(psi) for s = psi.
      template <class S>
      auto divExp(const S& s) const
      {
        using namespace Rodin::Variational;
        return Mult(dexp(Mult(Jacobian(s), unit(0))), unit(0)) +
          Mult(dexp(Mult(Jacobian(s), unit(1))), unit(1));
      }

      /**
       * @brief The derivative of div exp(psi) along s: divExp(s), and the
       * change of Dexp_psi with psi. Without the second part Newton
       * converges only linearly once psi is large.
       */
      template <class S>
      auto divExpDerivative(const S& s) const
      {
        return divExp(s) + combine(s, [this](std::size_t j) {
          return vectorAt(LogD2, [j](const PlanarLogPoint& q) { return q.V[j]; });
        });
      }

      /// @brief divExpDerivative(psi) - div exp(psi) at psi itself.
      auto divExpKnown() const
      {
        return vectorAt(LogD2, [](const PlanarLogPoint& q) { return q.Vk; }, LawOrder);
      }

    private:
      /// @brief sum_j c(j) w_j.
      template <class W, class Coefficient>
      static auto combine(const W& w, const Coefficient& c)
      {
        using namespace Rodin::Variational;
        return c(0) * Component(w, 0) + c(1) * Component(w, 1) + c(2) * Component(w, 2);
      }

      double hoop(const Rodin::Geometry::Point& p) const
      {
        if constexpr (std::is_void_v<Hoop>)
          return 0.0;
        else
          return m_hoop->getValue(p);
      }

      const Psi* m_psi;
      const Velocity* m_u;
      const Hoop* m_hoop;
      LogModel m_model;
      const LogRevision* m_revision;
  };
}

#endif
