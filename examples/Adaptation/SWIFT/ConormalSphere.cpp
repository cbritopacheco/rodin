/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2027.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <Rodin/Adaptation/SWIFT/Loss.h>
#include <Rodin/Geometry.h>
#include <Rodin/QF/QuadratureFormula.h>
#include <Eigen/Geometry>
#include <Eigen/SparseLU>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

using namespace Rodin;
using namespace Rodin::Geometry;

namespace
{
  using Vec = Eigen::Matrix<Real, 3, 1>;
  using Frame = Eigen::Matrix<Real, 3, 2>;
  using Mat = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
  using Vector = Eigen::Matrix<Real, Eigen::Dynamic, 1>;
  using Sparse = Eigen::SparseMatrix<Real>;
  using Positions = std::vector<Vec>;

  class ConormalSphere
  {
    public:
      explicit ConormalSphere(LocalMesh& mesh)
      {
        for (auto v = mesh.getVertex(); v; ++v)
        {
          const auto p = v->getCoordinates();
          m_initial.emplace_back(Vec(p(0), p(1), p(2)).normalized());
        }
        auto& conn = mesh.getConnectivity();
        conn.compute(2, 1).compute(1, 2).compute(1, 0);
        for (auto t = mesh.getPolytope(2); t; ++t)
        {
          if (t->getGeometry() != Polytope::Type::Triangle)
            throw std::runtime_error("Expected a triangular sphere mesh.");
          const auto& ids = t->getVertices();
          m_cells.push_back({ids[0], ids[1], ids[2]});
        }
        for (auto e = mesh.getPolytope(1); e; ++e)
        {
          const auto& vertices = conn.getIncidence({1, 0}, e->getIndex());
          const auto length = (m_initial[vertices[0]] - m_initial[vertices[1]]).norm();
          m_h = std::max(m_h, length);
          const auto& cells = conn.getIncidence({1, 2}, e->getIndex());
          if (cells.size() != 2)
            throw std::runtime_error("Expected a closed sphere mesh.");
          const bool left = mesh.getPolytope(2, cells[0])->getAttribute() == Cap;
          const bool right = mesh.getPolytope(2, cells[1])->getAttribute() == Cap;
          if (left != right)
            m_edges.push_back({vertices[0], vertices[1], length});
        }
        if (m_edges.empty())
          throw std::runtime_error("No boundary for cap attribute 3.");
      }

      bool run()
      {
        auto y = m_initial;
        const auto initial = report("initial", 0, y);
        Positions taper;
        for (const auto& p : y)
        {
          const Real b = latitude(p);
          taper.emplace_back(frame(p).col(0) *
            std::min(b / CapAngle,
              (std::numbers::pi_v<Real> - b) / (std::numbers::pi_v<Real> - CapAngle)));
        }
        const auto pilot = report("taper", 1, move(y, taper, scale(y, taper)));
        Real best = initial.error;
        size_t accepted = 0, backtracks = 0;
        for (size_t k = 1; k <= IterationLimit; ++k)
        {
          const Real energy = evaluate(y);
          auto v = direction(y);
          Real largest = 0;
          for (const auto& p : v)
            largest = std::max(largest, p.norm());
          if (!(largest > 0))
            break;
          for (auto& p : v)
            p /= largest;
          Real step = scale(y, v);
          bool updated = false;
          while (step > StepTolerance)
          {
            auto trial = move(y, v, step);
            if (evaluate(trial) < energy && quality(trial).valid())
            {
              y = std::move(trial);
              updated = true;
              break;
            }
            step /= 2;
            ++backtracks;
          }
          if (!updated)
            break;
          ++accepted;
          const auto row = report("metric", k, y);
          best = std::min(best, row.error);
          if (energy - row.energy <= EnergyTolerance * energy)
            break;
        }
        std::cout << "accepted=" << accepted << " backtracks=" << backtracks << '\n';
        return accepted > 0 && best < pilot.error && quality(y).valid();
      }

    private:
      static constexpr Attribute Cap = 3;
      static constexpr Real CapAngle = 0.20, TimeStep = 0.01, WelschScale = 0.02;
      static constexpr Real Distribution = 1e-4;
      static constexpr Real JacobianFloor = 0.1, DistortionCeiling = 10;
      static constexpr Real StepTolerance = 1e-12, EnergyTolerance = 1e-6;
      static constexpr Real LinearTolerance = 1e-7;
      static constexpr size_t IterationLimit = 30, LineIterations = 64,
                              EdgeSubdivisions = 64;
      static constexpr size_t QuadratureOrder = 9; // Five Gauss points on a segment.

      struct Edge
      {
        Index a, b;
        Real length;
      };

      struct Quality
      {
        Real j = std::numeric_limits<Real>::infinity(), q = 1;
        size_t flips = 0;

        bool valid() const
        {
          return j >= JacobianFloor && q <= DistortionCeiling && flips == 0;
        }
      };

      struct Fit
      {
        Real energy, error;
      };

      Positions m_initial;
      std::vector<std::array<Index, 3>> m_cells;
      std::vector<Edge> m_edges;
      Real m_h = 0;
      Adaptation::SWIFT::Loss m_loss{WelschScale};

      static Real latitude(const Vec& p)
      {
        return std::atan2(p.head<2>().norm(), p.z());
      }

      static Frame frame(const Vec& p)
      {
        const Real azimuth = std::atan2(p.y(), p.x());
        Frame result;
        result.col(1) = Vec(-std::sin(azimuth), std::cos(azimuth), 0);
        result.col(0) = result.col(1).cross(p);
        return result;
      }

      static Vec move(const Vec& y, const Vec& v, Real step)
      {
        const Real length = v.norm();
        return length > 0
          ? Vec(std::cos(step * length) * y + (std::sin(step * length) / length) * v)
          : y;
      }

      static Positions move(const Positions& y, const Positions& v, Real step)
      {
        Positions result;
        result.reserve(y.size());
        for (size_t i = 0; i < y.size(); ++i)
          result.push_back(move(y[i], v[i], step));
        return result;
      }

      static const auto& quadrature()
      {
        return QF::QuadratureFormula::get(QuadratureOrder, Polytope::Type::Segment);
      }

      Real evaluate(const Positions& y, const Positions* v = nullptr, Real step = 0) const
      {
        Real energy = 0;
        const auto& rule = quadrature();
        for (const auto& e : m_edges)
        {
          const Vec a = v ? move(y[e.a], (*v)[e.a], step) : y[e.a];
          const Vec b = v ? move(y[e.b], (*v)[e.b], step) : y[e.b];
          for (size_t i = 0; i < rule.getSize(); ++i)
          {
            const Real s = rule.getPoint(i)(0);
            const Real r = latitude((1 - s) * a + s * b) - CapAngle - TimeStep;
            energy += e.length * rule.getWeight(i) * m_loss.getValue(r);
          }
        }
        return energy;
      }

      Real scale(const Positions& y, const Positions& v) const
      {
        const auto energy = [&](Real a) { return evaluate(y, &v, a); };
        Real lo = 0, hi = 2 * TimeStep;
        for (size_t i = 0; i < LineIterations; ++i)
        {
          const Real l = (2 * lo + hi) / 3, r = (lo + 2 * hi) / 3;
          if (energy(l) < energy(r))
            hi = r;
          else
            lo = l;
        }
        const std::array<Real, 3> candidates{0, (lo + hi) / 2, 2 * TimeStep};
        return *std::min_element(candidates.begin(), candidates.end(),
          [&](Real a, Real b) { return energy(a) < energy(b); });
      }

      static Frame jacobian(const Positions& y, const std::array<Index, 3>& t)
      {
        Frame A;
        A.col(0) = y[t[1]] - y[t[0]];
        A.col(1) = y[t[2]] - y[t[0]];
        return A;
      }

      Quality quality(const Positions& y) const
      {
        Quality result;
        for (const auto& t : m_cells)
        {
          const Frame A = jacobian(m_initial, t), B = jacobian(y, t);
          const Vec n = A.col(0).cross(A.col(1)), m = B.col(0).cross(B.col(1));
          const Real j = m.norm() / n.norm();
          const Eigen::Matrix2<Real> G = A.transpose() * A, H = B.transpose() * B;
          const Real q = j > 0 ? (G.inverse() * H).trace() / (2 * j)
                               : std::numeric_limits<Real>::infinity();
          result.j = std::min(result.j, j);
          result.q = std::max(result.q, q);
          result.flips += n.dot(m_initial[t[0]]) * m.dot(y[t[0]]) <= 0;
        }
        return result;
      }

      Fit report(const char* name, size_t k, const Positions& y) const
      {
        Fit result{evaluate(y), 0};
        for (const auto& e : m_edges)
        {
          for (size_t i = 0; i <= EdgeSubdivisions; ++i)
          {
            const Real s = Real(i) / EdgeSubdivisions;
            result.error = std::max(result.error,
              std::abs(latitude((1 - s) * y[e.a] + s * y[e.b]) - CapAngle - TimeStep));
          }
        }
        const auto q = quality(y);
        std::cout << std::setprecision(10) << name << " iteration=" << k
                  << " D_inf=" << result.error << " E=" << result.energy
                  << " j_min=" << q.j << " Q_max=" << q.q << " flips=" << q.flips << '\n';
        return result;
      }

      Positions direction(const Positions& y) const
      {
        std::vector<Frame> B;
        for (const auto& p : y)
          B.push_back(frame(p));
        Index pin = m_edges.front().a;
        for (const auto& e : m_edges)
          pin = std::min({pin, e.a, e.b});
        const auto dof = [pin](Index vertex, Index component) -> Eigen::Index {
          const auto i = Eigen::Index(2 * vertex + component),
                     a = Eigen::Index(2 * pin + 1);
          return i == a ? -1 : i - (i > a);
        };
        const auto n = Eigen::Index(2 * y.size() - 1);
        std::vector<Eigen::Triplet<Real>> entries;
        Mat U = Mat::Zero(n, 7);
        Vector f = Vector::Zero(n);
        Real totalArea = 0;
        for (const auto& t : m_cells)
        {
          const Frame A = jacobian(y, t);
          const Vec normal = A.col(0).cross(A.col(1));
          const Real area = normal.norm() / 2;
          totalArea += area;
          Frame tangent;
          tangent.col(0) = A.col(0).normalized();
          tangent.col(1) = normal.normalized().cross(tangent.col(0));
          const Eigen::Matrix2<Real> inverse = (tangent.transpose() * A).inverse();
          Frame gradients;
          gradients.row(0) = -inverse.colwise().sum();
          gradients.bottomRows<2>() = inverse;
          Eigen::Matrix<Real, 7, 6> strain;
          std::array<Eigen::Index, 6> ids;
          for (size_t i = 0; i < 3; ++i)
          {
            for (size_t c = 0; c < 2; ++c)
            {
              const auto k = 2 * i + c;
              ids[k] = dof(t[i], c);
              const Eigen::Matrix2<Real> grad =
                tangent.transpose() * B[t[i]].col(c) * gradients.row(i);
              const Real trace = grad.trace();
              const Eigen::Matrix3<Real> dev = tangent *
                (0.5 * (grad + grad.transpose()) -
                  0.5 * trace * Eigen::Matrix2<Real>::Identity()) *
                tangent.transpose();
              const Real shear = std::sqrt(Real(2));
              strain.col(k) << dev(0, 0), dev(1, 1), dev(2, 2), shear * dev(0, 1),
                shear * dev(0, 2), shear * dev(1, 2), trace / shear;
            }
          }
          const auto local =
            (m_h * Distribution * area * strain.transpose() * strain).eval();
          for (size_t i = 0; i < ids.size(); ++i)
          {
            if (ids[i] < 0)
              continue;
            U.row(ids[i]) += area * strain.col(i).transpose();
            for (size_t j = 0; j < ids.size(); ++j)
            {
              if (ids[j] >= 0)
                entries.emplace_back(ids[i], ids[j], local(i, j));
            }
          }
        }
        U *= std::sqrt(m_h * Distribution / totalArea);
        const auto& rule = quadrature();
        for (const auto& e : m_edges)
        {
          const std::array<Index, 2> endpoints{e.a, e.b};
          for (size_t i = 0; i < rule.getSize(); ++i)
          {
            const Real s = rule.getPoint(i)(0), weight = e.length * rule.getWeight(i);
            const Vec p = (1 - s) * y[e.a] + s * y[e.b];
            const Real radius = p.head<2>().norm();
            const Vec g = Vec(p.z() * p.x() / radius, p.z() * p.y() / radius, -radius) /
              p.squaredNorm();
            const Real influence = m_loss.getInfluence(latitude(p) - CapAngle - TimeStep);
            Eigen::Matrix<Real, 4, 1> J;
            std::array<Eigen::Index, 4> ids;
            for (size_t a = 0; a < 2; ++a)
            {
              for (size_t c = 0; c < 2; ++c)
              {
                const auto k = 2 * a + c;
                ids[k] = dof(endpoints[a], c);
                J(k) = (a == 0 ? 1 - s : s) * g.dot(B[endpoints[a]].col(c));
              }
            }
            for (size_t a = 0; a < ids.size(); ++a)
            {
              if (ids[a] < 0)
                continue;
              f(ids[a]) -= weight * influence * J(a);
              for (size_t b = 0; b < ids.size(); ++b)
              {
                if (ids[b] >= 0)
                  entries.emplace_back(ids[a], ids[b], weight * J(a) * J(b));
              }
            }
          }
        }
        // Eliminate the seven strain moments without forming the dense correction.
        Sparse A(n, n);
        A.setFromTriplets(entries.begin(), entries.end());
        Eigen::SparseLU<Sparse> solver(A);
        if (solver.info() != Eigen::Success)
          throw std::runtime_error("Conormal metric factorization failed.");
        Mat rhs(n, 1 + U.cols());
        rhs.col(0) = f;
        rhs.rightCols(U.cols()) = U;
        const Mat solutions = solver.solve(rhs);
        const auto Z = solutions.rightCols(U.cols());
        const auto a = solutions.col(0);
        const Mat schur = Mat::Identity(U.cols(), U.cols()) - U.transpose() * Z;
        const Vector x = a + Z * schur.fullPivLu().solve(U.transpose() * a);
        if (!x.allFinite() ||
          (A * x - U * (U.transpose() * x) - f).norm() > LinearTolerance * f.norm())
          throw std::runtime_error("Conormal metric solve failed its residual check.");
        Positions v(y.size());
        for (size_t i = 0; i < y.size(); ++i)
        {
          v[i].setZero();
          for (Index c = 0; c < 2; ++c)
          {
            if (const auto k = dof(i, c); k >= 0)
              v[i] += B[i].col(c) * x(k);
          }
        }
        return v;
      }
  };
}

int main(int argc, char** argv)
{
  if (argc != 2)
  {
    std::cerr << "Usage: SWIFT_ConormalSphere <SphereCap.medit.mesh>\n";
    return 1;
  }
  try
  {
    LocalMesh mesh;
    mesh.load(argv[1], IO::FileFormat::MEDIT);
    return ConormalSphere(mesh).run() ? 0 : 1;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
