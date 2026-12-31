/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file BloodSums.cpp
 * @brief Energies, powers and flows of the blood after a solve, from its fields alone.
 *
 * Nothing here reads the matrix of the step: each term of the balance of the kinetic
 * energy is integrated again from the velocity and the pressure. Their sum is the
 * product of the solution by the residual of the system, so it vanishes with the
 * tolerance of the solver if, and only if, each term is the one that was assembled.
 */
#include "AneurysmDevice.h"

namespace Copos::Aneurysm::Device
{
  namespace
  {
    /// @brief Sums over the cells.
    struct CellSums
    {
      /// @brief The integrals.
      struct value_type
      {
        Real kinetic, kineticOld, time, viscous, stabilization, stress;
      };

      BloodState s; ///< Blood.
      StepData step; ///< Scalars of the step.

      /// @brief Starts a partial sum.
      KOKKOS_INLINE_FUNCTION void init(value_type& v) const
      {
        v = {0, 0, 0, 0, 0, 0};
      }

      /// @brief Adds two partial sums.
      KOKKOS_INLINE_FUNCTION void join(value_type& v, const value_type& w) const
      {
        v.kinetic += w.kinetic;
        v.kineticOld += w.kineticOld;
        v.time += w.time;
        v.viscous += w.viscous;
        v.stabilization += w.stabilization;
        v.stress += w.stress;
      }

      /// @brief Adds a cell.
      KOKKOS_INLINE_FUNCTION void operator()(const int c, value_type& v) const
      {
        const int N = s.nodes;
        const Real rho = step.density;
        int d[4];
        Real J[3][3];
        for (int a = 0; a < 4; ++a)
          d[a] = s.cellVertices(4 * c + a);
        for (int k = 0; k < 3; ++k)
        {
          for (int m = 0; m < 3; ++m)
            J[k][m] = s.coordinates(d[m + 1] + k * N) - s.coordinates(d[0] + k * N);
        }
        const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        Real G[4][3];
        G[1][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
        G[1][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
        G[1][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
        G[2][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
        G[2][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
        G[2][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
        G[3][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
        G[3][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
        G[3][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
        for (int k = 0; k < 3; ++k)
          G[0][k] = -(G[1][k] + G[2][k] + G[3][k]);
        const Real distortion = ::Kokkos::abs(det);
        const Real volume = distortion / 6;

        // Velocities of the two ends of the step, the one that convects, relative to
        // the mesh, and the pressure.
        Real U[4][3], P[4][3], W[4][3], p[4], Eta[4];
        Real eta = 0, etaD = 0;
        for (int a = 0; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
          {
            U[a][k] = s.next(d[a] + k * N);
            P[a][k] = s.velocity(d[a] + k * N);
            W[a][k] = P[a][k] - s.meshVelocity(d[a] + k * N);
          }
          p[a] = s.pressureNext(d[a]);
          Eta[a] = s.viscosity(d[a]);
          eta += Eta[a] / 4;
          etaD += s.increment(d[a]) / 4;
        }
        // Kinetic energies with the mass of the linear functions, and the energy of
        // the change of the velocity, which backward Euler dissipates.
        Real newSquare = 0, oldSquare = 0, changeSquare = 0;
        for (int a = 0; a < 4; ++a)
        {
          for (int b = 0; b < 4; ++b)
          {
            const Real m = (a == b ? 2 : 1) / Real(20);
            for (int k = 0; k < 3; ++k)
            {
              newSquare += m * U[a][k] * U[b][k];
              oldSquare += m * P[a][k] * P[b][k];
              changeSquare += m * (U[a][k] - P[a][k]) * (U[b][k] - P[b][k]);
            }
          }
        }
        v.kinetic += Real(0.5) * rho * s.volumeNew(c) * newSquare;
        v.kineticOld += Real(0.5) * rho * s.volumeOld(c) * oldSquare;
        v.time += Real(0.5) * rho * s.volumeOld(c) * changeSquare / step.dt;

        // Gradients of the new velocity, of the old one and of the pressure.
        Real gradU[3][3], gradP[3][3], gradPressure[3];
        Real square = 0;
        for (int i = 0; i < 3; ++i)
        {
          gradPressure[i] = 0;
          for (int a = 0; a < 4; ++a)
            gradPressure[i] += p[a] * G[a][i];
          for (int k = 0; k < 3; ++k)
          {
            gradU[i][k] = 0;
            gradP[i][k] = 0;
            for (int a = 0; a < 4; ++a)
            {
              gradU[i][k] += U[a][i] * G[a][k];
              gradP[i][k] += P[a][i] * G[a][k];
            }
            square += gradU[i][k] * gradU[i][k];
          }
        }
        v.viscous += eta * volume * square;

        // Subgrid scales: the time of each point from the velocity that convects.
        const Real hk = ::Kokkos::cbrt(volume);
        const Real inertia = 4 / (step.dt * step.dt);
        Real wc[3] = {0, 0, 0};
        for (int a = 0; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
            wc[k] += W[a][k] / 4;
        }
        Real pressureSquare = 0;
        for (int i = 0; i < 3; ++i)
          pressureSquare += gradPressure[i] * gradPressure[i];
        {
          const Real speed2 = wc[0] * wc[0] + wc[1] * wc[1] + wc[2] * wc[2];
          const Real cc = 4 * eta / (rho * hk * hk);
          const Real tauC =
            1 / ::Kokkos::sqrt(inertia + 4 * speed2 / (hk * hk) + cc * cc);
          v.stabilization += tauC / rho * volume * pressureSquare;
          if (step.law != Law::Newtonian)
          {
            // What the explicit stress leaves on the right-hand side.
            Real force[3], S[3][3];
            for (int i = 0; i < 3; ++i)
            {
              force[i] = 0;
              for (int k = 0; k < 3; ++k)
              {
                Real mean = 0;
                for (int a = 0; a < 4; ++a)
                {
                  const Real e = i == 0
                    ? s.extra0(d[a] + k * N)
                    : (i == 1 ? s.extra1(d[a] + k * N) : s.extra2(d[a] + k * N));
                  force[i] += e * G[a][k];
                  mean += e / 4;
                }
                S[i][k] = mean - etaD * gradP[i][k];
              }
            }
            Real power = 0;
            for (int i = 0; i < 3; ++i)
            {
              Real along = 0; // (wc . grad) u_i
              for (int k = 0; k < 3; ++k)
              {
                along += wc[k] * gradU[i][k];
                if (step.law == Law::Viscoelastic)
                  power += volume * S[i][k] * gradU[i][k];
              }
              if (step.law != Law::Viscoelastic)
              {
                for (int a = 0; a < 4; ++a)
                  power -= volume / 4 * force[i] * U[a][i];
              }
              power -= tauC * volume * force[i] * along;
              power -= tauC / rho * volume * force[i] * gradPressure[i];
            }
            v.stress += power;
          }
        }
        for (int q = 0; q < s.points; ++q)
        {
          Real wq[3] = {0, 0, 0}, etaQ = 0;
          for (int a = 0; a < 4; ++a)
          {
            const Real l = s.rule(5 * q + a);
            for (int k = 0; k < 3; ++k)
              wq[k] += l * W[a][k];
            etaQ += l * Eta[a];
          }
          const Real speed2 = wq[0] * wq[0] + wq[1] * wq[1] + wq[2] * wq[2];
          const Real cc = 4 * etaQ / (rho * hk * hk);
          const Real t = s.rule(5 * q + 4) * distortion /
            ::Kokkos::sqrt(inertia + 4 * speed2 / (hk * hk) + cc * cc);
          for (int i = 0; i < 3; ++i)
          {
            Real along = 0;
            for (int k = 0; k < 3; ++k)
              along += wq[k] * gradU[i][k];
            v.stabilization += t * (rho * along * along + 2 * along * gradPressure[i]);
          }
        }
      }
    };

    /// @brief Sums over the faces of the boundary.
    struct FaceSums
    {
      /// @brief The integrals: seven per opening, then the wall.
      struct value_type
      {
        Real opening[MaxOpenings][7];
        Real interface, wallArea;
      };

      BloodState s; ///< Blood.
      StepData step; ///< Scalars of the step.

      /// @brief Starts a partial sum.
      KOKKOS_INLINE_FUNCTION void init(value_type& v) const
      {
        for (int k = 0; k < MaxOpenings; ++k)
        {
          for (int m = 0; m < 7; ++m)
            v.opening[k][m] = 0;
        }
        v.interface = 0;
        v.wallArea = 0;
      }

      /// @brief Adds two partial sums.
      KOKKOS_INLINE_FUNCTION void join(value_type& v, const value_type& w) const
      {
        for (int k = 0; k < MaxOpenings; ++k)
        {
          for (int m = 0; m < 7; ++m)
            v.opening[k][m] += w.opening[k][m];
        }
        v.interface += w.interface;
        v.wallArea += w.wallArea;
      }

      /// @brief Adds a face.
      KOKKOS_INLINE_FUNCTION void operator()(const int f, value_type& v) const
      {
        const int N = s.nodes;
        int d[3];
        Real X[3][3], U[3][3];
        for (int a = 0; a < 3; ++a)
        {
          d[a] = s.faceVertices(3 * f + a);
          for (int k = 0; k < 3; ++k)
          {
            X[a][k] = s.coordinates(d[a] + k * N);
            U[a][k] = s.next(d[a] + k * N);
          }
        }
        Real e1[3], e2[3];
        for (int k = 0; k < 3; ++k)
        {
          e1[k] = X[1][k] - X[0][k];
          e2[k] = X[2][k] - X[0][k];
        }
        Real n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
          e1[0] * e2[1] - e1[1] * e2[0]};
        const Real twice = ::Kokkos::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        const Real area = twice / 2;
        for (int k = 0; k < 3; ++k)
          n[k] /= twice;
        const int kind = s.faceKind(f);
        if (kind == WallFace)
        {
          v.wallArea += area;
          for (int a = 0; a < 3; ++a)
          {
            for (int b = 0; b < 3; ++b)
            {
              const Real m = area * (a == b ? 2 : 1) / 12;
              for (int k = 0; k < 3; ++k)
              {
                const int e = d[a] + k * N;
                v.interface += m * U[b][k] *
                  (step.robin * (U[a][k] - s.wallVelocity(e)) +
                    step.tractionSign * s.traction(e));
              }
            }
          }
          return;
        }
        const bool inlet = kind == 0;
        const Real datum = inlet ? step.inletPressure : step.outletBase[kind - 1];
        const Real resistance = inlet ? Real(0) : step.outletResistance[kind - 1];
        const Real damping = inlet ? step.inletDamping : Real(0);
        Real normal[3], meshNormal[3], relative[3];
        Real flow = 0, through = 0, pressure = 0;
        for (int a = 0; a < 3; ++a)
        {
          normal[a] = 0;
          meshNormal[a] = 0;
          relative[a] = 0;
          for (int k = 0; k < 3; ++k)
          {
            const Real w = s.meshVelocity(d[a] + k * N);
            normal[a] += U[a][k] * n[k];
            meshNormal[a] += w * n[k];
            relative[a] += (s.velocity(d[a] + k * N) - w) * n[k];
          }
          flow += (normal[a] - meshNormal[a]) * area / 3;
          through += normal[a] * area / 3;
          pressure += s.pressureNext(d[a]) * area / 3;
        }
        Real carried = 0;
        for (int orbit = 0; orbit < 2; ++orbit)
        {
          for (int q = 0; q < 3; ++q)
          {
            Real leaving = 0, speed2 = 0;
            Real u[3] = {0, 0, 0};
            for (int a = 0; a < 3; ++a)
            {
              const Real l = getFacePoint(orbit, a == q);
              leaving += l * relative[a];
              for (int k = 0; k < 3; ++k)
                u[k] += l * U[a][k];
            }
            for (int k = 0; k < 3; ++k)
              speed2 += u[k] * u[k];
            if (leaving > 0)
              carried += getFaceWeight(orbit) * leaving * speed2;
          }
        }
        Real resisted = 0, damped = 0;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
          {
            const Real m = area * (a == b ? 2 : 1) / 12;
            Real dot = 0;
            for (int k = 0; k < 3; ++k)
              dot += (U[a][k] - s.meshVelocity(d[a] + k * N)) * U[b][k];
            resisted += m * (normal[a] - meshNormal[a]) * normal[b];
            damped += m * (dot - (normal[a] - meshNormal[a]) * normal[b]);
          }
        }
        Real* o = v.opening[kind];
        o[0] += area;
        o[1] += flow;
        o[2] += pressure;
        o[3] -= datum * through;
        o[4] -= resistance * resisted;
        o[5] -= damping * damped;
        o[6] -= Real(0.5) * step.density * area * carried;
      }
    };
  }

  std::array<Real, MaxOpenings> getOpeningAreas(const BloodState& state)
  {
    StepData step;
    FaceSums::value_type faces;
    ::Kokkos::parallel_reduce("BloodSums::areas",
      ::Kokkos::RangePolicy<Exec>(0, state.faces), FaceSums{state, step}, faces);
    std::array<Real, MaxOpenings> areas;
    for (int k = 0; k < MaxOpenings; ++k)
      areas[k] = faces.opening[k][0];
    return areas;
  }

  BloodSums getBloodSums(const BloodState& state, const StepData& step)
  {
    BloodSums sums;
    CellSums::value_type cells;
    ::Kokkos::parallel_reduce("BloodSums::cells",
      ::Kokkos::RangePolicy<Exec>(0, state.cells), CellSums{state, step}, cells);
    sums.kinetic = cells.kinetic;
    sums.kineticOld = cells.kineticOld;
    sums.timePower = cells.time;
    sums.viscousPower = cells.viscous;
    sums.stabilizationPower = cells.stabilization;
    sums.stressPower = cells.stress;
    FaceSums::value_type faces;
    ::Kokkos::parallel_reduce("BloodSums::faces",
      ::Kokkos::RangePolicy<Exec>(0, state.faces), FaceSums{state, step}, faces);
    for (int k = 0; k < MaxOpenings; ++k)
    {
      OpeningSums& o = sums.openings[k];
      o.area = faces.opening[k][0];
      o.flow = faces.opening[k][1];
      o.pressure = o.area > 0 ? faces.opening[k][2] / o.area : Real(0);
      o.pressurePower = faces.opening[k][3];
      o.resistancePower = faces.opening[k][4];
      o.dampingPower = faces.opening[k][5];
      o.outflowPower = faces.opening[k][6];
    }
    sums.interfacePower = faces.interface;
    sums.wallArea = faces.wallArea;
    const int N = state.nodes;
    const auto next = state.next;
    const auto wallVelocity = state.wallVelocity;
    const auto onWall = state.onWall;
    Real slip = 0, speed = 0;
    ::Kokkos::parallel_reduce(
      "BloodSums::nodes", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i, Real& a, Real& b) {
        Real u2 = 0, d2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real u = next(i + k * N);
          const Real d = u - wallVelocity(i + k * N);
          u2 += u * u;
          d2 += d * d;
        }
        b = ::Kokkos::max(b, ::Kokkos::sqrt(u2));
        if (onWall(i))
          a = ::Kokkos::max(a, ::Kokkos::sqrt(d2));
      },
      ::Kokkos::Max<Real>(slip), ::Kokkos::Max<Real>(speed));
    sums.slip = slip;
    sums.largestSpeed = speed;
    return sums;
  }
}
