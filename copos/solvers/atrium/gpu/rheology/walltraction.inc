  // The wall shear stress from the balance of momentum of the cells at the wall.
  // Included verbatim inside the anonymous namespace of the drivers, after
  // rheology/flow.inc and rheology/fused.inc.

  /**
   * @brief Shear stress of the wall that balances the momentum of its cells.
   *
   * At a vertex i of the wall, with its test function phi_i and the outward
   * normal n, the momentum equation in weak form gives
   *
   *   A_i tau_i = sum_K int_K T grad phi_i + (rho a + grad p) phi_i,
   *
   * with A_i a third of the area of its faces, T = eta grad u + E the stress of
   * the momentum equation without the pressure, as momentumStress() leaves it for
   * the solver, and a the acceleration. On a moving mesh a is that of its vertices
   * plus the convection by u* - w, w the velocity of the mesh, and the area is
   * that of the mesh of the step. This is the equation that the no-slip
   * condition takes the place of. The part along n is removed.
   *
   * updateTracers() takes the gradient of the velocity at the vertex as the mean
   * of its cells. That is the gradient at a third of a cell from the wall, and
   * the stress is low by h/(2 R) in a tube of radius R. The pressure gradient
   * and the acceleration give here the change of the stress across the cells, and
   * the error of its mean is of second order. The terms of the stabilisation are
   * left out.
   *
   * @param d Vertex data; wallStress is written, zero off the wall.
   * @param f Coefficients of the last system of the momentum equation.
   * @param u Velocity of the step. @param p Pressure of the step.
   * @param rho Density. @param dtEff Time step of the scheme, as FlowCoefficients.
   * @param meshVelocity Velocity of the mesh; empty if it is fixed.
   */
  void balanceWallStress(const FlowData& d, const FusedFields& f, const RealView& u,
    const RealView& p, Real rho, Real dtEff, const RealView& meshVelocity = {})
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto neighbours = d.cellNeighbours;
    const auto wall = d.wallNormal;
    const bool moving = meshVelocity.extent(0) > 0;
    const auto traction = d.wallStress;
    ::Kokkos::parallel_for(
      "Flow::balanceWallStress", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real force[3] = {0, 0, 0}, area = 0;
        if (onWall(wall, i, nodes))
        {
          for (int k = offsets(i); k < offsets(i + 1); ++k)
          {
            int v[4];
            int own = 0; // The place of the vertex i in the cell.
            for (int a = 0; a < 4; ++a)
            {
              v[a] = cv(4 * incident(k) + a);
              if (v[a] == i)
                own = a;
            }
            Real J[3][3], g[4][3];
            for (int r = 0; r < 3; ++r)
            {
              for (int a = 1; a < 4; ++a)
                J[r][a - 1] = x(v[a] + r * nodes) - x(v[0] + r * nodes);
            }
            const Real volume = ::Kokkos::fabs(barycentricGradients(J, g)) / 6;
            for (int a = 0; a < 4; ++a)
            {
              // The face across the vertex a, of the wall, has the area 3 |K| |g_a|.
              if (a != own && neighbours(4 * incident(k) + a) == -1)
                area += volume *
                  ::Kokkos::sqrt(g[a][0] * g[a][0] + g[a][1] * g[a][1] + g[a][2] * g[a][2]);
            }
            Real eta = 0, etaD = 0;
            for (int a = 0; a < 4; ++a)
            {
              eta += f.viscosity(v[a]) / 4;
              etaD += f.increment(v[a]) / 4;
            }
            Real mass[4]; // int phi_i phi_a = volume (1 + delta_ia)/20.
            for (int a = 0; a < 4; ++a)
              mass[a] = volume * (a == own ? 2 : 1) / 20;
            Real carried[3] = {0, 0, 0}; // int (u* - w) phi_i.
            for (int c = 0; c < 3; ++c)
            {
              for (int a = 0; a < 4; ++a)
                carried[c] += mass[a] *
                  (f.advecting(v[a] + c * nodes) -
                    (moving ? meshVelocity(v[a] + c * nodes) : Real(0)));
            }
            Real E[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
            for (int b = 0; b < 3; ++b)
            {
              for (int a = 0; a < 4; ++a)
              {
                E[0][b] += f.extra0(v[a] + b * nodes) / 4;
                E[1][b] += f.extra1(v[a] + b * nodes) / 4;
                E[2][b] += f.extra2(v[a] + b * nodes) / 4;
              }
            }
            for (int c = 0; c < 3; ++c)
            {
              for (int a = 0; a < 4; ++a)
                force[c] += rho / dtEff * mass[a] *
                  (u(v[a] + c * nodes) - f.past(v[a] + c * nodes));
              for (int b = 0; b < 3; ++b)
              {
                Real slope = 0, past = 0;
                for (int a = 0; a < 4; ++a)
                {
                  slope += u(v[a] + c * nodes) * g[a][b];
                  past += f.velocity(v[a] + c * nodes) * g[a][b];
                }
                force[c] += volume * (eta * slope - etaD * past + E[c][b]) * g[own][b] +
                  rho * slope * carried[b];
              }
              for (int a = 0; a < 4; ++a)
                force[c] += volume / 4 * p(v[a]) * g[a][c];
            }
          }
        }
        const Real n[3] = {wall(i), wall(i + nodes), wall(i + 2 * nodes)};
        const Real normal = force[0] * n[0] + force[1] * n[1] + force[2] * n[2];
        for (int c = 0; c < 3; ++c)
          traction(i + c * nodes) =
            area > 0 ? (force[c] - normal * n[c]) / area : Real(0);
      });
  }
