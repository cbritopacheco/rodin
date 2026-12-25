  /**
   * @brief Inverts the straight triangular prism of one column tier,
   *        @f$ x(\lambda, \theta) = \sum_a \lambda_a [(1 - \theta)\,
   *        \mathrm{base}_a + \theta\, \mathrm{top}_a] @f$ (section 4.2 of the
   *        specification), by Newton on the physical residual from the
   *        barycenter.
   *
   * The caller interpolates with the six weights lambda_a (1 - theta) on the
   * lower tier and lambda_a theta on the upper one. A point outside the
   * prism beyond the tolerance, or a degenerate prism, is refused rather
   * than extrapolated silently.
   *
   * @param base The three lower vertices, 3 reals each.
   * @param top The three upper vertices, 3 reals each.
   * @param[out] lam Barycentric surface coordinates.
   * @param[out] theta Transverse coordinate in [0, 1].
   * @return Whether the point was resolved inside the prism.
   */
  KOKKOS_INLINE_FUNCTION bool invertPrism(const Real X[3], const Real base[9],
    const Real top[9], Real lam[3], Real& theta)
  {
    Real l1 = 1. / 3, l2 = 1. / 3, t = .5;
    for (int it = 0; it < 25; ++it)
    {
      Real c[3][3], r[3], dt_[3];
      for (int a = 0; a < 3; ++a)
      {
        for (int k = 0; k < 3; ++k)
          c[a][k] = (1 - t) * base[3 * a + k] + t * top[3 * a + k];
      }
      const Real l0 = 1 - l1 - l2;
      for (int k = 0; k < 3; ++k)
      {
        r[k] = l0 * c[0][k] + l1 * c[1][k] + l2 * c[2][k] - X[k];
        dt_[k] = l0 * (top[k] - base[k]) + l1 * (top[3 + k] - base[3 + k]) +
          l2 * (top[6 + k] - base[6 + k]);
      }
      // Solve J d = r with J = [c1 - c0, c2 - c0, dt_] by Cramer.
      Real J[3][3];
      for (int k = 0; k < 3; ++k)
      {
        J[k][0] = c[1][k] - c[0][k];
        J[k][1] = c[2][k] - c[0][k];
        J[k][2] = dt_[k];
      }
      const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
        J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
        J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
      if (!(::Kokkos::fabs(det) > 0))
        return false;
      const Real d0 = (r[0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
                        J[0][1] * (r[1] * J[2][2] - J[1][2] * r[2]) +
                        J[0][2] * (r[1] * J[2][1] - J[1][1] * r[2])) /
        det;
      const Real d1 = (J[0][0] * (r[1] * J[2][2] - J[1][2] * r[2]) -
                        r[0] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
                        J[0][2] * (J[1][0] * r[2] - r[1] * J[2][0])) /
        det;
      const Real d2 = (J[0][0] * (J[1][1] * r[2] - r[1] * J[2][1]) -
                        J[0][1] * (J[1][0] * r[2] - r[1] * J[2][0]) +
                        r[0] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])) /
        det;
      l1 -= d0;
      l2 -= d1;
      t -= d2;
      if (d0 * d0 + d1 * d1 + d2 * d2 < 1e-30)
        break;
    }
    lam[0] = 1 - l1 - l2;
    lam[1] = l1;
    lam[2] = l2;
    theta = t;
    // The physical residual and the bounds certify the inversion.
    Real scale = 0, res = 0;
    for (int k = 0; k < 3; ++k)
    {
      Real xk = 0;
      for (int a = 0; a < 3; ++a)
        xk += lam[a] * ((1 - t) * base[3 * a + k] + t * top[3 * a + k]);
      res += (xk - X[k]) * (xk - X[k]);
      scale += X[k] * X[k] + base[k] * base[k];
    }
    if (res > 1e-24 * (scale > 0 ? scale : Real(1)))
      return false;
    const Real tol = 1e-10;
    return lam[0] > -tol && lam[1] > -tol && lam[2] > -tol && t > -tol && t < 1 + tol;
  }

  /**
   * @brief Tributary areas and area-weighted normals of the vertices of a
   *        triangulated wall: @f$ A_a = \sum_{f \ni a} |f|/3 @f$ in the plane
   *        approximation of section 3, with the normal of each face
   *        accumulated with the same weight.
   * @param tri Three vertex indices per face.
   * @param xyz Coordinates, planar by component: xyz[v + k n].
   * @param[out] area One tributary area per vertex (those off the wall get 0).
   * @param[out] normal Unnormalized area-weighted normals, 3 per vertex; the
   *             caller orients and checks them against a probe point.
   */
  inline void tributaryAreas(const std::vector<int>& tri, const std::vector<Real>& xyz,
    size_t n, std::vector<Real>& area, std::vector<Real>& normal)
  {
    area.assign(n, 0);
    normal.assign(3 * n, 0);
    for (size_t f = 0; f + 2 < tri.size(); f += 3)
    {
      Real e1[3], e2[3], cr[3];
      for (int k = 0; k < 3; ++k)
      {
        e1[k] = xyz[tri[f + 1] + k * n] - xyz[tri[f] + k * n];
        e2[k] = xyz[tri[f + 2] + k * n] - xyz[tri[f] + k * n];
      }
      cr[0] = e1[1] * e2[2] - e1[2] * e2[1];
      cr[1] = e1[2] * e2[0] - e1[0] * e2[2];
      cr[2] = e1[0] * e2[1] - e1[1] * e2[0];
      const Real a2 =
        .5 * std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
      for (int a = 0; a < 3; ++a)
      {
        area[tri[f + a]] += a2 / 3;
        for (int k = 0; k < 3; ++k)
          normal[tri[f + a] + k * n] += cr[k] / 6;
      }
    }
  }
