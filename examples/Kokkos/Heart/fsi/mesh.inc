  // Motion of the fluid mesh of the atrial FSI: the displacement of the wall
  // is extended into the cavity as a harmonic field, on the reference mesh.
  // Its matrix does not change, so it is built once on the host and kept on
  // the device, where a Jacobi conjugate gradient started from the field of
  // the step before solves the three components at once. Included inside the
  // anonymous namespace of AtriumThrombosis.cpp, after rheology/flow.inc.

  /// @brief Laplacian of the reference mesh (CSR, by scalar dof) and the
  ///        work vectors of its conjugate gradient.
  struct MeshMotion
  {
      int nodes = 0;
      IntView offsets, columns;
      RealView values;
      RealView inverseDiagonal;
      IntView interior;   ///< 1 at the vertices off the boundary.
      RealView residual, direction, product; ///< 3 nodes each.
      Real tolerance = 1e-5;
      int maxIterations = 2000;
  };

  /**
   * @brief Builds the Laplacian of the mesh.
   * @param cellVertices Four dofs per cell. @param x Reference coordinates,
   *        component k of dof i at i + k nodes.
   * @param boundary Nonzero at the dofs of the boundary.
   */
  MeshMotion makeMeshMotion(const std::vector<int>& cellVertices,
    const Rodin::Math::Vector<Real>& x, const std::vector<char>& boundary)
  {
    const size_t nodes = boundary.size(), cells = cellVertices.size() / 4;
    std::vector<std::vector<std::pair<int, Real>>> rows(nodes);
    for (size_t c = 0; c < cells; ++c)
    {
      const int* d = &cellVertices[4 * c];
      Real J[3][3];
      for (int k = 0; k < 3; ++k)
      {
        for (int m = 0; m < 3; ++m)
          J[k][m] = x(d[m + 1] + k * nodes) - x(d[0] + k * nodes);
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
      const Real volume = std::abs(det) / 6;
      for (int a = 0; a < 4; ++a)
      {
        for (int b = 0; b < 4; ++b)
        {
          rows[d[a]].emplace_back(d[b],
            volume * (G[a][0] * G[b][0] + G[a][1] * G[b][1] + G[a][2] * G[b][2]));
        }
      }
    }
    std::vector<int> offsets(nodes + 1, 0), columns, interior(nodes);
    std::vector<Real> values, inverse(nodes, 0);
    for (size_t i = 0; i < nodes; ++i)
    {
      auto& row = rows[i];
      std::sort(row.begin(), row.end(),
        [](const auto& p, const auto& q) { return p.first < q.first; });
      for (size_t e = 0; e < row.size(); ++e)
      {
        if (e > 0 && row[e].first == row[e - 1].first)
          values.back() += row[e].second;
        else
        {
          columns.push_back(row[e].first);
          values.push_back(row[e].second);
        }
        if (row[e].first == static_cast<int>(i))
          inverse[i] += row[e].second;
      }
      std::vector<std::pair<int, Real>>().swap(row);
      offsets[i + 1] = static_cast<int>(columns.size());
      inverse[i] = 1 / inverse[i];
      interior[i] = boundary[i] ? 0 : 1;
    }
    MeshMotion res;
    res.nodes = static_cast<int>(nodes);
    res.offsets = upload("MeshMotion::offsets", offsets.data(), offsets.size());
    res.columns = upload("MeshMotion::columns", columns.data(), columns.size());
    res.values = upload("MeshMotion::values", values.data(), values.size());
    res.inverseDiagonal = upload("MeshMotion::inverseDiagonal", inverse.data(), nodes);
    res.interior = upload("MeshMotion::interior", interior.data(), nodes);
    res.residual = RealView("MeshMotion::residual", 3 * nodes);
    res.direction = RealView("MeshMotion::direction", 3 * nodes);
    res.product = RealView("MeshMotion::product", 3 * nodes);
    return res;
  }

  /**
   * @brief Makes a displacement harmonic in the cavity.
   * @param d On entry, the displacement of the boundary at its vertices and a
   *        guess elsewhere; on return, the harmonic field with those values on
   *        the boundary.
   * @return The iterations of the conjugate gradient.
   */
  int extend(const MeshMotion& m, const RealView& d)
  {
    const int N = m.nodes;
    const auto offsets = m.offsets;
    const auto columns = m.columns;
    const auto values = m.values;
    const auto inverse = m.inverseDiagonal;
    const auto interior = m.interior;
    const auto r = m.residual;
    const auto p = m.direction;
    const auto q = m.product;
    // r = -K d at the interior vertices, and the size the residual would have
    // from a zero guess: that of K applied to the boundary values alone.
    Real scale2 = 0, rz = 0;
    ::Kokkos::parallel_reduce(
      "MeshMotion::residual", ::Kokkos::RangePolicy<Exec>(0, N),
      KOKKOS_LAMBDA(const int i, Real& scale, Real& dot) {
        for (int k = 0; k < 3; ++k)
        {
          Real all = 0, lift = 0;
          if (interior(i))
          {
            for (int e = offsets(i); e < offsets(i + 1); ++e)
            {
              const Real v = values(e) * d(columns(e) + k * N);
              all += v;
              if (!interior(columns(e)))
                lift += v;
            }
          }
          r(i + k * N) = -all;
          p(i + k * N) = -inverse(i) * all;
          scale += inverse(i) * lift * lift;
          dot += inverse(i) * all * all;
        }
      },
      scale2, rz);
    if (!(scale2 > 0))
      return 0;
    const Real target = m.tolerance * m.tolerance * scale2;
    int iterations = 0;
    while (rz > target && iterations < m.maxIterations)
    {
      Real pq = 0;
      ::Kokkos::parallel_reduce(
        "MeshMotion::product", ::Kokkos::RangePolicy<Exec>(0, N),
        KOKKOS_LAMBDA(const int i, Real& dot) {
          for (int k = 0; k < 3; ++k)
          {
            Real sum = 0;
            if (interior(i))
            {
              for (int e = offsets(i); e < offsets(i + 1); ++e)
                sum += values(e) * p(columns(e) + k * N);
            }
            q(i + k * N) = sum;
            dot += p(i + k * N) * sum;
          }
        },
        pq);
      const Real alpha = rz / pq;
      Real next = 0;
      ::Kokkos::parallel_reduce(
        "MeshMotion::update", ::Kokkos::RangePolicy<Exec>(0, 3 * N),
        KOKKOS_LAMBDA(const int e, Real& dot) {
          d(e) += alpha * p(e);
          r(e) -= alpha * q(e);
          dot += inverse(e % N) * r(e) * r(e);
        },
        next);
      const Real beta = next / rz;
      rz = next;
      ::Kokkos::parallel_for(
        "MeshMotion::direction", ::Kokkos::RangePolicy<Exec>(0, 3 * N),
        KOKKOS_LAMBDA(const int e) { p(e) = inverse(e % N) * r(e) + beta * p(e); });
      ++iterations;
    }
    return iterations;
  }
