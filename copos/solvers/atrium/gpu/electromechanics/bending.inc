  // Bending of the electromechanical wall. A membrane has none, and where the fibres
  // shorten it, it folds at the size of its triangles. The wall has a thickness h, so
  // its stiffness in bending is known: for the passive law at small strains, of modulus
  // 4 a in plane stress, and for its viscosity, of modulus 2 nu,
  //   D = 4 a h^3 / 12,   Dv = 2 nu h^3 / 12.
  // Every pair of triangles with a common edge is a hinge, whose angle gives the
  // curvature across the edge. On equilateral triangles the sum over the hinges is the
  // energy of a plate, D/2 times the integral of (Lap w)^2, up to a term of the
  // boundary; on right ones it is within 25 % of it. It is taken quadratic in the
  // displacement from the shape without bending, so that its matrix is constant
  // (Grinspun, Hirani, Desbrun and Schroder 2003; Bergou, Wardetzky, Harmon, Zorin and
  // Grinspun 2006). Included verbatim before electromechanics/dynamics.inc.

  /// @brief The pairs of triangles with a common edge.
  struct Hinges
  {
      std::vector<int> vertices; ///< Four each: the ends of the edge and the two others.
      std::vector<Real> weights; ///< Four each: the energy is D/2 |sum_a w_a u_a|^2.

      size_t count() const { return vertices.size() / 4; }
  };

  /// @brief Finds the hinges of a surface and their weights.
  inline Hinges makeHinges(const WallMesh& m)
  {
    std::map<std::pair<int, int>, std::array<int, 2>> edges; // the opposite vertices
    for (size_t t = 0; t < m.triangleCount(); ++t)
    {
      for (int a = 0; a < 3; ++a)
      {
        const int i = m.triangles[3 * t + a], j = m.triangles[3 * t + (a + 1) % 3];
        const int k = m.triangles[3 * t + (a + 2) % 3];
        const auto [edge, first] = edges.try_emplace(std::minmax(i, j), std::array{k, -1});
        if (!first)
          edge->second[1] = k;
      }
    }
    // Cotangent of the angle at p of the triangle p, q, r, and twice its area.
    const auto cotangent = [&](int p, int q, int r, Real& twice) {
      Real u[3], v[3], n[3];
      for (int k = 0; k < 3; ++k)
      {
        u[k] = m.x[3 * q + k] - m.x[3 * p + k];
        v[k] = m.x[3 * r + k] - m.x[3 * p + k];
      }
      crossProduct(u, v, n);
      twice = std::sqrt(dotProduct(n, n));
      return dotProduct(u, v) / twice;
    };
    Hinges h;
    for (const auto& [ends, others] : edges)
    {
      if (others[1] < 0)
        continue;
      const int i = ends.first, j = ends.second, k = others[0], l = others[1];
      Real first = 0, second = 0;
      const Real atI[2] = {cotangent(i, j, k, first), cotangent(i, j, l, second)};
      const Real atJ[2] = {cotangent(j, i, k, first), cotangent(j, i, l, second)};
      // For equilateral triangles of side e and height h the sum of the weights times u,
      // without the scale, is e h (k_t / 3 - k_n), with the curvatures along and across the
      // edge, and the mean of its square over the three directions is (e h Lap w)^2 / 3.
      const Real scale = std::sqrt(2 / (first + second));
      h.vertices.insert(h.vertices.end(), {i, j, k, l});
      h.weights.insert(h.weights.end(), {scale * (atJ[0] + atJ[1]), scale * (atI[0] + atI[1]),
        -scale * (atI[0] + atJ[0]), -scale * (atI[1] + atJ[1])});
    }
    return h;
  }
