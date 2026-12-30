  /// @brief Where the characteristic of a vertex ends.
  enum class Foot
  {
    Still,   ///< u = 0 at the vertex (the wall): it does not move.
    Inside,  ///< In the cell c, at the barycentric coordinates b.
    Opening, ///< Beyond an opening; c and b are where it left.
    Wall     ///< Brought back to a face of the wall; findFoot() alone tells it.
  };

  /**
   * @brief Locates the foot X of a characteristic by walking from the cell c
   *        across the face of the most negative barycentric coordinate. When
   *        the walk meets the boundary the foot is brought back to that face.
   * @param[in,out] c Starting cell; the cell of the foot.
   * @param[out] b Barycentric coordinates of the foot in c.
   * @return Inside, or Opening or Wall for a foot brought back to a face of the
   *         boundary (Wall also for a walk that does not end).
   */
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION Foot findFoot(const Real X[3], int& c, Real b[4],
    const Ints& cv, const Ints& neighbours, const Reals& x, int nodes)
  {
    Foot state = Foot::Inside;
    for (int walk = 0; walk < 512; ++walk)
    {
      // Barycentric coordinates of X in the cell c.
      Real P[4][3];
      for (int a = 0; a < 4; ++a)
      {
        for (int k = 0; k < 3; ++k)
          P[a][k] = x(cv(4 * c + a) + k * nodes);
      }
      Real J[3][3], r[3];
      for (int k = 0; k < 3; ++k)
      {
        for (int a = 1; a < 4; ++a)
          J[k][a - 1] = P[a][k] - P[0][k];
        r[k] = X[k] - P[0][k];
      }
      const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
        J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
        J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
      b[1] = (r[0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
               J[0][1] * (r[1] * J[2][2] - J[1][2] * r[2]) +
               J[0][2] * (r[1] * J[2][1] - J[1][1] * r[2])) /
        det;
      b[2] = (J[0][0] * (r[1] * J[2][2] - J[1][2] * r[2]) -
               r[0] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
               J[0][2] * (J[1][0] * r[2] - r[1] * J[2][0])) /
        det;
      b[3] = (J[0][0] * (J[1][1] * r[2] - r[1] * J[2][1]) -
               J[0][1] * (J[1][0] * r[2] - r[1] * J[2][0]) +
               r[0] * (J[1][0] * J[2][1] - J[1][1] * J[2][0])) /
        det;
      b[0] = 1 - b[1] - b[2] - b[3];
      int out = 0;
      for (int a = 1; a < 4; ++a)
      {
        if (b[a] < b[out])
          out = a;
      }
      if (b[out] >= -1e-12)
        break;
      const int next = neighbours(4 * c + out);
      if (next >= 0 && walk < 511)
      {
        c = next;
        continue;
      }
      // Beyond the boundary (or a walk that does not end): back to the cell.
      state = next == -2 ? Foot::Opening : Foot::Wall;
      Real sum = 0;
      for (int a = 0; a < 4; ++a)
      {
        if (b[a] < 0)
          b[a] = 0;
        sum += b[a];
      }
      for (int a = 0; a < 4; ++a)
        b[a] /= sum;
      break;
    }
    return state;
  }

  /// @brief findFoot(). @return Whether the walk left through an opening.
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION bool locateFoot(const Real X[3], int& c, Real b[4],
    const Ints& cv, const Ints& neighbours, const Reals& x, int nodes)
  {
    return findFoot(X, c, b, cv, neighbours, x, nodes) == Foot::Opening;
  }

  /**
   * @brief Traces the characteristic of vertex i back over @p substeps stored
   *        snapshots of the cycle, ending at snapshot @p first, with one
   *        sub-step per snapshot and no interpolation until the end.
   * @param replay Stored velocities, 3 n per snapshot.
   * @param dtSub Time between two snapshots (s).
   * @param[out] c Cell of the foot. @param[out] b Its barycentric coordinates.
   */
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION Foot traceFoot(int i, const Reals& replay, int snapshots, int first,
    int substeps, Real dtSub, const Ints& cv, const Ints& neighbours, const Ints& offsets,
    const Ints& incident, const Reals& x, int nodes, int& c, Real b[4])
  {
    Real X[3];
    for (int k = 0; k < 3; ++k)
      X[k] = x(i + k * nodes);
    c = incident(offsets(i));
    b[0] = 1;
    b[1] = b[2] = b[3] = 0;
    for (int j = 0; j < substeps; ++j)
    {
      const int snapshot = ((first - j) % snapshots + snapshots) % snapshots;
      const long base = 3L * snapshot * nodes;
      // Velocity at the current point: the first sub-step is at the vertex.
      Real u[3] = {0, 0, 0};
      if (j == 0)
      {
        for (int k = 0; k < 3; ++k)
          u[k] = replay(base + i + k * nodes);
      }
      else
      {
        for (int a = 0; a < 4; ++a)
        {
          const int v = cv(4 * c + a);
          for (int k = 0; k < 3; ++k)
            u[k] += b[a] * replay(base + v + k * nodes);
        }
      }
      Real move2 = 0;
      for (int k = 0; k < 3; ++k)
      {
        const Real step = dtSub * u[k];
        X[k] -= step;
        move2 += step * step;
      }
      if (move2 == 0 && j == 0)
        return Foot::Still;
      if (locateFoot(X, c, b, cv, neighbours, x, nodes))
        return Foot::Opening;
    }
    return Foot::Inside;
  }

  /// @return Whether vertex v lies on a vein (it has a vein normal).
  template <class Reals>
  KOKKOS_INLINE_FUNCTION bool onVein(const Reals& vein, int v, int nodes)
  {
    return vein(v) != 0 || vein(v + nodes) != 0 || vein(v + 2 * nodes) != 0;
  }

  /**
   * @brief The feet of every vertex for one phase of the stored cycle, as
   *        traceFoot() returns them: code(i) is the cell of the foot (Inside),
   *        -1 (Still) or -2 - cell (Opening), and weight(i + a nodes) its
   *        barycentric coordinates. Empty views: the kernels trace instead.
   */
  template <class Ints, class Reals>
  struct FootTableT
  {
      Ints code;
      Reals weight;
  };

  /// @return The code of a foot in a FootTableT.
  KOKKOS_INLINE_FUNCTION int footCode(Foot foot, int c)
  {
    return foot == Foot::Still ? -1 : foot == Foot::Inside ? c : -2 - c;
  }

  /// @brief The foot of vertex i stored in a FootTableT.
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION Foot storedFoot(
    int i, const Ints& code, const Reals& weight, int nodes, int& c, Real b[4])
  {
    const int k = code(i);
    if (k == -1)
      return Foot::Still;
    c = k >= 0 ? k : -2 - k;
    for (int a = 0; a < 4; ++a)
      b[a] = weight(i + a * nodes);
    return k >= 0 ? Foot::Inside : Foot::Opening;
  }

  /**
   * @brief traceFoot() from an arbitrary point of the domain, for the levels
   *        of the wall columns: unlike traceFoot(), which starts at a vertex
   *        and reads the velocity there, every sub-step interpolates the
   *        velocity at the current point, the first one included.
   * @param X0 The point (m). @param c0 A cell at or near it; the walk of
   *        findFoot() reaches the one that holds it.
   * @param[out] c Cell of the foot. @param[out] b Its barycentric coordinates.
   */
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION Foot traceFootFrom(const Real X0[3], int c0, const Reals& replay,
    int snapshots, int first, int substeps, Real dtSub, const Ints& cv,
    const Ints& neighbours, const Reals& x, int nodes, int& c, Real b[4])
  {
    Real X[3] = {X0[0], X0[1], X0[2]};
    c = c0;
    if (findFoot(X, c, b, cv, neighbours, x, nodes) == Foot::Opening)
      return Foot::Opening;
    for (int j = 0; j < substeps; ++j)
    {
      const int snapshot = ((first - j) % snapshots + snapshots) % snapshots;
      const long base = 3L * snapshot * nodes;
      Real u[3] = {0, 0, 0};
      for (int a = 0; a < 4; ++a)
      {
        const int v = cv(4 * c + a);
        for (int k = 0; k < 3; ++k)
          u[k] += b[a] * replay(base + v + k * nodes);
      }
      for (int k = 0; k < 3; ++k)
        X[k] -= dtSub * u[k];
      if (locateFoot(X, c, b, cv, neighbours, x, nodes))
        return Foot::Opening;
    }
    return Foot::Inside;
  }

  /**
   * @brief The displacement of the characteristic of a point of the layer:
   *        the same walk as traceFootFrom(), but it returns where the foot
   *        went rather than the cell it fell in, so that the layer can be
   *        advected in the coordinates of the wall.
   * @param[out] move X_foot - X0, the displacement over the step (m).
   * @return Whether the path left through an opening.
   */
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION bool traceDisplacement(const Real X0[3], int c0,
    const Reals& replay, int snapshots, int first, int substeps, Real dtSub, const Ints& cv,
    const Ints& neighbours, const Reals& x, int nodes, Real move[3])
  {
    Real X[3] = {X0[0], X0[1], X0[2]};
    int c = c0;
    Real b[4];
    bool opening = findFoot(X, c, b, cv, neighbours, x, nodes) == Foot::Opening;
    for (int j = 0; j < substeps && !opening; ++j)
    {
      const int snapshot = ((first - j) % snapshots + snapshots) % snapshots;
      const long base = 3L * snapshot * nodes;
      Real u[3] = {0, 0, 0};
      for (int a = 0; a < 4; ++a)
      {
        const int v = cv(4 * c + a);
        for (int k = 0; k < 3; ++k)
          u[k] += b[a] * replay(base + v + k * nodes);
      }
      for (int k = 0; k < 3; ++k)
        X[k] -= dtSub * u[k];
      opening = locateFoot(X, c, b, cv, neighbours, x, nodes);
    }
    for (int k = 0; k < 3; ++k)
      move[k] = X[k] - X0[k];
    return opening;
  }

  /**
   * @brief Barycentric coordinates of the orthogonal projection of @p X on
   *        the plane of a triangle. For X at a vertex they are exactly that
   *        vertex, which is what makes the advection of the layer the
   *        identity when the blood does not move.
   */
  KOKKOS_INLINE_FUNCTION void triangleWeights(
    const Real X[3], const Real P0[3], const Real P1[3], const Real P2[3], Real b[3])
  {
    Real e1[3], e2[3], r[3];
    for (int k = 0; k < 3; ++k)
    {
      e1[k] = P1[k] - P0[k];
      e2[k] = P2[k] - P0[k];
      r[k] = X[k] - P0[k];
    }
    Real a11 = 0, a12 = 0, a22 = 0, r1 = 0, r2 = 0;
    for (int k = 0; k < 3; ++k)
    {
      a11 += e1[k] * e1[k];
      a12 += e1[k] * e2[k];
      a22 += e2[k] * e2[k];
      r1 += e1[k] * r[k];
      r2 += e2[k] * r[k];
    }
    const Real det = a11 * a22 - a12 * a12;
    if (!(::Kokkos::fabs(det) > 0))
    {
      b[0] = 1;
      b[1] = b[2] = 0;
      return;
    }
    b[1] = (a22 * r1 - a12 * r2) / det;
    b[2] = (a11 * r2 - a12 * r1) / det;
    b[0] = 1 - b[1] - b[2];
  }

  /**
   * @brief Locates @p X on a triangulated wall by walking from the triangle
   *        @p t across the edge of the most negative coordinate, the surface
   *        counterpart of findFoot(). A walk that meets the rim of an
   *        opening, or that does not end, stops there with the coordinates
   *        clamped and renormalised, so the value stays a convex average.
   * @param tri Three vertices per triangle. @param nb The triangle across the
   *        edge opposite each vertex, -1 at the rim.
   * @return Whether @p X was found inside the wall.
   */
  template <class Ints, class Reals>
  KOKKOS_INLINE_FUNCTION bool walkSurface(
    const Real X[3], int& t, Real b[3], const Ints& tri, const Ints& nb, const Reals& x,
    int nodes)
  {
    for (int step = 0; step < 256; ++step)
    {
      Real P[3][3];
      for (int a = 0; a < 3; ++a)
      {
        for (int k = 0; k < 3; ++k)
          P[a][k] = x(tri(3 * t + a) + k * nodes);
      }
      triangleWeights(X, P[0], P[1], P[2], b);
      int out = 0;
      for (int a = 1; a < 3; ++a)
      {
        if (b[a] < b[out])
          out = a;
      }
      if (b[out] >= -1e-12)
        return true;
      const int next = nb(3 * t + out);
      if (next < 0 || step == 255)
      {
        Real sum = 0;
        for (int a = 0; a < 3; ++a)
        {
          if (b[a] < 0)
            b[a] = 0;
          sum += b[a];
        }
        for (int a = 0; a < 3; ++a)
          b[a] /= sum;
        return false;
      }
      t = next;
    }
    return false;
  }
