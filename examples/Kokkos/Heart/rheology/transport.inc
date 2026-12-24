  // Step 2 of the elastic splitting (file header of AtriumRheology.cpp): psi,
  // the aggregate size and the tracers at the feet of the characteristics, of
  // first or limited second order. Included verbatim inside the anonymous
  // namespace of the drivers, after rheology/flow.inc.

  /**
   * @brief Step 2: psi and n at the feet of the characteristics.
   *
   * For every vertex the foot X = x - dt u, u the velocity of FlowData::velocity
   * at the vertex, is located by walking from a cell of the vertex across the
   * face of the most negative barycentric coordinate. Inside the mesh the
   * values of the four vertices of the cell are interpolated; when the walk
   * meets the boundary the foot is brought back to that face, and the values
   * are those of the inflow (an opening) or the current ones (the wall).
   *
   * This function locates the feet and keeps their cell, barycentric
   * coordinates and state; interpolateFeet() takes the values.
   *
   * @param d Vertex data; velocity is read, foot* are written.
   * @param dt Time step.
   */
  void locateFeet(const FlowData& d, Real dt)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto u = d.velocity;
    const auto cell = d.footCell;
    const auto state = d.footState;
    const auto weights = d.footWeights;
    ::Kokkos::parallel_for(
      "Flow::locateFeet", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real X[3], move2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real step = dt * u(i + k * nodes);
          X[k] = x(i + k * nodes) - step;
          move2 += step * step;
        }
        int c = incident(offsets(i));
        if (move2 == 0)
        {
          cell(i) = c;
          state(i) = static_cast<int>(Foot::Still);
          return;
        }
        Real b[4];
        state(i) = static_cast<int>(findFoot(X, c, b, cv, neighbours, x, nodes));
        cell(i) = c;
        for (int a = 0; a < 4; ++a)
          weights(4 * i + a) = b[a];
      });
  }

  /**
   * @brief Gradients of the barycentric coordinates and volume of every cell,
   *        once for a mesh that does not move.
   * @param d Vertex data; coordinates is read, cellBasis (12 c + 3 a + k) and
   *        cellVolume are written.
   */
  void cellGeometry(const FlowData& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    const auto basis = d.cellBasis;
    const auto volume = d.cellVolume;
    ::Kokkos::parallel_for(
      "Flow::cellGeometry", ::Kokkos::RangePolicy<Exec>(0, d.cells),
      KOKKOS_LAMBDA(const int c) {
        Real X[4][3];
        for (int a = 0; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
            X[a][k] = x(cv(4 * c + a) + k * nodes);
        }
        Real J[3][3];
        for (int k = 0; k < 3; ++k)
        {
          for (int a = 1; a < 4; ++a)
            J[k][a - 1] = X[a][k] - X[0][k];
        }
        const Real det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
          J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
          J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
        Real g[4][3];
        g[1][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) / det;
        g[1][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) / det;
        g[1][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) / det;
        g[2][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) / det;
        g[2][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) / det;
        g[2][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) / det;
        g[3][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) / det;
        g[3][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) / det;
        g[3][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) / det;
        for (int k = 0; k < 3; ++k)
          g[0][k] = -(g[1][k] + g[2][k] + g[3][k]);
        for (int a = 0; a < 4; ++a)
        {
          for (int k = 0; k < 3; ++k)
            basis(12 * c + 3 * a + k) = g[a][k];
        }
        volume(c) = (det < 0 ? -det : det) / 6;
      });
  }

  /**
   * @brief Gradient of a vertex field at the vertices, the volume-weighted
   *        mean of its gradients in the cells of each vertex:
   *        fieldGradient(3 (i + k nodes) + j).
   * @param d Vertex data, with those of cellGeometry().
   * @param field Field. @param components Its blocks of `nodes` values.
   */
  void nodalGradient(const FlowData& d, const RealView& field, int components)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto basis = d.cellBasis;
    const auto volume = d.cellVolume;
    const auto gradient = d.fieldGradient;
    ::Kokkos::parallel_for(
      "Flow::nodalGradient", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real total = 0;
        for (int e = offsets(i); e < offsets(i + 1); ++e)
          total += volume(incident(e));
        for (int k = 0; k < components; ++k)
        {
          Real g[3] = {0, 0, 0};
          for (int e = offsets(i); e < offsets(i + 1); ++e)
          {
            const int c = incident(e);
            const Real w = volume(c);
            for (int a = 0; a < 4; ++a)
            {
              const Real value = w * field(cv(4 * c + a) + k * nodes);
              for (int j = 0; j < 3; ++j)
                g[j] += value * basis(12 * c + 3 * a + j);
            }
          }
          for (int j = 0; j < 3; ++j)
            gradient(3 * (i + k * nodes) + j) = g[j] / total;
        }
      });
  }

  /**
   * @brief Values of a vertex field at the feet of locateFeet().
   *
   * Order 1: linear interpolation in the cell of the foot. Order 2: to it is
   * added the fraction `blend` of the quadratic term built with the vertex
   * gradients of nodalGradient(),
   *   (1/2) sum_{a<b} l_a l_b (g_a - g_b).(x_b - x_a),
   * which makes the interpolation exact for a quadratic field whose vertex
   * gradients are exact, and the result is kept within the values at the
   * vertices of the cell (Bermejo & Staniforth, Mon. Wea. Rev. 120, 1992). With
   * blend < 1 the scheme keeps the fraction 1 - blend of the numerical
   * diffusion |u| h/2 of the first order, which damps the short waves that the
   * centred gradient does not. A foot brought back to the boundary is
   * interpolated linearly.
   *
   * @param d Vertex data with the feet (and fieldGradient for order 2).
   * @param from Field, `components` blocks of `nodes` values.
   * @param in Values taken by a foot beyond an opening.
   * @param to Result; a vertex that does not move keeps its value.
   * @param components Blocks of the field. @param order 1 or 2.
   * @param blend Fraction of the quadratic term, for order 2.
   */
  void interpolateFeet(const FlowData& d, const RealView& from, const RealView& in,
    const RealView& to, int components, int order, Real blend)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto x = d.coordinates;
    const auto cell = d.footCell;
    const auto state = d.footState;
    const auto weights = d.footWeights;
    const auto gradient = d.fieldGradient;
    const bool quadratic = order == 2;
    ::Kokkos::parallel_for(
      "Flow::interpolateFeet", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        const Foot foot = static_cast<Foot>(state(i));
        if (foot == Foot::Still)
        {
          for (int k = 0; k < components; ++k)
            to(i + k * nodes) = from(i + k * nodes);
          return;
        }
        const bool opening = foot == Foot::Opening;
        const int c = cell(i);
        int v[4];
        Real b[4];
        for (int a = 0; a < 4; ++a)
        {
          v[a] = cv(4 * c + a);
          b[a] = weights(4 * i + a);
        }
        for (int k = 0; k < components; ++k)
        {
          Real value = 0;
          for (int a = 0; a < 4; ++a)
            value += b[a] * (opening ? in(v[a] + k * nodes) : from(v[a] + k * nodes));
          if (quadratic && foot == Foot::Inside)
          {
            Real extra = 0, lo = from(v[0] + k * nodes), hi = lo;
            for (int a = 0; a < 4; ++a)
            {
              const Real fa = from(v[a] + k * nodes);
              lo = fa < lo ? fa : lo;
              hi = fa > hi ? fa : hi;
              for (int e = a + 1; e < 4; ++e)
              {
                Real dot = 0;
                for (int j = 0; j < 3; ++j)
                {
                  dot += (gradient(3 * (v[a] + k * nodes) + j) -
                           gradient(3 * (v[e] + k * nodes) + j)) *
                    (x(v[e] + j * nodes) - x(v[a] + j * nodes));
                }
                extra += b[a] * b[e] * dot;
              }
            }
            value += 0.5 * blend * extra;
            value = value < lo ? lo : (value > hi ? hi : value);
          }
          to(i + k * nodes) = value;
        }
      });
  }

  /// @brief A field at the feet of locateFeet(), see interpolateFeet().
  void transport(const FlowData& d, const RealView& field, const RealView& in,
    const RealView& to, int components, int order, Real blend)
  {
    if (order == 2)
      nodalGradient(d, field, components);
    interpolateFeet(d, field, in, to, components, order, blend);
  }

  /**
   * @brief psi and n at the feet of locateFeet(): psiAdvected, sizeAdvected.
   * @param d Vertex data. @param order 1 or 2. @param blend As interpolateFeet().
   */
  void advect(const FlowData& d, int order = 1, Real blend = 0.8)
  {
    transport(d, d.psi, d.psiIn, d.psiAdvected, d.psiComponents, order, blend);
    transport(d, d.size, d.sizeIn, d.sizeAdvected, 1, order, blend);
  }

  /**
   * @brief Tracers at the feet of locateFeet(), as advect(): zero for a foot
   *        beyond a vein, the current values beyond the mitral plane or the
   *        wall.
   * @param d Vertex data; tracer is read, tracerAdvected is written.
   * @param order 1 or 2. @param blend As interpolateFeet().
   */
  void advectTracers(const FlowData& d, int order = 1, Real blend = 0.8)
  {
    const int nodes = d.nodes;
    const auto vein = d.veinNormal;
    const auto from = d.tracer;
    const auto in = d.tracerIn;
    ::Kokkos::parallel_for(
      "Flow::tracerInflow", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int v) {
        const bool inflow = vein(v) * vein(v) + vein(v + nodes) * vein(v + nodes) +
            vein(v + 2 * nodes) * vein(v + 2 * nodes) >=
          0.5;
        for (int k = 0; k < 3; ++k)
          in(v + k * nodes) = inflow ? Real(0) : from(v + k * nodes);
      });
    transport(d, d.tracer, d.tracerIn, d.tracerAdvected, 3, order, blend);
  }
