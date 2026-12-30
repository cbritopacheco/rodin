  // The resolved wall layer of the atrium: one 1D column of quadrature levels
  // per vertex of the wall, in place of the lumped film of film.inc.
  //
  // The column of a vertex runs along its inward normal over [0, L], with
  // L = min(reach delta_c, margin h_w): the regulated part of the formulation
  // is [0, delta_c] and the buffer carries the rest up to the trace in the
  // volume at s = h_w, the mean height of the neighbours off the wall. Where
  // the mesh is so fine that delta_c >= L the whole column is regulated, so
  // refining never removes the wall law (the film is not built there at all).
  //
  // One step of a column is the split of section 4.2 of the formulation:
  //   advection of the mobile species along the wall at constant level,
  //   implicit normal diffusion with the dose j_X E at s = 0 as a boundary
  //     functional and the contact dt D/(h_w - s_last) to the lagged trace,
  //   the reaction of eqs. (27)-(28) at each level, with chi and phi on the
  //     regulated levels and chi = 0, phi = 1 beyond, exactly as the volume.
  // The diffusion stage is exactly conservative: summing the rows of
  // B c = M c^n + l c_int e + j e_0 against 1, and using that the conductance
  // block has zero row sums, gives m^T (c - c^n) = l (c_int - c_L) + j, so the
  // amount handed to the fluid is l (c_L - c_int) to the last digit.

  /// @brief Reads a planar std::vector the way a Kokkos view reads, so that
  ///        the walk of findFoot() locates the levels at set-up.
  struct PlainInts
  {
      const int* p;             ///< The data.
      int operator()(long i) const { return p[i]; }
  };

  /// @brief PlainInts for the coordinates.
  struct PlainReals
  {
      const Real* p;            ///< The data.
      Real operator()(long i) const { return p[i]; }
  };

  /// @brief Geometry, quadrature and factors of the wall columns.
  struct LayerSetup
  {
      int levels = 0;              ///< Levels of every column.
      std::vector<int> vertices;   ///< The wall vertices that carry one.
      std::vector<int> regulated;  ///< Levels of each column inside delta_c.
      std::vector<Real> mass;      ///< ncol x levels, m_j (m).
      std::vector<Real> position;  ///< ncol x levels, s_j (m).
      std::vector<Real> low;       ///< ncol x 3 x (levels - 1) Thomas factors.
      std::vector<Real> invp;      ///< ncol x 3 x levels inverse pivots.
      std::vector<Real> ell;       ///< ncol x 3 contacts l = dt D/(h_w - s_last).
      std::vector<Real> point;     ///< 3 x ncol x levels coordinates, planar.
      std::vector<int> cell;       ///< ncol x levels, the cell of each point.
      std::vector<Real> dir;       ///< 3 x ncol inward normals, planar.
      std::vector<int> tri;        ///< 3 x triangles of the wall.
      std::vector<int> triNb;      ///< Triangle across the edge opposite each vertex.
      std::vector<int> triOf;      ///< ncol, a triangle of the vertex of the column.
      std::vector<int> columnOf;   ///< Column of a vertex, -1 where none.
      std::vector<Real> thickness; ///< delta_c of each column (m).
      std::vector<Real> length;    ///< L of each column (m).
      size_t covered = 0;          ///< Columns that delta_c covers whole.
      size_t outside = 0;          ///< Levels that no cell of the mesh holds.
      Real minLength = 0;          ///< Shortest column (m).
      Real maxLength = 0;          ///< Longest column (m).
  };


  // LayerWall, traceLayerFeet() and LayerFootCache live here, before Nodal,
  // because the cache is a member of it; buildLayer() and the kernels are in
  // layer.inc.
  /**
   * @brief What the advection of the layer needs of the wall: where every
   *        level sits and in which cell, the inward normal of its column, and
   *        the triangulation of the wall it travels on.
   */
  struct LayerWall
  {
      RealView point;  ///< 3 x points, the coordinates of every level.
      IntView cell;    ///< points, the cell of the mesh that holds it.
      RealView normal; ///< 3 x ncol, the inward normal of the column.
      IntView tri;     ///< 3 x triangles, the faces of the wall.
      IntView triNb;   ///< Triangle across the edge opposite each vertex, -1 at a rim.
      IntView triOf;   ///< ncol, a triangle of the vertex of the column, -1 if none.
      IntView vertex;  ///< ncol, the vertex of the wall that carries the column.
      int levels = 0;  ///< Levels of a column.
  };

  /**
   * @brief The feet of the levels of every column for one phase. The level
   *        travels with the blood at its own height, so its displacement is
   *        integrated in the volume (traceDisplacement) and then laid on the
   *        wall: the tangential part of it moves the foot from the vertex of
   *        the column over the triangulation (walkSurface). A level of blood
   *        that does not move therefore stays exactly where it is, which is
   *        not true of interpolating in the cell that holds it.
   *
   * The table is indexed by level, p = n levels + j, with the stride of the
   * points: the triangle at code(p), -1 if the path left through an opening,
   * and its three weights at weight(p + a points).
   */
  void traceLayerFeet(const FlowData& d, const LayerWall& w, const RealView& replay,
    int snapshots, int first, int substeps, Real dtSub, const FootTable& t)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto code = t.code;
    const auto weight = t.weight;
    const auto point = w.point;
    const auto start = w.cell;
    const auto normal = w.normal;
    const auto tri = w.tri;
    const auto triNb = w.triNb;
    const auto triOf = w.triOf;
    const auto vertex = w.vertex;
    const int levels = w.levels;
    const int points = static_cast<int>(start.extent(0));
    const int ncol = static_cast<int>(triOf.extent(0));
    ::Kokkos::parallel_for(
      "AtriumThrombosis::traceLayerFeet", ::Kokkos::RangePolicy<Exec>(0, points),
      KOKKOS_LAMBDA(const int p) {
        const int n = p / levels;
        const int t0 = triOf(n);
        Real b[3] = {1, 0, 0};
        if (t0 < 0)
        {
          code(p) = -1;
          for (int a = 0; a < 3; ++a)
            weight(p + a * points) = b[a];
          return;
        }
        Real X[3], move[3];
        for (int c = 0; c < 3; ++c)
          X[c] = point(p + c * points);
        int cell = start(p);
        const bool opening = traceDisplacement(X, cell, replay, snapshots, first, substeps,
          dtSub, cv, neighbours, x, nodes, move);
        // The part of the displacement that runs along the wall, laid from
        // the vertex of the column: that is the level itself brought back to
        // s = 0, so a level that does not move stays on its own column.
        Real along = 0;
        for (int c = 0; c < 3; ++c)
          along += move[c] * normal(n + c * ncol);
        const int i = vertex(n);
        Real foot[3];
        for (int c = 0; c < 3; ++c)
          foot[c] = x(i + c * nodes) + move[c] - along * normal(n + c * ncol);
        int triangle = t0;
        walkSurface(foot, triangle, b, tri, triNb, x, nodes);
        code(p) = opening ? -1 : triangle;
        for (int a = 0; a < 3; ++a)
          weight(p + a * points) = b[a];
      });
  }

  /**
   * @brief The feet of the levels by phase, kept like FootCache but for the
   *        columns; past the budget the kernels trace at every step.
   */
  class LayerFootCache
  {
    public:
      /// @return The feet of phase @p first, or an empty table.
      const FootTable& get(const FlowData& d, const LayerWall& w, const RealView& replay,
        int snapshots, int first, int substeps, Real dtSub, Real budgetMb)
      {
        const int points = static_cast<int>(w.cell.extent(0));
        if (points == 0)
          return m_empty;
        if (substeps != m_substeps || dtSub != m_dtSub ||
            static_cast<size_t>(snapshots) != m_tables.size())
        {
          m_tables.assign(snapshots, FootTable{});
          m_substeps = substeps;
          m_dtSub = dtSub;
          m_bytes = 0;
          m_full = false;
        }
        FootTable& t = m_tables[first];
        if (t.code.extent(0) > 0)
          return t;
        const size_t bytes =
          static_cast<size_t>(points) * (sizeof(int) + 3 * sizeof(Real));
        if (static_cast<Real>(m_bytes + bytes) > budgetMb * 1048576)
        {
          if (!m_full && budgetMb > 0)
          {
            std::cout << "[species] layer_cache full at " << phases() << " phases ("
                      << megabytes() << " MB): the others are traced at every step"
                      << std::endl;
          }
          m_full = true;
          // One table over, traced again at every step: the same numbers for
          // more work, which is what the budget buys.
          if (m_scratch.code.extent(0) != static_cast<size_t>(points))
          {
            m_scratch.code = IntView("AtriumThrombosis::layerFootCode", points);
            m_scratch.weight = RealView("AtriumThrombosis::layerFootWeight", 3 * points);
          }
          traceLayerFeet(d, w, replay, snapshots, first, substeps, dtSub, m_scratch);
          return m_scratch;
        }
        t.code = IntView("AtriumThrombosis::layerFootCode", points);
        t.weight = RealView("AtriumThrombosis::layerFootWeight", 3 * points);
        traceLayerFeet(d, w, replay, snapshots, first, substeps, dtSub, t);
        m_bytes += bytes;
        return t;
      }

      /// @return The phases kept.
      size_t phases() const
      {
        size_t n = 0;
        for (const auto& t : m_tables)
          n += t.code.extent(0) > 0;
        return n;
      }

      /// @return The device memory they take (MB).
      Real megabytes() const { return static_cast<Real>(m_bytes) / 1048576; }

    private:
      std::vector<FootTable> m_tables;
      FootTable m_empty;
      FootTable m_scratch;
      int m_substeps = -1;
      Real m_dtSub = -1;
      size_t m_bytes = 0;
      bool m_full = false;
  };
