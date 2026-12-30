  // The kernels, the set-up and the measures of the resolved wall layer
  // whose banner, cache and types are in layer_feet.inc.
  /**
   * @brief The inward unit normal at a vertex of the wall: the stored normal,
   *        oriented by the volume-weighted mean direction to the neighbours
   *        off the wall, or that direction itself where the normal is
   *        degenerate (an edge of the wall).
   * @param[out] dir The direction; untouched when there is none.
   * @return Whether a direction was found.
   */
  inline bool inwardNormal(size_t i, size_t nodes, const FilmSetup& fs,
    const std::vector<Real>& x, const std::vector<Real>& normal,
    const std::vector<Real>& volume, Real dir[3])
  {
    Real mean[3] = {0, 0, 0};
    for (int j = fs.offsets[i]; j < fs.offsets[i + 1]; ++j)
    {
      const int v = fs.neighbours[j];
      for (int c = 0; c < 3; ++c)
        mean[c] += volume[v] * (x[v + c * nodes] - x[i + c * nodes]);
    }
    Real nn = 0, dot = 0, mm = 0;
    for (int c = 0; c < 3; ++c)
    {
      nn += normal[i + c * nodes] * normal[i + c * nodes];
      dot += normal[i + c * nodes] * mean[c];
      mm += mean[c] * mean[c];
    }
    if (nn > 0)
    {
      const Real sign = dot >= 0 ? 1 : -1;
      for (int c = 0; c < 3; ++c)
        dir[c] = sign * normal[i + c * nodes] / std::sqrt(nn);
      return true;
    }
    if (mm > 0)
    {
      for (int c = 0; c < 3; ++c)
        dir[c] = mean[c] / std::sqrt(mm);
      return true;
    }
    return false;
  }

  /**
   * @brief Builds one column per vertex of the wall that has neighbours off
   *        it: its quadrature, the Thomas factors of the three diffusivity
   *        classes for the step @p dt, the coordinates of its levels and the
   *        cell of the mesh that holds each one.
   *
   * The inward direction is the stored wall normal, oriented by the
   * volume-weighted mean direction to the neighbours off the wall; where the
   * normal is degenerate (an edge of the wall) that mean direction is used.
   * A level that no cell holds keeps the cell of the vertex: the walk of
   * findFoot() starts there anyway, and @c outside counts them.
   *
   * @param fs The neighbourhoods of buildFilm(); its heights and lists are
   *        reused unchanged, so a column and a film exchange with the same
   *        fluid vertices.
   * @param shear Cycle mean of the wall shear rate (1/s).
   * @param xi Transport length of eq. (12) (m).
   * @param dt Step of the species (s): the factors are built for it.
   * @param reach L/delta_c before the cap by the first cell.
   * @param margin L/h_w at most, so that the column stays under the trace.
   */
  inline LayerSetup buildLayer(size_t nodes, const FilmSetup& fs,
    const std::vector<Real>& x, const std::vector<Real>& normal,
    const std::vector<int>& cv, const std::vector<int>& nb,
    const std::vector<int>& offsets, const std::vector<int>& incident,
    const std::vector<Real>& volume, const Chemistry& chem,
    const std::vector<Real>& shear, Real xi, Real dt, int r, int k, Real reach, Real margin)
  {
    LayerSetup s;
    s.levels = r + 2 * k;
    assert(s.levels <= maxLevels);
    s.columnOf.assign(nodes, -1);
    const Real D[3] = {chem.diffusivity, chem.diffusivityFibrinogen, chem.diffusivityXa};
    for (size_t i = 0; i < nodes; ++i)
    {
      if (fs.offsets[i + 1] <= fs.offsets[i] || !(fs.height[i] > 0))
        continue;
      const Real h = fs.height[i];
      const Real delta = chem.filmThickness(shear[i], xi);
      const Real length = std::min(reach * delta, margin * h);
      if (!(length > 0))
        continue;
      Real dir[3];
      if (!inwardNormal(i, nodes, fs, x, normal, volume, dir))
        continue;
      const ColumnRule rule = buildWallColumn(delta, length, r, k);
      assert(static_cast<int>(rule.s.size()) == s.levels);
      const int n = static_cast<int>(s.vertices.size());
      s.columnOf[i] = n;
      s.vertices.push_back(static_cast<int>(i));
      s.regulated.push_back(rule.regulated);
      s.thickness.push_back(delta);
      s.length.push_back(length);
      s.covered += rule.regulated == s.levels;
      s.minLength = n == 0 ? length : std::min(s.minLength, length);
      s.maxLength = std::max(s.maxLength, length);
      s.mass.insert(s.mass.end(), rule.m.begin(), rule.m.end());
      s.position.insert(s.position.end(), rule.s.begin(), rule.s.end());
      for (int c = 0; c < 3; ++c)
      {
        const ColumnFactors f = factorColumn(rule, D[c], dt, h);
        s.low.insert(s.low.end(), f.low.begin(), f.low.end());
        s.invp.insert(s.invp.end(), f.invp.begin(), f.invp.end());
        s.ell.push_back(f.ell);
      }
    }
    // The triangulation of the wall and its adjacency across edges: the
    // levels travel on it, each at its own height.
    const size_t cells = cv.size() / 4;
    std::unordered_map<std::uint64_t, int> openEdge;
    s.triOf.assign(s.vertices.size(), -1);
    for (size_t c = 0; c < cells; ++c)
    {
      for (int a = 0; a < 4; ++a)
      {
        if (nb[4 * c + a] != -1)
          continue;
        const int t = static_cast<int>(s.tri.size() / 3);
        for (int e = 1; e <= 3; ++e)
          s.tri.push_back(cv[4 * c + (a + e) % 4]);
        s.triNb.resize(3 * static_cast<size_t>(t + 1), -1);
        for (int e = 0; e < 3; ++e)
        {
          const int u = s.tri[3 * t + (e + 1) % 3], v = s.tri[3 * t + (e + 2) % 3];
          const std::uint64_t key = (static_cast<std::uint64_t>(std::min(u, v)) << 32) |
            static_cast<std::uint64_t>(std::max(u, v));
          const auto found = openEdge.find(key);
          if (found == openEdge.end())
            openEdge.emplace(key, 3 * t + e);
          else
          {
            s.triNb[3 * t + e] = found->second / 3;
            s.triNb[found->second] = t;
            openEdge.erase(found);
          }
        }
        for (int e = 0; e < 3; ++e)
        {
          const int m = s.columnOf[s.tri[3 * t + e]];
          if (m >= 0 && s.triOf[m] < 0)
            s.triOf[m] = t;
        }
      }
    }
    // The coordinates of every level and the cell that holds it.
    const size_t points = s.vertices.size() * static_cast<size_t>(s.levels);
    s.point.assign(3 * points, 0);
    s.cell.assign(points, 0);
    s.dir.assign(3 * s.vertices.size(), 0);
    const PlainInts hcv{cv.data()}, hnb{nb.data()};
    const PlainReals hx{x.data()};
    for (size_t n = 0; n < s.vertices.size(); ++n)
    {
      const int i = s.vertices[n];
      Real dir[3] = {0, 0, 0};
      inwardNormal(i, nodes, fs, x, normal, volume, dir);
      for (int c = 0; c < 3; ++c)
        s.dir[n + c * s.vertices.size()] = dir[c];
      for (int j = 0; j < s.levels; ++j)
      {
        const size_t p = n * s.levels + j;
        Real X[3];
        for (int c = 0; c < 3; ++c)
        {
          X[c] = x[i + c * nodes] + s.position[p] * dir[c];
          s.point[p + c * points] = X[c];
        }
        int c0 = incident[offsets[i]];
        Real b[4];
        const Foot where =
          findFoot(X, c0, b, hcv, hnb, hx, static_cast<int>(nodes));
        s.outside += where != Foot::Inside;
        s.cell[p] = c0;
      }
    }
    return s;
  }


  /**
   * @brief Uploads the columns and fills them with the plasma of the initial
   *        state of the formulation: P_0 and G_0, no thrombin, Xa, precursor,
   *        deposit or conversion.
   */
  void uploadLayer(Nodal& d, const LayerSetup& ls, const Chemistry& chem)
  {
    const size_t ncol = ls.vertices.size();
    const size_t points = ncol * static_cast<size_t>(ls.levels);
    d.layerLevels = ls.levels;
    d.layerMass = upload("AtriumThrombosis::layerMass", ls.mass.data(), points);
    d.layerLow = upload("AtriumThrombosis::layerLow", ls.low.data(), ls.low.size());
    d.layerInvp = upload("AtriumThrombosis::layerInvp", ls.invp.data(), ls.invp.size());
    d.layerEll = upload("AtriumThrombosis::layerEll", ls.ell.data(), ls.ell.size());
    d.layerRegulated =
      upload("AtriumThrombosis::layerRegulated", ls.regulated.data(), ncol);
    d.layerWall.levels = ls.levels;
    d.layerWall.point = upload("AtriumThrombosis::layerPoint", ls.point.data(), 3 * points);
    d.layerWall.cell = upload("AtriumThrombosis::layerCell", ls.cell.data(), points);
    d.layerWall.normal = upload("AtriumThrombosis::layerNormal", ls.dir.data(), 3 * ncol);
    d.layerWall.tri = upload("AtriumThrombosis::layerTri", ls.tri.data(), ls.tri.size());
    d.layerWall.triNb =
      upload("AtriumThrombosis::layerTriNb", ls.triNb.data(), ls.triNb.size());
    d.layerWall.triOf = upload("AtriumThrombosis::layerTriOf", ls.triOf.data(), ncol);
    d.layerWall.vertex =
      upload("AtriumThrombosis::layerVertex", ls.vertices.data(), ncol);
    d.layerColumnOf =
      upload("AtriumThrombosis::layerColumnOf", ls.columnOf.data(), ls.columnOf.size());
    std::vector<Real> state(NF * points, 0);
    for (size_t p = 0; p < points; ++p)
    {
      state[NF * p] = chem.plasmaProthrombin();
      state[NF * p + 2] = chem.fibrinogen0;
    }
    d.layerState = upload("AtriumThrombosis::layerState", state.data(), NF * points);
    d.layerAdvected = RealView("AtriumThrombosis::layerAdvected", NF * points);
  }

  /**
   * @brief Advects the mobile species of every level along the wall, each at
   *        its own height: the foot comes from traceLayerFeet(), which lays
   *        the displacement of the blood there on the triangulation of the
   *        wall, and the value is the average of the columns of the triangle
   *        it lands in with the weights of the foot (the "corresponding
   *        surface triangles" of section 4.2). A vertex of the triangle with
   *        no column of its own hands over what the fluid holds there. F and
   *        C do not move.
   *
   * The weights are those of a point of the triangle, so the stage is a
   * convex average of values of the step before and the bounds of
   * Proposition 1 survive it; and the foot of blood that does not move is the
   * level itself, so the stage is then exactly the identity. A path that left
   * through an opening takes the entering plasma; with inflow=vein the level
   * keeps what it had, since the layer at the rim of an opening is the layer
   * of the wall around it.
   * @param plasmaInflow Plasma at every opening; false: the level stays.
   */
  void advectLayer(Nodal& d, const RealView& replay, int snapshots, int first, int substeps,
    Real dtSub, const Chemistry& chem, const FootTable& feet, bool plasmaInflow)
  {
    const int nodes = d.nodes;
    const int L = d.layerLevels;
    const auto tri = d.layerWall.tri;
    const auto columnOf = d.layerColumnOf;
    const auto from = d.layerState;
    const auto to = d.layerAdvected;
    const auto species = d.species;
    const int points = static_cast<int>(d.layerWall.cell.extent(0));
    const Real inletP = chem.plasmaProthrombin(), inletG = chem.fibrinogen0;
    const auto code = feet.code;
    const auto weight = feet.weight;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advectLayer", ::Kokkos::RangePolicy<Exec>(0, points),
      KOKKOS_LAMBDA(const int p) {
        const int j = p % L;
        const int t = code(p);
        Real value[NS] = {0, 0, 0, 0, 0};
        if (t < 0)
        {
          if (plasmaInflow)
          {
            value[0] = inletP;
            value[2] = inletG;
          }
          else
          {
            for (int k = 0; k < NS; ++k)
              value[k] = from(NF * p + k);
          }
        }
        else
        {
          for (int a = 0; a < 3; ++a)
          {
            const Real w = weight(p + a * points);
            const int v = tri(3 * t + a);
            const int m = columnOf(v);
            if (m >= 0)
            {
              const long q = NF * (static_cast<long>(m) * L + j);
              for (int k = 0; k < NS; ++k)
                value[k] += w * from(q + k);
            }
            else
            {
              for (int k = 0; k < NS; ++k)
                value[k] += w * species(NS * v + k);
            }
          }
        }
        for (int k = 0; k < NS; ++k)
          to(NF * p + k) = value[k];
        to(NF * p + NS) = from(NF * p + NS);
        to(NF * p + NS + 1) = from(NF * p + NS + 1);
      });
    std::swap(d.layerState, d.layerAdvected);
  }

  /**
   * @brief One step of every wall column: implicit normal diffusion with the
   *        dose at s = 0 and the contact to the lagged trace, then the
   *        reaction of each level. What the columns hand to the fluid is left
   *        in filmOut for scatterToFluid(), exactly as the film leaves it.
   * @param flux j_X p_X(t) (mol m^-2 s^-1).
   */
  void layerSpecies(const Nodal& d, const Chemistry& chem, Real dt, Real flux)
  {
    const int nodes = d.nodes;
    const auto cols = d.filmVertices;
    const int count = static_cast<int>(cols.extent(0));
    const int L = d.layerLevels;
    const auto state = d.layerState;
    const auto mass = d.layerMass;
    const auto low = d.layerLow;
    const auto invp = d.layerInvp;
    const auto ell = d.layerEll;
    const auto regulated = d.layerRegulated;
    const auto species = d.species;
    const auto volume = d.volume;
    const auto activation = d.activation;
    const auto area = d.filmArea;
    const auto out = d.filmOut;
    const auto offsets = d.filmOffsets;
    const auto neighbours = d.filmNeighbours;
    const Chemistry kin = chem;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::layer", ::Kokkos::RangePolicy<Exec>(0, count),
      KOKKOS_LAMBDA(const int n) {
        const int i = cols(n);
        Real cInt[NS] = {0, 0, 0, 0, 0};
        Real w = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          const int v = neighbours(j);
          const Real vol = volume(v);
          for (int k = 0; k < NS; ++k)
            cInt[k] += vol * species(NS * v + k);
          w += vol;
        }
        for (int k = 0; k < NS; ++k)
          cInt[k] /= w;
        const long base = NF * static_cast<long>(n) * L;
        Real moles[NS];
        columnStep(kin, L, regulated(n), &state(base), &mass(n * L), &low(3L * n * (L - 1)),
          &invp(3L * n * L), &ell(3 * n), cInt, dt, dt * flux * activation(i),
          activation(i), moles);
        for (int k = 0; k < NS; ++k)
        {
          // An increment to each neighbour (a gift) or a fraction of each
          // neighbour's content (a draw), as the film does.
          const Real gift = moles[k] > 0 ? moles[k] * area(i) / w : Real(0);
          const Real held = w * cInt[k];
          const Real draw = moles[k] < 0 && held > 0 ? moles[k] * area(i) / held : Real(0);
          out(2 * NS * n + k) = gift;
          out(2 * NS * n + NS + k) = draw > -1 ? draw : Real(-1);
        }
      });
    scatterToFluid(d);
  }

  /// @brief Maxima and amounts of the resolved wall layer, the counterpart of
  ///        measureFilm(): every integral over a column is sum_j m_j (.)_j.
  FilmMeasure measureLayer(const Nodal& d, const Chemistry& chem)
  {
    FilmMeasure res;
    const int L = d.layerLevels;
    const int count = static_cast<int>(d.filmVertices.extent(0));
    if (L == 0 || count == 0)
      return res;
    const auto cols = d.filmVertices;
    const auto state = d.layerState;
    const auto mass = d.layerMass;
    const auto area = d.filmArea;
    const auto region = d.region;
    const Chemistry kin = chem;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::layerMax", ::Kokkos::RangePolicy<Exec>(0, count),
      KOKKOS_LAMBDA(const int n, Real& all, Real& inside, Real& active) {
        const long base = NF * static_cast<long>(n) * L;
        const bool here = region(cols(n)) != 0;
        for (int j = 0; j < L; ++j)
        {
          const Real T = state(base + NF * j + 1);
          all = T > all ? T : all;
          if (here && T > inside)
            inside = T;
          const Real a = kin.activeThrombin(T);
          active = a > active ? a : active;
        }
      },
      ::Kokkos::Max<Real>(res.maxThrombin), ::Kokkos::Max<Real>(res.maxThrombinRegion),
      ::Kokkos::Max<Real>(res.maxActive));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::layerFibrin", ::Kokkos::RangePolicy<Exec>(0, count),
      KOKKOS_LAMBDA(const int n, Real& total, Real& inside, Real& conv, Real& convIn,
        Real& prec) {
        const long base = NF * static_cast<long>(n) * L;
        const Real dA = area(cols(n));
        const bool here = region(cols(n)) != 0;
        Real F = 0, C = 0, M = 0;
        for (int j = 0; j < L; ++j)
        {
          const Real m = mass(n * L + j);
          F += m * state(base + NF * j + NS);
          C += m * state(base + NF * j + NS + 1);
          M += m * state(base + NF * j + 4);
        }
        total += dA * F;
        conv += dA * C;
        prec += dA * M;
        if (here)
        {
          inside += dA * F;
          convIn += dA * C;
        }
      },
      res.fibrin, res.fibrinRegion, res.conversion, res.conversionRegion, res.precursor);
    Real lowest = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::layerMinP", ::Kokkos::RangePolicy<Exec>(0, count),
      KOKKOS_LAMBDA(const int n, Real& m) {
        if (!region(cols(n)))
          return;
        const long base = NF * static_cast<long>(n) * L;
        for (int j = 0; j < L; ++j)
        {
          const Real P = state(base + NF * j);
          if (P < m)
            m = P;
        }
      },
      ::Kokkos::Min<Real>(lowest));
    res.minProthrombinRegion = lowest < 1e29 ? lowest : Real(0);
    if (d.residence.extent(0) == 0)
      return res;
    const auto residence = d.residence;
    Real weighted = 0, mass2 = 0, spread = 0, surface = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::layerDistal", ::Kokkos::RangePolicy<Exec>(0, count),
      KOKKOS_LAMBDA(const int n, Real& wf, Real& f, Real& wa, Real& a) {
        const int i = cols(n);
        if (!region(i))
          return;
        const long base = NF * static_cast<long>(n) * L;
        Real F = 0;
        for (int j = 0; j < L; ++j)
          F += mass(n * L + j) * state(base + NF * j + NS);
        const Real dA = area(i);
        const Real t = residence(i);
        wf += dA * F * t;
        f += dA * F;
        wa += dA * t;
        a += dA;
      },
      weighted, mass2, spread, surface);
    res.residenceFibrin = mass2 > 0 ? weighted / mass2 : Real(0);
    res.residenceRegion = surface > 0 ? spread / surface : Real(0);
    res.distalIndex =
      res.residenceRegion > 0 && mass2 > 0 ? res.residenceFibrin / res.residenceRegion : Real(0);
    return res;
  }

  /**
   * @brief The two fields of the layer that the output carries, by vertex and
   *        zero off the wall: the thrombin of the level nearest the wall,
   *        which section 4.2 extends constantly to it, and the deposit per
   *        unit of area, sum_j m_j F_j (mol/m^2).
   */
  void layerWallFields(const Nodal& d, std::vector<Real>& thrombin, std::vector<Real>& fibrin)
  {
    thrombin.assign(d.nodes, 0);
    fibrin.assign(d.nodes, 0);
    const int L = d.layerLevels;
    const int count = static_cast<int>(d.filmVertices.extent(0));
    if (L == 0 || count == 0)
      return;
    const auto cols = toHost(d.filmVertices);
    const auto state = toHost(d.layerState);
    const auto mass = toHost(d.layerMass);
    for (int n = 0; n < count; ++n)
    {
      const long base = NF * static_cast<long>(n) * L;
      const int i = cols[n];
      thrombin[i] = state[base + 1];
      Real F = 0;
      for (int j = 0; j < L; ++j)
        F += mass[n * L + j] * state[base + NF * j + NS];
      fibrin[i] = F;
    }
  }
