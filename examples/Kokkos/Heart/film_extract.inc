  // FILM_SETUP_BEGIN
  /// @brief delta_c = min((1/0.538)(D xi/gamma_w)^(1/3), sqrt(D/k_dX)): the
  ///        Leveque film, or the range of Xa where the flow is slower.
  inline Real filmThickness(Real D, Real decay, Real xi, Real shear)
  {
    const Real reach = decay > 0 ? std::sqrt(D / decay) : std::numeric_limits<Real>::infinity();
    if (!(shear > 0))
      return reach;
    const Real leveque = std::cbrt(D * xi / shear) / 0.538;
    return leveque < reach ? leveque : reach;
  }

  /// @brief Neighbours off the wall of every vertex of the wall, and its film.
  struct FilmSetup
  {
      std::vector<int> offsets;    ///< nodes + 1
      std::vector<int> neighbours;
      std::vector<Real> delta;     ///< 0: no film (resolved, or film=0).
      std::vector<Real> weight;    ///< W_i = sum of the neighbour volumes.
      std::vector<Real> height;    ///< h_w = mean distance of the neighbours to the wall.
      size_t wall = 0, active = 0, isolated = 0, deep = 0;
  };

  /**
   * @brief Builds the neighbourhoods of the vertices of the wall and decides
   *        where the film goes.
   *
   * The neighbours of a vertex of the wall are the vertices off the wall of
   * its cells. A vertex of a crevice can have none; its neighbourhood then
   * grows by levels until it meets the fluid. h_w is the mean distance of the
   * neighbours to the tangent plane, the height of the fluid that the vertex
   * exchanges with; the film goes where delta_c < h_w, i.e. where the mesh
   * does not resolve it.
   */
  inline FilmSetup buildFilm(size_t nodes, const std::vector<int>& offsets,
    const std::vector<int>& incident, const std::vector<int>& cv,
    const std::vector<char>& interior, const std::vector<Real>& area,
    const std::vector<Real>& volume, const std::vector<Real>& x,
    const std::vector<Real>& normal, const std::vector<Real>& shear, Real D, Real decay,
    Real xi, bool enabled, int maxLevels = 6)
  {
    FilmSetup s;
    s.offsets.assign(nodes + 1, 0);
    s.delta.assign(nodes, 0);
    s.weight.assign(nodes, 0);
    s.height.assign(nodes, 0);
    std::vector<int> stamp(nodes, -1), frontier, next, hood;
    for (size_t i = 0; i < nodes; ++i)
    {
      s.offsets[i + 1] = s.offsets[i];
      if (interior[i] || !(area[i] > 0))
        continue;
      ++s.wall;
      hood.clear();
      frontier.assign(1, static_cast<int>(i));
      stamp[i] = static_cast<int>(i);
      int level = 0;
      while (hood.empty() && level < maxLevels && !frontier.empty())
      {
        next.clear();
        for (int f : frontier)
        {
          for (int j = offsets[f]; j < offsets[f + 1]; ++j)
          {
            for (int a = 0; a < 4; ++a)
            {
              const int v = cv[4 * incident[j] + a];
              if (stamp[v] == static_cast<int>(i))
                continue;
              stamp[v] = static_cast<int>(i);
              if (interior[v])
                hood.push_back(v);
              else
                next.push_back(v);
            }
          }
        }
        frontier.swap(next);
        ++level;
      }
      Real w = 0, hsum = 0;
      for (int v : hood)
      {
        w += volume[v];
        Real dn = 0, d2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          const Real dx = x[v + k * nodes] - x[i + k * nodes];
          dn += dx * normal[i + k * nodes];
          d2 += dx * dx;
        }
        // Without a normal (an edge of the wall), the distance itself.
        Real nn = 0;
        for (int k = 0; k < 3; ++k)
          nn += normal[i + k * nodes] * normal[i + k * nodes];
        hsum += nn > 0 ? std::fabs(dn) : std::sqrt(d2);
      }
      if (hood.empty() || !(w > 0))
      {
        ++s.isolated;
        continue;
      }
      if (level > 1)
        ++s.deep;
      s.neighbours.insert(s.neighbours.end(), hood.begin(), hood.end());
      s.offsets[i + 1] = static_cast<int>(s.neighbours.size());
      s.weight[i] = w;
      s.height[i] = hsum / static_cast<Real>(hood.size());
      const Real d = filmThickness(D, decay, xi, shear[i]);
      if (enabled && d < s.height[i])
      {
        s.delta[i] = d;
        ++s.active;
      }
    }
    return s;
  }
  // FILM_SETUP_END
