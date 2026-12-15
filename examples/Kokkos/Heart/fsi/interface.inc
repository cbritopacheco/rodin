  // Host side of the coupling of the atrial wall (fsi/shell.inc) with the
  // flow, shared by AtriumThrombosis.cpp (fsi=<wall mesh>) and test_shell.cpp:
  // the projection of the vertices of the fluid wall on the endocardium, and
  // the interface quasi-Newton iterations. Plain C++ and Eigen; included after
  // fsi/shell.inc and <deque>.

  /**
   * @brief Closest point of a triangle to p (Ericson, Real-Time Collision
   *        Detection, 5.1.5). @return The squared distance; l receives the
   *        barycentric coordinates of the point.
   */
  inline Real closestOnTriangle(
    const Real* p, const Real* a, const Real* b, const Real* c, Real l[3])
  {
    Real ab[3], ac[3], ap[3];
    for (int k = 0; k < 3; ++k)
    {
      ab[k] = b[k] - a[k];
      ac[k] = c[k] - a[k];
      ap[k] = p[k] - a[k];
    }
    const auto dot = [](const Real* u, const Real* v) {
      return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    };
    const Real d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0)
      l[0] = 1, l[1] = 0, l[2] = 0;
    else
    {
      Real bp[3], cp[3];
      for (int k = 0; k < 3; ++k)
      {
        bp[k] = p[k] - b[k];
        cp[k] = p[k] - c[k];
      }
      const Real d3 = dot(ab, bp), d4 = dot(ac, bp);
      const Real d5 = dot(ab, cp), d6 = dot(ac, cp);
      const Real vc = d1 * d4 - d3 * d2, vb = d5 * d2 - d1 * d6, va = d3 * d6 - d5 * d4;
      if (d3 >= 0 && d4 <= d3)
        l[0] = 0, l[1] = 1, l[2] = 0;
      else if (vc <= 0 && d1 >= 0 && d3 <= 0)
      {
        const Real v = d1 / (d1 - d3);
        l[0] = 1 - v, l[1] = v, l[2] = 0;
      }
      else if (d6 >= 0 && d5 <= d6)
        l[0] = 0, l[1] = 0, l[2] = 1;
      else if (vb <= 0 && d2 >= 0 && d6 <= 0)
      {
        const Real w = d2 / (d2 - d6);
        l[0] = 1 - w, l[1] = 0, l[2] = w;
      }
      else if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0)
      {
        const Real w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        l[0] = 0, l[1] = 1 - w, l[2] = w;
      }
      else
      {
        const Real denominator = 1 / (va + vb + vc);
        const Real v = vb * denominator, w = vc * denominator;
        l[0] = 1 - v - w, l[1] = v, l[2] = w;
      }
    }
    Real s = 0;
    for (int k = 0; k < 3; ++k)
    {
      const Real q = l[0] * a[k] + l[1] * b[k] + l[2] * c[k] - p[k];
      s += q * q;
    }
    return s;
  }

  /**
   * @brief Projects points on the endocardial triangles of the wall, with a
   *        grid of buckets of the triangles.
   * @param points 3 per point (mm). @param triangle Receives 3 indices of
   *        Shell::endocardium() per point. @param weight Receives 3 weights.
   * @return The largest distance (mm).
   */
  Real projectOnEndocardium(const Shell& shell, const std::vector<Real>& points,
    std::vector<int>& triangle, std::vector<Real>& weight)
  {
    const auto& mesh = shell.mesh();
    std::vector<std::array<int, 3>> faces;
    for (const auto& v : mesh.cells)
      faces.push_back({v[0], v[1], v[2]});
    Real lo[3], hi[3], mean = 0;
    for (int k = 0; k < 3; ++k)
    {
      lo[k] = std::numeric_limits<Real>::infinity();
      hi[k] = -lo[k];
    }
    for (const auto& f : faces)
    {
      for (int a = 0; a < 3; ++a)
      {
        for (int k = 0; k < 3; ++k)
        {
          lo[k] = std::min(lo[k], mesh.X[f[a]][k]);
          hi[k] = std::max(hi[k], mesh.X[f[a]][k]);
        }
      }
      mean += std::sqrt((mesh.X[f[1]][0] - mesh.X[f[0]][0]) * (mesh.X[f[1]][0] - mesh.X[f[0]][0]) +
        (mesh.X[f[1]][1] - mesh.X[f[0]][1]) * (mesh.X[f[1]][1] - mesh.X[f[0]][1]) +
        (mesh.X[f[1]][2] - mesh.X[f[0]][2]) * (mesh.X[f[1]][2] - mesh.X[f[0]][2]));
    }
    const Real size = std::max<Real>(2 * mean / faces.size(), 1e-3);
    int n[3];
    for (int k = 0; k < 3; ++k)
      n[k] = std::max(1, static_cast<int>(std::ceil((hi[k] - lo[k]) / size)));
    const auto cellOf = [&](Real value, int k) {
      return std::min(n[k] - 1, std::max(0, static_cast<int>((value - lo[k]) / size)));
    };
    std::vector<std::vector<int>> bucket(static_cast<size_t>(n[0]) * n[1] * n[2]);
    for (size_t t = 0; t < faces.size(); ++t)
    {
      int from[3], to[3];
      for (int k = 0; k < 3; ++k)
      {
        Real a = std::numeric_limits<Real>::infinity(), z = -a;
        for (int v = 0; v < 3; ++v)
        {
          a = std::min(a, mesh.X[faces[t][v]][k]);
          z = std::max(z, mesh.X[faces[t][v]][k]);
        }
        from[k] = cellOf(a, k);
        to[k] = cellOf(z, k);
      }
      for (int i = from[0]; i <= to[0]; ++i)
        for (int j = from[1]; j <= to[1]; ++j)
          for (int m = from[2]; m <= to[2]; ++m)
            bucket[(static_cast<size_t>(i) * n[1] + j) * n[2] + m].push_back(static_cast<int>(t));
    }
    const size_t count = points.size() / 3;
    triangle.assign(3 * count, 0);
    weight.assign(3 * count, 0);
    Real largest = 0;
    for (size_t q = 0; q < count; ++q)
    {
      const Real* p = &points[3 * q];
      int c[3];
      for (int k = 0; k < 3; ++k)
        c[k] = cellOf(p[k], k);
      Real best = std::numeric_limits<Real>::infinity();
      int found = -1;
      Real bestL[3] = {1, 0, 0};
      // Rings of buckets until the closest triangle cannot be farther.
      for (int ring = 0; ring <= std::max({n[0], n[1], n[2]}); ++ring)
      {
        for (int i = c[0] - ring; i <= c[0] + ring; ++i)
        {
          for (int j = c[1] - ring; j <= c[1] + ring; ++j)
          {
            for (int m = c[2] - ring; m <= c[2] + ring; ++m)
            {
              if (std::max({std::abs(i - c[0]), std::abs(j - c[1]), std::abs(m - c[2])}) != ring)
                continue;
              if (i < 0 || j < 0 || m < 0 || i >= n[0] || j >= n[1] || m >= n[2])
                continue;
              for (int t : bucket[(static_cast<size_t>(i) * n[1] + j) * n[2] + m])
              {
                Real l[3];
                const Real d = closestOnTriangle(p, mesh.X[faces[t][0]].data(),
                  mesh.X[faces[t][1]].data(), mesh.X[faces[t][2]].data(), l);
                if (d < best)
                {
                  best = d;
                  found = t;
                  std::copy(l, l + 3, bestL);
                }
              }
            }
          }
        }
        // Every point within ring * size of p has been seen.
        if (found >= 0 && std::sqrt(best) <= ring * size)
          break;
      }
      for (int a = 0; a < 3; ++a)
      {
        triangle[3 * q + a] = shell.endocardialIndex(faces[found][a]);
        weight[3 * q + a] = bestL[a];
      }
      largest = std::max(largest, std::sqrt(best));
    }
    return largest;
  }

  /**
   * @brief Interface quasi-Newton with least squares (IQN-ILS, Degroote et
   *        al. 2009) on the displacement of the endocardium, with the secant
   *        pairs of the last few steps kept (reuse).
   */
  class InterfaceQuasiNewton
  {
    public:
      InterfaceQuasiNewton(Real relaxation, int reuse)
        : m_relaxation(relaxation), m_reuse(reuse)
      {}

      /// @brief Starts the iterations of a step.
      void begin()
      {
        m_steps.push_back({});
        while (static_cast<int>(m_steps.size()) > m_reuse + 1)
          m_steps.pop_front();
        m_hasLast = false;
      }

      /**
       * @brief The next trial from the trial x and the output H(x) of the
       *        last iteration. @return The next trial.
       */
      Eigen::VectorXd next(const Eigen::VectorXd& trial, const Eigen::VectorXd& output)
      {
        const Eigen::VectorXd r = output - trial;
        if (m_hasLast)
          m_steps.back().push_back({r - m_lastResidual, output - m_lastOutput});
        m_lastResidual = r;
        m_lastOutput = output;
        m_hasLast = true;
        size_t columns = 0;
        for (const auto& s : m_steps)
          columns += s.size();
        if (columns == 0)
          return trial + m_relaxation * r;
        // Newest first: the least squares keep the newest when columns clash.
        Eigen::MatrixXd V(r.size(), columns), W(r.size(), columns);
        size_t k = 0;
        for (auto s = m_steps.rbegin(); s != m_steps.rend(); ++s)
        {
          for (auto p = s->rbegin(); p != s->rend(); ++p, ++k)
          {
            V.col(k) = p->first;
            W.col(k) = p->second;
          }
        }
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(V);
        qr.setThreshold(1e-10);
        const Eigen::VectorXd c = qr.solve(-r);
        // V c ~ -r: the step (W - V) c cancels the linearised residual, and
        // trial + r + W c = output + W c (V c = -r in the least squares).
        return output + W * c;
      }

    private:
      Real m_relaxation;
      int m_reuse;
      std::deque<std::vector<std::pair<Eigen::VectorXd, Eigen::VectorXd>>> m_steps;
      Eigen::VectorXd m_lastResidual, m_lastOutput;
      bool m_hasLast = false;
  };
