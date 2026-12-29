  // Arrival time of the activation on the wall of the atrium: the anisotropic eikonal
  // equation sqrt(grad T . M grad T) = 1, M = ct^2 I + (cl^2 - ct^2) f (x) f, on the
  // triangles of the surface, on the device. Included verbatim by
  // AtriumElectromechanics.cpp and by test_electromechanics.cpp, after
  // electromechanics/surface.inc.

  /// Arrival at a vertex that no wave has reached (s).
  constexpr Real unreached = 1e30;

  /**
   * @brief Earliest arrival at a vertex of a triangle through its opposite edge.
   *
   * The arrival on the edge is linear. In the metric of the slowness the time from the
   * point s of the edge is |p - s q|, so the arrival is the minimum of a convex
   * function of s, which is known in closed form.
   * @param p From the first vertex of the edge to the vertex. @param q The edge.
   * @param f Unit fibre. @param cl,ct Speeds along and across it.
   * @param first,second Arrivals at the ends of the edge.
   */
  KOKKOS_INLINE_FUNCTION Real arrivalThrough(const Real p[3], const Real q[3],
    const Real f[3], Real cl, Real ct, Real first, Real second)
  {
    const Real across = 1 / (ct * ct), along = 1 / (cl * cl) - across;
    const Real pf = dotProduct(p, f), qf = dotProduct(q, f);
    const Real pp = across * dotProduct(p, p) + along * pf * pf;
    const Real pq = across * dotProduct(p, q) + along * pf * qf;
    const Real qq = across * dotProduct(q, q) + along * qf * qf;
    const Real toFirst = first + ::Kokkos::sqrt(pp);
    const Real toSecond = second + ::Kokkos::sqrt(pp - 2 * pq + qq);
    const Real best = toFirst < toSecond ? toFirst : toSecond;
    const Real delay = second - first;
    if (delay * delay >= qq)
      return best;
    const Real height = pp - pq * pq / qq;
    const Real u =
      delay * ::Kokkos::sqrt((height > 0 ? height : Real(0)) / (1 - delay * delay / qq));
    const Real s = (pq - u) / qq;
    if (s <= 0 || s >= 1)
      return best;
    const Real inside = first + s * delay + ::Kokkos::sqrt(pp - 2 * s * pq + s * s * qq);
    return inside < best ? inside : best;
  }

  /// @brief A surface on the device, with the triangles of each vertex.
  struct EikonalSurface
  {
      int vertices = 0;
      int triangles = 0;
      RealView x;          ///< Three per vertex.
      IntView corners;     ///< Three per triangle.
      RealView fiber;      ///< Three per triangle.
      IntView offsets;     ///< Of the corners of a vertex in incident.
      IntView incident;    ///< 3 t + a: the vertex is the corner a of the triangle t.
  };

  /// @brief Sends a surface with its fibres to the device.
  inline EikonalSurface makeEikonalSurface(const WallMesh& m)
  {
    const size_t nv = m.vertexCount(), nt = m.triangleCount();
    std::vector<int> offsets(nv + 1, 0), incident(3 * nt);
    for (const int v : m.triangles)
      ++offsets[v + 1];
    for (size_t v = 0; v < nv; ++v)
      offsets[v + 1] += offsets[v];
    std::vector<int> next(offsets.begin(), offsets.end() - 1);
    for (size_t c = 0; c < 3 * nt; ++c)
      incident[next[m.triangles[c]]++] = static_cast<int>(c);
    EikonalSurface s;
    s.vertices = static_cast<int>(nv);
    s.triangles = static_cast<int>(nt);
    s.x = upload("Eikonal::x", m.x.data(), m.x.size());
    s.corners = upload("Eikonal::corners", m.triangles.data(), m.triangles.size());
    s.fiber = upload("Eikonal::fiber", m.fiber.data(), m.fiber.size());
    s.offsets = upload("Eikonal::offsets", offsets.data(), offsets.size());
    s.incident = upload("Eikonal::incident", incident.data(), incident.size());
    return s;
  }

  /**
   * @brief Solves the eikonal equation by Jacobi iterations of the local problem over
   *        all the vertices, until none of them changes.
   *
   * It is the fast iterative method on a triangulated surface (Fu, Jeong, Pan, Kirby
   * and Whitaker 2011) without its list of active vertices: a pass over the whole
   * surface takes the device less than keeping the list.
   * @param s Surface. @param cl,ct Speeds along and across the fibres.
   * @param[in,out] arrival Times of the seeds, and unreached elsewhere; the solution.
   * @return Iterations.
   */
  inline int solveEikonal(const EikonalSurface& s, Real cl, Real ct, const RealView& arrival)
  {
    const RealView other("Eikonal::other", s.vertices);
    const auto x = s.x, fiber = s.fiber;
    const auto corners = s.corners, offsets = s.offsets, incident = s.incident;
    RealView from = arrival, to = other;
    int iterations = 0;
    for (int changed = 1; changed > 0; ++iterations)
    {
      changed = 0;
      const RealView in = from, out = to;
      ::Kokkos::parallel_reduce(
        "Eikonal::iterate", ::Kokkos::RangePolicy<Exec>(0, s.vertices),
        KOKKOS_LAMBDA(const int i, int& moved) {
          Real best = in(i);
          for (int e = offsets(i); e < offsets(i + 1); ++e)
          {
            const int t = incident(e) / 3, a = incident(e) % 3;
            const int j = corners(3 * t + (a + 1) % 3), k = corners(3 * t + (a + 2) % 3);
            if (in(j) >= unreached && in(k) >= unreached)
              continue;
            Real p[3], q[3], f[3];
            for (int r = 0; r < 3; ++r)
            {
              p[r] = x(3 * i + r) - x(3 * j + r);
              q[r] = x(3 * k + r) - x(3 * j + r);
              f[r] = fiber(3 * t + r);
            }
            const Real time = arrivalThrough(p, q, f, cl, ct, in(j), in(k));
            best = time < best ? time : best;
          }
          out(i) = best;
          // The arrivals only decrease; changes at rounding level are not followed.
          if (best < in(i) - Real(1e-14))
            ++moved;
        },
        changed);
      const RealView swap = from;
      from = to;
      to = swap;
    }
    const RealView last = from;
    ::Kokkos::parallel_for(
      "Eikonal::copy", ::Kokkos::RangePolicy<Exec>(0, s.vertices),
      KOKKOS_LAMBDA(const int i) { arrival(i) = last(i); });
    return iterations;
  }

  /// @brief A place where the activation enters the wall.
  struct ActivationSite
  {
      std::array<Real, 3> centre; ///< Metres.
      Real time;                  ///< After the onset (s).
  };

  /**
   * @brief Arrival of the activation at the vertices of the wall.
   *
   * The surface is refined with the midpoints of its edges before the equation is
   * solved, and the vertices keep the values of the finest one.
   * @param m Wall with its fibres. @param cl,ct Speeds (m/s).
   * @param sites Places where it enters. @param radius Vertices of the refined surface
   *        within this distance of a site start with it, or the nearest one.
   * @param levels Refinements. @param[out] iterations Of the solution.
   */
  inline std::vector<Real> arrivalTimes(const WallMesh& m, Real cl, Real ct,
    const std::vector<ActivationSite>& sites, Real radius, int levels, int& iterations)
  {
    WallMesh fine = m;
    for (int level = 0; level < levels; ++level)
      fine = refineSurface(fine);
    const size_t nv = fine.vertexCount();
    std::vector<Real> start(nv, unreached);
    for (const ActivationSite& site : sites)
    {
      const auto distance = [&](size_t v) {
        Real sum = 0;
        for (int k = 0; k < 3; ++k)
          sum += (fine.x[3 * v + k] - site.centre[k]) * (fine.x[3 * v + k] - site.centre[k]);
        return std::sqrt(sum);
      };
      size_t nearest = 0;
      for (size_t v = 0; v < nv; ++v)
      {
        if (distance(v) < distance(nearest))
          nearest = v;
        if (distance(v) <= radius)
          start[v] = std::min(start[v], site.time);
      }
      start[nearest] = std::min(start[nearest], site.time);
    }
    const RealView arrival = upload("Eikonal::arrival", start.data(), nv);
    iterations = solveEikonal(makeEikonalSurface(fine), cl, ct, arrival);
    std::vector<Real> out = download(arrival);
    out.resize(m.vertexCount());
    return out;
  }
