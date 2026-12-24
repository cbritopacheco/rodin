  // The checks of verify=rheology and verify=transport of AtriumRheology.cpp,
  // with the kernels of the run. Included verbatim inside its anonymous
  // namespace, after rheology/transport.inc.

  /**
   * @brief verify=rheology: steady simple shear of every mode (or of Owens
   *        with the structure at equilibrium) by advance(), against the
   *        closed forms tau_xy = eta gd/f and N1 = 2 eta lambda gd^2/f^2.
   * @param model Fluid constants. @param dt Time step.
   * @return Whether the largest relative error is below 1e-3.
   */
  bool verifyRheology(const Rheology& model, Real dt)
  {
    const Real rates[] = {0.1, 1, 10, 100, 1000};
    Real worst = 0;
    std::cout << "[verify] steady simple shear, dt = " << dt << " s\n"
              << "  mode  gd      eta_model   eta_exact   N1_model    N1_exact"
              << std::endl;
    for (int m = 0; m < model.tensors(); ++m)
    {
      for (const Real gd : rates)
      {
        Real lambda, eta, epsilon = 0;
        if (model.modes > 0)
        {
          lambda = model.modeLambda[m];
          eta = model.modeEta[m];
          epsilon = model.modeEpsilon[m];
        }
        else
        {
          lambda = model.steadyRelaxation(gd);
          eta = model.modulus * lambda;
        }
        const Real modulus = eta / lambda;
        const Real f = steadyPTTFactor(lambda * gd, epsilon);
        Tensor L;
        for (int a = 0; a < 3; ++a)
        {
          for (int b = 0; b < 3; ++b)
            L.a[a][b] = 0;
        }
        L.a[0][1] = gd;
        Real s[6] = {0, 0, 0, 0, 0, 0};
        const size_t steps = static_cast<size_t>(std::ceil(40 * lambda / dt));
        for (size_t k = 0; k < std::min<size_t>(steps, 400000); ++k)
          advance(s, L, lambda, dt, epsilon);
        const Tensor c = conformation(s);
        const Real shear = modulus * c.a[0][1] / gd;
        const Real n1 = modulus * (c.a[0][0] - c.a[1][1]);
        const Real shearExact = eta / f;
        const Real n1Exact = 2 * eta * lambda * gd * gd / (f * f);
        worst = std::max(worst, std::abs(shear - shearExact) / shearExact);
        worst = std::max(worst, std::abs(n1 - n1Exact) / n1Exact);
        std::cout << "  " << m << "     " << gd << "  " << shear << "  " << shearExact
                  << "  " << n1 << "  " << n1Exact << std::endl;
      }
    }
    std::cout << "[verify] largest relative error = " << worst << std::endl;
    return worst < 1e-3;
  }

  /**
   * @brief verify=transport: a Gaussian carried one turn by a rigid rotation
   *        inside the mesh, with the kernels of the run, at both orders. The
   *        sphere (centre c, radius) must lie in the fluid; the field after
   *        the turn is the initial one. The peak says how much of the field
   *        the numerical diffusion has left, the shift of its centroid how far
   *        the scheme has carried it from where it belongs.
   * @param d Vertex data; velocity, size and increment are overwritten.
   * @param c Centre of the sphere. @param radius Its radius.
   * @param steps Steps of the turn. @param dt Time step.
   * @param blend Fraction of the quadratic term.
   * @return Whether the second order keeps more of the peak than the first.
   */
  bool verifyTransport(
    const FlowData& d, const Real c[3], Real radius, size_t steps, Real dt, Real blend)
  {
    const int nodes = d.nodes;
    // The axis is set off the centre, which may be a vertex: a vertex on the
    // axis does not move and would keep its initial value.
    const Real centre[3] = {c[0] + 0.011 * radius, c[1] + 0.007 * radius, c[2]};
    const Real orbit = 0.33 * radius, sigma = 0.12 * radius;
    const Real omega = 2 * Rodin::Math::Constants::pi() / (steps * dt);
    const auto x = d.coordinates;
    const auto u = d.velocity;
    const auto volume = d.volume;
    const auto size = d.size;
    const auto advected = d.sizeAdvected;
    const auto exact = d.increment;
    ::Kokkos::parallel_for(
      "Flow::verifyField", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real r[3], r2 = 0, b2 = 0;
        for (int k = 0; k < 3; ++k)
        {
          r[k] = x(i + k * nodes) - centre[k];
          r2 += r[k] * r[k];
          const Real y = r[k] - (k == 0 ? orbit : Real(0));
          b2 += y * y;
        }
        // Rigid rotation about z within 0.7 of the radius, at rest beyond 0.9.
        const Real t = (::Kokkos::sqrt(r2) / radius - 0.7) / 0.2;
        const Real w =
          t <= 0 ? Real(1) : (t >= 1 ? Real(0) : 1 - t * t * (3 - 2 * t));
        u(i) = -omega * r[1] * w;
        u(i + nodes) = omega * r[0] * w;
        u(i + 2 * nodes) = 0;
        exact(i) = ::Kokkos::exp(-b2 / (2 * sigma * sigma));
      });
    Real peaks[2] = {0, 0};
    for (int order = 1; order <= 2; ++order)
    {
      ::Kokkos::deep_copy(size, exact);
      locateFeet(d, dt);
      for (size_t k = 0; k < steps; ++k)
      {
        transport(d, size, size, advected, 1, order, blend);
        ::Kokkos::deep_copy(size, advected);
      }
      Real difference = 0, norm = 0, peak = 0, low = 0;
      ::Kokkos::parallel_reduce(
        "Flow::verifyError", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& sum) {
          sum += volume(i) * (size(i) - exact(i)) * (size(i) - exact(i));
        },
        difference);
      ::Kokkos::parallel_reduce(
        "Flow::verifyNorm", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& sum) { sum += volume(i) * exact(i) * exact(i); },
        norm);
      ::Kokkos::parallel_reduce(
        "Flow::verifyPeak", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& m) { m = size(i) > m ? size(i) : m; },
        ::Kokkos::Max<Real>(peak));
      ::Kokkos::parallel_reduce(
        "Flow::verifyLow", ::Kokkos::RangePolicy<Exec>(0, nodes),
        KOKKOS_LAMBDA(const int i, Real& m) { m = size(i) < m ? size(i) : m; },
        ::Kokkos::Min<Real>(low));
      // Centroid of the field, against that of the initial one.
      Real moments[2][4];
      for (int which = 0; which < 2; ++which)
      {
        const auto field = which == 0 ? size : exact;
        for (int k = 0; k < 4; ++k)
        {
          ::Kokkos::parallel_reduce(
            "Flow::verifyMoment", ::Kokkos::RangePolicy<Exec>(0, nodes),
            KOKKOS_LAMBDA(const int i, Real& sum) {
              const Real arm = k < 3 ? x(i + k * nodes) - centre[k] : Real(1);
              sum += volume(i) * field(i) * arm;
            },
            moments[which][k]);
        }
      }
      Real shift[3], along = 0, across = 0;
      for (int k = 0; k < 3; ++k)
        shift[k] = moments[0][k] / moments[0][3] - moments[1][k] / moments[1][3];
      along = shift[1];  // The orbit passes the start along +y.
      across = std::sqrt(shift[0] * shift[0] + shift[2] * shift[2]);
      peaks[order - 1] = peak;
      std::cout << "[verify] transport order " << order << ": one turn (path "
                << 1e3 * 2 * Rodin::Math::Constants::pi() * orbit << " mm) in " << steps
                << " steps, sigma = " << 1e3 * sigma << " mm: peak = " << peak
                << " (1), minimum = " << low << " (0), mass = "
                << moments[0][3] / moments[1][3] << " (1), centroid shift along the path "
                << 1e3 * along << " mm, across " << 1e3 * across << " mm, L2 error = "
                << std::sqrt(difference / norm) << std::endl;
    }
    return peaks[1] > peaks[0];
  }

  /**
   * @brief The largest sphere in the fluid about one of a sample of vertices,
   *        for verify=transport.
   * @param host Mesh, in metres. @param[out] centre Its centre.
   * @return Its radius, less 5 %.
   */
  template <class Mesh>
  Real largestSphere(const Mesh& host, Real centre[3])
  {
    const size_t nodes = host.getVertexCount();
    std::vector<char> boundary(nodes, 0);
    for (Rodin::Index f = 0; f < host.getFaceCount(); ++f)
    {
      if (!host.isBoundary(f))
        continue;
      const auto& key = host.getConnectivity().getPolytope(2, f);
      for (std::uint8_t c = 0; c < 3; ++c)
        boundary[key(c)] = 1;
    }
    Real best = -1;
    const size_t stride = std::max<size_t>(1, nodes / 3000);
    for (size_t i = 0; i < nodes; i += stride)
    {
      const auto xi = host.getVertexCoordinates(i);
      Real nearest = std::numeric_limits<Real>::max();
      for (size_t j = 0; j < nodes && nearest >= best * best; ++j)
      {
        if (!boundary[j])
          continue;
        const auto xj = host.getVertexCoordinates(j);
        Real r2 = 0;
        for (int k = 0; k < 3; ++k)
          r2 += (xi(k) - xj(k)) * (xi(k) - xj(k));
        nearest = std::min(nearest, r2);
      }
      if (std::sqrt(nearest) > best)
      {
        best = std::sqrt(nearest);
        for (int k = 0; k < 3; ++k)
          centre[k] = xi(k);
      }
    }
    return 0.95 * best;
  }
