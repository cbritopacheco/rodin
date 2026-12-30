  /// @brief Maxima and amounts of the wall film.
  struct FilmMeasure
  {
      Real maxThrombin = 0;
      Real maxThrombinRegion = 0;
      Real maxActive = 0;       ///< max d_w, the thrombin not bound to the anti-IIa.
      Real fibrin = 0;          ///< sum A_i delta_i F_i (mol), the deposit.
      Real precursor = 0;       ///< sum A_i delta_i M_i (mol), the soluble precursor.
      Real fibrinRegion = 0;
      Real conversion = 0;      ///< sum A_i delta_i C_i (mol).
      Real conversionRegion = 0;
      Real residenceFibrin = 0; ///< <tau_R>_F of eq. (29) (s).
      Real residenceRegion = 0; ///< <tau_R>_LAA of eq. (29) (s).
      Real distalIndex = 0;     ///< I_dist of eq. (29); zero when not solved.
      Real minProthrombinRegion = 0; ///< min_LAA P over the film (mol/m^3).
  };

  FilmMeasure measureFilm(const Nodal& d, const Chemistry& chem)
  {
    FilmMeasure res;
    if (d.filmDelta.extent(0) == 0)
      return res;
    const int nodes = d.nodes;
    const auto film = d.film;
    const auto delta = d.filmDelta;
    const auto area = d.filmArea;
    const auto region = d.region;
    const Chemistry kin = chem;
    // One reduction per maximum; zero off the film, so that a mesh without
    // one gives 0.
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMax", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = delta(i) > 0 ? film(i + nodes) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxThrombin));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMaxRegion", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = delta(i) > 0 && region(i) ? film(i + nodes) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxThrombinRegion));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMaxActive", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real v = delta(i) > 0 ? kin.activeThrombin(film(i + nodes)) : Real(0);
        m = v > m ? v : m;
      },
      ::Kokkos::Max<Real>(res.maxActive));
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmFibrin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& total, Real& inside, Real& conv, Real& convIn,
        Real& prec) {
        if (!(delta(i) > 0))
          return;
        const Real m = area(i) * delta(i);
        total += m * film(i + NS * nodes);
        conv += m * film(i + (NS + 1) * nodes);
        prec += m * film(i + 4 * nodes);
        if (region(i))
        {
          inside += m * film(i + NS * nodes);
          convIn += m * film(i + (NS + 1) * nodes);
        }
      },
      res.fibrin, res.fibrinRegion, res.conversion, res.conversionRegion, res.precursor);
    // min_LAA P over the film: the apex running out of substrate is what the
    // protocol of section 7 reads alongside I_dist.
    Real lowest = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmMinP", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real P = delta(i) > 0 && region(i) ? film(i) : Real(1e30);
        if (P < m)
          m = P;
      },
      ::Kokkos::Min<Real>(lowest));
    res.minProthrombinRegion = lowest < 1e29 ? lowest : Real(0);
    // I_dist of eq. (29): the fibrin-weighted mean of tau_R over the wall of
    // the appendage, over its area-weighted mean. tau_R grows monotonically
    // towards the apex, so this says where the fibrin sits without needing a
    // geometric partition: above one is distal, below one is proximal.
    if (d.residence.extent(0) == 0)
      return res;
    const auto residence = d.residence;
    Real weighted = 0, mass = 0, spread = 0, surface = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::filmDistal", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& wf, Real& f, Real& wa, Real& a) {
        if (!(delta(i) > 0) || !region(i))
          return;
        const Real dA = area(i);
        const Real F = delta(i) * film(i + NS * nodes);
        const Real t = residence(i);
        wf += dA * F * t;
        f += dA * F;
        wa += dA * t;
        a += dA;
      },
      weighted, mass, spread, surface);
    res.residenceFibrin = mass > 0 ? weighted / mass : Real(0);
    res.residenceRegion = surface > 0 ? spread / surface : Real(0);
    res.distalIndex = res.residenceRegion > 0 && mass > 0
      ? res.residenceFibrin / res.residenceRegion : Real(0);
    return res;
  }

  /**
   * @brief min_LAA P over the VOLUME of the appendage (mol/m^3), the companion
   *        of the film minimum: the film burns first, the volume behind it is
   *        the reservoir that either refills it or does not. The protocol of
   *        section 7 reads this against I_dist to tell a sub-threshold regime
   *        (P stays at P_0) from a substrate-limited one (P collapses).
   */
  Real volumeProthrombinFloor(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto species = d.species;
    const auto region = d.region;
    Real lowest = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::minProthrombin", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& m) {
        const Real P = region(i) ? species(NS * i) : Real(1e30);
        if (P < m)
          m = P;
      },
      ::Kokkos::Min<Real>(lowest));
    return lowest < 1e29 ? lowest : Real(0);
  }

