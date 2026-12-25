  /// @brief Area means of tau_R over the wall of the region and over the
  ///        rest of the wall (s).
  void measureResidence(const Nodal& d, Real& inRegion, Real& offRegion)
  {
    const int nodes = d.nodes;
    const auto residence = d.residence;
    const auto interior = d.interior;
    const auto region = d.region;
    const auto area = d.wallArea;
    Real sr = 0, wr = 0, sb = 0, wb = 0;
    ::Kokkos::parallel_reduce(
      "AtriumThrombosis::measureResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i, Real& ar, Real& br, Real& ab, Real& bb) {
        if (interior(i))
          return;
        const Real w = area(i);
        if (region(i))
        {
          ar += w * residence(i);
          br += w;
        }
        else
        {
          ab += w * residence(i);
          bb += w;
        }
      },
      sr, wr, sb, wb);
    inRegion = wr > 0 ? sr / wr : Real(0);
    offRegion = wb > 0 ? sb / wb : Real(0);
  }

