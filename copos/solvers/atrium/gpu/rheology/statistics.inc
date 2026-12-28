  // The statistics of AtriumRheology.cpp: the stagnant volume and the means of
  // the region of every step, on the device, and the indices of the wall shear
  // stress of a cycle, on the host. Included verbatim inside its anonymous
  // namespace, after rheology/blood.inc and rheology/indices.inc.

  /// @brief Volumes and integrals off the wall and in the region of a step.
  struct RegionSums
  {
      /// @brief Volumes and integrals.
      struct value_type
      {
          Real volume, stagnant; ///< Off the wall.
          Real regionVolume, regionStagnant;
          Real shearRate, speed2, size, viscosity; ///< Integrals in the region.
      };

      int nodes;
      Real stasisRate; ///< Shear rate below which the blood is stagnant.
      IntView mask;    ///< 0 on the wall, 1 off it, 2 also in the region.
      RealView volume, shearRates, velocity, aggregate, eta; ///< By vertex.

      KOKKOS_INLINE_FUNCTION void init(value_type& v) const
      {
        v = {0, 0, 0, 0, 0, 0, 0, 0};
      }

      KOKKOS_INLINE_FUNCTION void join(value_type& v, const value_type& w) const
      {
        v.volume += w.volume;
        v.stagnant += w.stagnant;
        v.regionVolume += w.regionVolume;
        v.regionStagnant += w.regionStagnant;
        v.shearRate += w.shearRate;
        v.speed2 += w.speed2;
        v.size += w.size;
        v.viscosity += w.viscosity;
      }

      KOKKOS_INLINE_FUNCTION void operator()(const int i, value_type& v) const
      {
        if (mask(i) == 0)
          return;
        const Real w = volume(i), gd = shearRates(i);
        const Real still = gd < stasisRate ? w : Real(0);
        v.volume += w;
        v.stagnant += still;
        if (mask(i) == 1)
          return;
        v.regionVolume += w;
        v.regionStagnant += still;
        v.shearRate += w * gd;
        for (int c = 0; c < 3; ++c)
          v.speed2 += w * velocity(i + c * nodes) * velocity(i + c * nodes);
        v.size += w * aggregate(i);
        v.viscosity += w * eta(i);
      }
  };

  /// Columns of writeRegion().
  constexpr const char* regionColumns =
    ",stasis,regionStasis,regionShearRate,regionKineticEnergy,regionAggregateSize,"
    "regionViscosity";

  /// @brief Uploads the vertices of RegionSums: 0 on the wall, 1 off it, 2 also in the
  ///        region.
  IntView regionMask(const FlowMesh& mesh)
  {
    std::vector<int> mask(mesh.interior.size());
    for (size_t i = 0; i < mask.size(); ++i)
      mask[i] = mesh.interior[i] ? (mesh.region[i] ? 2 : 1) : 0;
    return upload("AtriumRheology::regionMask", mask.data(), mask.size());
  }

  /**
   * @brief Writes the stagnant fraction of the volume off the wall and the means of the
   *        region in the table of the run. The viscosity is mu, eta(gd) or the effective
   *        one of the elastic fluids.
   * @param stasisRate Shear rate below which the blood counts as stagnant.
   * @param mask regionMask(). @param velocity Velocity of the step.
   */
  void writeRegion(std::ostream& csv, const FlowData& d, const FlowParameters& P,
    Real stasisRate, const IntView& mask, const RealView& velocity)
  {
    RegionSums::value_type r;
    ::Kokkos::parallel_reduce("AtriumRheology::regionSums",
      ::Kokkos::RangePolicy<Exec>(0, d.nodes),
      RegionSums{d.nodes, stasisRate, mask, d.volume, d.shearRate, velocity, d.size,
        isElastic(P.fluid) ? d.effective : d.viscosity},
      r);
    csv << ',' << ratio(r.stagnant, r.volume) << ','
        << ratio(r.regionStagnant, r.regionVolume) << ','
        << ratio(r.shearRate, r.regionVolume) << ','
        << ratio(0.5 * P.rho * r.speed2, r.regionVolume) << ','
        << (P.fluid == Fluid::Thixotropic ? ratio(r.size, r.regionVolume) : Real(1)) << ','
        << ratio(r.viscosity, r.regionVolume);
  }

  /// Columns of the table of the cycles: ECAP is the ratio of the means of OSI and TAWSS.
  constexpr const char* cycleColumns =
    "cycle,tawss,osi,ecap,regionTawss,regionOsi,regionEcap,lowTawssArea,"
    "regionLowTawssArea";

  /// @brief TAWSS and OSI of a cycle, by vertex, and their row of cycles.csv.
  struct WallCycle
  {
      Rodin::Math::Vector<Real> tawss, osi;
      std::array<Real, 8> row; ///< tawss, osi, ecap (atrium, region), low area (both).
  };

  /**
   * @brief TAWSS and OSI of a cycle and their area means on the wall and on
   *        the wall inside the region; ECAP is the ratio of the two means, and
   *        the low area the fraction of the wall with TAWSS below 0.04 Pa.
   * @param sum int tau_w dt. @param magnitude int |tau_w| dt.
   * @param area Area of the wall by vertex. @param region Whether a vertex is
   *        in the region. @param period Length of the cycle.
   */
  inline WallCycle wallCycle(const Rodin::Math::Vector<Real>& sum,
    const Rodin::Math::Vector<Real>& magnitude, const std::vector<Real>& area,
    const std::vector<char>& region, Real period)
  {
    const size_t nodes = area.size();
    WallCycle res;
    res.tawss = Rodin::Math::Vector<Real>::Zero(nodes);
    res.osi = Rodin::Math::Vector<Real>::Zero(nodes);
    Real total[2] = {0, 0}, mean[2][2] = {{0, 0}, {0, 0}}, low[2] = {0, 0};
    for (size_t i = 0; i < nodes; ++i)
    {
      if (!(area[i] > 0))
        continue;
      const Real net[3] = {sum(i), sum(i + nodes), sum(i + 2 * nodes)};
      res.tawss(i) = magnitude(i) / period;
      res.osi(i) = wallIndex(net, magnitude(i), res.tawss(i)).osi;
      for (int r = 0; r < (region[i] ? 2 : 1); ++r)
      {
        total[r] += area[i];
        mean[r][0] += area[i] * res.tawss(i);
        mean[r][1] += area[i] * res.osi(i);
        if (res.tawss(i) < 0.04)
          low[r] += area[i];
      }
    }
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    for (int r = 0; r < 2; ++r)
    {
      const bool some = total[r] > 0 && mean[r][0] > 0;
      res.row[3 * r] = some ? mean[r][0] / total[r] : nan;
      res.row[3 * r + 1] = some ? mean[r][1] / total[r] : nan;
      res.row[3 * r + 2] = some ? mean[r][1] / mean[r][0] : nan;
      res.row[6 + r] = total[r] > 0 ? low[r] / total[r] : nan;
    }
    return res;
  }
