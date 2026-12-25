  // The sums of the flow of a cycle and the indices of its wall shear stress,
  // on the host. Included verbatim by AtriumThrombosis.cpp and by the CPU test
  // test_indices.cpp, which defines Real before including it.

  /// @brief Scalars of the recorded cycle, summed step by step on the host.
  struct CycleSummary
  {
      Real time = 0;          ///< Seconds recorded,
      Real open = 0;          ///< and of them with the valve open.
      Real outflow = 0;       ///< int qOut dt (m^3).
      Real peak = 0;          ///< max qOut (m^3/s).
      Real venous = 0;        ///< int of the mean pressure of the veins dt.
      Real plane = 0;         ///< int of that of the mitral plane dt.
      Real ventricle = 0;     ///< int p_out dt with the valve open.
      Real ventricleEnd = 0;  ///< p_out at the end of diastole, set by the driver.
      Real kinetic = 0;       ///< int E_k dt.

      void add(Real dt, bool valveOpen, Real qOut, Real pVein, Real pPlane, Real pOut,
        Real energy)
      {
        time += dt;
        outflow += qOut * dt;
        peak = std::max(peak, qOut);
        venous += pVein * dt;
        plane += pPlane * dt;
        kinetic += energy * dt;
        if (valveOpen)
        {
          open += dt;
          ventricle += pOut * dt;
        }
      }
  };

  /// @brief Indices of the wall shear stress of a cycle at a point of the wall.
  struct WallIndex
  {
      Real osi;  ///< Oscillatory shear index, 0 to 1/2.
      Real ecap; ///< OSI/TAWSS (1/Pa).
      Real rrt;  ///< 1/((1 - 2 OSI) TAWSS) (1/Pa).
  };

  /**
   * @brief OSI = (1 - |int tau_w dt|/int |tau_w| dt)/2 (He and Ku, J. Biomech.
   *        Eng. 118, 1996), the endothelial cell activation potential
   *        ECAP = OSI/TAWSS (Di Achille et al., Proc. R. Soc. A 470, 2014) and
   *        the relative residence time RRT = 1/((1 - 2 OSI) TAWSS) (Himburg et
   *        al., Am. J. Physiol. 286, 2004).
   * @param net Time mean of the vector tau_w. @param gross Time mean of |tau_w|.
   * @param tawss TAWSS (Pa).
   * @return The indices; OSI = 0 where the wall saw no stress in the cycle,
   *         which has no direction, and a floor of 1e-9 Pa keeps ECAP and RRT
   *         finite there.
   */
  inline WallIndex wallIndex(const Real net[3], Real gross, Real tawss)
  {
    constexpr Real floor = 1e-9;
    const Real norm = std::sqrt(net[0] * net[0] + net[1] * net[1] + net[2] * net[2]);
    const Real osi =
      gross > 0 ? std::clamp(0.5 * (1 - norm / gross), Real(0), Real(0.5)) : Real(0);
    return {osi, osi / std::max(tawss, floor), 1 / std::max((1 - 2 * osi) * tawss, floor)};
  }

  /// @brief Area mean, median and 90th percentile of the pairs (value, area).
  inline std::array<Real, 3> areaStatistics(std::vector<std::pair<Real, Real>> samples)
  {
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    Real area = 0, sum = 0;
    for (const auto& [value, a] : samples)
    {
      area += a;
      sum += a * value;
    }
    if (!(area > 0))
      return {nan, nan, nan};
    std::sort(samples.begin(), samples.end());
    const auto quantile = [&](Real q) {
      Real below = 0;
      for (const auto& [value, a] : samples)
      {
        below += a;
        if (below >= q * area)
          return value;
      }
      return samples.back().first;
    };
    return {sum / area, quantile(0.5), quantile(0.9)};
  }
