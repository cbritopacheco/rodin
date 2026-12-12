  /**
   * @brief Residence time of the blood by the same semi-Lagrangian step as
   *        the species,
   *            d tau_R/dt + u . grad tau_R = 1,   tau_R = 0 entering a vein,
   *        so that tau_R is the time the parcel at the vertex has spent inside
   *        the atrium. Written to residenceAdvected; wallResidence() closes
   *        the step.
   *
   * @details The field is capped at @p cap. In a pocket that never empties
   *        tau_R grows without bound, which is physically right and
   *        numerically useless: the modulator that reads it saturates far
   *        below, so the ceiling costs nothing and keeps the output finite.
   *
   * @param dt Step of the species (s). @param cap Ceiling of tau_R (s).
   * @param feet The feet of this phase, if already traced; empty: trace them.
   */
  void advectResidence(const Nodal& d, const RealView& replay, int snapshots, int first,
    int substeps, Real dtSub, Real dt, Real cap,
    const FootTableT<IntView, RealView>& feet = FootTableT<IntView, RealView>{})
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto neighbours = d.cellNeighbours;
    const auto x = d.coordinates;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto vein = d.veinNormal;
    const auto from = d.residence;
    const auto to = d.residenceAdvected;
    const bool stored = feet.code.extent(0) > 0;
    const auto code = feet.code;
    const auto weight = feet.weight;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advectResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        int c = 0;
        Real b[4];
        const Foot foot = stored
          ? storedFoot(i, code, weight, nodes, c, b)
          : traceFoot(i, replay, snapshots, first, substeps, dtSub, cv, neighbours, offsets,
              incident, x, nodes, c, b);
        Real value = 0;
        if (foot == Foot::Still)
        {
          // The wall: wallResidence() replaces it by the fluid above it.
          value = from(i);
        }
        else
        {
          // Beyond a vein the blood is fresh; beyond the mitral plane or the
          // wall it carries what is inside, as the species do.
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * c + a);
            if (!(foot == Foot::Opening && onVein(vein, v, nodes)))
              value += b[a] * from(v);
          }
        }
        value += dt;
        to(i) = value < cap ? value : cap;
      });
  }

  /**
   * @brief tau_R at the vertices of the wall: the volume-weighted mean of the
   *        neighbours off the wall, the same construction as c_int of the
   *        film. At a no-slip vertex the characteristic does not move, so the
   *        transported value there only counts the steps and carries no
   *        information; what the film sees is the blood just above it.
   * @param d Vertex data; residenceAdvected is read, residence written.
   */
  void wallResidence(const Nodal& d)
  {
    const int nodes = d.nodes;
    const auto cv = d.cellVertices;
    const auto offsets = d.nodeOffsets;
    const auto incident = d.nodeCells;
    const auto interior = d.interior;
    const auto volume = d.volume;
    const auto residence = d.residence;
    const auto before = d.residenceAdvected;
    ::Kokkos::parallel_for(
      "AtriumThrombosis::wallResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        if (interior(i))
        {
          residence(i) = before(i);
          return;
        }
        Real sum = 0, weight = 0;
        for (int j = offsets(i); j < offsets(i + 1); ++j)
        {
          for (int a = 0; a < 4; ++a)
          {
            const int v = cv(4 * incident(j) + a);
            if (!interior(v))
              continue;
            const Real w = volume(v);
            sum += w * before(v);
            weight += w;
          }
        }
        residence(i) = weight > 0 ? sum / weight : before(i);
      });
  }

