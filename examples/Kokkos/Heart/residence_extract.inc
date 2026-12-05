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
   */
  void advectResidence(const Nodal& d, const RealView& replay, int snapshots, int first,
    int substeps, Real dtSub, Real dt, Real cap)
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
    ::Kokkos::parallel_for(
      "AtriumThrombosis::advectResidence", ::Kokkos::RangePolicy<Exec>(0, nodes),
      KOKKOS_LAMBDA(const int i) {
        Real X[3];
        for (int k = 0; k < 3; ++k)
          X[k] = x(i + k * nodes);
        int c = incident(offsets(i));
        Real b[4] = {1, 0, 0, 0};
        bool opening = false;
        for (int j = 0; j < substeps; ++j)
        {
          const int snapshot = ((first - j) % snapshots + snapshots) % snapshots;
          const long base = 3L * snapshot * nodes;
          Real u[3] = {0, 0, 0};
          if (j == 0)
          {
            for (int k = 0; k < 3; ++k)
              u[k] = replay(base + i + k * nodes);
          }
          else
          {
            for (int a = 0; a < 4; ++a)
            {
              const int v = cv(4 * c + a);
              for (int k = 0; k < 3; ++k)
                u[k] += b[a] * replay(base + v + k * nodes);
            }
          }
          Real move2 = 0;
          for (int k = 0; k < 3; ++k)
          {
            const Real step = dtSub * u[k];
            X[k] -= step;
            move2 += step * step;
          }
          if (move2 == 0 && j == 0)
          {
            // u = 0 at the vertex (the wall): the foot does not move. The
            // value is replaced afterwards by that of the fluid above it.
            const Real held = from(i) + dt;
            to(i) = held < cap ? held : cap;
            return;
          }
          if (locateFoot(X, c, b, cv, neighbours, x, nodes))
          {
            opening = true;
            break;
          }
        }
        Real value = 0;
        for (int a = 0; a < 4; ++a)
        {
          const int v = cv(4 * c + a);
          // Beyond a vein the blood is fresh. Beyond the mitral plane or the
          // wall it carries what is inside, as the species do.
          const bool fromVein = opening &&
            (vein(v) != 0 || vein(v + nodes) != 0 || vein(v + 2 * nodes) != 0);
          if (!fromVein)
            value += b[a] * from(v);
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

