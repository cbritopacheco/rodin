/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
// Runs the species stage of AtriumThrombosis.cpp with the real Kokkos: the
// solver is compiled in this translation unit with its main renamed, and its
// own functions (setupWall, speciesStep, measureAll, ...) are called on a box
// of tetrahedra with a stored pulsatile cycle. Target TestPTAGXSpeciesKokkos;
// any Kokkos backend, the host ones included.
#define main solver_main
#include "AtriumThrombosis.cpp"
#undef main

#include "Check.h"

using namespace Copos::Check;

namespace H
{
  struct Box
  {
      int nx, ny, nz, nodes, cells;
      double Lx, Ly, Lz;
      std::vector<Real> x, volume, area, wallN, veinN;
      std::vector<int> cv, offsets, incident, nb;
      std::vector<char> interior, region;
  };

  Box box(int nx, int ny, int nz, double Lx, double Ly, double Lz)
  {
    Box m{nx, ny, nz, 0, 0, Lx, Ly, Lz};
    const int sx = nx + 1, sy = ny + 1, sz = nz + 1;
    m.nodes = sx * sy * sz;
    const auto id = [&](int i, int j, int k) { return (k * sy + j) * sx + i; };
    m.x.resize(3 * m.nodes);
    for (int k = 0; k < sz; ++k)
      for (int j = 0; j < sy; ++j)
        for (int i = 0; i < sx; ++i)
        {
          const int v = id(i, j, k);
          m.x[v] = Lx * i / nx;
          m.x[v + m.nodes] = Ly * j / ny;
          m.x[v + 2 * m.nodes] = Lz * k / nz;
        }
    static const int kuhn[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7}, {0, 2, 6, 7},
      {0, 4, 5, 7}, {0, 4, 6, 7}};
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
          const int c[8] = {id(i, j, k), id(i + 1, j, k), id(i, j + 1, k),
            id(i + 1, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i, j + 1, k + 1),
            id(i + 1, j + 1, k + 1)};
          for (auto& t : kuhn)
          {
            // Positive orientation is not required by the solver's walk.
            for (int a = 0; a < 4; ++a)
              m.cv.push_back(c[t[a]]);
          }
        }
    m.cells = static_cast<int>(m.cv.size()) / 4;
    m.offsets.assign(m.nodes + 1, 0);
    m.volume.assign(m.nodes, 0.0);
    for (int c = 0; c < m.cells; ++c)
      for (int a = 0; a < 4; ++a)
        ++m.offsets[m.cv[4 * c + a] + 1];
    for (int i = 0; i < m.nodes; ++i)
      m.offsets[i + 1] += m.offsets[i];
    m.incident.assign(4 * m.cells, 0);
    std::vector<int> next(m.offsets.begin(), m.offsets.end() - 1);
    for (int c = 0; c < m.cells; ++c)
    {
      Real e[3][3];
      for (int a = 1; a < 4; ++a)
        for (int k = 0; k < 3; ++k)
          e[a - 1][k] = m.x[m.cv[4 * c + a] + k * m.nodes] - m.x[m.cv[4 * c] + k * m.nodes];
      const Real det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
        e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
        e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
      for (int a = 0; a < 4; ++a)
      {
        m.incident[next[m.cv[4 * c + a]]++] = c;
        m.volume[m.cv[4 * c + a]] += std::fabs(det) / 24;
      }
    }
    // Faces: x = 0 is the vein, x = Lx the mitral plane (openings, -2), the
    // rest wall (-1). Lumped areas and averaged unit normals of the wall.
    m.nb.assign(4 * m.cells, -1);
    std::vector<std::pair<long long, int>> faces;
    for (int c = 0; c < m.cells; ++c)
      for (int a = 0; a < 4; ++a)
      {
        long long v[3] = {m.cv[4 * c + (a + 1) % 4], m.cv[4 * c + (a + 2) % 4],
          m.cv[4 * c + (a + 3) % 4]};
        std::sort(v, v + 3);
        faces.push_back({(v[0] << 42) | (v[1] << 21) | v[2], 4 * c + a});
      }
    std::sort(faces.begin(), faces.end());
    for (size_t i = 1; i < faces.size(); ++i)
      if (faces[i].first == faces[i - 1].first)
      {
        m.nb[faces[i].second] = faces[i - 1].second / 4;
        m.nb[faces[i - 1].second] = faces[i].second / 4;
      }
    m.area.assign(m.nodes, 0.0);
    m.wallN.assign(3 * m.nodes, 0.0);
    m.veinN.assign(3 * m.nodes, 0.0);
    for (int c = 0; c < m.cells; ++c)
      for (int a = 0; a < 4; ++a)
      {
        if (m.nb[4 * c + a] >= 0)
          continue;
        int v[3] = {m.cv[4 * c + (a + 1) % 4], m.cv[4 * c + (a + 2) % 4],
          m.cv[4 * c + (a + 3) % 4]};
        Real P[3][3];
        for (int t = 0; t < 3; ++t)
          for (int k = 0; k < 3; ++k)
            P[t][k] = m.x[v[t] + k * m.nodes];
        Real n[3] = {0, 0, 0};
        int axis = -1;
        for (int k = 0; k < 3; ++k)
        {
          const double L = k == 0 ? Lx : (k == 1 ? Ly : Lz);
          if (std::fabs(P[0][k]) < 1e-12 && std::fabs(P[1][k]) < 1e-12 && std::fabs(P[2][k]) < 1e-12)
          { n[k] = -1; axis = k; }
          if (std::fabs(P[0][k] - L) < 1e-12 && std::fabs(P[1][k] - L) < 1e-12 &&
              std::fabs(P[2][k] - L) < 1e-12)
          { n[k] = 1; axis = k; }
        }
        const bool opening = axis == 0;
        if (opening)
          m.nb[4 * c + a] = -2;
        Real u[3], w[3];
        for (int k = 0; k < 3; ++k)
        {
          u[k] = P[1][k] - P[0][k];
          w[k] = P[2][k] - P[0][k];
        }
        const Real cr[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2],
          u[0] * w[1] - u[1] * w[0]};
        const Real A = 0.5 * std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
        for (int t = 0; t < 3; ++t)
        {
          if (opening)
          {
            if (n[0] < 0)
              for (int k = 0; k < 3; ++k)
                m.veinN[v[t] + k * m.nodes] += n[k];
          }
          else
          {
            m.area[v[t]] += A / 3;
            for (int k = 0; k < 3; ++k)
              m.wallN[v[t] + k * m.nodes] += n[k];
          }
        }
      }
    m.interior.assign(m.nodes, 1);
    m.region.assign(m.nodes, 0);
    for (int v = 0; v < m.nodes; ++v)
    {
      for (auto* N : {&m.wallN, &m.veinN})
      {
        Real l = 0;
        for (int k = 0; k < 3; ++k)
          l += (*N)[v + k * m.nodes] * (*N)[v + k * m.nodes];
        if (l > 0)
          for (int k = 0; k < 3; ++k)
            (*N)[v + k * m.nodes] /= std::sqrt(l);
      }
      const bool wall = m.area[v] > 0;
      m.interior[v] = wall ? 0 : 1;
      // The "appendage": the last third, near the floor y < Ly/3.
      m.region[v] = m.x[v] > 2 * Lx / 3 && m.x[v + m.nodes] < Ly / 3;
    }
    return m;
  }

  /// Pulsatile duct flow with no slip, slower in the appendage corner.
  void velocity(const Box& m, Real U, Real* u)
  {
    for (int v = 0; v < m.nodes; ++v)
    {
      const Real y = m.x[v + m.nodes] / m.Ly, z = m.x[v + 2 * m.nodes] / m.Lz;
      Real ux = U * 16 * y * (1 - y) * z * (1 - z);
      if (m.region[v])
        ux *= 0.1;
      u[v] = ux;
      u[v + m.nodes] = 0;
      u[v + 2 * m.nodes] = 0;
    }
  }

  /// Mean velocity at a snapshot of the cycle.
  Real pulse(Real U, int snapshot, int snapshots)
  {
    return U * (1 + 0.5 * std::sin(2 * M_PI * snapshot / snapshots));
  }

  /// Velocity of all the snapshots, as main() keeps it.
  RealView storeCycle(const Box& m, Real U, int snapshots)
  {
    RealView replay("replay", 3 * m.nodes * snapshots);
    std::vector<Real> u(3 * m.nodes);
    auto host = ::Kokkos::create_mirror_view(replay);
    for (int s = 0; s < snapshots; ++s)
    {
      velocity(m, pulse(U, s, snapshots), u.data());
      for (int k = 0; k < 3 * m.nodes; ++k)
        host(3L * s * m.nodes + k) = u[k];
    }
    ::Kokkos::deep_copy(replay, host);
    return replay;
  }

  Nodal upload(const Box& m)
  {
    Nodal d;
    d.nodes = m.nodes;
    d.cells = m.cells;
    d.cellVertices = ::upload("cv", m.cv.data(), m.cv.size());
    d.cellNeighbours = ::upload("nb", m.nb.data(), m.nb.size());
    d.coordinates = ::upload("x", m.x.data(), m.x.size());
    d.nodeOffsets = ::upload("off", m.offsets.data(), m.offsets.size());
    d.nodeCells = ::upload("inc", m.incident.data(), m.incident.size());
    d.volume = ::upload("vol", m.volume.data(), m.volume.size());
    d.wallNormal = ::upload("wn", m.wallN.data(), m.wallN.size());
    d.veinNormal = ::upload("vn", m.veinN.data(), m.veinN.size());
    std::vector<int> in(m.nodes), reg(m.nodes);
    for (int i = 0; i < m.nodes; ++i)
    {
      in[i] = m.interior[i];
      reg[i] = m.region[i];
    }
    d.interior = ::upload("in", in.data(), m.nodes);
    d.region = ::upload("reg", reg.data(), m.nodes);
    d.tawss = RealView("tawss", m.nodes);
    d.wallShear = RealView("ws", m.nodes);
    d.activation = RealView("E", m.nodes);
    d.source = RealView("src", m.nodes);
    d.wallArea = ::upload("wa", m.area.data(), m.area.size());
    d.residence = RealView("tauR", m.nodes);
    d.residenceAdvected = RealView("tauRa", m.nodes);
    d.species = RealView("c", NS * m.nodes);
    d.speciesAdvected = RealView("ca", NS * m.nodes);
    d.fibrin = RealView("F", m.nodes);
    d.conversion = RealView("C", m.nodes);
    return d;
  }

  struct Run
  {
      Real maxT = 0, maxTfilm = 0, maxXfilm = 0, maxXfluid = 0, minC = 1e300;
      Real gf0 = 0, gf1 = 0, fibrin = 0, fibrinRegion = 0, ignition = -1;
      size_t filmVertices = 0;
      bool finite = true;
      Real regionShare = 0;
  };

  /// The species stage as main() runs it.
  Run run(const Box& m, Parameters P, Real U, Real seconds, bool quiet = true)
  {
    Run r;
    Nodal d = upload(m);
    Chemistry chem = P.chemistry;
    chem.setGain(P.gain, P.xaShare);
    // Stored cycle: 85 snapshots of 0.85 s; TAWSS and the wall shear rate from
    // the analytic profile (|du/dn| at the wall, mu = 3.5 mPa s).
    const int snapshots = 85;
    const Real period = 0.85, replayDt = period / snapshots;
    const RealView replay = storeCycle(m, U, snapshots);
    std::vector<Real> tw(m.nodes, 0), gw(m.nodes, 0);
    for (int s = 0; s < snapshots; ++s)
    {
      const Real Ut = pulse(U, s, snapshots);
      for (int v = 0; v < m.nodes; ++v)
      {
        if (m.interior[v])
          continue;
        const Real y = m.x[v + m.nodes] / m.Ly, z = m.x[v + 2 * m.nodes] / m.Lz;
        // |d u_x/dn| on the walls y = 0, y = 1, z = 0, z = 1 (largest term).
        const Real dy = 16 * std::fabs(1 - 2 * y) * z * (1 - z) / m.Ly;
        const Real dz = 16 * std::fabs(1 - 2 * z) * y * (1 - y) / m.Lz;
        Real g = Ut * std::max(dy, dz) * (m.region[v] ? 0.1 : 1.0);
        gw[v] += g / snapshots;
        tw[v] += 3.5e-3 * g / snapshots;
      }
    }
    toDevice(tw.data(), d.tawss);
    toDevice(gw.data(), d.wallShear);
    settleResidence(
      d, replay, snapshots, static_cast<int>(std::lround(0.1 / replayDt)), replayDt, P);
    // The step of the species: setupWall() factors the columns for it.
    const int substeps = static_cast<int>(std::lround(0.1 / replayDt));
    const Real dtChem = substeps * replayDt;
    // Steps 1-2, the solver's own code.
    Rodin::Math::Vector<Real> E;
    std::streambuf* old = nullptr;
    std::ostringstream sink;
    if (quiet)
      old = std::cout.rdbuf(sink.rdbuf());
    const bool ok = setupWall(d, P, chem, dtChem, m.nodes, m.interior, m.region, m.area,
      m.volume, m.offsets, m.incident, m.cv, E);
    if (quiet)
      std::cout.rdbuf(old);
    if (!ok)
    {
      r.finite = false;
      return r;
    }
    const auto log = sink.str();
    const auto at = log.find("share of the dose emitted by the region: ");
    if (at != std::string::npos)
      r.regionShare = std::stod(log.substr(at + 41));
    r.filmVertices = d.filmVertices.extent(0);
    // 3. Plasma.
    std::vector<Real> c(NS * m.nodes, 0.0);
    for (int i = 0; i < m.nodes; ++i)
    {
      c[NS * i] = chem.plasmaProthrombin();
      c[NS * i + 2] = chem.fibrinogen0;
    }
    toDevice(c.data(), d.species);
    ::Kokkos::deep_copy(d.fibrin, Real(0));
    ::Kokkos::deep_copy(d.conversion, Real(0));
    // G + M + F of the volume and the film.
    const auto gf = [&]() {
      const auto s = toHost(d.species);
      const auto f = toHost(d.fibrin);
      Real total = 0;
      for (int i = 0; i < m.nodes; ++i)
        if (m.interior[i])
          total += m.volume[i] * (s(NS * i + 2) + s(NS * i + 4) + f(i));
      if (d.layerLevels > 0)
      {
        const int L = d.layerLevels;
        const auto cols = toHost(d.filmVertices);
        const auto st = toHost(d.layerState);
        const auto ms = toHost(d.layerMass);
        const auto ar = toHost(d.filmArea);
        for (int n = 0; n < static_cast<int>(cols.size()); ++n)
        {
          const long base = NF * static_cast<long>(n) * L;
          for (int j = 0; j < L; ++j)
          {
            total += ar(cols[n]) * ms[n * L + j] *
              (st[base + NF * j + 2] + st[base + NF * j + 4] + st[base + NF * j + NS]);
          }
        }
      }
      else if (d.filmDelta.extent(0) > 0)
      {
        const auto fl = toHost(d.film);
        const auto dl = toHost(d.filmDelta);
        const auto ar = toHost(d.filmArea);
        for (int i = 0; i < m.nodes; ++i)
          if (dl(i) > 0)
            total += ar(i) * dl(i) *
              (fl(i + 2 * m.nodes) + fl(i + 4 * m.nodes) + fl(i + NS * m.nodes));
      }
      return total;
    };
    r.gf0 = gf();
    const long steps = std::lround(seconds / dtChem);
    for (long k = 1; k <= steps; ++k)
    {
      const Real tBlood = k * dtChem;
      const long phase = std::llround(tBlood / replayDt) % snapshots;
      speciesStep(d, replay, snapshots, static_cast<int>(phase), substeps, replayDt,
        dtChem, chem, P, P.xaFlux);
      if (k % 50 == 0 || k == steps)
      {
        FilmMeasure fm;
        const Coagulation cm = measureAll(d, chem, fm);
        if (r.ignition < 0 && cm.maxActive >= chem.burst)
          r.ignition = tBlood;
      }
    }
    FilmMeasure fm;
    const Coagulation cm = measureAll(d, chem, fm);
    r.maxT = cm.maxThrombin;
    r.maxTfilm = fm.maxThrombin;
    r.fibrin = cm.fibrin;
    r.fibrinRegion = cm.fibrinRegion;
    r.gf1 = gf();
    const auto s = toHost(d.species);
    for (int i = 0; i < NS * m.nodes; ++i)
    {
      r.finite = r.finite && std::isfinite(s(i));
      r.minC = smaller(r.minC, s(i));
    }
    for (int i = 0; i < m.nodes; ++i)
      if (m.interior[i])
        r.maxXfluid = larger(r.maxXfluid, s(NS * i + 3));
    if (d.layerLevels > 0)
    {
      const int L = d.layerLevels;
      const auto st = toHost(d.layerState);
      for (long q = 0; q < static_cast<long>(st.size()) / NF; ++q)
      {
        if (q % L == 0)
          r.maxXfilm = larger(r.maxXfilm, st[NF * q + 3]);
        for (int k = 0; k < NF; ++k)
        {
          r.finite = r.finite && std::isfinite(st[NF * q + k]);
          r.minC = smaller(r.minC, st[NF * q + k]);
        }
      }
    }
    else if (d.filmDelta.extent(0) > 0)
    {
      const auto fl = toHost(d.film);
      const auto dl = toHost(d.filmDelta);
      for (int i = 0; i < m.nodes; ++i)
        if (dl(i) > 0)
        {
          r.maxXfilm = larger(r.maxXfilm, fl(i + 3 * m.nodes));
          for (int k = 0; k < NF; ++k)
          {
            r.finite = r.finite && std::isfinite(fl(i + k * m.nodes));
            r.minC = smaller(r.minC, fl(i + k * m.nodes));
          }
        }
    }
    return r;
  }
}

int main(int argc, char** argv)
{
  ::Kokkos::initialize(argc, argv);
  {
    std::printf("Species stage of AtriumThrombosis on a box (Kokkos %s)\n",
      typeid(Exec).name());
    // 8 x 4 x 4 mm, h = 0.5 mm, like Coarse.mesh near the wall.
    const auto m = H::box(16, 8, 8, 8e-3, 4e-3, 4e-3);
    const auto fine = H::box(32, 16, 16, 8e-3, 4e-3, 4e-3);
    Parameters P;

    // 1. Quiescent and closed (no flow): G + M + F of volume + film is conserved
    //    exactly, nothing is negative, the films are where they should be.
    {
      Parameters Q = P;
      Q.xaFlux = 100 * 4e-13;
      const auto r = H::run(m, Q, 0.0, 120.0);
      std::printf("       layer on %zu vertices\n", r.filmVertices);
      check(r.filmVertices > 0, "the wall layer is on (delta_c = 68 um < h_w = 500 um)",
        r.filmVertices, 1);
      check(std::fabs(r.gf1 - r.gf0) < 1e-12 * r.gf0, "quiescent: G + M + F conserved (rel.)",
        std::fabs(r.gf1 - r.gf0) / r.gf0, 0);
      check(r.finite && r.minC > -1e-15, "finite and non-negative", r.minC, 0);
      check(r.maxXfilm > r.maxXfluid,
        "the layer holds more Xa than the fluid (layer / fluid max)",
        r.maxXfilm / std::max(r.maxXfluid, 1e-300), 1);
    }

    // 1b. The column against the film it reduces to, and its own advection on
    //     blood that does not move: the stage has to be the identity there.
    {
      Parameters Q = P;
      Q.xaFlux = 100 * 4e-13;
      Parameters F = Q;
      F.layer = Parameters::Layer::Film;
      Parameters S = Q;
      S.layerAdvect = false;
      const auto column = H::run(m, Q, 0.0, 120.0);
      const auto film = H::run(m, F, 0.0, 120.0);
      const auto still = H::run(m, S, 0.0, 120.0);
      std::printf("       quiescent 120 s: wall Xa column %.3g, film %.3g mol/m^3; "
                  "fibrin %.3g and %.3g mol\n",
        column.maxXfilm, film.maxXfilm, column.fibrin, film.fibrin);
      check(column.maxXfilm > 0 && film.maxXfilm > 0 &&
          column.maxXfilm / film.maxXfilm > 0.2 && column.maxXfilm / film.maxXfilm < 5,
        "the column and the film agree within a factor of five on the wall Xa",
        column.maxXfilm / std::max(film.maxXfilm, Real(1e-300)), 1);
      const auto rel = [](Real x, Real y) {
        return x == y ? Real(0) : std::fabs(x - y) / larger(std::fabs(x), std::fabs(y));
      };
      Real worst = 0;
      for (const Real difference :
        {rel(column.maxT, still.maxT), rel(column.maxXfilm, still.maxXfilm),
          rel(column.fibrin, still.fibrin), rel(column.gf1, still.gf1)})
        worst = larger(worst, difference);
      check(worst < 1e-12,
        "advecting the layer of blood that does not move changes nothing (rel.)", worst,
        0);
      check(std::fabs(column.gf1 - column.gf0) < 1e-12 * column.gf0,
        "the column keeps G + M + F of volume and wall (rel.)",
        std::fabs(column.gf1 - column.gf0) / column.gf0, 0);
    }

    // 2. Mesh: the film does not scale with h.
    {
      Parameters Q = P;
      Q.xaFlux = 4e-13;
      Q.diffusion = true;
      const auto a = H::run(m, Q, 0.0, 60.0), b = H::run(fine, Q, 0.0, 60.0);
      std::printf("       film max X: h %.3g, h/2 %.3g mol/m^3\n", a.maxXfilm, b.maxXfilm);
      check(std::fabs(b.maxXfilm / a.maxXfilm - 1) < 0.10,
        "film Xa independent of the mesh (h/2 vs h)", b.maxXfilm / a.maxXfilm, 1);
    }

    // 3. With the stored pulsatile cycle, 600 s: finite, non-negative, and the
    //    appendage (slow) emits more than its share of area.
    {
      Parameters Q = P;
      Q.xaFlux = 30 * 4e-13;
      const auto r = H::run(m, Q, 0.05, 600.0);
      std::printf("       flow: max T %.3g nM (film %.3g), ignition %s, fibrin %.3g mol (%.0f %% "
                  "in the region), region emits %.1f %% of the dose\n",
        1e6 * r.maxT, 1e6 * r.maxTfilm, r.ignition >= 0 ? std::to_string(r.ignition).c_str() : "no",
        r.fibrin, 100 * (r.fibrin > 0 ? r.fibrinRegion / r.fibrin : 0), r.regionShare);
      check(r.finite && r.minC > -1e-15, "pulsatile 600 s: finite and non-negative", r.minC, 0);
      check(r.regionShare > 0, "the dose share of the region is reported", r.regionShare, 1);
      // The slow corner is 1/9 of the volume.
      check(r.fibrin > 0 && r.fibrinRegion / r.fibrin > 2.0 / 9,
        "fibrin concentrates in the slow region (> 2 x its volume share)",
        r.fibrin > 0 ? r.fibrinRegion / r.fibrin : 0, 2.0 / 9);
    }

    // 4. The feet kept by phase (FootCache) against feet traced at every step
    //    (foot_cache=0): the same species. They are the same numbers, so the
    //    difference should be zero; 1e-12 leaves room for a compiler that
    //    contracts the walk differently in the two kernels.
    {
      Parameters Q = P;
      Q.xaFlux = 30 * 4e-13;
      Parameters T = Q;
      T.footCache = 0;
      const auto a = H::run(m, Q, 0.05, 120.0), b = H::run(m, T, 0.05, 120.0);
      const auto rel = [](Real x, Real y) {
        return x == y ? Real(0) : std::fabs(x - y) / larger(std::fabs(x), std::fabs(y));
      };
      Real worst = 0;
      for (const Real difference : {rel(a.maxT, b.maxT), rel(a.maxTfilm, b.maxTfilm),
             rel(a.fibrin, b.fibrin), rel(a.fibrinRegion, b.fibrinRegion),
             rel(a.gf1, b.gf1), rel(a.maxXfluid, b.maxXfluid)})
        worst = larger(worst, difference);
      check(worst < 1e-12, "feet kept by phase = traced every step (max rel. difference)",
        worst, 0);
    }

    // 5. The spin-up of tau_R with a step that is no divisor of the cycle: ten of 85
    //    snapshots, so the phase comes back after 17 steps, in two cycles. The control
    //    goes on for eight steps, about one cycle, and compares another phase.
    {
      const int snapshots = 85, substeps = 10;
      const Real replayDt = 0.01, dt = substeps * replayDt;
      const RealView replay = H::storeCycle(m, 0.05, snapshots);
      Nodal d = H::upload(m);
      const auto age = settleResidence(d, replay, snapshots, substeps, replayDt, P);
      check(age.settled && age.steps % 17 == 0,
        "tau_R settles with a step that is no divisor of the cycle (s)", age.time, 0);
      const auto advance = [&](size_t steps) {
        for (size_t k = age.steps + 1; k <= age.steps + steps; ++k)
        {
          advectResidence(d, replay, snapshots,
            static_cast<int>(k * substeps % snapshots), substeps, replayDt, dt,
            P.residenceMax);
          wallResidence(d);
        }
        Real region = 0, body = 0;
        measureResidence(d, region, body);
        return std::max(std::fabs(region - age.region), std::fabs(body - age.body)) /
          (steps * dt);
      };
      const auto kept = toHost(d.residence);
      const Real same = advance(17);
      toDevice(kept.data(), d.residence);
      const Real other = advance(8);
      check(same <= P.residenceTol, "drift of tau_R at the same phase (s/s)", same, 0);
      check(other > 10 * P.residenceTol,
        "control: at another phase it looks like a drift", other, P.residenceTol);
    }
  }
  ::Kokkos::finalize();
  return finish();
}
