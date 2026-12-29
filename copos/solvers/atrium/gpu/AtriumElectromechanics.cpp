/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file AtriumElectromechanics.cpp
 * @brief Electromechanics of the wall of the left atrium on the device, without solving
 *        the flow: an eikonal activation, the active stress of the fibres and a cavity of
 *        incompressible blood between the veins and a lumped ventricle.
 *
 * It joins the two models of the atrium that COPOS had apart. From the FSI on the device
 * (AtriumThrombosis.cpp, wall=membrane) come the membrane, its fibres and its prestress
 * (fsi/membrane.inc, fsi/prestress.inc). From the CPU model (AtriumShell, branch
 * atriumShell, examples/Heart/atriumShell) come the activation, the active law, the
 * constants, the circulation and the support of the mitral ring.
 *
 * WALL. The triangles of label 4 of the mesh carry an incompressible membrane: a Demiray
 * matrix and one fibre family, Kelvin-Voigt viscosity, and the active stress along the
 * fibre. A membrane has no stiffness in bending; it needs three unknowns per vertex where
 * the wedges of AtriumShell need the displacement of two faces, the pressure and, in
 * u-p-S, the stress. The stiffness in bending of the thickness is added apart
 * (electromechanics/bending.inc): without it the wall folds when it contracts. The
 * internal variables of the active law are constant in each triangle, as in each wedge
 * there, and are solved inside it.
 *
 * ACTIVATION. The arrival time T of the wave solves sqrt(grad T . M grad T) = 1, with M
 * of the fibres (cv_longitudinal, cv_transverse), from Bachmann's bundle at T = 0 and the
 * septum at T = septal_delay (electromechanics/eikonal.inc). Every triangle repeats the
 * potential of a cell of Courtemanche, Ramirez and Nattel, paced at the period, from its
 * arrival: u = V(t - onset - T), in mV read as 1/s. The cells of the wall being equal and
 * not coupled by diffusion, this is the reaction-eikonal model without diffusion (RE-,
 * Neic et al. 2017). The deformation does not act on the activation.
 *
 * CAVITY. The pressure P is uniform and balances the blood:
 *   (V^{n+1} - V^n)/dt = (p_veins - P)/R - K (P - p_v),
 * with the valve law of the ventricle in K (electromechanics/circulation.inc). V is the
 * volume within the wall, fixed cones on the veins and the cone from the first centre of
 * the mitral ring to the moving ring. P follows V inside Newton's method.
 *
 * STEP. Newmark's average acceleration; Newton's method on the positions with the exact
 * matrix (wall_geometric=tensile leaves the compression out of it); BiCGStab with the
 * inverses of the blocks of the vertices (electromechanics/dynamics.inc). The rims of the
 * veins do not move. The mitral ring is free on springs and dashpots.
 *
 * START. reference=unloaded (default): the mesh is the wall without load, inflated to the
 * first pressure P0 before the first beat, as AtriumShell does. reference=image: the mesh
 * is the wall under P0, and a prestretch keeps it there, as in the FSI; what the
 * prestretch cannot hold is a constant force, which the program prints: on the atrium of
 * AtriumShell it is 0.83 of the force of the pressure. P0 is initial_pressure, by default
 * that of balanced flows at the start.
 *
 * Usage:
 *   KokkosAtriumElectromechanics mesh.mesh [key=value ...]
 * The mesh is a MEDIT text file in millimetres with the triangles of the wall (4) and the
 * faces of the veins (1, 2, 3, 5) and of the mitral ring (6): that of the blood which the
 * flow programs take, or the wedges of AtriumShell. Its cells are not read.
 * Keys, and their defaults:
 *   cycles (3), steps (850, per cycle), period (0.85 s), t_end (s; the run ends there
 *   in place of after the cycles), scale (1e-3), output
 *   (AtriumElectromechanics), output_every (10; 0 writes no surface);
 *   wall_a (6e3), wall_b (5.5), wall_af (12e3), wall_bf (11.75), wall_viscosity (1e3),
 *   wall_density (1060), wall_thickness (1e-3), wall_geometric (full, tensile, none),
 *   wall_bending (1, a factor on the stiffness in bending of that thickness),
 *   wall_support (0 Pa/m) and wall_damping (0 Pa s/m) of an elastic bed across the wall,
 *   wall_apex (x,y,z,r in the units of the mesh: the patch the fibres turn towards), as in
 *   KokkosAtriumThrombosisPETSc;
 *   active (1), active_stiffness (5e4 Pa), active_damping (100 Pa s), cross_bridges
 *   (1e5 Pa), contractility (12e6 Pa), destruction (3);
 *   cv_longitudinal (1.2 m/s), cv_transverse (0.5 m/s), bachmann_site and septal_site
 *   (x,y,z in the units of the mesh), septal_delay (0.02 s), site_radius (2e-3 m),
 *   eikonal_refine (1), onset (0.06 s);
 *   vein_base (8 mmHg), vein_a (2), vein_a_time (0.10 s), vein_a_width (0.04), vein_v (4),
 *   vein_v_time (0.42), vein_v_width (0.07), vein_resistance (0.015 mmHg s/mL);
 *   ring_stiffness (2e6 Pa/m) and ring_damping (5e4 Pa s/m), on the section of the wall at
 *   the ring;
 *   reference (unloaded, image), initial_pressure (Pa; by default that of
 *   balanced flows), prestress_iterations (30),
 *   tolerance (1e-6, of Newton), linear_tolerance (1e-2), newton_iterations (40),
 *   linear_iterations (2000).
 * An unknown key stops the program.
 *
 * Output. <output>.csv, a row per step: pressures (Pa), volume (mL), flows (mL/s), valve,
 * the largest displacement (m), the excursion of the mitral ring along its normal,
 * out of the atrium (m), the largest active stress (Pa), the energies of the step (J) and
 * the iterations. energyDefect is what the scheme adds to the energy of the passive law,
 * summed over the run. <output>.pvd: the surfaces, with the displacement, the velocity
 * and the arrival time by vertex, and the fibre, the active stress, the strain of the
 * fibre, the extension and the potential by triangle. <output>_cycles.csv, a row per
 * whole cycle: largest and smallest volume, volume at the onset, and the total, passive and
 * active emptying fractions; the active one is that from the onset until the valve closes.
 */
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Sparse>
#include <Kokkos_Core.hpp>

#include <Rodin/Heart/CCMLC2014.h>

#include "Copos/Electrophysiology/Courtemanche1998.h"
#include "Copos/Run/Progress.h"
#include "Copos/Run/Settings.h"

using Ventricle = Rodin::Heart::CCMLC2014T<>;

namespace
{
  using Real = Rodin::Real;
  using Exec = ::Kokkos::DefaultExecutionSpace;
  using Memory = Exec::memory_space;
  using RealView = ::Kokkos::View<Real*, Memory>;
  using IntView = ::Kokkos::View<int*, Memory>;

#include "device.inc"
#include "fsi/membrane.inc"
#include "fsi/prestress.inc"
#include "../ventricle.inc"
#include "electromechanics/vectors.inc"
#include "electromechanics/surface.inc"
#include "electromechanics/fiber.inc"
#include "electromechanics/element.inc"
#include "electromechanics/eikonal.inc"
#include "electromechanics/bending.inc"
#include "electromechanics/dynamics.inc"
#include "electromechanics/circulation.inc"
#include "electromechanics/output.inc"

  /// @brief Settings of a run.
  struct Parameters
  {
    size_t cycles = 3;
    size_t steps = 850; ///< Per cycle.
    Real period = 0.85;
    Real endTime = 0; ///< Where it is positive, the run ends there and not by cycles.
    Real scale = 1e-3; ///< Of the coordinates of the mesh, to metres.
    std::string output = "AtriumElectromechanics";
    size_t outputEvery = 10;

    Membrane membrane;
    ActiveFiber active;
    bool contracts = true;
    Real bending = 1; ///< Factor on the stiffness of the wall in bending.
    Real support = 0;
    Real supportDamping = 0;

    /// Patch the fibres turn towards, in the units of the mesh: the tip of the appendage
    /// of the atrium of AtriumShell.
    std::array<Real, 4> apex{46.39638367, 187.44307667, -205.03317767, 3};

    Real longitudinalSpeed = 1.2;
    Real transverseSpeed = 0.5;

    /// Sites of AtriumShell: the roof next to the septum, where Bachmann's bundle
    /// enters, and the septum in front of the right inferior vein.
    std::array<Real, 3> bachmannSite{7.324, 236.891, -166.819};
    std::array<Real, 3> septalSite{-14.8, 206.085, -186.147};
    Real septalDelay = 0.02;
    Real siteRadius = 2e-3;
    size_t refinements = 1;
    Real onset = 0.06;

    Veins veins;
    Real ringStiffness = 2e6;
    Real ringDamping = 5e4;

    bool unloaded = true;

    /// Where it is not a number, that of balanced flows.
    Real initialPressure = std::numeric_limits<Real>::quiet_NaN();
    size_t prestressIterations = 30;
    WallTolerances limits;

    Real getStep() const
    {
      return period / static_cast<Real>(steps);
    }

    size_t getStepCount() const
    {
      return endTime > 0
        ? std::max<size_t>(1, static_cast<size_t>(std::llround(endTime / getStep())))
        : cycles * steps;
    }
  };

  /// @brief Reads the settings. @param argc,argv Arguments of `main`, the mesh first.
  Parameters parse(int argc, char** argv)
  {
    Parameters P;
    const Copos::Run::Settings settings(argc - 1, argv + 1);
    settings.read("cycles", P.cycles);
    settings.read("steps", P.steps);
    settings.read("period", P.period);
    settings.read("t_end", P.endTime);
    settings.read("scale", P.scale);
    settings.read("output", P.output);
    settings.read("output_every", P.outputEvery);

    settings.read("wall_a", P.membrane.matrixScale);
    settings.read("wall_b", P.membrane.matrixExponent);
    settings.read("wall_af", P.membrane.fiberScale);
    settings.read("wall_bf", P.membrane.fiberExponent);
    settings.read("wall_viscosity", P.membrane.viscosity);
    settings.read("wall_density", P.membrane.density);
    settings.read("wall_thickness", P.membrane.thickness);
    settings.read("wall_bending", P.bending);
    settings.read("wall_support", P.support);
    settings.read("wall_damping", P.supportDamping);
    settings.readNumbers("wall_apex", "x,y,z,r", P.apex);
    const std::string geometric =
      settings.choose("wall_geometric", {"full", "tensile", "none"});
    P.membrane.geometric = geometric == "tensile" ? Membrane::Geometric::Tensile
      : geometric == "none"                       ? Membrane::Geometric::None
                                                  : Membrane::Geometric::Full;

    settings.read("active", P.contracts);
    settings.read("active_stiffness", P.active.stiffness);
    settings.read("active_damping", P.active.damping);
    settings.read("cross_bridges", P.active.crossBridgeStiffness);
    settings.read("contractility", P.active.contractility);
    settings.read("destruction", P.active.destruction);

    settings.read("cv_longitudinal", P.longitudinalSpeed);
    settings.read("cv_transverse", P.transverseSpeed);
    settings.readNumbers("bachmann_site", "x,y,z", P.bachmannSite);
    settings.readNumbers("septal_site", "x,y,z", P.septalSite);
    settings.read("septal_delay", P.septalDelay);
    settings.read("site_radius", P.siteRadius);
    settings.read("eikonal_refine", P.refinements);
    settings.read("onset", P.onset);

    settings.read("vein_base", P.veins.base);
    settings.read("vein_a", P.veins.aAmplitude);
    settings.read("vein_a_time", P.veins.aTime);
    settings.read("vein_a_width", P.veins.aWidth);
    settings.read("vein_v", P.veins.vAmplitude);
    settings.read("vein_v_time", P.veins.vTime);
    settings.read("vein_v_width", P.veins.vWidth);
    settings.read("vein_resistance", P.veins.resistance);
    settings.read("ring_stiffness", P.ringStiffness);
    settings.read("ring_damping", P.ringDamping);

    P.unloaded = settings.choose("reference", {"unloaded", "image"}) == "unloaded";
    settings.read("initial_pressure", P.initialPressure);
    settings.read("prestress_iterations", P.prestressIterations);
    settings.read("tolerance", P.limits.newton);
    settings.read("linear_tolerance", P.limits.linear);
    settings.read("newton_iterations", P.limits.newtonIterations);
    settings.read("linear_iterations", P.limits.linearIterations);
    settings.requireAllRead();

    const auto require = [](bool valid, const char* what) {
      if (!valid)
        throw std::invalid_argument(what);
    };
    require(P.steps > 0 && P.cycles > 0 && P.period > 0 && P.scale > 0,
      "cycles, steps, period and scale must be positive.");
    require(P.membrane.matrixScale > 0 && P.membrane.matrixExponent > 0 &&
        P.membrane.fiberScale >= 0 && P.membrane.fiberExponent > 0 &&
        P.membrane.viscosity >= 0 && P.membrane.density > 0 && P.membrane.thickness > 0,
      "wall_a, wall_b, wall_bf, wall_density and wall_thickness must be positive, and "
      "wall_af and wall_viscosity not negative.");
    require(P.active.stiffness > 0 && P.active.damping > 0 &&
        P.active.crossBridgeStiffness >= 0 && P.active.contractility >= 0 &&
        P.active.destruction >= 0,
      "active_stiffness and active_damping must be positive, and cross_bridges, "
      "contractility and destruction not negative.");
    require(P.transverseSpeed > 0 && P.longitudinalSpeed > 0,
      "cv_longitudinal and cv_transverse must be positive.");
    require(P.septalDelay >= 0 && P.siteRadius >= 0 && P.refinements <= 3,
      "septal_delay and site_radius must not be negative, and eikonal_refine is 0 to 3.");
    require(P.onset >= 0 && P.onset < P.period, "onset must be a time of the cycle.");
    require(P.endTime >= 0, "t_end must not be negative.");
    require(!(P.initialPressure <= 0), "initial_pressure must be positive.");
    require(P.veins.resistance > 0 && P.veins.aWidth > 0 && P.veins.vWidth > 0,
      "vein_resistance, vein_a_width and vein_v_width must be positive.");
    require(P.ringStiffness >= 0 && P.ringDamping >= 0 && P.support >= 0 &&
        P.supportDamping >= 0,
      "The supports of the wall must not be negative.");
    return P;
  }

  /// @brief Potential of a paced cell over a cycle, on the device.
  struct ActionPotential
  {
    static constexpr Real sample = 1e-4; ///< Between its values (s).
    RealView values; ///< mV
    Real period;
  };

  /**
   * @brief Paces a cell of Courtemanche, Ramirez and Nattel until its beat repeats: ten
   *        beats with 20 pA/pF during 2 ms, of which the last one is kept.
   */
  ActionPotential paceCell(Real period)
  {
    using Cell = Copos::Electrophysiology::Courtemanche1998;
    constexpr Real step = 1e-2, stimulus = 20, duration = 2; // ms, pA/pF, ms
    constexpr size_t beats = 10;
    const size_t steps = static_cast<size_t>(std::llround(1e3 * period / step));
    const size_t stride =
      static_cast<size_t>(std::llround(1e3 * ActionPotential::sample / step));
    auto state = Cell::initialState();
    std::vector<Real> values;
    for (size_t beat = 0; beat < beats; ++beat)
    {
      for (size_t k = 0; k < steps; ++k)
      {
        if (beat + 1 == beats && k % stride == 0)
          values.push_back(state[Cell::V]);
        state =
          Cell::step(state, step, static_cast<Real>(k) * step < duration ? stimulus : 0);
      }
    }
    values.push_back(state[Cell::V]);
    if (!std::isfinite(values.back()))
      throw std::runtime_error("The paced action potential is not finite.");
    return {upload("ActionPotential::values", values.data(), values.size()), period};
  }

  /**
   * @brief Electrical drive of the triangles at a time: the potential of the cell since
   *        the arrival of the wave, periodic.
   * @param arrival At the triangles (s). @param elapsed Time since the onset.
   * @param[out] drive mV, read as 1/s.
   */
  void evaluateDrive(const ActionPotential& potential, const RealView& arrival,
    Real elapsed, const RealView& drive)
  {
    const auto values = potential.values;
    const Real period = potential.period;
    const int last = static_cast<int>(values.extent(0)) - 2;
    ::Kokkos::parallel_for(
      "Activation::drive",
      ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(drive.extent(0))),
      KOKKOS_LAMBDA(const int t) {
        const Real since = elapsed - arrival(t);
        const Real phase =
          (since - period * ::Kokkos::floor(since / period)) / ActionPotential::sample;
        const int k = phase < last ? static_cast<int>(phase) : last;
        const Real weight = phase - k < 1 ? phase - k : Real(1);
        drive(t) = (1 - weight) * values(k) + weight * values(k + 1);
      });
  }

  /// @brief Gives the wall its fibres, around the axis from the mitral ring to a patch.
  void orientFibers(CavityWall& w, const Parameters& P)
  {
    const auto& x = w.surface.x;
    const size_t nv = w.surface.vertexCount();
    std::vector<char> tip(nv, 0);
    size_t inPatch = 0, farthest = 0;
    Real most = -1;
    Real centre[3] = {0, 0, 0};
    const Real onRing = static_cast<Real>(std::count(w.ring.begin(), w.ring.end(), 1));
    for (size_t v = 0; v < nv; ++v)
    {
      for (int k = 0; k < 3; ++k)
        centre[k] += w.ring[v] ? x[3 * v + k] / onRing : 0;
    }
    for (size_t v = 0; v < nv; ++v)
    {
      Real toPatch = 0, toRing = 0;
      for (int k = 0; k < 3; ++k)
      {
        toPatch += std::pow(x[3 * v + k] - P.scale * P.apex[k], 2);
        toRing += std::pow(x[3 * v + k] - centre[k], 2);
      }
      tip[v] = !w.ring[v] && toPatch < std::pow(P.scale * P.apex[3], 2);
      inPatch += tip[v] ? 1 : 0;
      if (!w.surface.clamped[v] && toRing > most)
      {
        most = toRing;
        farthest = v;
      }
    }
    if (4 * inPatch > nv)
    {
      throw std::invalid_argument("The patch of wall_apex holds " +
        std::to_string(inPatch) + " of the " + std::to_string(nv) +
        " vertices of the wall: its radius is too large, "
        "or not in the units of the mesh.");
    }
    if (inPatch == 0)
    {
      tip[farthest] = 1;
      std::cout << "[wall] no vertex in the patch of wall_apex: the fibres turn towards "
                << "the vertex farthest from the mitral ring" << std::endl;
    }
    circumferentialFibers(w.surface, w.ring, tip);
  }

  /// @brief Arrival times of a wall, at its vertices and at its triangles.
  struct Activation
  {
    std::vector<Real> vertices;
    RealView triangles;
  };

  /// @brief Solves the activation of the wall from the two sites.
  Activation activate(const CavityWall& w, const Parameters& P)
  {
    const auto place = [&](const std::array<Real, 3>& given, const char* key) {
      std::array<Real, 3> site;
      Real nearest = std::numeric_limits<Real>::max();
      for (int k = 0; k < 3; ++k)
        site[k] = P.scale * given[k];
      for (size_t v = 0; v < w.surface.vertexCount(); ++v)
      {
        nearest = std::min(nearest,
          std::hypot(w.surface.x[3 * v] - site[0], w.surface.x[3 * v + 1] - site[1],
            w.surface.x[3 * v + 2] - site[2]));
      }
      constexpr Real farthest = 5e-3; // of a site from the wall
      if (nearest > farthest)
      {
        const std::string name = key;
        throw std::invalid_argument(name + " is " + std::to_string(1e3 * nearest) +
          " mm away from the wall. The default is that of the atrium of AtriumShell; for "
          "another one give " +
          name +
          "=x,y,z in the units of its mesh "
          "(activation_sites.py proposes one).");
      }
      return site;
    };
    const std::vector<ActivationSite> sites{{place(P.bachmannSite, "bachmann_site"), 0},
      {place(P.septalSite, "septal_site"), P.septalDelay}};
    Activation out;
    int iterations = 0;
    out.vertices = arrivalTimes(w.surface, P.longitudinalSpeed, P.transverseSpeed, sites,
      P.siteRadius, static_cast<int>(P.refinements), iterations);
    const auto& corners = w.surface.triangles;
    std::vector<Real> mean(w.surface.triangleCount());
    for (size_t t = 0; t < mean.size(); ++t)
    {
      mean[t] = (out.vertices[corners[3 * t]] + out.vertices[corners[3 * t + 1]] +
                  out.vertices[corners[3 * t + 2]]) /
        3;
    }
    out.triangles = upload("Activation::triangles", mean.data(), mean.size());
    std::cout << "[activation] eikonal in " << iterations
              << " iterations: the whole wall in "
              << 1e3 * *std::max_element(out.vertices.begin(), out.vertices.end())
              << " ms" << std::endl;
    return out;
  }

  /// @brief Gives the wall without prestretch: the mesh is its unloaded shape.
  WallState unloadedState(const CavityWall& w, const Membrane& law)
  {
    WallState s = prestress(w.surface, law, 0, 0);
    const WallMesh& m = w.surface;
    for (size_t t = 0; t < m.triangleCount(); ++t)
    {
      const TriangleFrame frame(m, t);
      for (int a = 0; a < 3; ++a)
      {
        for (int al = 0; al < 2; ++al)
          s.gradients[6 * t + 2 * a + al] = frame.B[a][al];
      }
    }
    return s;
  }

  /**
   * @brief Takes as the constant force of the wall what its present state lacks of
   *        equilibrium at a pressure.
   * @return The norm of that force on the vertices that are neither fixed nor of the
   *         mitral ring, over that of the force of the pressure.
   */
  Real balanceReaction(const ElectricWall& w, WallMaterial material, Real pressure,
    const RealView& x, const RealView& zero, WallSystem& system)
  {
    evaluateCavity(w, x, system.cavity);
    material.pressure = pressure;
    material.contracts = false;
    material.velocitySlope = 0;
    Real norm = 0;
    ::Kokkos::deep_copy(w.reaction, 0);
    assembleWall(w, material, {x, zero, 0, 0}, x, system, norm);
    const auto residual = system.residual, reaction = w.reaction;
    const auto fixed = w.fixed;
    ::Kokkos::parallel_for(
      "Wall::reaction", ::Kokkos::RangePolicy<Exec>(0, 3 * w.vertices),
      KOKKOS_LAMBDA(
        const int i) { reaction(i) = fixed(i / 3) ? Real(0) : -residual(i); });
    const auto rim = w.rimLength;
    Real sum = 0;
    ::Kokkos::parallel_reduce(
      "Wall::reactionNorm", ::Kokkos::RangePolicy<Exec>(0, 3 * w.vertices),
      KOKKOS_LAMBDA(const int i, Real& s) {
        s += rim(i / 3) > 0 ? Real(0) : reaction(i) * reaction(i);
      },
      sum);
    return std::sqrt(sum / dotFields(system.cavity.load, system.cavity.load)) / pressure;
  }

  /**
   * @brief Inflates the unloaded wall to a pressure with the mitral ring held.
   *
   * With the ring held the forces have a potential: the energy of the wall less P V. Its
   * minimum is found by Newton's method with the inertia of the wall added to the matrix
   * (Levenberg), since a wall without load does not resist a motion across it, and by
   * steps that lower the potential, since folds appear and leave at once as the pressure
   * grows. The pressure grows whenever the residual is small. The last residual,
   * relativeRest of the force of the pressure, stays in the constant force.
   */
  void inflate(ElectricWall w, WallMaterial material, Real pressure, const IntView& held,
    const WallSolver& solver, WallSystem& system, const RealView& x)
  {
    constexpr Real relativeRest = 1e-6, followed = 1e-2; // at the end, and on the way
    constexpr Real linear = 1e-2, decrease = 1e-4; // of the residual, and of Armijo
    constexpr Real first = 1e7, least = 1, worst = 1e12; // of the inertia, 1/s^2
    constexpr int loads = 20, most = 1000, linearIterations = 500;
    w.fixed = held;
    material.contracts = false;
    material.velocitySlope = 0;
    const auto geometric = material.passive.geometric;
    const RealView last("Wall::last", x.extent(0)), zero("Wall::zero", x.extent(0));
    const RealView shape("Wall::shape", x.extent(0));
    Real inertia = first, norm = 0, volume = 0;
    // Assembles the system at x and gives the potential there.
    const auto evaluate = [&]() {
      volume = evaluateCavity(w, x, system.cavity);
      system.rankOne = 0;
      ::Kokkos::deep_copy(last, x);
      const WallSums sums =
        assembleWall(w, material, {last, zero, inertia, 0}, x, system, norm);
      ::Kokkos::deep_copy(shape, x);
      addField(shape, -1, w.unbent);
      return sums.energy - dotFields(system.support, shape) / 2 -
        material.pressure * volume;
    };
    int load = 1;
    material.pressure = pressure / loads;
    Real potential = evaluate();
    for (int k = 1; k <= most && inertia <= worst; ++k)
    {
      const Real scale =
        material.pressure * std::sqrt(dotFields(system.cavity.load, system.cavity.load));
      if (norm <= (load < loads ? followed : relativeRest) * scale)
      {
        if (load == loads)
        {
          std::cout << "[wall] inflated to " << pressure << " Pa in " << k - 1
                    << " iterations: cavity of " << volume / millilitre << " mL"
                    << std::endl;
          return;
        }
        ++load;
        material.pressure = pressure * load / loads;
        potential = evaluate();
      }
      solver.solve(w, system, linear * norm, linearIterations);
      Real descent = dotFields(system.residual, solver.solution);
      if (!(descent > 0))
      {
        // The matrix is not positive here: the part of the tension is.
        material.passive.geometric = Membrane::Geometric::Tensile;
        inertia *= 4;
        evaluate();
        material.passive.geometric = geometric;
        solver.solve(w, system, linear * norm, linearIterations);
        descent = dotFields(system.residual, solver.solution);
        if (!(descent > 0))
        {
          evaluate();
          continue;
        }
      }
      const Real before = potential, normBefore = norm;
      // What the potential cannot resolve is judged by the residual.
      const Real resolved = 1e-11 * std::abs(before);
      Real length = 1;
      addField(x, 1, solver.solution);
      potential = evaluate();
      const auto accepted = [&]() {
        return potential <= before - decrease * length * descent ||
          (length * descent < resolved && norm < normBefore);
      };
      int halves = 0;
      for (; halves < 12 && !accepted(); ++halves)
      {
        length /= 2;
        addField(x, -length, solver.solution);
        potential = evaluate();
      }
      if (!accepted())
      {
        addField(x, -length, solver.solution);
        potential = evaluate();
      }
      inertia =
        halves == 0 ? std::max(least, inertia / 4) : inertia * (halves > 2 ? 16 : 2);
    }
    throw std::runtime_error(
      "The unloaded wall could not be inflated to the first pressure.");
  }

  /// @brief Forces of the start of a step, to follow the work of the step.
  struct StepForces
  {
    RealView passive, viscous, others;

    explicit StepForces(size_t n)
      : passive("StepForces::passive", n),
        viscous("StepForces::viscous", n),
        others("StepForces::others", n)
    {}
  };

  /// @brief Energies and works of a step (J), by the rule of the scheme: the mean of the
  ///        forces of its two ends times the displacement.
  struct StepWork
  {
    Real passive = 0; ///< Of the forces of the passive law.
    Real viscous = 0;
    Real others = 0; ///< Of the pressure, the supports and the constant force.
    Real kinetic = 0; ///< Kinetic energy at the end.
    Real largest = 0; ///< Largest displacement from the mesh (m).
    Real excursion = 0; ///< Mean one of the mitral ring along its normal (m).
  };

  /**
   * @brief Computes the works of a step and keeps its forces for the next one.
   * @param pressure Of the cavity at the end. @param old,x Positions at the two ends.
   */
  StepWork followStep(const ElectricWall& w, const WallSystem& system,
    const StepForces& f, Real pressure, const std::array<Real, 3>& ringNormal,
    const RealView& old, const RealView& x, const RealView& velocity)
  {
    const auto wall = w;
    const auto passive = system.passive, viscous = system.viscous,
               support = system.support;
    const auto load = system.cavity.load;
    const auto lastPassive = f.passive, lastViscous = f.viscous, lastOthers = f.others;
    const Real normal[3] = {ringNormal[0], ringNormal[1], ringNormal[2]};
    const Real nx = normal[0], ny = normal[1], nz = normal[2];
    StepWork out;
    Real length = 0;
    ::Kokkos::parallel_reduce(
      "Wall::work", ::Kokkos::RangePolicy<Exec>(0, w.vertices),
      KOKKOS_LAMBDA(const int v, Real& a, Real& b, Real& c, Real& kinetic,
        Real& excursion, Real& ring) {
        const Real n[3] = {nx, ny, nz};
        for (int e = 3 * v; e < 3 * v + 3; ++e)
        {
          const Real moved = (x(e) - old(e)) / 2;
          const Real other = support(e) + wall.reaction(e) + pressure * load(e);
          a += (passive(e) + lastPassive(e)) * moved;
          b += (viscous(e) + lastViscous(e)) * moved;
          c += (other + lastOthers(e)) * moved;
          kinetic += wall.mass(v) * velocity(e) * velocity(e) / 2;
          excursion += wall.rimLength(v) * (x(e) - wall.reference(e)) * n[e - 3 * v];
          lastPassive(e) = passive(e);
          lastViscous(e) = viscous(e);
          lastOthers(e) = other;
        }
        ring += wall.rimLength(v);
      },
      out.passive, out.viscous, out.others, out.kinetic, out.excursion, length);
    out.excursion /= length;
    ::Kokkos::parallel_reduce(
      "Wall::largest", ::Kokkos::RangePolicy<Exec>(0, w.vertices),
      KOKKOS_LAMBDA(const int v, Real& most) {
        Real square = 0;
        for (int e = 3 * v; e < 3 * v + 3; ++e)
          square += (x(e) - wall.reference(e)) * (x(e) - wall.reference(e));
        const Real size = ::Kokkos::sqrt(square);
        most = size > most ? size : most;
      },
      ::Kokkos::Max<Real>(out.largest));
    return out;
  }

  /// @brief Largest value of a field.
  Real largestOf(const RealView& field)
  {
    Real out = 0;
    ::Kokkos::parallel_reduce(
      "Wall::max", ::Kokkos::RangePolicy<Exec>(0, static_cast<int>(field.extent(0))),
      KOKKOS_LAMBDA(
        const int i, Real& most) { most = field(i) > most ? field(i) : most; },
      ::Kokkos::Max<Real>(out));
    return out;
  }

  /**
   * @brief x*, v* and the guess x of a step of the average acceleration, from the
   *        positions x, the velocities and the accelerations of its start.
   */
  void predict(const ElectricWall& w, const WallScheme& scheme, Real dt,
    const RealView& x, const RealView& velocity, const RealView& acceleration)
  {
    const auto xs = scheme.position, vs = scheme.velocity;
    const auto fixed = w.fixed;
    ::Kokkos::parallel_for(
      "Wall::predict", ::Kokkos::RangePolicy<Exec>(0, 3 * w.vertices),
      KOKKOS_LAMBDA(const int i) {
        if (fixed(i / 3))
        {
          xs(i) = x(i);
          return;
        }
        xs(i) = x(i) + dt * velocity(i) + dt * dt / 4 * acceleration(i);
        vs(i) = velocity(i) + dt / 2 * acceleration(i);
        x(i) = xs(i) + dt * dt / 4 * acceleration(i);
      });
  }

  /// @brief The velocities and the accelerations of the end of a step.
  void correct(const ElectricWall& w, const WallScheme& scheme, const RealView& x,
    const RealView& velocity, const RealView& acceleration)
  {
    const auto xs = scheme.position, vs = scheme.velocity;
    const Real inertia = scheme.inertia, slope = scheme.velocitySlope;
    ::Kokkos::parallel_for(
      "Wall::correct", ::Kokkos::RangePolicy<Exec>(0, 3 * w.vertices),
      KOKKOS_LAMBDA(const int i) {
        const Real change = x(i) - xs(i);
        acceleration(i) = inertia * change;
        velocity(i) = vs(i) + slope * change;
      });
  }

  /// @brief Sets the fibres at rest: no cross-bridges, and no force in the element in
  ///        series at the strain of the last system.
  void restFibers(const ElectricWall& w)
  {
    const auto wall = w;
    ::Kokkos::parallel_for(
      "Wall::rest", ::Kokkos::RangePolicy<Exec>(0, w.triangles),
      KOKKOS_LAMBDA(const int t) {
        wall.strain(t) = wall.extension(t) = wall.nextStrain(t);
        wall.gamma(t) = wall.beta(t) = wall.activeStress(t) = 0;
      });
  }

  /// @brief Stops the run where a table could not be written.
  void requireWritten(const std::ofstream& file, const std::string& path)
  {
    if (!file)
      throw std::runtime_error("Cannot write " + path + ".");
  }

  /// @brief Volumes that describe a cycle, and its emptying fractions.
  class CycleVolumes
  {
    public:
      /// @param path Of the table. @param volume At the start of the run (mL).
      CycleVolumes(const std::string& path, Real volume)
        : m_file(path),
          m_last(volume)
      {
        reset();
        m_file << "cycle,largestVolume_mL,onsetVolume_mL,smallestVolume_mL,"
                  "totalEmptying,passiveEmptying,activeEmptying,largestPressure_Pa,"
                  "smallestPressure_Pa"
               << std::endl;
        requireWritten(m_file, path);
      }

      /// @param phase Time in the cycle (s). @param onset Of the contraction.
      /// @param volume mL @param pressure Pa @param open Whether the mitral valve is.
      void add(Real phase, Real onset, Real volume, Real pressure, bool open)
      {
        if (phase < onset)
          m_onset = volume;
        m_largest = std::max(m_largest, volume);
        m_smallest = std::min(m_smallest, volume);
        m_high = std::max(m_high, pressure);
        m_low = std::min(m_low, pressure);
        // The active emptying: what the volume falls from the onset until the mitral valve
        // closes.
        if (phase >= onset)
        {
          m_closed = m_closed || !open;
          m_emptied = m_closed ? m_emptied : std::min(m_emptied, volume);
        }
        m_last = volume;
      }

      /// @brief Writes the cycle and starts another one.
      void close(size_t cycle)
      {
        const Real active = std::max(Real(0), (m_onset - m_emptied) / m_onset);
        const Real passive = (m_largest - m_onset) / m_largest;
        const Real total = (m_largest - m_smallest) / m_largest;
        m_file << cycle << ',' << m_largest << ',' << m_onset << ',' << m_smallest << ','
               << total << ',' << passive << ',' << active << ',' << m_high << ','
               << m_low << std::endl;
        std::cout << "[cycle " << cycle << "] volume " << m_smallest << " to "
                  << m_largest << " mL, at the onset " << m_onset << "; emptying: total "
                  << 100 * total << " %, passive " << 100 * passive << " %, active "
                  << 100 * active << " %" << std::endl;
        reset();
      }

    private:
      void reset()
      {
        constexpr Real huge = std::numeric_limits<Real>::max();
        m_largest = m_high = -huge;
        m_smallest = m_low = m_emptied = huge;
        m_onset = m_last;
        m_closed = false;
      }

      std::ofstream m_file;
      Real m_last; ///< Volume of the last step.
      Real m_onset; ///< Volume at the onset.
      Real m_emptied; ///< Smallest volume between the onset and the closed valve.
      Real m_largest, m_smallest;
      Real m_high, m_low; ///< Pressures.
      bool m_closed;
  };

  /// @brief Solves all the cycles. @param path Mesh. @param P Settings.
  void run(const std::string& path, const Parameters& P)
  {
    using Clock = std::chrono::steady_clock;
    const auto began = Clock::now();
    const auto seconds = [&](Clock::time_point since) {
      return std::chrono::duration<Real>(Clock::now() - since).count();
    };

    CavityWall cavity = makeCavityWall(readFaces(path, P.scale));
    orientFibers(cavity, P);
    const WallMesh& surface = cavity.surface;
    std::cout << "[mesh] " << path << ": " << surface.triangleCount()
              << " triangles of the wall, " << surface.vertexCount() << " vertices, "
              << cavity.veins << " veins and a mitral ring; cavity of "
              << cavityVolume(cavity) / millilitre << " mL" << std::endl;

    CavityBalance circulation(P.veins, P.period);
    const Real first =
      std::isnan(P.initialPressure) ? circulation.getRestPressure() : P.initialPressure;
    if (!(first > 0))
    {
      throw std::invalid_argument("The flows balance at a pressure of " +
        std::to_string(first) +
        " Pa, and the wall needs a positive one: change vein_base or "
        "vein_resistance, or give initial_pressure.");
    }
    circulation.start(first);

    const WallState state = P.unloaded
      ? unloadedState(cavity, P.membrane)
      : prestress(surface, P.membrane, first, static_cast<int>(P.prestressIterations));
    ElectricWall wall = makeElectricWall(cavity, state, P.membrane, P.bending);
    wall.ringStiffness = P.ringStiffness * P.membrane.thickness;
    wall.ringDamping = P.ringDamping * P.membrane.thickness;
    wall.bedStiffness = P.support;
    wall.bedDamping = P.supportDamping;

    const size_t n = 3 * surface.vertexCount();
    const RealView x = upload("Wall::x", surface.x.data(), n), old("Wall::old", n);
    const RealView velocity("Wall::velocity", n), acceleration("Wall::acceleration", n);
    const RealView zero("Wall::zero", n);
    WallSystem system(wall);
    const WallSolver solver(wall.vertices);
    const Real dt = P.getStep();
    WallMaterial material;
    material.passive = P.membrane;
    material.active = P.active;
    material.contracts = P.contracts;
    material.dt = dt;
    if (P.unloaded)
    {
      std::vector<int> held(surface.clamped.begin(), surface.clamped.end());
      for (size_t v = 0; v < held.size(); ++v)
        held[v] = held[v] || cavity.ring[v];
      ElectricWall free = wall;
      free.bedStiffness = free.bedDamping = 0;
      inflate(free, material, first, upload("Wall::held", held.data(), held.size()),
        solver, system, x);
      // The supports are at rest in the inflated wall.
      ::Kokkos::deep_copy(wall.reference, x);
    }
    else
    {
      std::cout << "[wall] prestress at " << first << " Pa: stretch " << state.stretchMin
                << " to " << state.stretchMax << ", residual " << state.residual << " in "
                << state.iterations << " iterations" << std::endl;
    }
    const Real held = balanceReaction(wall, material, first, x, zero, system);
    std::cout << "[wall] constant force: " << held << " of that of the pressure"
              << std::endl;
    restFibers(wall);

    const Activation activation = activate(cavity, P);
    const ActionPotential potential = paceCell(P.period);

    // The first forces, for the work of the first step.
    StepForces forces(n);
    Real volume = evaluateCavity(wall, x, system.cavity);
    ::Kokkos::deep_copy(old, x);
    followStep(wall, system, forces, first, cavity.ringNormal, old, x, velocity);
    Real stored = 0, kinetic = 0, defect = 0;
    {
      Real norm = 0;
      WallMaterial rest = material;
      rest.contracts = false;
      stored = assembleWall(wall, rest, {x, zero, 0, 0}, x, system, norm).energy;
    }
    const Real firstStored = stored;

    SurfaceWriter surfaces(P.output, surface.triangles);
    const auto write = [&](Real time) {
      const std::vector<Real> position = download(x), start = download(wall.reference);
      std::vector<Real> displacement(position);
      for (size_t i = 0; i < displacement.size(); ++i)
        displacement[i] -= start[i];
      surfaces.write(time, position,
        {{"displacement", 3, displacement}, {"velocity", 3, download(velocity)},
          {"arrival", 1, activation.vertices}},
        {{"fiber", 3, surface.fiber}, {"activeStress", 1, download(wall.activeStress)},
          {"fiberStrain", 1, download(wall.strain)},
          {"extension", 1, download(wall.extension)},
          {"potential", 1, download(wall.drive)}});
    };
    evaluateDrive(potential, activation.triangles, -P.onset, wall.drive);
    if (P.outputEvery > 0)
      write(0);
    std::ofstream csv(P.output + ".csv");
    csv << "time,cycle,pressure_Pa,volume_mL,venousPressure_Pa,ventriclePressure_Pa,"
           "aorticPressure_Pa,venousFlow_mLs,mitralFlow_mLs,valveOpen,"
           "largestDisplacement_m,"
           "ringExcursion_m,largestActiveStress_Pa,kineticEnergy_J,storedEnergy_J,"
           "activeWork_J,dissipated_J,energyDefect_J,newton,linear\n";
    CycleVolumes cycles(P.output + "_cycles.csv", volume / millilitre);

    WallScheme scheme{RealView("Scheme::position", n), RealView("Scheme::velocity", n),
      4 / (dt * dt), 2 / dt};
    material.velocitySlope = scheme.velocitySlope;
    const size_t total = P.getStepCount();
    size_t newton = 0, linear = 0;
    std::cout << "[start] " << total << " steps of " << 1e3 * dt << " ms, after "
              << seconds(began) << " s" << std::endl;
    const auto loop = Clock::now();
    for (size_t step = 1; step <= total; ++step)
    {
      const Real time = static_cast<Real>(step) * dt;
      circulation.advance(dt);
      evaluateDrive(potential, activation.triangles, time - P.onset, wall.drive);
      ::Kokkos::deep_copy(old, x);
      predict(wall, scheme, dt, x, velocity, acceleration);
      const auto balance = [&](Real next) {
        CavityPressure out = circulation.solve((next - volume) / dt);
        out.slope /= dt;
        return out;
      };
      const WallStep result =
        solveWall(wall, material, scheme, balance, P.limits, solver, system, x);
      if (!result.converged)
      {
        throw std::runtime_error("Newton's method did not converge at t = " +
          std::to_string(time) + " s: residual " + std::to_string(result.residual) +
          " after " + std::to_string(result.newton) + " iterations. The step is of " +
          std::to_string(1e3 * dt) + " ms: raise steps.");
      }
      correct(wall, scheme, x, velocity, acceleration);
      acceptWall(wall);
      circulation.accept(result.pressure);
      volume = result.volume;
      newton += static_cast<size_t>(result.newton);
      linear += static_cast<size_t>(result.linear);

      const StepWork work = followStep(
        wall, system, forces, result.pressure, cavity.ringNormal, old, x, velocity);
      // The scheme is exact in the kinetic energy, so the work of the fibres is what the
      // other forces leave of its change.
      const Real activeWork =
        work.kinetic - kinetic - work.passive - work.viscous - work.others;
      defect += result.energy - stored + work.passive;
      kinetic = work.kinetic;
      stored = result.energy;

      const auto flows = circulation.getFlows(result.pressure);
      const size_t cycle = (step - 1) / P.steps + 1;
      const Real phase = time - static_cast<Real>(cycle - 1) * P.period;
      cycles.add(phase, P.onset, volume / millilitre, result.pressure, flows.open);
      csv << time << ',' << cycle << ',' << result.pressure << ',' << volume / millilitre
          << ',' << circulation.getVenousPressure() << ','
          << circulation.getVentriclePressure() << ',' << circulation.getAorticPressure()
          << ',' << flows.venous / millilitre << ',' << flows.mitral / millilitre << ','
          << flows.open << ',' << work.largest << ',' << work.excursion << ','
          << largestOf(wall.activeStress) << ',' << kinetic << ',' << stored - firstStored
          << ',' << activeWork << ',' << -work.viscous << ',' << defect << ','
          << result.newton << ',' << result.linear << '\n';
      if (P.outputEvery > 0 && (step % P.outputEvery == 0 || step == total))
        write(time);
      if (step % P.steps == 0)
      {
        cycles.close(cycle);
        csv.flush();
        requireWritten(csv, P.output + ".csv");
      }
      constexpr size_t lines = 50; // of the terminal in a cycle
      if (step % std::max<size_t>(1, P.steps / lines) == 0 || step == total)
      {
        char line[200];
        std::snprintf(line, sizeof(line),
          "t=%.4f s  P=%.1f Pa  V=%.2f mL  Qv=%.1f Qm=%.1f mL/s  valve %s  u=%.2f mm  "
          "Newton %d  linear %d",
          time, result.pressure, volume / millilitre, flows.venous / millilitre,
          flows.mitral / millilitre, flows.open ? "open  " : "closed", 1e3 * work.largest,
          result.newton, result.linear);
        std::cout << Copos::Run::progress(step, total, Copos::Run::getProgressStyle())
                  << line << std::endl;
      }
      else
        Copos::Run::tick(step, total);
    }
    csv.flush();
    requireWritten(csv, P.output + ".csv");
    const Real spent = seconds(loop);
    std::cout << "[end] " << spent << " s, " << 1e3 * spent / static_cast<Real>(total)
              << " ms per step; per step " << static_cast<Real>(newton) / total
              << " Newton iterations and " << static_cast<Real>(linear) / total
              << " of BiCGStab" << std::endl;
  }
}

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "Usage: KokkosAtriumElectromechanics mesh.mesh [key=value ...]"
              << std::endl;
    return EXIT_FAILURE;
  }
  const Parameters P = Copos::Run::readOrExit([&] { return parse(argc, argv); });
  const ::Kokkos::ScopeGuard runtime(argc, argv);
  try
  {
    run(argv[1], P);
    return EXIT_SUCCESS;
  }
  catch (const std::exception& e)
  {
    std::cerr << "Fatal error: " << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
