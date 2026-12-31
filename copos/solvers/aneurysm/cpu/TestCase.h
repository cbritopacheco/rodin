/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file TestCase.h
 * @brief What the checks of the CPU program of the artery with an aneurysm share.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_CPU_TESTCASE_H
#define COPOS_SOLVERS_ANEURYSM_CPU_TESTCASE_H

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <string>
#include <vector>

#include "../../atrium/gpu/Check.h"
#include "Run.h"

namespace Copos::Aneurysm::Test
{
  /// Pressure of the preload of the checks: ninety millimetres of mercury (Pa).
  inline constexpr Real ReferencePressure = 12000.0;

  /// @brief Folders that a check receives from the command line.
  struct Folders
  {
    std::string meshes; ///< Folder of the meshes of the build tree.
    std::string results; ///< Folder where the checks write.
    std::string tube = "tube_h080"; ///< Mesh of the straight tube.
  };

  /**
   * @brief Data of a run of a check.
   * @param[in] folders Folders of the check.
   * @param[in] mesh Name of the mesh, without extension.
   * @param[in] sac `H` or `S`.
   * @param[in] results Folder of this run inside that of the checks.
   * @return Data with the reference pressure of the checks and no warm-up.
   */
  inline Case makeCase(const Folders& folders, const std::string& mesh,
    const std::string& sac, const std::string& results)
  {
    Case data;
    data.mesh = folders.meshes + "/" + mesh + ".mesh";
    data.sac = sac;
    data.wall.sac = makeSac(sac);
    data.referencePressure = ReferencePressure;
    data.results = folders.results + "/" + results;
    std::filesystem::create_directories(data.results);
    return data;
  }

  /**
   * @brief Data of a run on the straight tube, with one outlet.
   * @param[in] folders Folders of the check.
   * @param[in] results Folder of this run inside that of the checks.
   * @return Data of the tube.
   */
  inline Case makeTube(const Folders& folders, const std::string& results)
  {
    Case data = makeCase(folders, folders.tube, "S", results);
    data.labels.outlets.resize(1);
    return data;
  }

  /// @brief Controls of a run that prints nothing. @return Controls.
  inline RunControls makeQuiet()
  {
    RunControls controls;
    controls.isQuiet = true;
    return controls;
  }

  /**
   * @brief Fall of the pressure of the blood along the middle half of the tube.
   *
   * It is the slope of a line fitted by least squares to the pressures of the
   * vertices. The two ends are left out: the blood that enters takes its dynamic
   * pressure from that of the inlet, and the outlet lets it turn.
   *
   * @param[in] view Step of a run on the straight tube.
   * @param[in] length Length of the tube (m).
   * @return Fall of the pressure per unit of length, positive along the flow (Pa/m).
   */
  inline Real getPressureSlope(const StepView& view, Real length)
  {
    const BloodMesh& mesh = view.blood.getMesh();
    const Vector3 origin = view.lumen.openingCentre[0];
    const Vector3 axis = (view.lumen.openingCentre[1] - origin).normalized();
    Real count = 0;
    Real sums[4] = {0, 0, 0, 0};
    for (int v = 0; v < mesh.getVertexCount(); ++v)
    {
      const Real station = (mesh.points[v] - origin).dot(axis);
      if (station < length / 4 || station > 3 * length / 4)
        continue;
      const Real pressure = view.blood.getPressure()(v) - ReferencePressure;
      count += 1;
      sums[0] += station;
      sums[1] += pressure;
      sums[2] += station * station;
      sums[3] += station * pressure;
    }
    return -(count * sums[3] - sums[0] * sums[1]) / (count * sums[2] - sums[0] * sums[0]);
  }

  /// @brief Shear stress of the wall over the middle half of the straight tube.
  struct TubeShear
  {
    Real axial = 0; ///< Mean of the shear stress along the axis (Pa).
    Real modulus = 0; ///< Mean of its modulus (Pa).

    /**
     * Shear stress whose force is the fall of the pressure times the section (Pa): the
     * wall holds the blood back, so it is negative along the flow. A steady flow in a
     * tube has it whatever its law.
     */
    Real balance = 0;

    Real elasticShare = 0; ///< Share of the shear that the elastic stress carries.

    /// @brief Force of the shear over that of the pressure. @return One when exact.
    Real getRatio() const
    {
      return axial / balance;
    }
  };

  /**
   * @brief Means of a shear stress over the wall of the middle half of the tube.
   * @param[in] view Step of a run on the straight tube.
   * @param[in] shear Shear stress at the vertices of its wall.
   * @param[in] length Length of the tube (m).
   * @return Means, and the shear that balances the fall of the pressure.
   */
  inline TubeShear getTubeShear(const StepView& view, const WallShear& shear, Real length)
  {
    const BloodMesh& mesh = view.blood.getMesh();
    const LumenLabels& labels = view.blood.getParameters().labels;
    const Vector3 origin = view.lumen.openingCentre[0];
    const Vector3 axis = (view.lumen.openingCentre[1] - origin).normalized();
    TubeShear tube;
    Real area = 0;
    Real carried = 0;
    for (int k = 0; k < shear.getVertexCount(); ++k)
    {
      const Real station = (mesh.points[mesh.wall[k]] - origin).dot(axis);
      if (station < length / 4 || station > 3 * length / 4)
        continue;
      const Real weight =
        shear.getVertexArea(Region::Artery)[k] + shear.getVertexArea(Region::Sac)[k];
      const Vector3& stress = shear.getStress()[k];
      area += weight;
      tube.axial += weight * stress.dot(axis);
      tube.modulus += weight * stress.norm();
      carried += weight * shear.getElasticStress()[k].dot(stress) / stress.norm();
    }
    if (!(area > 0))
      throw std::logic_error("No vertex of the wall of the tube is compared.");
    tube.elasticShare = carried / tube.modulus;
    tube.axial /= area;
    tube.modulus /= area;
    // The force of the pressure on the section over the area of the wall of a length.
    tube.balance = -getPressureSlope(view, length) * mesh.getArea(labels.inlet) * length /
      (mesh.getArea(labels.artery) + mesh.getArea(labels.sac));
    return tube;
  }

  /**
   * @brief Share of the shear of a parabola at the wall that the cell of a face has.
   *
   * The gradient of a cell is that of the chord of the profile across it, which for a
   * parabola is low by the height of the cell over the diameter: first order. The
   * size of the cells is taken as the mean edge of the faces of the wall.
   *
   * @param[in] view Step of a run on the straight tube.
   * @param[in] radius Radius of the tube (m).
   * @return @f$ 1 - h / D @f$.
   */
  inline Real getChordShare(const StepView& view, Real radius)
  {
    static constexpr int Corners = 3;
    const LumenSurface& surface = view.lumen.surface;
    Real edges = 0;
    for (const auto& triangle : surface.triangles)
    {
      for (int a = 0; a < Corners; ++a)
      {
        edges +=
          (surface.points[triangle[(a + 1) % Corners]] - surface.points[triangle[a]])
            .norm();
      }
    }
    const Real size = edges / (Corners * surface.triangles.size());
    return 1 - size / (2 * radius);
  }

  /**
   * @brief The same means with a shear computed again, for the controls.
   * @param[in] view Step of a run on the straight tube.
   * @param[in] length Length of the tube (m).
   * @param[in] law Law of the blood that the shear takes.
   * @param[in] isTurned Whether the normals of the wall point into the blood.
   * @param[in] hasElastic Whether the elastic stress of the run is taken.
   * @return Means of that shear.
   */
  inline TubeShear getTubeShear(const StepView& view, Real length,
    const BloodShear::Law& law, bool isTurned, bool hasElastic)
  {
    LumenSurface surface = view.lumen.surface;
    if (isTurned)
    {
      for (auto& triangle : surface.triangles)
        std::swap(triangle[1], triangle[2]);
    }
    BloodShear other(law, view.blood.getMesh(), surface);
    other.update(
      view.record.time, view.blood.getVelocity(), hasElastic ? view.elasticity : nullptr);
    return getTubeShear(view, other.getWall(), length);
  }

  /**
   * @brief Pressures of an outlet from its flows, with the exact solution of a step.
   * @param[in] data Elements of the windkessel.
   * @param[in] start Pressure of the store at the start (Pa).
   * @param[in] flows Flow of each step (m^3/s), constant in it.
   * @param[in] dt Time step (s).
   * @return Pressure of the outlet at the end of each step (Pa).
   */
  inline std::vector<Real> integrateAlone(
    const WindkesselParameters& data, Real start, const std::vector<Real>& flows, Real dt)
  {
    std::vector<Real> pressures;
    Real stored = start;
    const Real decay = std::exp(-dt / (data.distal * data.compliance));
    for (const Real flow : flows)
    {
      const Real steady = data.venous + data.distal * flow;
      stored = steady + (stored - steady) * decay;
      pressures.push_back(stored + data.proximal * flow);
    }
    return pressures;
  }

  int checkRest(const Folders& folders); ///< Check of rest. @return Failures.
  int checkMotion(const Folders& folders); ///< Blood that rides with the mesh.
  int checkEnergy(const Folders& folders); ///< Check of the energy. @return Failures.
  int checkCoupling(const Folders& folders); ///< Check of the iterations.
  int checkWave(const Folders& folders); ///< Pressure wave in the tube.
  int checkRobin(const Folders& folders); ///< Study of the Robin coefficient.
  int checkTube(const Folders& folders); ///< Poiseuille flow and the windkessel.
  int checkLaws(const Folders& folders); ///< The three laws and the two sacs.
  int checkElastic(const Folders& folders); ///< Viscoelastic blood in the tube.
  int checkOwens(const Folders& folders); ///< Owens' blood against Carreau-Yasuda.
  int checkLimit(const Folders& folders); ///< Its limit of a short relaxation time.
}

#endif
