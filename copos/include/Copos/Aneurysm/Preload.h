/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Preload.h
 * @brief Unloaded shape of a wall whose observed shape is that of a known pressure, and
 *        the file that keeps it.
 */
#ifndef COPOS_ANEURYSM_PRELOAD_H
#define COPOS_ANEURYSM_PRELOAD_H

#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <string>

#include "Copos/Aneurysm/ShellWall.h"

namespace Copos::Aneurysm
{
  /// @brief Parameters of the search of the unloaded shape.
  struct PreloadOptions
  {
    Real pressure = 12000.0; ///< Pressure of the lumen less the outer one (Pa).
    Real diameter = 4.0e-3; ///< Diameter @f$ D @f$ that measures the errors (m).

    /**
     * Root mean square distance of the lumen to the observed one, over @f$ D @f$, at
     * which the search stops.
     */
    Real tolerance = 1.0e-5;

    /**
     * Most corrections of the shape. A wall of 0.6 mm takes 5 to 8. A thinner one
     * answers the pressure very differently from one mode of its shape to another, and
     * the one factor of the relaxation then serves the slowest badly: the artery of
     * 0.3 mm with the sac S took 112 on a mesh of 2 284 vertices and 196 on one of 3 872.
     */
    int iterations = 200;

    int increments = 8; ///< Increments of the first load, and of the check.

    /**
     * Most times that a correction is halved when the wall finds no equilibrium on its
     * shape. Zero gives the search up at the first such correction.
     */
    int halvings = 5;
  };

  /**
   * @brief Result of the search and of the check that loads the wall again.
   *
   * The protocol of the study has two goals, and a state is accepted when it meets
   * both, whether or not the search reached its own tolerance, which is much tighter.
   */
  struct PreloadReport
  {
    /// Goal of the root mean square distance to the observed lumen, over D.
    static constexpr Real DistanceGoal = 0.01;

    /// Goal of the relative error of the volume of the sac.
    static constexpr Real VolumeGoal = 0.01;

    bool isConverged = false; ///< Whether the search reached its tolerance.
    int iterations = 0; ///< Corrections of the shape.
    int shortened = 0; ///< Times that a correction was halved to find its equilibrium.
    Real tolerance = 0; ///< Tolerance of the search, a distance over D.
    Real rootMeanSquare = 0; ///< Of the distance to the observed lumen, over D.
    Real largest = 0; ///< Largest distance to the observed lumen, over D.
    Real sacVolumeError = 0; ///< Relative error of the volume of the sac.
    Real largestDisplacement = 0; ///< Largest displacement of the load (m).
    Real sacVolume = 0; ///< Volume of the sac of the observed shape (m^3).
    Real sacGrowth = 0; ///< Volume of the sac under the load over the unloaded one.

    /// @brief Whether the lumen is the observed one. @return Distance below the goal.
    bool meetsDistanceGoal() const
    {
      return rootMeanSquare < DistanceGoal;
    }

    /// @brief Whether the sac has its volume back. @return Error below the goal.
    bool meetsVolumeGoal() const
    {
      return std::abs(sacVolumeError) < VolumeGoal;
    }

    /**
     * @brief Whether the two goals of the protocol are met.
     * @return Distance below 0.01 D and volume of the sac within one per cent.
     */
    bool isAccepted() const
    {
      return meetsDistanceGoal() && meetsVolumeGoal();
    }

    /**
     * @brief Says which goals are met, with the numbers.
     * @return Text that follows the subject, such as "misses its goal of distance: ...".
     */
    std::string describeGoals() const
    {
      std::ostringstream out;
      if (isAccepted())
        out << "meets its two goals";
      else if (meetsVolumeGoal())
        out << "misses its goal of distance";
      else if (meetsDistanceGoal())
        out << "misses its goal of volume";
      else
        out << "misses its two goals";
      out << ": the lumen is " << rootMeanSquare
          << " D from the observed one, root mean square (goal " << DistanceGoal
          << " D), and the volume of the sac is off by " << sacVolumeError << " (goal "
          << VolumeGoal << ")";
      return out.str();
    }

    /**
     * @brief Says how the search ended, with its tolerance and its corrections.
     * @return Text that states whether the search converged.
     */
    std::string describeSearch() const
    {
      std::ostringstream out;
      out << "the search of the unloaded shape "
          << (isConverged ? "reached" : "did not reach") << " its tolerance of "
          << tolerance << " D in " << iterations << " corrections";
      if (shortened > 0)
        out << ", " << shortened << " of them halved for the wall to hold its shape";
      return out.str();
    }
  };

  /**
   * @brief Finds the shape at rest that the pressure takes to the observed lumen.
   *
   * The image shows the lumen under a pressure, and the thickness of the wall is known
   * at rest. The unknown is the position at rest @f$ X @f$ of the vertices of the lumen;
   * the outer nodes stand over them at the thickness at rest. With @f$ x(X) @f$ the
   * equilibrium under the pressure, the backward displacement iteration of Sellier
   * corrects @f$ X \leftarrow X - \omega (x(X) - x_{obs}) @f$, with the relaxation of
   * Aitken, until the lumen is the observed one. The rims stay in their planes. A
   * correction on whose shape the wall finds no equilibrium is halved and tried again.
   *
   * It ends by loading the unloaded wall again from zero, which is the check: the lumen
   * and the volume of the sac must come back. A search that uses all its corrections
   * still ends so, and its report tells whether the goals of the protocol are met.
   *
   * @param[in,out] wall Wall built over the observed lumen; it ends at rest on the
   *                unloaded shape, with the unknowns of the pressure.
   * @param[in] options Pressure and tolerances.
   * @return Report of the check.
   */
  inline PreloadReport recoverUnloaded(ShellWall& wall, const PreloadOptions& options)
  {
    const int count = wall.getVertexCount();
    const std::vector<Vector3> observed = wall.getSurface().points;
    const auto& surface = wall.getSurface();
    PreloadReport report;
    report.tolerance = options.tolerance;
    report.sacVolume = wall.getSacVolume(observed);

    const auto getDistances = [&](std::vector<Vector3>& distance) {
      Real sum = 0;
      report.largest = 0;
      for (int v = 0; v < count; ++v)
      {
        distance[v] = wall.getPosition(v) - observed[v];
        const int opening = surface.opening[v];
        if (opening >= 0)
          distance[v] -= distance[v].dot(surface.axes[opening]) * surface.axes[opening];
        sum += distance[v].squaredNorm();
        report.largest = std::max(report.largest, distance[v].norm() / options.diameter);
      }
      report.rootMeanSquare = std::sqrt(sum / count) / options.diameter;
    };

    wall.setState(Eigen::VectorXd::Zero(wall.getState().size()));
    wall.setStaticPressure(0);
    if (!wall.solveStatic(options.pressure, options.increments).isConverged)
      throw std::runtime_error("The wall does not hold the pressure of the start.");

    std::vector<Vector3> rest = observed;
    std::vector<Vector3> distance(count);
    std::vector<Vector3> last(count);
    Real relaxation = 1;
    for (int it = 0; it <= options.iterations; ++it)
    {
      getDistances(distance);
      if (report.rootMeanSquare < options.tolerance)
      {
        report.isConverged = true;
        break;
      }
      if (it == options.iterations)
        break;
      if (it > 0)
      {
        Real product = 0;
        Real norm = 0;
        for (int v = 0; v < count; ++v)
        {
          product += last[v].dot(distance[v] - last[v]);
          norm += (distance[v] - last[v]).squaredNorm();
        }
        static constexpr Real Smallest = 0.1;
        static constexpr Real Largest = 2.0;
        relaxation = std::clamp(-relaxation * product / norm, Smallest, Largest);
      }
      last = distance;
      // The present shape is the first guess of the next equilibrium.
      std::vector<Vector3> present(2 * count);
      for (int n = 0; n < 2 * count; ++n)
        present[n] = wall.getPosition(n);
      const std::vector<Vector3> kept = rest;
      const Eigen::VectorXd unknowns = wall.getState();
      // A correction that is too long leaves a shape on which Newton finds no
      // equilibrium from the present one: it is taken back and halved.
      for (int halving = 0;; ++halving)
      {
        for (int v = 0; v < count; ++v)
          rest[v] -= relaxation * distance[v];
        wall.setReference(rest);
        Eigen::VectorXd state = unknowns;
        for (int n = 0; n < 2 * count; ++n)
        {
          state.segment<3>(ShellWall::Unknowns * n) = present[n] - wall.getReference()[n];
        }
        wall.setState(state);
        if (wall.solveStatic(options.pressure).isConverged)
          break;
        if (halving >= options.halvings)
        {
          throw std::runtime_error(
            "The wall does not hold the pressure on a corrected shape.");
        }
        rest = kept;
        relaxation *= 0.5;
        ++report.shortened;
      }
      report.iterations = it + 1;
    }

    // The check: from rest and from zero load, up to the pressure again.
    const Real unloadedSac = wall.getSacVolume(rest);
    wall.setState(Eigen::VectorXd::Zero(wall.getState().size()));
    wall.setStaticPressure(0);
    if (!wall.solveStatic(options.pressure, options.increments).isConverged)
      throw std::runtime_error("The unloaded wall does not hold the pressure again.");
    getDistances(distance);
    const Real loadedSac = wall.getSacVolume(wall.getLumen());
    if (report.sacVolume > 0)
    {
      report.sacVolumeError = loadedSac / report.sacVolume - 1;
      report.sacGrowth = loadedSac / unloadedSac;
    }
    report.largestDisplacement = wall.getLargestDisplacement();
    return report;
  }

  /**
   * @brief Writes the unloaded shape and the unknowns of a wall under its pressure.
   *
   * The file keeps the observed lumen too, by which another run recognises its vertices
   * whatever their order, and the parameters of the wall, so that a state is not read
   * for another wall.
   *
   * @param[in] path File.
   * @param[in] wall Wall after @ref recoverUnloaded.
   * @param[in] observed Observed position of each vertex of the lumen (m).
   */
  inline void writePreload(
    const std::string& path, const ShellWall& wall, const std::vector<Vector3>& observed);

  /**
   * @brief Reads a state written by @ref writePreload into a wall over the same lumen.
   * @param[in] path File.
   * @param[in,out] wall Wall built over the observed lumen.
   * @return Pressure that the state balances (Pa).
   */
  inline Real readPreload(const std::string& path, ShellWall& wall);

  namespace Internal
  {
    /// Word that starts the file of a state, with its version.
    inline constexpr std::uint64_t PreloadMagic = 0x32'4C'41'57'53'4F'50'43; // COPSWAL2

    /// @brief Numbers of a wall that a state depends on.
    inline std::vector<Real> getSignature(const ShellParameters& p)
    {
      return {p.artery.c10, p.artery.c01, p.artery.c11, p.artery.bulk, p.sac.c10,
        p.sac.c01, p.sac.c11, p.sac.bulk, p.arteryThickness, p.sacThickness,
        p.stabilization, p.stabilizationAcross, p.supportFactor, p.externalPressure,
        p.externalStiffness};
    }

    /// @brief Key of a point on a grid of a given step.
    inline std::array<std::int64_t, 3> getKey(const Vector3& point, Real step)
    {
      return {static_cast<std::int64_t>(std::llround(point(0) / step)),
        static_cast<std::int64_t>(std::llround(point(1) / step)),
        static_cast<std::int64_t>(std::llround(point(2) / step))};
    }
  }

  inline void writePreload(
    const std::string& path, const ShellWall& wall, const std::vector<Vector3>& observed)
  {
    std::ofstream file(path, std::ios::binary);
    if (!file)
      throw std::runtime_error("The state " + path + " cannot be written.");
    const auto put = [&](const void* data, std::size_t size) {
      file.write(static_cast<const char*>(data), static_cast<std::streamsize>(size));
    };
    const auto signature = Internal::getSignature(wall.getParameters());
    const std::uint64_t count = observed.size();
    const std::uint64_t numbers = signature.size();
    const std::uint64_t size = static_cast<std::uint64_t>(wall.getState().size());
    const Real pressure = wall.getStaticPressure();
    put(&Internal::PreloadMagic, sizeof(std::uint64_t));
    put(&count, sizeof(count));
    put(&numbers, sizeof(numbers));
    put(&size, sizeof(size));
    put(&pressure, sizeof(pressure));
    put(signature.data(), numbers * sizeof(Real));
    for (std::uint64_t v = 0; v < count; ++v)
      put(observed[v].data(), 3 * sizeof(Real));
    for (std::uint64_t v = 0; v < count; ++v)
      put(wall.getReference()[v].data(), 3 * sizeof(Real));
    put(wall.getState().data(), size * sizeof(Real));
    if (!file)
      throw std::runtime_error("The state " + path + " was not written whole.");
  }

  inline Real readPreload(const std::string& path, ShellWall& wall)
  {
    std::ifstream file(path, std::ios::binary);
    if (!file)
      throw std::runtime_error("The state " + path + " cannot be read.");
    const auto get = [&](void* data, std::size_t size) {
      file.read(static_cast<char*>(data), static_cast<std::streamsize>(size));
    };
    std::uint64_t magic = 0;
    std::uint64_t count = 0;
    std::uint64_t numbers = 0;
    std::uint64_t size = 0;
    Real pressure = 0;
    get(&magic, sizeof(magic));
    get(&count, sizeof(count));
    get(&numbers, sizeof(numbers));
    get(&size, sizeof(size));
    get(&pressure, sizeof(pressure));
    const auto signature = Internal::getSignature(wall.getParameters());
    if (!file || magic != Internal::PreloadMagic)
      throw std::runtime_error(path + " is not the state of a wall.");
    if (count != static_cast<std::uint64_t>(wall.getVertexCount()) ||
      numbers != signature.size() ||
      size != static_cast<std::uint64_t>(wall.getState().size()))
    {
      throw std::runtime_error("The state " + path + " is that of another mesh.");
    }
    std::vector<Real> written(numbers);
    get(written.data(), numbers * sizeof(Real));
    for (std::size_t k = 0; k < numbers; ++k)
    {
      static constexpr Real Same = 1e-12;
      if (std::abs(written[k] - signature[k]) > Same * std::abs(signature[k]))
      {
        throw std::runtime_error("The state " + path +
          " is that of a wall with other parameters (materials, thickness, "
          "stabilisation or supports): compute the preload of this wall.");
      }
    }
    std::vector<Vector3> observed(count);
    std::vector<Vector3> rest(count);
    for (auto& point : observed)
      get(point.data(), 3 * sizeof(Real));
    for (auto& point : rest)
      get(point.data(), 3 * sizeof(Real));
    Eigen::VectorXd state(static_cast<Eigen::Index>(size));
    get(state.data(), size * sizeof(Real));
    if (!file)
      throw std::runtime_error("The state " + path + " is cut short.");

    // The vertices of this run are those of the file in another order: they are
    // recognised by their observed position, on a grid much finer than any edge.
    Vector3 low = observed[0];
    Vector3 high = observed[0];
    for (const auto& point : observed)
    {
      low = low.cwiseMin(point);
      high = high.cwiseMax(point);
    }
    static constexpr Real GridShare = 1e-7;
    const Real step = GridShare * (high - low).norm();
    std::map<std::array<std::int64_t, 3>, int> byPosition;
    for (std::uint64_t v = 0; v < count; ++v)
      byPosition[Internal::getKey(observed[v], step)] = static_cast<int>(v);
    const int n = wall.getVertexCount();
    std::vector<Vector3> ordered(n);
    Eigen::VectorXd orderedState = wall.getState();
    static constexpr int Unknowns = ShellWall::Unknowns;
    for (int v = 0; v < n; ++v)
    {
      const auto found =
        byPosition.find(Internal::getKey(wall.getSurface().points[v], step));
      if (found == byPosition.end())
      {
        throw std::runtime_error("The state " + path +
          " has no vertex where this mesh has one: it is that of another mesh.");
      }
      const int w = found->second;
      ordered[v] = rest[w];
      orderedState.segment<Unknowns>(Unknowns * v) =
        state.segment<Unknowns>(Unknowns * w);
      orderedState.segment<Unknowns>(Unknowns * (v + n)) =
        state.segment<Unknowns>(Unknowns * (w + n));
      orderedState(wall.getThicknessOffset() + v) = state(wall.getThicknessOffset() + w);
    }
    const int springs = static_cast<int>(state.size()) - wall.getSpringOffset();
    orderedState.tail(springs) = state.tail(springs);
    wall.setReference(ordered);
    wall.setState(orderedState);
    wall.setStaticPressure(pressure);
    return pressure;
  }
}

#endif
