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

    int iterations = 60; ///< Most corrections of the shape.
    int increments = 8; ///< Increments of the first load, and of the check.
  };

  /// @brief Result of the search and of the check that loads the wall again.
  struct PreloadReport
  {
    bool isConverged = false; ///< Whether the search reached its tolerance.
    int iterations = 0; ///< Corrections of the shape.
    Real rootMeanSquare = 0; ///< Of the distance to the observed lumen, over D.
    Real largest = 0; ///< Largest distance to the observed lumen, over D.
    Real sacVolumeError = 0; ///< Relative error of the volume of the sac.
    Real largestDisplacement = 0; ///< Largest displacement of the load (m).
    Real sacVolume = 0; ///< Volume of the sac of the observed shape (m^3).
    Real sacGrowth = 0; ///< Volume of the sac under the load over the unloaded one.

    /**
     * @brief Whether the two goals of the protocol are met.
     * @return Distance below 0.01 D and volume of the sac within one per cent.
     */
    bool isAccepted() const
    {
      static constexpr Real DistanceGoal = 0.01;
      static constexpr Real VolumeGoal = 0.01;
      return isConverged && rootMeanSquare < DistanceGoal &&
        std::abs(sacVolumeError) < VolumeGoal;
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
   * Aitken, until the lumen is the observed one. The rims stay in their planes.
   *
   * It ends by loading the unloaded wall again from zero, which is the check: the lumen
   * and the volume of the sac must come back.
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
      for (int v = 0; v < count; ++v)
        rest[v] -= relaxation * distance[v];
      wall.setReference(rest);
      Eigen::VectorXd state = wall.getState();
      for (int n = 0; n < 2 * count; ++n)
        state.segment<3>(ShellWall::Unknowns * n) = present[n] - wall.getReference()[n];
      wall.setState(state);
      if (!wall.solveStatic(options.pressure).isConverged)
      {
        throw std::runtime_error(
          "The wall does not hold the pressure on a corrected shape.");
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
