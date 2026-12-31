/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file RheologyOutput.h
 * @brief Files of the shear stress of the wall and of the rheology of the blood of a
 *        run of the artery with an aneurysm, the same for every program.
 */
#ifndef COPOS_ANEURYSM_RHEOLOGYOUTPUT_H
#define COPOS_ANEURYSM_RHEOLOGYOUTPUT_H

#include <fstream>
#include <iomanip>
#include <string>

#include "Copos/Aneurysm/WallShear.h"

namespace Copos::Aneurysm
{
  /// Digits of the numbers of the files, those of the history of a run.
  inline constexpr int OutputDigits = 12;

  /// @brief Shear and rheology of each step of a run as a CSV file.
  class RheologyHistory
  {
    public:
      /// @brief Opens the file and writes its columns. @param[in] path File.
      explicit RheologyHistory(const std::string& path)
        : m_file(path)
      {
        if (!m_file)
          throw std::runtime_error("The history " + path + " cannot be written.");
        m_file << "t,wss_sac_mean,wss_sac_max,wss_artery_mean,wss_artery_max,"
                  "low_shear_area,shear_rate_mean,shear_rate_max,viscosity_mean,"
                  "viscosity_min,viscosity_max,apparent_viscosity,elastic_energy,"
                  "elastic_stress_max,weissenberg_max,elastic_share\n"
               << std::setprecision(OutputDigits);
      }

      /// @brief Writes a step. @param[in] r What the step left.
      void write(const RheologyRecord& r)
      {
        m_file << r.time << ',' << r.sacShear << ',' << r.sacLargestShear << ','
               << r.arteryShear << ',' << r.arteryLargestShear << ',' << r.lowShearArea
               << ',' << r.shearRate << ',' << r.largestShearRate << ',' << r.viscosity
               << ',' << r.smallestViscosity << ',' << r.largestViscosity << ','
               << r.apparentViscosity << ',' << r.elasticEnergy << ','
               << r.largestElasticStress << ',' << r.largestWeissenberg << ','
               << r.elasticShare << '\n';
        m_file.flush();
      }

    private:
      std::ofstream m_file; ///< CSV file.
  };

  /// @brief Indices of the shear and means of each window of a run as a CSV file.
  class BeatHistory
  {
    public:
      /// @brief Opens the file and writes its columns. @param[in] path File.
      explicit BeatHistory(const std::string& path)
        : m_file(path)
      {
        if (!m_file)
          throw std::runtime_error("The history " + path + " cannot be written.");
        m_file << "beat,seconds,complete,tawss_sac,tawss_artery,osi_sac,osi_artery,"
                  "rrt_sac,rrt_artery,ecap_sac,ecap_artery,tawss_sac_min,tawss_sac_max,"
                  "low_shear_area,viscosity_mean,shear_rate_mean,elastic_energy_mean,"
                  "elastic_energy_max,elastic_share,rrt_sac_median,rrt_sac_p90,"
                  "ecap_sac_median,ecap_sac_p90\n"
               << std::setprecision(OutputDigits);
        m_file.flush();
      }

      /// @brief Writes a window. @param[in] r What the window left.
      void write(const BeatRecord& r)
      {
        static constexpr int Artery = static_cast<int>(Region::Artery);
        static constexpr int Sac = static_cast<int>(Region::Sac);
        m_file << r.beat << ',' << r.seconds << ',' << (r.isComplete ? 1 : 0) << ','
               << r.tawss[Sac] << ',' << r.tawss[Artery] << ',' << r.osi[Sac] << ','
               << r.osi[Artery] << ',' << r.rrt[Sac] << ',' << r.rrt[Artery] << ','
               << r.ecap[Sac] << ',' << r.ecap[Artery] << ',' << r.smallestTawss << ','
               << r.largestTawss << ',' << r.lowShearArea << ',' << r.viscosity << ','
               << r.shearRate << ',' << r.elasticEnergy << ',' << r.largestElasticEnergy
               << ',' << r.elasticShare << ',' << r.rrtMedian << ',' << r.rrtHigh << ','
               << r.ecapMedian << ',' << r.ecapHigh << '\n';
        m_file.flush();
      }

    private:
      std::ofstream m_file; ///< CSV file.
  };

  /**
   * @brief Writes the points and the triangles of the wall as the start of a legacy
   *        VTK file, with the region of each triangle.
   * @param[in,out] file File, just opened.
   * @param[in] title Second line of the file.
   * @param[in] points Position of each vertex of the wall (m).
   * @param[in] shear Wall, which has its triangles and their regions.
   */
  inline void writeWallSurface(std::ofstream& file, const std::string& title,
    const std::vector<Vector3>& points, const WallShear& shear)
  {
    const auto& triangles = shear.getTriangles();
    file << "# vtk DataFile Version 3.0\n"
         << title << "\nASCII\nDATASET POLYDATA\nPOINTS " << points.size() << " double\n"
         << std::setprecision(OutputDigits);
    for (const Vector3& point : points)
      file << point.transpose() << '\n';
    file << "POLYGONS " << triangles.size() << ' ' << 4 * triangles.size() << '\n';
    for (const auto& t : triangles)
      file << "3 " << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';
    file << "CELL_DATA " << triangles.size() << "\nSCALARS region int 1\n"
         << "LOOKUP_TABLE default\n";
    for (const Region region : shear.getRegions())
      file << static_cast<int>(region) << '\n';
  }

  /**
   * @brief Writes the indices of the shear of a window on the wall as a legacy VTK file.
   *
   * The fields of the vertices are `tawss` (Pa), `osi`, `rrt` and `ecap` (1/Pa),
   * `wss_mean`, the time mean of the vector (Pa), `wss_peak`, its largest modulus (Pa),
   * and `wall_viscosity`, the time mean of the viscosity of the law at the wall (Pa s).
   *
   * @param[in] path File.
   * @param[in] points Position of each vertex of the wall (m).
   * @param[in] shear Wall.
   * @param[in] indices Integrals of the shear stress of the window.
   */
  inline void writeIndices(const std::string& path, const std::vector<Vector3>& points,
    const WallShear& shear, const ShearIndices& indices)
  {
    const int count = indices.getVertexCount();
    if (static_cast<int>(points.size()) != count || shear.getVertexCount() != count)
      throw std::invalid_argument("The indices of the shear have a wrong size.");
    std::ofstream file(path);
    if (!file)
      throw std::runtime_error("The file " + path + " cannot be written.");
    writeWallSurface(file, "Indices of the wall shear stress", points, shear);
    file << "POINT_DATA " << count << '\n';
    const auto writeScalar = [&](const char* name, Real ShearIndex::*member) {
      file << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
      for (int v = 0; v < count; ++v)
        file << indices.getIndex(v).*member << '\n';
    };
    writeScalar("tawss", &ShearIndex::tawss);
    writeScalar("osi", &ShearIndex::osi);
    writeScalar("rrt", &ShearIndex::rrt);
    writeScalar("ecap", &ShearIndex::ecap);
    file << "SCALARS wss_peak double 1\nLOOKUP_TABLE default\n";
    for (int v = 0; v < count; ++v)
      file << indices.getPeak(v) << '\n';
    file << "SCALARS wall_viscosity double 1\nLOOKUP_TABLE default\n";
    for (int v = 0; v < count; ++v)
      file << indices.getMeanViscosity(v) << '\n';
    file << "VECTORS wss_mean double\n";
    for (int v = 0; v < count; ++v)
      file << indices.getMeanStress(v).transpose() << '\n';
  }
}

#endif
