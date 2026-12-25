/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file
 * @brief Graded remeshing of the left atrium for AtriumThrombosis.
 *
 * Refines towards the appendage and coarsens into the body, to a target cell
 * count. The appendage is where every quantity the solver reports is decided,
 * and it is also where the transport is worst resolved: the residence time is
 * carried by a semi-Lagrangian step whose numerical diffusion goes as the cell
 * size, so a coarse pouch reads YOUNGER than it is and the model under-calls
 * stasis. Spending the cells there and not in the body is the whole point.
 *
 * The size map is
 *     h(x) = h_f + (h_c - h_f) s(|x - c|),
 * with s a smoothstep from 0 on the appendage sphere to 1 one band outside it,
 * so the two scales meet smoothly; `gradation` then caps the ratio between
 * neighbouring cells, which is what keeps the elements well shaped across the
 * transition rather than merely small on one side of it.
 *
 * MMG takes a size map and not a cell count, so the target is reached by
 * iteration: N scales as h^-3, so after a pass that gave N cells the sizes are
 * multiplied by (N/N*)^(1/3) and the ORIGINAL mesh is adapted again. Adapting
 * the already-adapted mesh instead would compound its errors. Three or four
 * passes usually land within a few per cent, and each one prints what it got.
 * The number of cells can jump between two close sizes, so the mesh saved is the
 * closest one of all the passes. The program ends with an error when that mesh
 * does not meet the tolerance.
 *
 * Usage, with the same region sphere the solver uses:
 *
 *     ./KokkosAtriumRemesh in=Coarse.mesh out=Fine.mesh cells=1500000 \
 *       region=44,188.4,-197.3,13 ratio=2.5
 *
 * Options (defaults in brackets): in, out, cells [1500000], region x,y,z,r [none:
 * a uniform mesh], ratio [2.5] coarse/fine size, band [1.0] width of the
 * transition in radii, gradation [1.3], hausdorff [0: h_f/10], passes [4],
 * tolerance [0.03].
 */
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include <Rodin/Geometry.h>
#include <Rodin/MMG.h>
#include <Rodin/Variational.h>

#include "Copos/Run/Settings.h"

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  /// @brief Sphere of the appendage, in the units of the mesh.
  struct Sphere
  {
    std::array<Real, 3> centre{};
    Real radius = 0;

    /**
     * @brief Reads the sphere from its text x,y,z,r.
     * @param text Four numbers separated by commas.
     * @return The sphere.
     */
    static Sphere parse(const std::string& text)
    {
      Sphere sphere;
      std::istringstream numbers(text);
      char comma = 0;
      for (Real& x : sphere.centre)
        numbers >> x >> comma;
      numbers >> sphere.radius;
      if (numbers.fail() || !numbers.eof() || !(sphere.radius > 0))
        throw std::invalid_argument("region=" + text + " no es x,y,z,r con r > 0");
      return sphere;
    }

    /// @param p Point. @return Its distance to the centre.
    Real distance(const Point& p) const
    {
      const Real dx = p.x() - centre[0], dy = p.y() - centre[1], dz = p.z() - centre[2];
      return std::sqrt(dx * dx + dy * dy + dz * dz);
    }
  };

  /// @brief Smoothstep from 0 at @p a to 1 at @p b, with zero slope at both
  ///        ends so that the two sizes meet without a kink.
  Real ramp(Real x, Real a, Real b)
  {
    if (b <= a)
      return x < a ? 0.0 : 1.0;
    const Real t = (x - a) / (b - a);
    if (t <= 0)
      return 0;
    if (t >= 1)
      return 1;
    return t * t * (3 - 2 * t);
  }

  /**
   * @brief Reads the options, adapts the mesh and saves the closest one.
   * @param argc Number of arguments of `main`.
   * @param argv Arguments of `main`.
   */
  void remesh(int argc, char** argv)
  {
    std::string in, out, region;
    Real target = 1500000, ratio = 2.5, band = 1, gradation = 1.3, hausdorff = 0;
    Real tolerance = 0.03;
    int passes = 4;
    const Copos::Run::Settings settings(argc, argv);
    in = settings.get("in", in);
    out = settings.get("out", out);
    target = settings.get("cells", target);
    region = settings.get("region", region);
    ratio = settings.get("ratio", ratio);
    band = settings.get("band", band);
    gradation = settings.get("gradation", gradation);
    hausdorff = settings.get("hausdorff", hausdorff);
    passes = settings.get("passes", passes);
    tolerance = settings.get("tolerance", tolerance);
    settings.requireAllRead();
    if (in.empty() || out.empty())
    {
      throw std::invalid_argument("uso: in=<malla> out=<malla> cells=<N> region=x,y,z,r "
                                  "[ratio=2.5] [band=1] [gradation=1.3]");
    }
    if (passes < 1 || !(target > 0))
      throw std::invalid_argument("cells y passes deben ser positivos.");
    const bool graded = !region.empty();
    const Sphere sphere = graded ? Sphere::parse(region) : Sphere();

    MMG::Mesh original;
    original.load(in, IO::FileFormat::MEDIT);
    if (original.isEmpty())
      throw std::runtime_error("no pude leer " + in);
    const Real volume = original.getVolume();
    std::cout << in << ": " << original.getVertexCount() << " vertices, "
              << original.getCellCount() << " celdas, volumen " << volume << std::endl;

    // First guess from the volume: a tetrahedron of size h fills about h^3/6, so
    // N h^3 / 6 = V. With a region that size is the coarse one, so the first pass
    // gives too many cells and the iteration corrects it.
    Real fine = std::cbrt(6 * volume / target) / (graded ? ratio : 1);

    MMG::Mesh closest;
    Real smallest = std::numeric_limits<Real>::infinity();
    for (int pass = 1; pass <= passes && !(smallest < tolerance); ++pass)
    {
      const Real coarse = graded ? ratio * fine : fine;
      MMG::Mesh mesh;
      mesh.load(in, IO::FileFormat::MEDIT);

      P1 vh(mesh);
      MMG::RealGridFunction sizeMap(vh);
      sizeMap = [&](const Point& p) {
        if (!graded)
          return fine;
        const Real r = sphere.radius;
        return fine + (coarse - fine) * ramp(sphere.distance(p), r, r * (1 + band));
      };

      MMG::Adapt adapt;
      adapt.setHMin(0.5 * fine)
        .setHMax(2.0 * coarse)
        .setGradation(gradation)
        .setHausdorff(hausdorff > 0 ? hausdorff : 0.1 * fine)
        .adapt(mesh, sizeMap);

      const auto cells = static_cast<Real>(mesh.getCellCount());
      const Real error = (cells - target) / target;
      std::cout << "  pasada " << pass << ": h_fina " << fine << ", h_gruesa " << coarse
                << " -> " << mesh.getVertexCount() << " vertices, " << mesh.getCellCount()
                << " celdas (" << 100 * error << " %)" << std::endl;
      if (std::fabs(error) < smallest)
      {
        smallest = std::fabs(error);
        closest = std::move(mesh);
      }
      // N ~ h^-3, so this is one Newton step on log N against log h.
      fine *= std::cbrt(cells / target);
    }

    closest.save(out, IO::FileFormat::MEDIT);
    std::cout << out << ": " << closest.getVertexCount() << " vertices, "
              << closest.getCellCount() << " celdas, volumen " << closest.getVolume()
              << " (el original: " << volume << ")" << std::endl;
    if (std::fabs(closest.getVolume() - volume) > 0.02 * volume)
      throw std::runtime_error("el volumen cambio mas de 2 %, baja hausdorff");
    if (!(smallest < tolerance))
    {
      throw std::runtime_error(
        "ninguna pasada cumple tolerance: la malla guardada se aleja " +
        std::to_string(100 * smallest) + " % de cells");
    }
  }
}

int main(int argc, char** argv)
{
  try
  {
    remesh(argc, argv);
    return EXIT_SUCCESS;
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
