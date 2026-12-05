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
 * passes land within a few per cent, and each one prints what it got.
 *
 * Usage, with the same region sphere the solver uses:
 *
 *     ./KokkosAtriumRemesh in=Coarse.mesh out=Fine.mesh cells=1500000 \
 *       region=44,188.4,-197.3,13 ratio=2.5
 *
 * Options (defaults in brackets): in, out, cells [1500000], region [none: a
 * uniform mesh], ratio [2.5] coarse/fine size, band [1.0] width of the
 * transition in radii, gradation [1.3], hausdorff [0: h_f/10], passes [4],
 * tolerance [0.03].
 */
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/MMG.h>
#include <Rodin/Variational.h>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

namespace
{
  std::map<std::string, std::string> parse(int argc, char** argv)
  {
    std::map<std::string, std::string> kv;
    for (int i = 1; i < argc; ++i)
    {
      const std::string a = argv[i];
      const auto eq = a.find('=');
      if (eq != std::string::npos)
        kv[a.substr(0, eq)] = a.substr(eq + 1);
    }
    return kv;
  }

  std::vector<Real> numbers(const std::string& s)
  {
    std::vector<Real> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ','))
      if (!item.empty())
        out.push_back(std::stod(item));
    return out;
  }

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
}

int main(int argc, char** argv)
{
  const auto kv = parse(argc, argv);
  const auto get = [&](const std::string& k, const std::string& d) {
    const auto it = kv.find(k);
    return it == kv.end() ? d : it->second;
  };
  const std::string in = get("in", "");
  const std::string out = get("out", "");
  if (in.empty() || out.empty())
  {
    std::cerr << "uso: in=<malla> out=<malla> cells=<N> "
                 "region=x,y,z,r [ratio=2.5] [band=1] [gradation=1.3]"
              << std::endl;
    return EXIT_FAILURE;
  }
  const Real target = std::stod(get("cells", "1500000"));
  const Real ratio = std::stod(get("ratio", "2.5"));
  const Real band = std::stod(get("band", "1"));
  const Real gradation = std::stod(get("gradation", "1.3"));
  const Real hausdorff = std::stod(get("hausdorff", "0"));
  const int passes = std::stoi(get("passes", "4"));
  const Real tolerance = std::stod(get("tolerance", "0.03"));
  const auto sphere = numbers(get("region", ""));
  const bool graded = sphere.size() == 4 && sphere[3] > 0;

  MMG::Mesh probe;
  probe.load(in, IO::FileFormat::MEDIT);
  if (probe.isEmpty())
  {
    std::cerr << "no pude leer " << in << std::endl;
    return EXIT_FAILURE;
  }
  const size_t startCells = probe.getCellCount();
  const Real volume = probe.getVolume();
  std::cout << in << ": " << probe.getVertexCount() << " vertices, "
            << startCells << " celdas, volumen " << volume << std::endl;

  // First guess from the volume: a tetrahedron of size h fills about h^3/6,
  // so N h^3 / 6 = V. The graded map then redistributes that budget, and the
  // iteration corrects whatever the redistribution costs.
  Real fine = std::cbrt(6 * volume / target);
  if (graded)
  {
    // Share the budget so that the mean size is the uniform one: with the
    // appendage at 1/ratio of the coarse size, start the coarse size above it.
    fine /= ratio;
  }

  for (int pass = 1; pass <= passes; ++pass)
  {
    const Real coarse = graded ? ratio * fine : fine;
    MMG::Mesh mesh;
    mesh.load(in, IO::FileFormat::MEDIT);

    P1 vh(mesh);
    MMG::RealGridFunction sizeMap(vh);
    if (graded)
    {
      const Real cx = sphere[0], cy = sphere[1], cz = sphere[2], r = sphere[3];
      sizeMap = [&](const Point& p) {
        const Real dx = p.x() - cx, dy = p.y() - cy, dz = p.z() - cz;
        const Real d = std::sqrt(dx * dx + dy * dy + dz * dz);
        return fine + (coarse - fine) * ramp(d, r, r * (1 + band));
      };
    }
    else
    {
      sizeMap = [&](const Point&) { return fine; };
    }

    MMG::Adapt adapt;
    adapt.setHMin(0.5 * fine)
         .setHMax(2.0 * coarse)
         .setGradation(gradation)
         .setHausdorff(hausdorff > 0 ? hausdorff : 0.1 * fine)
         .adapt(mesh, sizeMap);

    const size_t cells = mesh.getCellCount();
    const Real error = (static_cast<Real>(cells) - target) / target;
    std::cout << "  pasada " << pass << ": h_fina " << fine << ", h_gruesa "
              << coarse << " -> " << mesh.getVertexCount() << " vertices, "
              << cells << " celdas (" << 100 * error << " %)" << std::endl;

    if (std::fabs(error) < tolerance || pass == passes)
    {
      mesh.save(out, IO::FileFormat::MEDIT);
      std::cout << out << ": " << mesh.getVertexCount() << " vertices, "
                << cells << " celdas, volumen " << mesh.getVolume()
                << " (el original: " << volume << ")" << std::endl;
      if (std::fabs(mesh.getVolume() - volume) > 0.02 * volume)
      {
        std::cerr << "AVISO: el volumen cambio mas de 2 %, baja hausdorff"
                  << std::endl;
        return EXIT_FAILURE;
      }
      return EXIT_SUCCESS;
    }
    // N ~ h^-3, so this is one Newton step on log N against log h.
    fine *= std::cbrt(static_cast<Real>(cells) / target);
  }
  return EXIT_SUCCESS;
}
