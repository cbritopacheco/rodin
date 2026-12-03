/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <cmath>
#include <cstdlib>
#include <iostream>

#include <Rodin/Eikonal/FIM.h>
#include <Rodin/Eikonal/FMM.h>
#include <Rodin/Variational/MatrixFunction.h>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

int main()
{
  try
  {
    auto mesh = LocalMesh::UniformGrid(Polytope::Type::Triangle, {5, 5});
    mesh.scale(Real(0.25));
    mesh.getConnectivity().compute(2, 0);
    mesh.getConnectivity().compute(0, 2);
    mesh.getConnectivity().compute(0, 0);
    P1 space(mesh);
    GridFunction scalar(space), tensor(space), marching(space);
    IndexVector seeds;
    for (auto vertex = mesh.getVertex(); vertex; ++vertex)
    {
      if (vertex->getCoordinates()(0) == 0)
        seeds.push_back(vertex->getIndex());
    }
    Eikonal::FIM scalarSolver(scalar, [](const Point&) { return Real(2); });
    auto velocity = Math::SpatialMatrix<Real>::Identity(2, 2);
    velocity(0, 0) = 4;
    MatrixFunction coefficient(velocity);
    Eikonal::FIM tensorSolver(tensor, coefficient);
    Eikonal::FMM marchingSolver(marching, coefficient);
    scalarSolver.seed(seeds).solve();
    tensorSolver.seed(seeds).solve();
    marchingSolver.seed(seeds).solve();
    const auto serial = tensor.getData();
#ifdef RODIN_USE_OPENMP
    tensorSolver.setThreadCount(4).seed(seeds).solve();
    if (!(tensor.getData().array() == serial.array()).all())
      return EXIT_FAILURE;
#else
    bool rejected = false;
    try
    {
      tensorSolver.setThreadCount(2);
    }
    catch (const Alert::Exception&)
    {
      rejected = true;
    }
    if (!rejected)
      return EXIT_FAILURE;
#endif
    for (auto vertex = mesh.getVertex(); vertex; ++vertex)
    {
      const Index dof = space.getDOFs(0, vertex->getIndex())[0];
      const Real exact = vertex->getCoordinates()(0) / 2;
      if (!std::isfinite(tensor[dof]) || std::abs(tensor[dof] - exact) > 1e-10 ||
        std::abs(scalar[dof] - exact) > 1e-10 || std::abs(marching[dof] - exact) > 1e-10)
        return EXIT_FAILURE;
    }
    std::cout << "Installed eikonal scalar/tensor and threading checks passed.\n";
    return EXIT_SUCCESS;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return EXIT_FAILURE;
  }
}
