/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file PlanarWallShearTest.cpp
 * @brief Wall shear stress, TAWSS and OSI of a flow with constant gradient.
 *
 * The velocity (a y + b x, -b y) gives the shear stress (-mu a, 0) on the wall
 * y = 0, whatever b is. With three steps with a = 1 and one with a = -1, TAWSS is mu
 * and OSI is (1 - 2/4)/2. The control has no reversal, and its OSI is zero.
 */
#include <cmath>
#include <fstream>
#include <string>
#include <type_traits>

#include <gtest/gtest.h>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/PlanarWallShear.h"
#include "Copos/Run/DistributedMesh.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

namespace
{
  using namespace Rodin;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using Copos::Flow::PlanarWallShear;

  /// @brief Context owned by main; the meshes borrow it.
  const Context::MPI* context = nullptr;

  constexpr Attribute Wall = 1;
  constexpr Attribute Open = 2;
  constexpr Real Side = 0.02;      ///< Side of the square, in metres.
  constexpr Real Viscosity = 0.3;  ///< Viscosity of the solvent.
  constexpr Real Polymer = 0.7;    ///< Shear stress of the polymer.

  /// @brief Relative error of the stress. The volume term of its projection weighs
  ///        a thousandth of the size of a cell.
  constexpr Real Tolerance = 1e-5;

  /// @brief Writes a square of side one with the wall on y = 0.
  /// @param path Name of the file.
  void writeSquare(const std::string& path)
  {
    constexpr int N = 8;
    const auto vertex = [](int i, int j) { return j * (N + 1) + i + 1; };
    std::ofstream file(path);
    file << "MeshVersionFormatted 2\nDimension 2\nVertices\n"
         << (N + 1) * (N + 1) << '\n';
    for (int j = 0; j <= N; ++j)
      for (int i = 0; i <= N; ++i)
        file << Real(i) / N << ' ' << Real(j) / N << " 0\n";
    file << "Edges\n" << 4 * N << '\n';
    for (int i = 0; i < N; ++i)
      file << vertex(i, 0) << ' ' << vertex(i + 1, 0) << ' ' << Wall << '\n'
           << vertex(i + 1, N) << ' ' << vertex(i, N) << ' ' << Open << '\n'
           << vertex(0, i + 1) << ' ' << vertex(0, i) << ' ' << Open << '\n'
           << vertex(N, i) << ' ' << vertex(N, i + 1) << ' ' << Open << '\n';
    file << "Triangles\n" << 2 * N * N << '\n';
    for (int j = 0; j < N; ++j)
      for (int i = 0; i < N; ++i)
        file << vertex(i, j) << ' ' << vertex(i + 1, j) << ' ' << vertex(i + 1, j + 1)
             << " 0\n"
             << vertex(i, j) << ' ' << vertex(i + 1, j + 1) << ' ' << vertex(i, j + 1)
             << " 0\n";
    file << "End\n";
  }

  class PlanarWallShearTest : public testing::Test
  {
    protected:
      static PlanarWallShear::Mesh readSquare()
      {
        const std::string path = testing::TempDir() + "planar_wall_shear.mesh";
        if (context->getCommunicator().rank() == 0)
          writeSquare(path);
        return Copos::Run::readDistributedMesh(*context, path, Side, 2);
      }

      /// @brief Solves a step with the shear rate a.
      /// @param a Shear rate, positive or negative.
      void advance(Real a)
      {
        constexpr Real Extension = 0.4;
        constexpr Real TimeStep = 0.1;
        m_u = VectorFunction(a * F::y + Extension * F::x, -Extension * F::y);
        m_shear.advance(m_u, TimeStep);
      }

      PlanarWallShear::Mesh m_mesh = readSquare();
      PlanarWallShear::VectorSpace m_vectors{
        std::integral_constant<size_t, 1>{}, m_mesh, 2};
      PlanarWallShear::ScalarSpace m_scalars{std::integral_constant<size_t, 1>{}, m_mesh};
      PlanarWallShear::VectorField m_u{m_vectors};
      PlanarWallShear m_shear{
        m_vectors, m_scalars, PlanarWallShear::Attributes{Wall}, "t_"};
  };

  TEST_F(PlanarWallShearTest, GivesTheIndicesOfAReversingShear)
  {
    m_shear.setStress(RealFunction(Viscosity));
    for (const Real a : {1.0, 1.0, -1.0, 1.0})
      advance(a);
    EXPECT_NEAR(m_shear.getStress().min(), -Viscosity, Tolerance);
    EXPECT_NEAR(m_shear.getStress().max(), 0.0, Tolerance);
    m_shear.closeCycle();
    EXPECT_NEAR(m_shear.getTAWSS().max(), Viscosity, Tolerance);
    EXPECT_NEAR(m_shear.getOSI().max(), 0.25, Tolerance);

    // The next cycle starts from zero. It is the control of the oscillatory index.
    advance(-2.0);
    advance(-1.0);
    m_shear.closeCycle();
    EXPECT_NEAR(m_shear.getTAWSS().max(), 1.5 * Viscosity, Tolerance);
    EXPECT_NEAR(m_shear.getOSI().max(), 0.0, Tolerance);
  }

  TEST_F(PlanarWallShearTest, AddsTheStressOfThePolymer)
  {
    const PlanarWallShear::VectorSpace tensors{
      std::integral_constant<size_t, 1>{}, m_mesh, 3};
    PlanarWallShear::VectorField sigma(tensors);
    sigma = VectorFunction(5.0, Polymer, -2.0);
    m_shear.setStress(RealFunction(Viscosity), sigma);
    advance(1.0);
    EXPECT_NEAR(m_shear.getStress().min(), -Viscosity - Polymer, Tolerance);
  }

  TEST_F(PlanarWallShearTest, IsZeroOutsideTheWall)
  {
    m_shear.setStress(RealFunction(Viscosity));
    advance(1.0);
    m_shear.closeCycle();
    Copos::Flow::BoundaryFunctional boundary(m_scalars);
    constexpr Real Rounding = 1e-14;
    // Only the last edge of each side touches the wall: half of it at each end.
    EXPECT_NEAR(boundary.measure(Wall), Side, Rounding);
    EXPECT_NEAR(boundary.measure(Open), 3.0 * Side, Rounding);
    EXPECT_NEAR(
      boundary.integrate(m_shear.getTAWSS(), Wall), Viscosity * Side, Tolerance * Side);
    EXPECT_NEAR(boundary.integrate(m_shear.getTAWSS(), Open), Viscosity * Side / 8.0,
      Tolerance * Side);
  }
}

int main(int argc, char** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [&] {
    Copos::Run::setDefaultOption("-t_vproj_ksp_rtol", "1e-13");
    Copos::Run::setDefaultOption("-t_wss_ksp_rtol", "1e-13");
    boost::mpi::environment environment(argc, argv);
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    const Rodin::Context::MPI mpi(environment, world);
    context = &mpi;
    return RUN_ALL_TESTS();
  });
}
