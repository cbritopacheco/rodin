/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file AtriumRunTest.cpp
 * @brief Runs the solver of the 3D atrium on a box with one vein and the mitral
 *        plane.
 *
 * The time step does not divide the period. The cycles must follow the period all
 * the same, and the run must cover them.
 *
 * With Kokkos the device path must give the flow of the host. The host without
 * the subscales, the control, gives another one.
 */

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>

#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
#include <Kokkos_Core.hpp>
#endif

#include "../Box.h"
#include "../Maximum.h"
#include "Atrium.h"
#include "Copos/Run/Options.h"
#include "Copos/Run/Program.h"

namespace
{
  using namespace Rodin;
  using Examples::Heart::Atrium;
  using Config = Examples::Heart::AtriumBase::Config;

  /// @brief Columns of the output that the tests read.
  enum Column
  {
    Time = 0,
    Cycle = 1,
    Inflow = 7,
    Outflow = 8,
    Speed = 9
  };

  /**
   * @brief Writes a cube of 4 cm with the attributes of the atrium.
   * @param[in] cfg Attributes and path of the mesh.
   */
  void writeMesh(const Config& cfg)
  {
    constexpr size_t cells = 6;
    constexpr Real side = 0.04, h = side / cells;
    auto mesh = Copos::Benchmarks::makeBox<3>({cells, cells, cells}, h);
    for (auto face = mesh.getBoundary(); face; ++face)
    {
      Real x[3] = {0, 0, 0};
      for (auto v = face->getVertex(); v; ++v)
      {
        for (int k = 0; k < 3; ++k)
          x[k] += v->getCoordinates()(k) / 3;
      }
      const bool centred =
        std::abs(x[0] - side / 2) < 2 * h && std::abs(x[1] - side / 2) < 2 * h;
      const Geometry::Attribute opening = x[2] < h / 4 ? cfg.outlet : cfg.inlets[0];
      const bool open = centred && (x[2] < h / 4 || x[2] > side - h / 4);
      mesh.setAttribute({2, face->getIndex()}, open ? opening : cfg.wall);
    }
    mesh.save(cfg.meshPath, IO::FileFormat::MEDIT);
  }

  /**
   * @brief Runs the solver without species.
   * @param[in] cfg Configuration.
   * @return The rows of its CSV file.
   */
  std::vector<std::vector<Real>> run(const Config& cfg)
  {
    const boost::mpi::environment environment;
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    Atrium<1>(Context::MPI(environment, world), cfg).run();
    world.barrier();

    std::ifstream csv(cfg.csvPath);
    std::string line;
    std::getline(csv, line);
    std::vector<std::vector<Real>> rows;
    while (std::getline(csv, line))
    {
      std::stringstream text(line);
      auto& row = rows.emplace_back();
      for (std::string value; std::getline(text, value, ',');)
        row.push_back(std::stod(value));
    }
    return rows;
  }

  /// @return Configuration of the tests, whose mesh is written.
  Config makeConfig()
  {
    const boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
    // The runs with one and with several processes can go at the same time.
    const std::string name =
      ::testing::TempDir() + "atrium_box_np" + std::to_string(world.size());
    Config cfg;
    cfg.meshPath = name + ".mesh";
    cfg.xdmfBasename = name;
    cfg.csvPath = name + ".csv";
    cfg.meshScale = 1;
    cfg.dt = 0.04;
    cfg.flowCycles = 2;
    cfg.solveKinetics = false;
    cfg.outputEvery = 0;
    // Only the first process reads the mesh.
    if (world.rank() == 0)
      writeMesh(cfg);
    return cfg;
  }

  TEST(AtriumRunTest, CyclesFollowThePeriod)
  {
    const Config cfg = makeConfig();
    const auto rows = run(cfg);
    const Real end = cfg.flowCycles * cfg.period;
    ASSERT_EQ(rows.size(), static_cast<size_t>(std::ceil(end / cfg.dt)));
    EXPECT_GE(rows.back()[Time], end);
    for (const auto& row : rows)
      EXPECT_EQ(row[Cycle], std::floor((row[Time] - cfg.dt) / cfg.period)) << row[Time];
  }

  TEST(AtriumRunTest, TheFluidThatEntersLeaves)
  {
    Config cfg = makeConfig();
    cfg.maxSteps = 5;
    const auto rows = run(cfg);
    // The valve is open in the first step and closed in the last ones.
    const Real flow = std::abs(rows.front()[Inflow]);
    EXPECT_GT(flow, 1e-6);
    for (const auto& row : rows)
      EXPECT_NEAR(row[Inflow] + row[Outflow], 0, 1e-5 * flow) << row[Time];
  }

#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
  TEST(AtriumRunTest, DeviceGivesTheFlowOfTheHost)
  {
    Config cfg = makeConfig();
    cfg.maxSteps = 5;
    const auto host = run(cfg);
    // Largest difference to the host, relative to its first step.
    const auto difference = [&](const auto& rows) {
      Real largest = 0;
      for (size_t i = 0; i < host.size(); ++i)
      {
        for (const Column c : {Inflow, Outflow, Speed})
        {
          largest = Copos::Benchmarks::Maximum()(
            largest, std::abs(rows.at(i)[c] - host[i][c]) / std::abs(host[0][c]));
        }
      }
      return largest;
    };
    cfg.device = true;
    EXPECT_LT(difference(run(cfg)), 1e-5);

    // The control is another flow, that without the subscales.
    cfg.device = false;
    cfg.useVMS = false;
    EXPECT_GT(difference(run(cfg)), 1e-3);
  }
#endif
}

int main(int argc, char** argv)
{
#ifdef RODIN_EXAMPLES_ATRIUM_DEVICE
  const ::Kokkos::ScopeGuard kokkos(argc, argv);
#endif
  ::testing::InitGoogleTest(&argc, argv);
  return Copos::Run::program(argc, argv, [] {
    Copos::Run::setDirectSolver();
    return RUN_ALL_TESTS();
  });
}
