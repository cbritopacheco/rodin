/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include <array>
#include <cmath>
#include <limits>

#include <gtest/gtest.h>
#include <Rodin/Kokkos/Adaptation/SWIFT/Loss.h>

#include "../TestContext.h"

namespace Rodin::Tests::Unit
{
  TEST(KokkosSWIFTLoss, MatchesHostAcrossResidualScales)
  {
    const std::array<Real, 8> ratios = { -10, -1, -0.5, 0, 1e-8, 0.5, 1, 10 };
    for (const Real scale : { Real(0.3), Real(2) })
    {
      const Adaptation::SWIFT::Loss host(scale);
      const Kokkos::View<Adaptation::SWIFT::Loss> loss(host);
      ::Kokkos::View<Real*, TestMemorySpace> input("residual", ratios.size());
      ::Kokkos::View<Real*[4], TestMemorySpace> output("loss", ratios.size());
      auto values = ::Kokkos::create_mirror_view(input);
      for (size_t i = 0; i < ratios.size(); ++i)
        values(i) = scale * ratios[i];
      ::Kokkos::deep_copy(input, values);

      ::Kokkos::parallel_for("SWIFT loss", ::Kokkos::RangePolicy<TestExecutionSpace>(0, ratios.size()),
        KOKKOS_LAMBDA(const int i)
        {
          const Real r = input(i);
          output(i, 0) = loss.getValue(r);
          output(i, 1) = loss.getWeight(r);
          output(i, 2) = loss.getInfluence(r);
          output(i, 3) = loss.getCurvature(r);
        });
      TestExecutionSpace().fence();
      const auto result = ::Kokkos::create_mirror_view_and_copy(::Kokkos::HostSpace(), output);
      for (size_t i = 0; i < ratios.size(); ++i)
      {
        const Real r = values(i);
        const std::array<Real, 4> expected = {
          host.getValue(r), host.getWeight(r), host.getInfluence(r), host.getCurvature(r)
        };
        for (size_t j = 0; j < expected.size(); ++j)
          EXPECT_NEAR(result(i, j), expected[j],
            128 * std::numeric_limits<Real>::epsilon() * std::abs(expected[j]))
            << "scale=" << scale << ", residual=" << r << ", component=" << j;
      }
    }
  }
}
