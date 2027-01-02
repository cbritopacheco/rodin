/*
 *          Copyright Jean-Baptiste KECK 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_RODIN_KOKKOS_VARIATIONAL_INTERNALVIRTUALWORK_H
#define RODIN_RODIN_KOKKOS_VARIATIONAL_INTERNALVIRTUALWORK_H

#include <cmath>
#include <type_traits>

#include <Rodin/Solid.h>

#include "Common.h"

namespace Rodin::Tests::Unit
{
  /// @brief Degree tag of the quadratic spaces.
  constexpr std::integral_constant<size_t, 2> Quadratic{};

  /// @brief Degree tag of the cubic spaces.
  constexpr std::integral_constant<size_t, 3> Cubic{};

  /**
   * @brief Sets a small displacement, keeping the deformation invertible.
   * @param data Coefficients.
   */
  template <class Data>
  void fillDisplacement(Data& data)
  {
    for (Index i = 0; i < static_cast<Index>(data.size()); ++i)
      data.coeffRef(i) = Real(0.005) * std::sin(Real(0.7) * i);
  }

  /// @brief Device laws, the Neo-Hookean one first.
  template <class F>
  void visitLaws(const F& f)
  {
    {
      SCOPED_TRACE("Neo-Hookean");
      f(Solid::NeoHookean(Real(1.2), Real(0.8)));
    }
    {
      SCOPED_TRACE("Saint Venant-Kirchhoff");
      f(Solid::SaintVenantKirchhoff(Real(1.2), Real(0.8)));
    }
    {
      SCOPED_TRACE("Mooney-Rivlin");
      f(Solid::MooneyRivlin(Real(0.3), Real(0.1), Real(2.5)));
    }
    {
      SCOPED_TRACE("Yeoh");
      f(Solid::Yeoh(Real(0.4), Real(0.2), Real(0.1), Real(2.5)));
    }
  }
}

#endif
