/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AtriumPieces.h
 * @brief What the pieces of the device solvers of the atrium (solvers/atrium/gpu) need
 *        before a unit of this folder includes them, unchanged, in its anonymous
 *        namespace.
 *
 * Those pieces are written to be included verbatim after their program declares the
 * types `Real`, `Exec`, `Memory`, `RealView` and `IntView` and the alias `Ventricle`.
 * COPOS_ANEURYSM_ATRIUM_TYPES declares the first five with the types of this folder.
 */
#ifndef COPOS_SOLVERS_ANEURYSM_GPU_ATRIUMPIECES_H
#define COPOS_SOLVERS_ANEURYSM_GPU_ATRIUMPIECES_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Kokkos_Core.hpp>
#include <Rodin/Geometry.h>
#include <Rodin/Heart/CCMLC2014.h>
#include <Rodin/QF.h>
#include <petscksp.h>
#include <petscmat_kokkos.hpp>

#include "AneurysmDevice.h"

/// Lumped ventricle that rheology/base.inc names; this folder does not use it there.
using Ventricle = Rodin::Heart::CCMLC2014T<>;

/// Declares, inside the namespace of a unit, the types that the pieces of the atrium use.
#define COPOS_ANEURYSM_ATRIUM_TYPES                                                      \
  using Real = ::Copos::Aneurysm::Device::Real;                                          \
  using Exec = ::Copos::Aneurysm::Device::Exec;                                          \
  using Memory = ::Copos::Aneurysm::Device::Memory;                                      \
  using RealView = ::Copos::Aneurysm::Device::RealView;                                  \
  using IntView = ::Copos::Aneurysm::Device::IntView;

#endif
