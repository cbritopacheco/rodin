/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file SerialKokkos.h
 * @brief The part of Kokkos that the pieces of the solvers use, as serial loops.
 *
 * The tests that include this file compile those pieces (*.inc) without a device,
 * without Kokkos and without Rodin.
 */
#ifndef COPOS_SOLVERS_ATRIUM_GPU_SERIALKOKKOS_H
#define COPOS_SOLVERS_ATRIUM_GPU_SERIALKOKKOS_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#define KOKKOS_INLINE_FUNCTION inline
#define KOKKOS_LAMBDA [=]

using Real = double;

/// @brief Array whose copies share the values, as those of a Kokkos view.
template <class T>
struct View
{
  std::shared_ptr<std::vector<T>> values;

  View() = default;

  explicit View(size_t n)
    : values(std::make_shared<std::vector<T>>(n, T()))
  {}

  View(const std::string&, size_t n)
    : View(n)
  {}

  T& operator()(long i) const
  {
    return (*values)[static_cast<size_t>(i)];
  }

  size_t extent(int) const
  {
    return values ? values->size() : 0;
  }
};

using RealView = View<Real>;
using IntView = View<int>;

struct Exec
{};

/// @brief Copies values of the host to an array of the device. @return The array.
template <class T>
View<T> upload(const std::string&, const T* data, size_t n)
{
  View<T> out(n);
  std::copy(data, data + n, out.values->begin());
  return out;
}

/// @brief Copies an array of the device to the host. @return The copy.
template <class T>
std::vector<T> download(const View<T>& device)
{
  return *device.values;
}

/// @brief download() under the name the device code uses. @return The copy.
template <class T>
std::vector<T> toHost(const View<T>& device)
{
  return download(device);
}

namespace Kokkos
{
  using std::exp;
  using std::fabs;
  using std::log;
  using std::pow;
  using std::sqrt;

  template <class Space>
  struct RangePolicy
  {
    int first, last;

    RangePolicy(int a, int b)
      : first(a),
        last(b)
    {}
  };

  /// @brief Reducer of a maximum. It starts from its identity, as in Kokkos.
  template <class T>
  struct Max
  {
    T& value;

    explicit Max(T& result)
      : value(result)
    {
      value = -std::numeric_limits<T>::max();
    }
  };

  /// @brief Reducer of a minimum. It starts from its identity, as in Kokkos.
  template <class T>
  struct Min
  {
    T& value;

    explicit Min(T& result)
      : value(result)
    {
      value = std::numeric_limits<T>::max();
    }
  };

  template <class T>
  void atomic_add(T* sum, T value)
  {
    *sum += value;
  }

  template <class Policy, class Kernel>
  void parallel_for(const char*, Policy policy, Kernel kernel)
  {
    for (int i = policy.first; i < policy.last; ++i)
      kernel(i);
  }

  /// @brief Sets a sum to its identity. The other reducers set theirs.
  template <class T>
  T& start(T& sum)
  {
    return sum = T();
  }

  template <class T>
  T& start(Max<T>& reducer)
  {
    return reducer.value;
  }

  template <class T>
  T& start(Min<T>& reducer)
  {
    return reducer.value;
  }

  template <class Policy, class Kernel, class... Results>
  void parallel_reduce(const char*, Policy policy, Kernel kernel, Results&&... results)
  {
    const auto reduce = [&](auto&... values) {
      for (int i = policy.first; i < policy.last; ++i)
        kernel(i, values...);
    };
    // The values are set once, before the loop.
    reduce(start(results)...);
  }
}

#endif
