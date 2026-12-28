/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file AcceleratedInterface.h
 * @brief Traction and velocity that a fluid gives to a wall, with quasi-Newton iterations.
 */
#ifndef COPOS_COUPLING_ACCELERATEDINTERFACE_H
#define COPOS_COUPLING_ACCELERATEDINTERFACE_H

#include <cstddef>
#include <utility>
#include <vector>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coupling/InterfaceAcceleration.h"

namespace Copos::Coupling
{
  /**
   * @brief Applies InterfaceAcceleration to two fields of the fluid on the interface.
   *
   * Both go in one vector, the velocity times the Robin coefficient, so that they have the
   * same unit. A degree of freedom outside the interface does not change.
   *
   * @tparam Field Vector grid function of one process, for the traction and the velocity.
   */
  template <class Field>
  class AcceleratedInterface
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Finds the degrees of freedom of the interface.
       * @param[in] field Any field of the space.
       * @param[in] interface Label of the faces of the interface.
       * @param[in] coefficient Robin coefficient (Pa s/m).
       */
      AcceleratedInterface(
        const Field& field, Rodin::Geometry::Attribute interface, Real coefficient)
        : m_coefficient(coefficient)
      {
        using Vector = Rodin::Math::SpatialVector<Real>;
        const auto& space = field.getFiniteElementSpace();
        const size_t dimension = space.getMesh().getSpaceDimension();
        Vector one = Vector::Zero(dimension);
        for (size_t i = 0; i < dimension; ++i)
          one(i) = 1;
        Field mark(space);
        mark.project(Rodin::Geometry::Region::Faces,
          Rodin::Variational::VectorFunction(
            dimension, [&](const Rodin::Geometry::Point&) { return one; }),
          interface);
        const Field& marked = mark;
        for (size_t i = 0; i < space.getSize(); ++i)
        {
          if (marked[i] != 0)
            m_indices.push_back(i);
        }
        marked.flush();
      }

      /**
       * @brief Begins a time step with the data that the wall receives first.
       * @param[in] traction Traction (Pa).
       * @param[in] velocity Velocity of the fluid (m/s).
       */
      void beginStep(const Field& traction, const Field& velocity)
      {
        m_acceleration.beginStep();
        m_iterate = gather(traction, velocity);
      }

      /**
       * @brief Computes the next data for the wall.
       * @param[in] newTraction Traction that the fluid has returned (Pa).
       * @param[in] newVelocity Velocity that it has returned (m/s).
       * @param[out] traction Next traction.
       * @param[out] velocity Next velocity.
       */
      void advance(const Field& newTraction, const Field& newVelocity, Field& traction,
        Field& velocity)
      {
        m_iterate = m_acceleration.advance(m_iterate, gather(newTraction, newVelocity));
        const Eigen::Index count = m_indices.size();
        for (Eigen::Index i = 0; i < count; ++i)
        {
          traction[m_indices[i]] = m_iterate(i);
          velocity[m_indices[i]] = m_iterate(count + i) / m_coefficient;
        }
        traction.flush();
        velocity.flush();
      }

    private:
      using Data = InterfaceAcceleration::Vector;

      /// @brief Puts both fields in one vector.
      Data gather(const Field& traction, const Field& velocity) const
      {
        const Eigen::Index count = m_indices.size();
        Data data(2 * count);
        for (Eigen::Index i = 0; i < count; ++i)
        {
          data(i) = traction[m_indices[i]];
          data(count + i) = m_coefficient * velocity[m_indices[i]];
        }
        traction.flush();
        velocity.flush();
        return data;
      }

      /// @brief Past steps whose iterations accelerate those of a step.
      static constexpr size_t ReusedSteps = 4;

      Real m_coefficient;
      std::vector<Rodin::Index> m_indices;
      InterfaceAcceleration m_acceleration{ReusedSteps};
      Data m_iterate; ///< Data that the wall has received last.
  };
}

#endif
