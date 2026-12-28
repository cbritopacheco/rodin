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
#include <vector>

#include <Eigen/Core>

#include <Rodin/Geometry.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coupling/InterfaceQuasiNewton.h"

namespace Copos::Coupling
{
  /**
   * @brief Applies InterfaceQuasiNewton to two fields of the fluid on the interface.
   *
   * Both go in one vector, the velocity times the Robin coefficient, so that they have the
   * same unit. A degree of freedom outside the interface does not change.
   *
   * @tparam Traction Vector grid function of one process.
   * @tparam Velocity Vector grid function of one process. It may be in the space of the
   *         wall.
   */
  template <class Traction, class Velocity>
  class AcceleratedInterface
  {
    public:
      using Real = Rodin::Real;

      /**
       * @brief Finds the degrees of freedom of the interface.
       * @param[in] traction Any field of the space of the traction.
       * @param[in] velocity Any field of the space of the velocity.
       * @param[in] interface Label of the faces of the interface, in both meshes.
       * @param[in] coefficient Robin coefficient (Pa s/m).
       */
      AcceleratedInterface(const Traction& traction, const Velocity& velocity,
        Rodin::Geometry::Attribute interface, Real coefficient)
        : m_coefficient(coefficient),
          m_tractionIndices(findIndices(traction, interface)),
          m_velocityIndices(findIndices(velocity, interface))
      {}

      /**
       * @brief Begins a time step with the data that the wall receives first.
       * @param[in] traction Traction (Pa).
       * @param[in] velocity Velocity of the fluid (m/s).
       */
      void beginStep(const Traction& traction, const Velocity& velocity)
      {
        m_acceleration.start();
        m_iterate = gather(traction, velocity);
      }

      /**
       * @brief Computes the next data for the wall.
       * @param[in] newTraction Traction that the fluid has returned (Pa).
       * @param[in] newVelocity Velocity that it has returned (m/s).
       * @param[out] traction Next traction.
       * @param[out] velocity Next velocity.
       */
      void advance(const Traction& newTraction, const Velocity& newVelocity,
        Traction& traction, Velocity& velocity)
      {
        m_acceleration.add(m_iterate, gather(newTraction, newVelocity));
        m_iterate = m_acceleration.getNext();
        Eigen::Index i = 0;
        for (const auto index : m_tractionIndices)
          traction[index] = m_iterate(i++);
        for (const auto index : m_velocityIndices)
          velocity[index] = m_iterate(i++) / m_coefficient;
        traction.flush();
        velocity.flush();
      }

    private:
      using Indices = std::vector<Rodin::Index>;

      /// @brief Finds the degrees of freedom of a space on the faces with a label.
      template <class Field>
      static Indices findIndices(const Field& field, Rodin::Geometry::Attribute interface)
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
        Indices indices;
        for (size_t i = 0; i < space.getSize(); ++i)
        {
          if (marked[i] != 0)
            indices.push_back(i);
        }
        marked.flush();
        return indices;
      }

      /// @brief Puts both fields in one vector.
      Eigen::VectorXd gather(const Traction& traction, const Velocity& velocity) const
      {
        Eigen::VectorXd data(m_tractionIndices.size() + m_velocityIndices.size());
        Eigen::Index i = 0;
        for (const auto index : m_tractionIndices)
          data(i++) = traction[index];
        for (const auto index : m_velocityIndices)
          data(i++) = m_coefficient * velocity[index];
        traction.flush();
        velocity.flush();
        return data;
      }

      Real m_coefficient;
      Indices m_tractionIndices;
      Indices m_velocityIndices;
      InterfaceQuasiNewton<Eigen::VectorXd> m_acceleration;
      Eigen::VectorXd m_iterate; ///< Data that the wall has received last.
  };
}

#endif
