/*
 *          Copyright Carlos BRITO PACHECO 2021 - 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_EXAMPLES_PETSC_PDES_TABULATEDBASIS_H
#define RODIN_EXAMPLES_PETSC_PDES_TABULATEDBASIS_H

/**
 * @file TabulatedBasis.h
 * @brief Tabulated scalar basis of a scalar or vector H1 element.
 *
 * A vector element replicates one scalar basis per component, so its local
 * degree of freedom @f$\alpha d+c@f$ is @f$\varphi_\alpha e_c@f$. Integrators
 * that loop over the scalar basis need @f$d@f$ times fewer basis evaluations
 * and @f$d^2@f$ times fewer products than loops over the vector basis.
 */

#include <cassert>
#include <cstddef>
#include <vector>

#include <Eigen/Dense>

#include <Rodin/Math/SpatialVector.h>
#include <Rodin/QF/QuadratureFormula.h>
#include <Rodin/Types.h>
#include <Rodin/Variational/H1/H1Element.h>

namespace Rodin::Examples
{
  /// @brief Scalar element replicated by a vector element.
  template <class Element>
  struct ScalarComponent;

  /// @brief Specialization for the vector H1 family.
  template <size_t K, class Scalar>
  struct ScalarComponent<Variational::H1Element<K, Math::SpatialVector<Scalar>>>
  {
    /// @brief Scalar element type.
    using Type = Variational::H1Element<K, Scalar>;
  };

  /// @brief Specialization for the scalar H1 family, its own component.
  template <size_t K>
  struct ScalarComponent<Variational::H1Element<K, Real>>
  {
    /// @brief Scalar element type.
    using Type = Variational::H1Element<K, Real>;
  };

  /// @brief Values and physical gradients of the scalar basis on one formula.
  class TabulatedBasis
  {
    public:
      /// @brief One value per scalar basis function.
      using Values = Eigen::Matrix<Real, Eigen::Dynamic, 1>;

      /// @brief One gradient per row.
      using Gradients = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;

      /**
       * @brief Copies the reference table unless the formula is already bound.
       *
       * Formulas are persistent and belong to one geometry, so the address
       * identifies the table for a fixed element family.
       * @param fe Scalar or vector element.
       * @param qf Persistent quadrature formula.
       */
      template <class Element>
      void setFormula(const Element& fe, const QF::QuadratureFormula& qf)
      {
        if (m_formula == &qf)
          return;
        const auto geometry = fe.getGeometry();
        const typename ScalarComponent<Element>::Type scalar(geometry);
        const size_t count = scalar.getCount();
        const size_t dim = Geometry::Polytope::Traits(geometry).getDimension();
        assert(fe.getCount() % count == 0);
        const auto& table = scalar.getTabulation(qf);
        m_values.assign(qf.getSize(), Values(count));
        m_references.assign(qf.getSize(), Gradients(count, dim));
        for (size_t q = 0; q < qf.getSize(); ++q)
        {
          for (size_t a = 0; a < count; ++a)
          {
            m_values[q](a) = table.getBasis(q, a);
            const auto gradient = table.getGradient(q, a);
            for (size_t j = 0; j < dim; ++j)
              m_references[q](a, j) = gradient[j];
          }
        }
        m_formula = &qf;
      }

      /**
       * @brief Maps the reference gradients of one sample.
       * @param q Sample index.
       * @param inverse Inverse Jacobian of the cell map at the sample.
       */
      template <class Inverse>
      void setPoint(size_t q, const Inverse& inverse)
      {
        const auto& reference = m_references[q];
        m_point = q;
        m_gradients.resize(reference.rows(), reference.cols());
        for (Eigen::Index j = 0; j < reference.cols(); ++j)
        {
          m_gradients.col(j) = reference.col(0) * inverse(0, j);
          for (Eigen::Index r = 1; r < reference.cols(); ++r)
            m_gradients.col(j) += reference.col(r) * inverse(r, j);
        }
      }

      /// @brief Returns the number of scalar basis functions.
      Eigen::Index getCount() const
      {
        return m_gradients.rows();
      }

      /// @brief Returns the basis values at the current sample.
      const Values& getValues() const
      {
        return m_values[m_point];
      }

      /// @brief Returns the basis values at any sample.
      const Values& getValues(size_t q) const
      {
        return m_values[q];
      }

      /// @brief Returns the physical gradients at the current sample.
      const Gradients& getGradients() const
      {
        return m_gradients;
      }

    private:
      const QF::QuadratureFormula* m_formula = nullptr;
      size_t m_point = 0;
      std::vector<Values> m_values;
      std::vector<Gradients> m_references;
      Gradients m_gradients;
  };
}

#endif
