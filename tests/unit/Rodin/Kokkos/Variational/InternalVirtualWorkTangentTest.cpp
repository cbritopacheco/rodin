/*
 *          Copyright Carlos BRITO PACHECO 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file
 * @brief Finite-difference checks of the device hyperelastic tangents.
 *
 * The other tests compare the device forms with the host ones. These need no
 * host reference: the action of the assembled tangent must be the derivative
 * of the assembled residual.
 */
#include <cmath>
#include <type_traits>
#include <utility>

#include "InternalVirtualWork.h"

namespace Rodin::Tests::Unit
{
  using namespace Rodin::Variational;

  /**
   * @brief Device residual and tangent of a law on a space.
   * @tparam Law Hyperelastic law.
   * @tparam FES Vector device space.
   */
  template <class Law, class FES>
  class TangentProbe
  {
    using State = decltype(GridFunction(std::declval<const FES&>()));
    using Trial = decltype(TrialFunction(std::declval<const FES&>()));
    using Test = decltype(TestFunction(std::declval<const FES&>()));

    public:
      /**
       * @brief Constructs the probe at a small nonzero displacement.
       * @param law Hyperelastic law.
       * @param fes Vector device space.
       * @param quadratureOrder Quadrature order, zero for the automatic one.
       */
      TangentProbe(const Law& law, const FES& fes, size_t quadratureOrder)
        : m_law(law),
          m_order(quadratureOrder),
          m_state(fes),
          m_u(fes),
          m_v(fes),
          m_displacement(static_cast<Eigen::Index>(fes.getSize())),
          m_direction(m_displacement.size())
      {
        fillDisplacement(m_displacement);
        for (Eigen::Index i = 0; i < m_direction.size(); ++i)
          m_direction(i) = std::sin(Real(0.37) * (i + 1)) + std::cos(Real(0.19) * i);
        m_direction /= m_direction.norm();
      }

      /**
       * @brief Applies the tangent of a law at the displacement to the direction.
       * @param law Law of the tangent.
       * @return Tangent action.
       */
      Math::Vector<Real> getTangentAction(const Law& law)
      {
        m_state.getData().upload(m_displacement);
        auto work = Solid::InternalVirtualWork(law, m_state);
        work.setQuadratureOrder(m_order);
        BilinearForm form(m_u, m_v);
        form = work.Tangent(m_u, m_v);
        form.assemble();
        return form.getOperator().download() * m_direction;
      }

      /**
       * @brief Central difference of the residual along the direction.
       * @param step Difference step.
       * @return Approximate directional derivative.
       */
      Math::Vector<Real> getDifference(Real step)
      {
        const Math::Vector<Real> plus = getResidual(m_displacement + step * m_direction);
        const Math::Vector<Real> minus = getResidual(m_displacement - step * m_direction);
        return (plus - minus) / (2 * step);
      }

    private:
      /**
       * @brief Assembles the residual.
       * @param displacement Coefficients of the displacement.
       * @return Residual vector.
       */
      Math::Vector<Real> getResidual(const Math::Vector<Real>& displacement)
      {
        m_state.getData().upload(displacement);
        auto work = Solid::InternalVirtualWork(m_law, m_state);
        work.setQuadratureOrder(m_order);
        LinearForm form(m_v);
        form = work.Residual(m_v);
        form.assemble();
        return form.getVector().download();
      }

      Law m_law;
      size_t m_order;
      State m_state;
      Trial m_u;
      Test m_v;
      Math::Vector<Real> m_displacement;
      Math::Vector<Real> m_direction;
  };

  /**
   * @brief Checks the tangent of a law against differences of its residual.
   *
   * The tangent must match the difference at a small step, the error must
   * decrease as the square of larger steps, and the check must reject the
   * tangent of slightly different material parameters.
   *
   * @param law Hyperelastic law.
   * @param perturbed Same law with one parameter changed by one percent.
   * @param fes Vector device space.
   * @param quadratureOrder Quadrature order, zero for the automatic one.
   */
  template <class Law, class FES>
  void checkTangent(
    const Law& law, const Law& perturbed, const FES& fes, size_t quadratureOrder = 0)
  {
    // Balances the truncation and rounding errors of the central difference.
    constexpr Real Step = 1e-5;
    constexpr Real Tolerance = 1e-8;
    TangentProbe<Law, FES> probe(law, fes, quadratureOrder);
    const Math::Vector<Real> tangent = probe.getTangentAction(law);
    const Real norm = tangent.norm();
    ASSERT_GT(norm, Real(0));
    const Math::Vector<Real> difference = probe.getDifference(Step);
    EXPECT_LE((tangent - difference).norm(), Tolerance * norm);
    EXPECT_GE((probe.getTangentAction(perturbed) - difference).norm(), 1e-4 * norm);
    // Steps large enough for the truncation error to dominate.
    const Real coarse = (tangent - probe.getDifference(4e-2)).norm();
    const Real fine = (tangent - probe.getDifference(2e-2)).norm();
    EXPECT_NEAR(std::log2(coarse / fine), Real(2), Real(0.1));
  }

  /**
   * @brief Checks the tangents of every device law on a space.
   * @param fes Vector device space.
   * @param quadratureOrder Quadrature order, zero for the automatic one.
   */
  template <class FES>
  void checkTangents(const FES& fes, size_t quadratureOrder = 0)
  {
    const Real scale = 1.01;
    visitLaws([&](const auto& law) {
      using Law = std::decay_t<decltype(law)>;
      const auto perturbed = [&] {
        if constexpr (std::is_same_v<Law, Solid::NeoHookean> ||
          std::is_same_v<Law, Solid::SaintVenantKirchhoff>)
          return Law(law.getLameFirstParameter(), scale * law.getShearModulus());
        else if constexpr (std::is_same_v<Law, Solid::MooneyRivlin>)
        {
          // The other constant is inert in the plane, where the second
          // isochoric invariant is constant.
          return Law(scale * law.getMaterialConstantC1(), law.getMaterialConstantC2(),
            law.getBulkModulus());
        }
        else
        {
          return Law(scale * law.getMaterialConstantC1(), law.getMaterialConstantC2(),
            law.getMaterialConstantC3(), law.getBulkModulus());
        }
      }();
      checkTangent(law, perturbed, fes, quadratureOrder);
    });
  }

  /**
   * @brief Checks the tangents on vector P1 and quadratic spaces.
   * @param source Host mesh.
   */
  void checkTangents(const HostMesh& source)
  {
    const DeviceMesh mesh(TestContext{}, source);
    const size_t d = source.getSpaceDimension();
    {
      SCOPED_TRACE("P1");
      checkTangents(P1(mesh, d));
    }
    {
      SCOPED_TRACE("H1 quadratic");
      checkTangents(H1(Quadratic, mesh, d));
    }
  }

  TEST(Kokkos_Variational_InternalVirtualWork, FiniteDifferencesOnTriangles)
  {
    checkTangents(withClosure(makeTriangleMesh()));
  }

  TEST(Kokkos_Variational_InternalVirtualWork, FiniteDifferencesOnTetrahedra)
  {
    checkTangents(withClosure(makeTetrahedronMesh()));
  }

  TEST(Kokkos_Variational_InternalVirtualWork, FiniteDifferencesOnMixedMesh)
  {
    checkTangents(withClosure(makeMixedMesh()));
  }

  /**
   * One team per cell integrates these local matrices. The low order fits
   * every quadrature point in one group, kept between the passes of a team;
   * the high one takes several groups, computed again at each pass.
   */
  TEST(Kokkos_Variational_InternalVirtualWork, FiniteDifferencesOfDegreeThreeOnHexahedra)
  {
    const auto source = withClosure(makeHexahedronMesh({2, 3, 2}));
    const DeviceMesh mesh(TestContext{}, source);
    for (const size_t order : {2, 6})
    {
      SCOPED_TRACE(order);
      checkTangents(H1(Cubic, mesh, 3), order);
    }
  }

  /**
   * On simplices of degree one the single point rule must integrate the same
   * tangent and residual as an explicit rule of order two.
   */
  TEST(Kokkos_Variational_InternalVirtualWork, SinglePointOnLinearSimplices)
  {
    for (const auto& source :
      {withClosure(makeTriangleMesh()), withClosure(makeTetrahedronMesh())})
    {
      const DeviceMesh mesh(TestContext{}, source);
      P1 fes(mesh, source.getSpaceDimension());
      GridFunction state(fes);
      fillDisplacement(state.getData());
      TrialFunction u(fes);
      TestFunction v(fes);
      visitLaws([&](const auto& law) {
        const auto assemble = [&](size_t order) {
          auto work = Solid::InternalVirtualWork(law, state);
          work.setQuadratureOrder(order);
          BilinearForm tangent(u, v);
          tangent = work.Tangent(u, v);
          tangent.assemble();
          LinearForm residual(v);
          residual = work.Residual(v);
          residual.assemble();
          return std::pair{
            tangent.getOperator().download(), residual.getVector().download()};
        };
        const auto [matrix, vector] = assemble(0);
        const auto [reference, load] = assemble(2);
        expectSameOperator(reference, matrix);
        expectSameVector(load, vector);
      });
    }
  }
}
