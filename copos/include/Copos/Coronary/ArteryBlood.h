/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArteryBlood.h
 * @brief Blood of an artery in a mesh that follows the wall: spaces, weak form and flows.
 */
#ifndef COPOS_CORONARY_ARTERYBLOOD_H
#define COPOS_CORONARY_ARTERYBLOOD_H

#include <cmath>
#include <cstddef>
#include <map>
#include <string>
#include <type_traits>

#include <petscvec.h>

#include <Rodin/Alert.h>
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/PETSc.h>
#include <Rodin/Types.h>
#include <Rodin/Variational.h>

#include "Copos/Coronary/Mesh.h"
#include "Copos/Coronary/MeshLift.h"
#include "Copos/Coronary/PoroelasticArtery.h"
#include "Copos/Coronary/WallStress.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/BoundaryFunctional.h"
#include "Copos/Flow/MeshTransport.h"
#include "Copos/Flow/SplitSubscales.h"
#include "Copos/Run/Program.h"

namespace Copos::Coronary
{
  /// @brief Difference between the velocities of the blood and of the wall.
  struct InterfaceSlip
  {
    Rodin::Real flow; ///< Blood that crosses the wall (m^3/s).
    Rodin::Real rms; ///< Root mean square of the difference (m/s).
  };

  /**
   * @brief One step of the blood, with P1 velocity and P1 pressure.
   *
   * With the velocity @f$ w @f$ of the mesh and @f$ a = u^n - w @f$, the new velocity and
   * pressure satisfy, for all @f$ v @f$ and @f$ q @f$,
   * @f[
   *   \rho \left( \tfrac{u - u^n}{\Delta t} + a \cdot \nabla u, v \right)
   *   + (2 \mu(\dot\gamma^n) D(u), D(v)) - (p, \nabla \cdot v) + (\nabla \cdot u, q)
   *   + \text{orthogonal subscales}
   *   + \int_{in, out} \tfrac{\rho}{2} \max(-a \cdot n, 0) \, u \cdot v
   *   + \int_{out} R_a A \, (u - w) \cdot n \, v \cdot n
   *   + \int_{in} \left( Z \, u_n + Z_t \, u_t \right) \cdot v
   *   = - \int_{in, out} p_\Gamma \, v \cdot n .
   * @f]
   * The arterioles resist the blood that crosses an outlet, which moves with the wall:
   * @f$ p_\Gamma @f$ and @f$ R_a A @f$ are the data of OpenFaces. The step and its
   * stabilization are those of OseenStep.
   *
   * The weak form has no term on the interface but the ring, where the blood is at rest.
   * Each program adds those of its coupling to `flow`, before the first solve.
   *
   * @tparam MeshType Type of the mesh, of one process or of several.
   */
  template <class MeshType>
  class ArteryBlood
  {
    public:
      using Real = Rodin::Real;
      using Attribute = Rodin::Geometry::Attribute;
      using VectorSpace =
        Rodin::Variational::H1<1, Rodin::Math::SpatialVector<Real>, MeshType>;
      using ScalarSpace = Rodin::Variational::H1<1, Real, MeshType>;
      using VectorField = Rodin::PETSc::Variational::GridFunction<VectorSpace>;
      using ScalarField = Rodin::PETSc::Variational::GridFunction<ScalarSpace>;
      using VectorTrial =
        Rodin::PETSc::Variational::TrialFunction<VectorField, VectorSpace>;
      using ScalarTrial =
        Rodin::PETSc::Variational::TrialFunction<ScalarField, ScalarSpace>;
      using VectorTest = Rodin::PETSc::Variational::TestFunction<VectorSpace>;
      using ScalarTest = Rodin::PETSc::Variational::TestFunction<ScalarSpace>;
      using FlowProblem = Rodin::Variational::Problem<Rodin::PETSc::Math::LinearSystem,
        VectorTrial, ScalarTrial, VectorTest, ScalarTest>;

      /**
       * @brief Prepares the blood at rest and its weak form.
       * @param[in] cfg Parameters.
       * @param[in,out] mesh Mesh of the blood, in the reference position. It moves.
       * @param[in] faces Data of the open faces. The weak form reads them each time that
       *            it is assembled, so they must outlive this object.
       * @param[in] motionPrefix Prefix of the options of the solver of the mesh motion.
       */
      ArteryBlood(const PoroelasticArtery& cfg, MeshType& mesh, const OpenFaces& faces,
        const std::string& motionPrefix)
        : m_density(cfg.fluidDensity),
          m_timeStep(cfg.dt),
          m_vectors(std::integral_constant<std::size_t, 1>{}, mesh, 3),
          m_scalars(std::integral_constant<std::size_t, 1>{}, mesh),
          mesh(mesh),
          u(m_vectors),
          p(m_scalars),
          v(m_vectors),
          q(m_scalars),
          velocity(u.getSolution()),
          pressure(p.getSolution()),
          oldVelocity(m_vectors),
          oldPressure(m_scalars),
          wallDisplacement(m_vectors),
          motion(mesh, m_vectors, wallDisplacement, BoundaryFluid::FSI,
            {BoundaryFluid::Inlet, BoundaryFluid::FSIRing}, cfg.aleStiffPower,
            motionPrefix),
          meshVelocity(motion.getVelocity()),
          stress(oldVelocity, oldPressure, cfg.viscosity, BoundaryFluid::FSI,
            "coronary_mass_"),
          boundary(m_scalars),
          flow(u, p, v, q),
          m_subscales(getSubscalesParameters(cfg), m_scalars, m_vectors),
          m_step(oldVelocity, meshVelocity, m_subscales)
      {
        using namespace Rodin::Variational;
        using namespace Rodin::Examples::Heart;
        u.setName("u");
        p.setName("p");

        const Rodin::FlatSet<Attribute> outlets(
          BoundaryFluid::Outlets.begin(), BoundaryFluid::Outlets.end());
        Rodin::FlatSet<Attribute> openFaces(outlets);
        openFaces.insert(BoundaryFluid::Inlet);

        const auto n = BoundaryNormal(mesh);
        const auto normalVelocity = Dot(u, n) * n;
        const auto tangentialVelocity = u - normalVelocity;
        const auto backflow = 0.5 * m_density * Copos::Flow::entering(getTransport(), n);
        const auto facePressure = byLabel(faces.pressure);
        const auto faceResistance = byLabel(faces.resistance);
        // The resistance declares no degree, so both sides get the same order.
        auto outletReaction = BoundaryIntegral(faceResistance * Dot(normalVelocity, v));
        auto outletLoad = BoundaryIntegral(faceResistance * Dot(meshVelocity, n) * n, v);
        outletReaction.over(outlets).setOrder(2);
        outletLoad.over(outlets).setOrder(2);

        flow = FlowBilinearIntegrator(m_step, u, v) - FlowLinearIntegrator(m_step, v) -
          Integral(p, Div(v)) + Integral(Div(u), q) +
          BoundaryIntegral(backflow * Dot(u, v)).over(openFaces) +
          BoundaryIntegral(facePressure * Dot(v, n)).over(openFaces) + outletReaction -
          outletLoad +
          cfg.inletImpedance *
            BoundaryIntegral(Dot(normalVelocity, v)).over(BoundaryFluid::Inlet) +
          cfg.inletTangentialDamping *
            BoundaryIntegral(Dot(tangentialVelocity, v)).over(BoundaryFluid::Inlet) +
          DirichletBC(u, VectorFunction(0.0, 0.0, 0.0)).on(BoundaryFluid::FSIRing);
        addPressureStabilization(flow, m_subscales, p, q);
      }

      // The weak form refers to the fields of this object.
      ArteryBlood(const ArteryBlood&) = delete;
      ArteryBlood& operator=(const ArteryBlood&) = delete;

      /**
       * @brief Velocity @f$ a @f$ of the last step relative to the mesh.
       *
       * It is averaged over the step as in the cells, so a term of the boundary with it
       * balances the flux of the convection.
       *
       * @return Function on the mesh.
       */
      auto getTransport() const
      {
        return oldVelocity - Copos::Flow::meshTransport(meshVelocity, m_timeStep);
      }

      /**
       * @brief Assembles the weak form with the present mesh and its velocity.
       * @return Assembled problem.
       */
      FlowProblem& assemble()
      {
        m_subscales.setTransport(oldVelocity, meshVelocity);
        flow.assemble();
        return flow;
      }

      /// @brief Ends the step: the new fields are the old ones of the next step.
      void commit()
      {
        m_subscales.advance(oldVelocity, velocity, pressure, meshVelocity);
        oldVelocity.setData(velocity.getData());
        oldPressure.setData(pressure.getData());
        motion.commit();
      }

      /// @brief Computes the present area of each outlet, by label (m^2).
      std::map<Attribute, Real> getOutletAreas()
      {
        std::map<Attribute, Real> areas;
        for (const Attribute outlet : BoundaryFluid::Outlets)
          areas[outlet] = boundary.measure(outlet);
        return areas;
      }

      /// @brief Computes the flows of the open faces.
      ArteryFlows getFlows()
      {
        using namespace Rodin::Variational;
        const auto n = BoundaryNormal(mesh);
        ArteryFlows flows;
        flows.inlet = boundary.integrate(Dot(velocity, n), BoundaryFluid::Inlet);
        // The outlets move with the wall, and the inlet does not.
        const auto crossing = Dot(velocity - meshVelocity, n);
        for (const Attribute outlet : BoundaryFluid::Outlets)
        {
          flows.byOutlet[outlet] = boundary.integrate(crossing, outlet);
          flows.outlets += flows.byOutlet[outlet];
        }
        return flows;
      }

      /**
       * @brief Measures how much the blood and the wall disagree. Both values vanish when
       *        the coupling converges.
       * @return Difference of their velocities on the interface.
       */
      InterfaceSlip getSlip()
      {
        using namespace Rodin::Variational;
        const auto slip = velocity - meshVelocity;
        const Real flow =
          boundary.integrate(Dot(slip, BoundaryNormal(mesh)), BoundaryFluid::FSI);
        const Real square = boundary.integrate(Dot(slip, slip), BoundaryFluid::FSI);
        return {flow, std::sqrt(square / boundary.measure(BoundaryFluid::FSI))};
      }

      /**
       * @brief Prints the limits of the pressure and the balance of the flows.
       * @param[in] flows Flows of the step.
       * @param[in] slip Slip of the step.
       */
      void print(const ArteryFlows& flows, const InterfaceSlip& slip) const
      {
        PetscReal lowest = 0.0, highest = 0.0;
        Run::checkPETSc(VecMin(pressure.getData(), PETSC_NULLPTR, &lowest));
        Run::checkPETSc(VecMax(pressure.getData(), PETSC_NULLPTR, &highest));
        if (Run::isRoot())
          Rodin::Alert::Info() << "  [diag] p in [" << lowest << ", " << highest
                               << "] Pa  mass(qIn+qOut) = "
                               << (flows.inlet + flows.outlets)
                               << "  slip(RMS|u_f-v_G|) = " << slip.rms
                               << " m/s  int(u_f-v_G).n = " << slip.flow << " m^3/s"
                               << Rodin::Alert::Raise;
      }

    private:
      using Subscales =
        Rodin::Examples::Heart::SplitSubscales<VectorField, ScalarField, VectorField>;
      using Step = Rodin::Examples::Heart::OseenStep<
        Rodin::Examples::Heart::GalerkinStep<VectorField, VectorField>, Subscales>;

      /**
       * @brief Gives the data of the artery to the stabilization.
       * @param[in] cfg Parameters.
       * @return Data of the subscales.
       */
      static Rodin::Examples::Heart::SplitSubscalesParameters getSubscalesParameters(
        const PoroelasticArtery& cfg)
      {
        const auto viscosity = [law = cfg.viscosity](Real squaredShear) -> Real {
          const Real smallest = law.gammaRegularization;
          return law(std::sqrt(smallest * smallest + squaredShear));
        };
        return {.density = cfg.fluidDensity,
          .timeStep = cfg.dt,
          .convectionScale = cfg.vmsScale,
          .divergenceScale = cfg.gradDivScale,
          .pressureScale = cfg.pgpScale,
          .viscosity = viscosity};
      }

      const Real m_density, m_timeStep;
      VectorSpace m_vectors;
      ScalarSpace m_scalars;

    public:
      MeshType& mesh;
      VectorTrial u;
      ScalarTrial p;
      VectorTest v;
      ScalarTest q;
      VectorField& velocity; ///< Solution of the last solve (m/s).
      ScalarField& pressure; ///< Solution of the last solve (Pa).
      VectorField oldVelocity; ///< Velocity at the start of the step (m/s).
      ScalarField oldPressure; ///< Pressure at the start of the step (Pa).
      VectorField wallDisplacement; ///< Displacement of the wall at the interface (m).
      MeshLift<MeshType, VectorSpace> motion; ///< Follows wallDisplacement.
      VectorField& meshVelocity; ///< Velocity of the mesh in the step (m/s).
      WallStress<VectorField, ScalarField> stress; ///< Only for the output.
      Copos::Flow::BoundaryFunctional<ScalarSpace> boundary;
      FlowProblem flow; ///< Weak form. The program adds the terms of the interface.

    private:
      Subscales m_subscales;
      Step m_step;
  };
}

#endif
