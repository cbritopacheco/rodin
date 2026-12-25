/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArterialLesionAxi_viscous_logarithmic_implicit.cpp
 * @brief The lesion of PlaneArtery.h in a pipe, axisymmetric, with BDF1 or BDF2 and
 *        three models of blood.
 *
 * The domain is the meridian half plane: x is the axis, y = r >= 0 the radius, and
 * u = u_x e_x + u_r e_r has no swirl. In the pipe S is the reduction of the area. The
 * formulation is that of ArterialLesion2D with these changes:
 *
 *  - every integral has the weight r. The factor 2 pi is left out, and only the flow
 *    rates have it;
 *  - the velocity gradient is L = blockdiag(grad u, u_r/r), so that
 *    div u = div_P u + u_r/r and eps(u) has the hoop entry u_r/r;
 *  - psi = blockdiag(psi_P, psi_t). The block psi_P, as (xx, xr, rr), is the field of
 *    the plane, and the hoop component psi_t is a scalar unknown. exp, Dexp and its
 *    inverse act block by block. So psi_P has the equation of the plane, coupled to
 *    psi_t by f = 1 + epsilon (lambda/lambda0)(tr exp(psi_P) + exp(psi_t) - 3), and
 *
 *      d_t psi_t + u . grad psi_t + a(psi_t) u_r/r + g(psi_P, psi_t) = 0,
 *      a = -2 + c exp(-psi_t),  g = (f/lambda)(1 - exp(-psi_t)).
 *
 *    Without swirl the advection of a tensor has no Christoffel terms;
 *  - the momentum has the hoop terms 2 eta_s (u_r/r)(v_r/r) and sigma_tt v_r/r, with
 *    sigma_tt = (eta_p/lambda0)(exp(psi_t) - 1);
 *  - u_r = 0 on the axis, by a penalty: Rodin has no condition on one component. psi
 *    needs none there.
 *
 * With the weight only the viscous hoop term keeps a 1/r, at points of quadrature
 * inside the cells. The subscales leave out the hoop terms, except for the divergence
 * and the advection of psi_t. They are weakly consistent with any residual.
 *
 * Fluids (option fluid):
 *
 *   sptt   that of PlaneArtery.h. Its reference viscosity is eta_s + eta_p;
 *   cy     T = 2 eta(g) eps(u), with the viscosity of Carreau and Yasuda
 *            eta(g) = eta_inf + (eta_0 - eta_inf)(1 + (lambda_cy g)^a)^((n - 1)/a),
 *            g = sqrt(2 eps:eps). It has no psi, and a step is one linear problem;
 *   gsptt  the polymer of sptt in a solvent with the viscosity eta(g) - eta_p/f(g), f
 *          the factor of the polymer in steady shear, f^3 - f^2 = 2 epsilon lambda^2
 *          g^2. So its viscosity in steady shear is that of cy (after Bodnar, Sequeira
 *          and Prosi, 2011, with the sPTT polymer). It needs lambda0 = lambda.
 *
 * The reference viscosity of the last two is eta_inf. g is that of the velocity that
 * advects the step.
 *
 * Run (from the build directory). The mesh of the pipe without lesion is in the
 * repository; the others are made with make_lesion_mesh.py:
 *   python3 ../copos/solvers/arteries/cpu/make_lesion_mesh.py S75 0.5 S75_axi.mesh --axi
 *   mpirun -n 5 ./copos/bin/ArterialLesionAxi_viscous_logarithmic_implicit \
 *     -al_mesh S75_axi.mesh -al_re 300 -al_wo 4 -al_amplitude 0.5 -al_wi 1
 *
 * Options: those of PlaneArtery.h, and with the same prefix
 *
 *   fluid                               sptt, cy or gsptt
 *   eta_ref                             reference viscosity (Pa s), which gives two
 *                                       fluids the same flow; with 0, that of the fluid
 *   cy_eta_zero, cy_eta_inf, cy_lambda, viscosities (Pa s), time (s) and exponents of
 *   cy_n, cy_a                          the law of Carreau and Yasuda
 *   time_order                          1 (BDF1) or 2 (BDF2)
 *   bdf2_extrapolate                    subscales that BDF2 extrapolates: see
 *                                       SplitTerm
 *   axis_penalty                        gamma of (gamma eta/D) int u_r v_r on the axis
 *   inlet_developed_conformation        whether the fluid enters with the psi of the
 *                                       steady shear of the mean flow, and not relaxed.
 *                                       A pipe of length lambda Ubar would give the same.
 *                                       It needs lambda0 = lambda
 */
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <petscvec.h>

#include <Rodin/Alert.h>

#include "../PlaneArtery.h"

#include "Copos/Flow/Backflow.h"
#include "Copos/Run/DistributedProgram.h"
#include "Copos/Run/GhostedVector.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  namespace
  {
    /// @brief Order of the projections: the radius times two linear functions.
    constexpr size_t MassOrder = 3;

    /// @brief 1/r at the points of quadrature, which are inside the cells.
    auto inverseRadius()
    {
      return PointwiseScalar([](const Point& p) -> Real {
        return 1.0 / std::max<Real>(p.getPhysicalCoordinates()(1), 1.0e-300);
      });
    }

    /// @brief z <- a x + b y.
    template <class Field>
    void combine(Real a, const Field& x, Real b, const Field& y, Field& z)
    {
      z.setData(y.getData());
      const PetscErrorCode ierr = VecScale(z.getData(), b);
      assert(ierr == PETSC_SUCCESS);
      (void)ierr;
      Copos::Run::axpy(a, x.getData(), z.getData());
    }

    /**
     * @brief Finds the root of an increasing function by bisection.
     * @tparam Function Callable that takes and returns a number.
     * @param[in] f Function, negative at low and positive at high.
     * @param[in] low Lower end.
     * @param[in] high Upper end.
     * @param[in] isClose Whether an interval, given by its ends, is small enough.
     * @return Middle of the last interval.
     */
    template <class Function, class IsClose>
    Real bisect(const Function& f, Real low, Real high, const IsClose& isClose)
    {
      constexpr int MaxIterations = 200;
      for (int i = 0; i < MaxIterations && !isClose(low, high); ++i)
      {
        const Real middle = 0.5 * (low + high);
        (f(middle) < 0.0 ? low : high) = middle;
      }
      return 0.5 * (low + high);
    }
  }

  /// @brief Pulsatile axisymmetric flow of blood through a lesion of a pipe.
  class ArterialLesionAxiViscousLogImplicit final : public PlaneArtery
  {
    public:
      explicit ArterialLesionAxiViscousLogImplicit(const Context::MPI& context);

    private:
      static constexpr Attribute Axis = 4; ///< Label that make_lesion_mesh.py writes.

      using FlowProblemType =
        Problem<LinearSystemType, VectorTrialFunctionType, ScalarTrialFunctionType,
          VectorTrialFunctionType, ScalarTrialFunctionType, VectorTestFunctionType,
          ScalarTestFunctionType, VectorTestFunctionType, ScalarTestFunctionType>;
      using NewtonianProblemType = Problem<LinearSystemType, VectorTrialFunctionType,
        ScalarTrialFunctionType, VectorTestFunctionType, ScalarTestFunctionType>;

      /// @brief Law of Carreau and Yasuda for whole blood (Cho and Kensey, 1991).
      struct CarreauYasuda
      {
        Real etaZero = 0.056;  ///< Viscosity without shear (Pa s).
        Real etaInf = 0.00345; ///< Viscosity at a high shear rate (Pa s).
        Real lambda = 1.902;   ///< (s)
        Real n = 0.22;
        Real a = 1.25;
      };

      /**
       * @brief Terms of the subscales with a projection of their own, as bits.
       *
       * With BDF2 the projection of the last step leaves an error O(dt) times the
       * weight of its term, and bdf2_extrapolate is the sum of the terms whose
       * projection is taken at 2 x^n - x^{n-1}. The default is that of eps(u), whose
       * weight, about eta_p/2, does not vanish with the mesh. Those of grad p and
       * div sigma do, as h^2. In a pulsatile flow the extrapolation of the other
       * terms is unstable.
       */
      enum SplitTerm : unsigned
      {
        SplitDivergence = 1u,    ///< div u
        SplitPressure = 2u,      ///< grad p
        SplitStress = 4u,        ///< div sigma
        SplitStrain = 8u,        ///< eps(u)
        SplitAdvection = 16u,    ///< (u^n . grad) psi_P
        SplitHoopAdvection = 32u ///< u^n . grad psi_t
      };

      /// @brief Viscosity of Carreau and Yasuda.
      /// @param[in] g Shear rate (1/s).
      /// @return Viscosity (Pa s).
      Real carreauYasuda(Real g) const
      {
        const auto& [zero, infinite, lambda, n, a] = m_carreauYasuda;
        return infinite +
          (zero - infinite) * std::pow(1.0 + std::pow(lambda * g, a), (n - 1.0) / a);
      }

      /// @brief Shear rate of the fluid of Carreau and Yasuda.
      /// @param[in] stress Shear stress, not negative (Pa).
      /// @return The g with eta(g) g = stress (1/s).
      Real getShearRate(Real stress) const;

      /// @brief Factor f of the polymer in steady shear:
      ///        f^3 - f^2 = 2 epsilon (lambda g)^2.
      /// @param[in] g Shear rate (1/s).
      /// @return The root f >= 1.
      Real getSteadyPTTFactor(Real g) const;

      /// @brief Viscosity of the solvent.
      /// @param[in] g Shear rate (1/s).
      /// @return Viscosity (Pa s).
      Real getSolventViscosity(Real g) const;

      /// @brief Viscosity of the solvent in a flow.
      /// @param[in] u Velocity.
      /// @param[in] p Point of a cell.
      /// @return Viscosity (Pa s).
      Real getSolventViscosity(const VectorGridFunctionType& u, const Point& p) const;

      /// @brief Viscosity of the solvent as a coefficient of the forms.
      /// @param[in] u Velocity, read each time the form is assembled.
      /// @return Coefficient, constant for sptt.
      auto getSolventViscosity(const VectorGridFunctionType& u) const
      {
        return PointwiseScalar(
          [this, &u](const Point& p) -> Real { return getSolventViscosity(u, p); },
          m_isShearThinning ? PointwiseOrder : 0);
      }

      Real getSolventViscosity(const Point& p) const override
      {
        return getSolventViscosity(m_uAdv, p);
      }

      Real getPTTFactor(const Point& p) const override
      {
        return logPTTFactor(m_model,
          planarExp(unpack(m_psiOld.getValue(p))).trace() +
            std::exp(m_psiTOld.getValue(p)));
      }

      PulsatileInflow& getInflow() override
      {
        return m_inflow;
      }

      Section getSection(Attribute label) override
      {
        const auto& r = m_radius;
        const Real measure = m_boundary.integrate(r, label);
        return {2.0 * M_PI * measure,
          2.0 * M_PI *
            m_boundary.integrate(
              r * Dot(m_u.getSolution(), BoundaryNormal(m_mesh)), label),
          m_boundary.integrate(r * m_p.getSolution(), label) / measure};
      }

      /// @brief Gives the inlet the steady flow of the law of Carreau and Yasuda.
      void setCarreauYasudaInflow();

      /// @brief psi_P that the fluid has when it enters.
      /// @param[in] r Distance to the axis (m).
      /// @return Zero, or the value of a steady shear with the mean velocity.
      Math::SpatialVector<Real> getInletConformation(Real r) const;

      /// @return The law of psi, at the Newton iterate.
      auto getLaw() const
      {
        return LogConformation(m_psiIt, m_uIt, m_model, m_revision, &m_psiTIt);
      }

      /// @return dt or, with BDF2, 2 dt/3: d_t x is (x - its history) over it.
      Real getMassStep() const
      {
        return m_timeOrder == 2 ? 2.0 * m_dt / 3.0 : m_dt;
      }

      void setupFlow() override;

      /**
       * @brief Adds the momentum, the continuity and the boundary conditions of (u, p).
       * @tparam ProblemType NewtonianProblemType, or FlowProblemType, which takes the
       *         terms of the polymer too.
       * @param[in,out] flow Problem.
       */
      template <class ProblemType>
      void addFlow(ProblemType& flow);

      /// @brief Adds the stress of the polymer to the momentum.
      void addStress();

      /// @brief Adds the equation of psi and the subscales of the stress.
      void addConstitutiveEquation();

      bool solveFlow() override;
      void updateStress() override;

      /**
       * @brief Hands the subscales of the step to the next one.
       *
       * It goes before advanceHistory, because each term keeps the velocity and the
       * parameters of its step.
       */
      void advanceSubscales();

      /**
       * @brief Projects terms of the subscales, at the Newton iterate.
       * @param[in] pressure Pressure of the iterate.
       * @param[in] terms Bits of SplitTerm. The others keep their projections.
       */
      void projectSplitTerms(const ScalarGridFunctionType& pressure, unsigned terms);

      /// @brief Moves the fields of the last steps, and the velocity that advects.
      void advanceHistory();

      /**
       * @brief Moves the last steps of a field.
       * @param[in] solution Field of the step.
       * @param[in,out] old Field of the step before, which takes the solution.
       * @param[in,out] older Field two steps before, for BDF2.
       * @param[out] history x^n, or (4 x^n - x^{n-1})/3 with BDF2.
       */
      template <class Field>
      void advanceHistory(
        const Field& solution, Field& old, Field& older, Field& history) const
      {
        older.setData(old.getData());
        old.setData(solution.getData());
        if (m_timeOrder == 2)
          combine(4.0 / 3.0, old, -1.0 / 3.0, older, history);
        else
          history.setData(old.getData());
      }

      bool m_hasPolymer = true;       ///< sptt and gsptt.
      bool m_isShearThinning = false; ///< cy and gsptt.
      CarreauYasuda m_carreauYasuda;
      Real m_viscosity = 0.0; ///< The reference one (Pa s).

      /// @brief Gradient G of the steady flow of Carreau and Yasuda in the pipe, where
      ///        the shear stress is G r/2 (Pa/m).
      Real m_pressureGradient = 0.0;
      int m_timeOrder = 1;
      int m_extrapolated = SplitStrain;
      Real m_axisPenalty = 1.0e8;
      bool m_isInletDeveloped = false;

      PulsatilePipeInflow m_inflow;
      ScalarGridFunctionType m_radius; ///< r = y, the weight of the integrals.

      VectorGridFunctionType m_uOlder; ///< u^{n-1}.
      VectorGridFunctionType m_uHistory; ///< See advanceHistory.
      VectorGridFunctionType m_uAdv; ///< The one that advects: u^n, or 2 u^n - u^{n-1}.
      ScalarGridFunctionType m_pOld;
      ScalarGridFunctionType m_pOlder;
      ScalarGridFunctionType m_pIt; ///< Pressure at which BDF2 starts a step.
      VectorGridFunctionType m_psiOlder;
      VectorGridFunctionType m_psiHistory;

      ScalarTrialFunctionType m_psiT; ///< psi_t.
      ScalarTestFunctionType m_chiT;
      ScalarGridFunctionType m_psiTOld;
      ScalarGridFunctionType m_psiTIt;
      ScalarGridFunctionType m_psiTOlder;
      ScalarGridFunctionType m_psiTHistory;
      ScalarGridFunctionType m_sigmaT; ///< Nodal hoop stress of the polymer.
      Heart::OrthogonalProjection<ScalarFESType> m_piAdvPsiT;

      FlowProblemType m_flow;
      Rodin::Solver::KSP m_flowKSP;
      NewtonianProblemType m_newtonianFlow;
      Rodin::Solver::KSP m_newtonianKSP;
  };

  ArterialLesionAxiViscousLogImplicit::ArterialLesionAxiViscousLogImplicit(
    const Context::MPI& context)
    : PlaneArtery(
        context, "ArterialLesionAxi_viscous_logarithmic_implicit", "H_axi_coarse.mesh"),
      m_radius(m_sh),
      m_uOlder(m_vh),
      m_uHistory(m_vh),
      m_uAdv(m_vh),
      m_pOld(m_sh),
      m_pOlder(m_sh),
      m_pIt(m_sh),
      m_psiOlder(m_tauh),
      m_psiHistory(m_tauh),
      m_psiT(m_sh),
      m_chiT(m_sh),
      m_psiTOld(m_sh),
      m_psiTIt(m_sh),
      m_psiTOlder(m_sh),
      m_psiTHistory(m_sh),
      m_sigmaT(m_sh),
      m_piAdvPsiT(m_sh, "al_proj_"),
      m_flow(m_u, m_p, m_psi, m_psiT, m_v, m_q, m_chi, m_chiT),
      m_flowKSP(m_flow),
      m_newtonianFlow(m_u, m_p, m_v, m_q),
      m_newtonianKSP(m_newtonianFlow)
  {
    using Copos::Run::readOption;
    std::string fluid = "sptt";
    readOption("-al_fluid", fluid);
    if (fluid != "sptt" && fluid != "cy" && fluid != "gsptt")
      throw std::invalid_argument("The fluid must be sptt, cy or gsptt.");
    m_hasPolymer = fluid != "cy";
    m_isShearThinning = fluid != "sptt";
    readOption("-al_cy_eta_zero", m_carreauYasuda.etaZero);
    readOption("-al_cy_eta_inf", m_carreauYasuda.etaInf);
    readOption("-al_cy_lambda", m_carreauYasuda.lambda);
    readOption("-al_cy_n", m_carreauYasuda.n);
    readOption("-al_cy_a", m_carreauYasuda.a);
    readOption("-al_time_order", m_timeOrder, 1, 2);
    readOption("-al_bdf2_extrapolate", m_extrapolated);
    readOption("-al_axis_penalty", m_axisPenalty);
    readOption("-al_inlet_developed_conformation", m_isInletDeveloped);

    auto& ob = m_cfg.oldroydB;
    if (!m_hasPolymer)
      ob.etaP = 0.0;
    else if (!(ob.etaP > 0.0))
      throw std::invalid_argument(
        "eta_p must be positive. Without a polymer the fluid is cy.");
    readOption("-al_eta_ref", m_viscosity, 0);
    if (m_viscosity == 0.0)
      m_viscosity = m_isShearThinning ? m_carreauYasuda.etaInf : ob.etaS + ob.etaP;

    const Real D = m_cfg.diameter;
    setScales(m_viscosity, 0.25 * M_PI * D * D);
    if ((fluid == "gsptt" || m_isInletDeveloped) && m_model.lambda0 != m_model.lambda)
      throw std::invalid_argument(
        "gsptt and inlet_developed_conformation need lambda0 = lambda.");

    // The harmonics of a shear-thinning fluid are linearised about its viscosity at a
    // high shear rate. The flow adjusts in the straight pipe before the lesion.
    m_inflow.setFluid(m_cfg.rho, m_isShearThinning ? m_carreauYasuda.etaInf : ob.etaS,
      ob.etaP, m_model.lambda, m_omega, 0.5 * D);
    if (m_isShearThinning)
      setCarreauYasudaInflow();
    if (m_isShearThinning && m_hasPolymer)
      for (Real g = 1.0e-3; g < 1.0e5; g *= 1.5)
        if (!(getSolventViscosity(g) > 0.0))
          throw std::invalid_argument("At a shear rate of " + std::to_string(g) +
            " 1/s the polymer is more viscous than the blood: lower eta_p or raise "
            "ptt_epsilon.");

    m_radius.project(
      RealFunction([](const Point& p) -> Real { return p.getPhysicalCoordinates()(1); }));
  }

  Real ArterialLesionAxiViscousLogImplicit::getSteadyPTTFactor(Real g) const
  {
    const Real c = 2.0 * m_model.epsilon * m_model.lambda * m_model.lambda * g * g;
    if (c <= 0.0)
      return 1.0;
    // Newton from above falls to the root.
    constexpr int MaxIterations = 50;
    constexpr Real Tolerance = 1.0e-13;
    Real f = 1.0 + std::cbrt(c);
    for (int i = 0; i < MaxIterations; ++i)
    {
      const Real step = (f * f * f - f * f - c) / (3.0 * f * f - 2.0 * f);
      f -= step;
      if (std::abs(step) < Tolerance * f)
        break;
    }
    return std::max<Real>(f, 1.0);
  }

  Real ArterialLesionAxiViscousLogImplicit::getSolventViscosity(Real g) const
  {
    if (!m_isShearThinning)
      return m_cfg.oldroydB.etaS;
    const Real blood = carreauYasuda(g);
    return m_hasPolymer ? blood - m_cfg.oldroydB.etaP / getSteadyPTTFactor(g) : blood;
  }

  Real ArterialLesionAxiViscousLogImplicit::getSolventViscosity(
    const VectorGridFunctionType& u, const Point& p) const
  {
    if (!m_isShearThinning)
      return m_cfg.oldroydB.etaS;
    const auto L = Jacobian(u).getValue(p);
    const Real shear = 0.5 * (L(0, 1) + L(1, 0));
    const Real r = p.getPhysicalCoordinates()(1);
    const Real hoop = r > 1.0e-300 ? u.getValue(p)(1) / r : L(1, 1);
    return getSolventViscosity(std::sqrt(
      2.0 * (L(0, 0) * L(0, 0) + L(1, 1) * L(1, 1) + hoop * hoop + 2.0 * shear * shear)));
  }

  Real ArterialLesionAxiViscousLogImplicit::getShearRate(Real stress) const
  {
    // The stress eta(g) g grows with g, and eta >= eta_inf bounds g.
    return bisect([this, stress](Real g) { return carreauYasuda(g) * g - stress; }, 0.0,
      stress / m_carreauYasuda.etaInf,
      [](Real low, Real high) { return high - low <= 1.0e-14 * high; });
  }

  void ArterialLesionAxiViscousLogImplicit::setCarreauYasudaInflow()
  {
    constexpr size_t Points = 801;
    const Real R = 0.5 * m_cfg.diameter;
    std::vector<Real> r(Points);
    for (size_t i = 0; i < Points; ++i)
      r[i] = R * static_cast<Real>(i) / static_cast<Real>(Points - 1);

    // The mean velocity for a pressure gradient G, and the velocity in the table.
    std::vector<Real> shear(Points);
    std::vector<Real> u(Points);
    const auto getMeanVelocity = [&](Real G) {
      for (size_t i = 0; i < Points; ++i)
        shear[i] = getShearRate(0.5 * G * r[i]);
      u.back() = 0.0;
      for (size_t i = Points - 1; i-- > 0;)
        u[i] = u[i + 1] + 0.5 * (shear[i] + shear[i + 1]) * (r[i + 1] - r[i]);
      Real flowRate = 0.0; // int u r dr
      for (size_t i = 0; i + 1 < Points; ++i)
        flowRate += 0.5 * (u[i] * r[i] + u[i + 1] * r[i + 1]) * (r[i + 1] - r[i]);
      return 2.0 * flowRate / (R * R);
    };

    // The gradients of the Newtonian fluids with the two viscosities bracket G.
    const auto getNewtonian = [&](Real eta) {
      return std::log(8.0 * eta * m_meanVelocity / (R * R));
    };
    m_pressureGradient = std::exp(
      bisect([&](Real logG) { return getMeanVelocity(std::exp(logG)) - m_meanVelocity; },
        getNewtonian(m_carreauYasuda.etaInf), getNewtonian(m_carreauYasuda.etaZero) + 1.0,
        [](Real low, Real high) { return high - low < 1.0e-13; }));
    const Real mean = getMeanVelocity(m_pressureGradient);
    for (Real& velocity : u)
      velocity /= mean;

    if (isRoot())
      Alert::Info() << "[inflow] developed flow of Carreau and Yasuda: dp/dx="
                    << m_pressureGradient << " Pa/m  largest velocity=" << u.front()
                    << " Ubar  shear rate of the wall=" << shear.back() << " 1/s"
                    << Alert::Raise;
    m_inflow.setMeanProfile(std::move(r), std::move(u));
  }

  Math::SpatialVector<Real> ArterialLesionAxiViscousLogImplicit::getInletConformation(
    Real r) const
  {
    if (!m_isInletDeveloped)
      return Math::SpatialVector<Real>{{0.0, 0.0, 0.0}};
    const Real D = m_cfg.diameter;
    const Real shear = m_isShearThinning
      ? -getShearRate(0.5 * m_pressureGradient * std::abs(r))
      : -16.0 * m_meanVelocity * r / (D * D);
    // c_xr = lambda g/f, c_xx = 1 + 2 c_xr^2, c_rr = 1.
    const Real c = m_model.lambda * shear / getSteadyPTTFactor(std::abs(shear));
    Eigen::Matrix2d conformation;
    conformation << 1.0 + 2.0 * c * c, c, c, 1.0;
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eigen(conformation);
    return pack(eigen.eigenvectors() *
      eigen.eigenvalues().array().log().matrix().asDiagonal() *
      eigen.eigenvectors().transpose());
  }

  void ArterialLesionAxiViscousLogImplicit::setupFlow()
  {
    if (!m_hasPolymer)
    {
      addFlow(m_newtonianFlow);
      m_wallShear.setStress(getSolventViscosity(m_uOld));
      return;
    }
    addFlow(m_flow);
    if (m_cfg.inletConformation)
    {
      const auto conformation =
        VectorFunction(size_t(3), [this](const Point& p) -> Math::SpatialVector<Real> {
          return getInletConformation(p.getPhysicalCoordinates()(1));
        });
      m_flow += DirichletBC(m_psi, conformation).on(m_cfg.labels.inlet);
      m_flow += DirichletBC(m_psiT, RealFunction(0.0)).on(m_cfg.labels.inlet);
    }
    m_psiT.setName("logConformationTheta");
    m_xdmf.add("logConformation", m_psi.getSolution());
    m_xdmf.add("logConformationTheta", m_psiT.getSolution());
    m_xdmf.add("elasticStress", m_sigma);
    m_xdmf.add("elasticStressTheta", m_sigmaT);
    // m_uOld holds the velocity of the step when the stress is computed.
    m_wallShear.setStress(getSolventViscosity(m_uOld), m_sigma);
  }

  template <class ProblemType>
  void ArterialLesionAxiViscousLogImplicit::addFlow(ProblemType& flow)
  {
    constexpr bool HasPolymer = std::is_same_v<ProblemType, FlowProblemType>;
    const Real rho = m_cfg.rho;
    const Real dtM = getMassStep();
    const auto normal = BoundaryNormal(m_mesh);
    const auto& r = m_radius;
    const auto invR = inverseRadius();
    const auto eta = getSolventViscosity(m_uAdv);

    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    const auto ur = Component(m_u, 1);
    const auto vr = Component(m_v, 1);
    const auto divU = Div(m_u) + invR * ur;
    const auto divV = Div(m_v) + invR * vr;
    const auto convU = Mult(Jacobian(m_u), m_uAdv);
    // The streamline of the subscales is that of u^n, also with BDF2.
    const auto streamU = Mult(Jacobian(m_u), m_uOld);
    const auto streamV = Mult(Jacobian(m_v), m_uOld);

    // Momentum. In the skew-symmetric term, r div u = r div_P u + u_r.
    flow += (rho / dtM) * Integral(r * m_u, m_v);
    flow -= (rho / dtM) * Integral(r * m_uHistory, m_v);
    flow += rho * Integral(r * convU, m_v);
    flow +=
      0.5 * rho * Integral((r * Div(m_uAdv) + Dot(m_uAdv, unit(1))) * Dot(m_u, m_v));
    flow += 2.0 * Integral(r * (eta * symU), symV);
    flow += 2.0 * Integral((eta * invR) * ur, vr);
    if constexpr (HasPolymer)
      addStress();
    flow -= Integral(r * m_p, Div(m_v));
    flow -= Integral(m_p, vr);

    // Continuity.
    flow += Integral(r * Div(m_u), m_q);
    flow += Integral(ur, m_q);
    flow += m_cfg.pressurePenalty * Integral(r * m_p, m_q);

    // S1, the momentum, and S2, the continuity.
    const SubscaleFunction subscale(m_subscale, 2);
    flow += rho * rho * Integral(r * (m_tauK * streamU), streamV);
    flow -= rho * rho *
      Integral(r * (m_tauK * (m_piConv.get() + (1.0 / m_dt) * subscale)), streamV);
    flow += m_cfg.pressureScale * Integral(r * (m_alphaP * Grad(m_p)), Grad(m_q));
    flow -=
      m_cfg.pressureScale * Integral(r * (Sqrt(m_alphaP) * m_piGradP.get()), Grad(m_q));
    flow += Integral(r * (m_alpha2 * divU), divV);
    flow -= Integral(r * (Sqrt(m_alpha2) * m_piDiv.get()), divV);
    if constexpr (HasPolymer)
      addConstitutiveEquation();

    const auto& [inlet, outlet, lesion, wall] = m_cfg.labels;
    flow += m_cfg.outletPressure * BoundaryIntegral(r * Dot(m_v, normal)).over(outlet);
    flow += BoundaryIntegral(r * (0.5 * rho * entering(m_uAdv, normal)) * Dot(m_u, m_v))
              .over(outlet);
    const RealFunction penalty(m_axisPenalty * m_viscosity / m_cfg.diameter);
    flow += BoundaryIntegral(penalty * Dot(Mult(voigtBasis(2), m_u), m_v)).over(Axis);
    flow += DirichletBC(m_u, getInletVelocity()).on(inlet);
    flow += DirichletBC(m_u, Zero(size_t(2))).on(m_wallSet);
  }

  void ArterialLesionAxiViscousLogImplicit::addStress()
  {
    const Real s = m_modulus;
    const auto law = getLaw();
    const auto& r = m_radius;
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    const auto vr = Component(m_v, 1);
    const auto I = MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));

    // Newton takes exp(psi) = exp(psi^k) + Dexp[psi - psi^k], and the same for psi_t.
    m_flow += s * Integral(r * law.dexp(m_psi), symV);
    m_flow += s * Integral(r * (law.exp() - law.dexp(m_psiIt)), symV);
    m_flow -= s * Integral(r * I, symV);
    const auto expT =
      law.scalarAt(LogHoop, [](const PlanarLogPoint& q) { return q.expT; });
    const auto knownT = law.scalarAt(
      LogHoop,
      [s](const PlanarLogPoint& q) { return s * (q.expT * (1.0 - q.psiT) - 1.0); },
      LawOrder);
    m_flow += s * Integral(expT * m_psiT, vr);
    m_flow += Integral(knownT, vr);
  }

  void ArterialLesionAxiViscousLogImplicit::addConstitutiveEquation()
  {
    const Real dtM = getMassStep();
    const Real s = m_modulus;
    const auto law = getLaw();
    const auto& r = m_radius;
    const auto X = tensor(m_chi);
    const auto divX = divergence(m_chi);
    const auto advectionX = advection(m_chi, m_uOld);
    const auto advectionChiT = Dot(m_uOld, Grad(m_chiT));

    // psi_P, linearised at (psi^k, u^k): the terms in psi, in u and the known ones.
    const auto dNdT =
      law.tensorAt(LogNewton, [](const PlanarLogPoint& q) { return q.JNT; });
    m_flow += Integral(
      r * ((1.0 / dtM) * tensor(m_psi) + law.jacobianN(m_psi) + advection(m_psi, m_uIt)),
      X);
    m_flow += Integral(r * (dNdT * m_psiT), X);
    m_flow += Integral(r * (advection(m_psiIt, m_u) + law.velocityMap(m_u)), X);
    m_flow += Integral(r *
        (law.N() - law.jacobianN(m_psiIt) - dNdT * m_psiTIt - law.velocityMap(m_uIt) -
          (1.0 / dtM) * tensor(m_psiHistory) - advection(m_psiIt, m_uIt)),
      X);

    // psi_t, times r: r (d_t psi_t + u . grad psi_t + g) + a u_r = 0.
    const auto a = law.scalarAt(LogHoop, [](const PlanarLogPoint& q) { return q.a; });
    const auto da = law.scalarAt(LogHoop, [](const PlanarLogPoint& q) { return q.da; });
    const auto g = law.scalarAt(LogNewton, [](const PlanarLogPoint& q) { return q.g; });
    const auto dgdT =
      law.scalarAt(LogNewton, [](const PlanarLogPoint& q) { return q.gT; });
    const auto dgdP = [&law](const auto& psi) {
      const auto component = [&law](size_t j) {
        return law.scalarAt(LogNewton, [j](const PlanarLogPoint& q) { return q.gP[j]; });
      };
      return component(0) * Component(psi, 0) + component(1) * Component(psi, 1) +
        component(2) * Component(psi, 2);
    };
    const auto radialIt = Dot(m_uIt, unit(1));
    m_flow += Integral(
      r * ((1.0 / dtM) * m_psiT + dgdT * m_psiT + Dot(m_uIt, Grad(m_psiT))), m_chiT);
    m_flow += Integral(da * radialIt * m_psiT, m_chiT);
    m_flow += Integral(r * dgdP(m_psi), m_chiT);
    m_flow += Integral(r * Dot(m_u, Grad(m_psiTIt)), m_chiT);
    m_flow += Integral(a * Component(m_u, 1), m_chiT);
    m_flow += Integral(r *
          (g - dgdT * m_psiTIt - dgdP(m_psiIt) - (1.0 / dtM) * m_psiTHistory -
            Dot(m_uIt, Grad(m_psiTIt))) -
        da * radialIt * m_psiTIt,
      m_chiT);

    // S1, the stress. The equation of psi is twice that of the stress, hence the factor.
    const Real stressDiv = 2.0 * m_cfg.stressDivScale;
    m_flow +=
      stressDiv * s * Integral(r * (m_alpha1 * law.divExpDerivative(m_psi)), divX);
    m_flow -= stressDiv * s * Integral(r * (m_alpha1 * law.divExpKnown()), divX);
    m_flow -= stressDiv * Integral(r * (Sqrt(m_alpha1) * m_piDivSigma.get()), divX);

    // S3, the strain and the advection of psi.
    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    m_flow += Integral(r * (m_alpha3 * symU), symV);
    m_flow -= Integral(r * (Sqrt(m_alpha3) * tensor(m_piEps.get())), symV);
    const Real weight = getAdvectionWeight();
    m_flow += weight * Integral(r * (m_alpha3 * advection(m_psi, m_uOld)), advectionX);
    m_flow -=
      weight * Integral(r * (Sqrt(m_alpha3) * tensor(m_piAdvPsi.get())), advectionX);
    m_flow +=
      weight * Integral(r * (m_alpha3 * Dot(m_uOld, Grad(m_psiT))), advectionChiT);
    m_flow -= weight * Integral(r * (Sqrt(m_alpha3) * m_piAdvPsiT.get()), advectionChiT);
  }

  bool ArterialLesionAxiViscousLogImplicit::solveFlow()
  {
    updateParameters();
    // The step starts from x^n, or with BDF2 from 2 x^n - x^{n-1}.
    m_uIt.setData(m_uAdv.getData());
    if (m_timeOrder == 2)
    {
      combine(2.0, m_pOld, -1.0, m_pOlder, m_pIt);
      // psi jumps in the first step if it is not zero at the inlet, and its
      // extrapolation in the second one would be a bad guess.
      if (m_step >= 2)
      {
        combine(2.0, m_psiOld, -1.0, m_psiOlder, m_psiIt);
        combine(2.0, m_psiTOld, -1.0, m_psiTOlder, m_psiTIt);
      }
      ++m_revision;
      projectSplitTerms(m_pIt, static_cast<unsigned>(m_extrapolated));
    }

    const bool converged = m_hasPolymer
      ? solveNewton(m_flow, m_flowKSP,
          {{&m_psi.getSolution().getData(), &m_psiIt.getData()},
            {&m_psiT.getSolution().getData(), &m_psiTIt.getData()}})
      : solveOnce(m_newtonianFlow, m_newtonianKSP);
    if (!converged)
      return false;
    if (!m_hasPolymer)
      m_uIt.setData(m_u.getSolution().getData());
    advanceSubscales();
    advanceHistory();
    if (m_hasPolymer)
      updateStress();
    return true;
  }

  void ArterialLesionAxiViscousLogImplicit::updateStress()
  {
    PlaneArtery::updateStress();
    m_psiT.getSolution().setData(m_psiTIt.getData());
    m_sigmaT.project(RealFunction([this](const Point& p) -> Real {
      return m_modulus * std::expm1(m_psiTIt.getValue(p));
    }));
    m_maxSigma =
      std::max({m_maxSigma, std::abs(m_sigmaT.max()), std::abs(m_sigmaT.min())});
  }

  void ArterialLesionAxiViscousLogImplicit::advanceSubscales()
  {
    m_subscale.advance(
      m_mesh, m_radius, Mult(Jacobian(m_uIt), m_uOld) - m_piConv.get(),
      [this](
        Index cell) { return m_cfg.rho * m_tauK[m_ch.getGlobalIndex({2, cell}, 0)]; },
      m_dt);
    m_piConv.project(m_radius, Mult(Jacobian(m_uIt), m_uIt), MassOrder);
    const auto extrapolated =
      m_timeOrder == 2 ? static_cast<unsigned>(m_extrapolated) : 0u;
    projectSplitTerms(m_p.getSolution(), ~extrapolated);
  }

  void ArterialLesionAxiViscousLogImplicit::projectSplitTerms(
    const ScalarGridFunctionType& pressure, unsigned terms)
  {
    const auto& r = m_radius;
    if (terms & SplitDivergence)
      m_piDiv.project(r,
        Sqrt(m_alpha2) * (Div(m_uIt) + inverseRadius() * Dot(m_uIt, unit(1))), MassOrder);
    if (terms & SplitPressure)
      m_piGradP.project(r, Sqrt(m_alphaP) * Grad(pressure), MassOrder);
    if (!m_hasPolymer)
      return;
    if (terms & SplitStress)
      m_piDivSigma.project(
        r, Sqrt(m_alpha1) * (m_modulus * getLaw().divExp(m_psiIt)), MassOrder);
    if (terms & SplitStrain)
      m_piEps.project(r,
        Sqrt(m_alpha3) * voigt(0.5 * (Jacobian(m_uIt) + Transpose(Jacobian(m_uIt)))),
        MassOrder);
    if (terms & SplitAdvection)
      m_piAdvPsi.project(r, Sqrt(m_alpha3) * Mult(Jacobian(m_psiIt), m_uOld), MassOrder);
    if (terms & SplitHoopAdvection)
      m_piAdvPsiT.project(r, Sqrt(m_alpha3) * Dot(m_uOld, Grad(m_psiTIt)), MassOrder);
  }

  void ArterialLesionAxiViscousLogImplicit::advanceHistory()
  {
    advanceHistory(m_uIt, m_uOld, m_uOlder, m_uHistory);
    if (m_timeOrder == 2)
      combine(2.0, m_uOld, -1.0, m_uOlder, m_uAdv);
    else
      m_uAdv.setData(m_uOld.getData());
    m_pOlder.setData(m_pOld.getData());
    m_pOld.setData(m_p.getSolution().getData());
    if (!m_hasPolymer)
      return;
    advanceHistory(m_psiIt, m_psiOld, m_psiOlder, m_psiHistory);
    advanceHistory(m_psiTIt, m_psiTOld, m_psiTOlder, m_psiTHistory);
  }
}

int main(int argc, char** argv)
{
  using Rodin::Examples::ViscoelasticFluids::ArterialLesionAxiViscousLogImplicit;
  return Copos::Run::runSolver<ArterialLesionAxiViscousLogImplicit>(argc, argv);
}
