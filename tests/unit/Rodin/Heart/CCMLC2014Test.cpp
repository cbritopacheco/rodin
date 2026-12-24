#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <type_traits>

#include "Rodin/Heart/CCMLC2014.h"
#include "Rodin/Heart/CCMLC2014/Numerics/DynamicSystem.h"

using namespace Rodin;

namespace
{
  using Model = Heart::CCMLC2014T<>;
  using PassiveLaw = Heart::CCMLC2014PassiveLaw<Real>;
  namespace CCMLC2014Vars = Heart::CCMLC2014::Model;

  Model::Input makeGenericCardiacInput()
  {
    Model::Input cardiacInput;

    cardiacInput.rho = 1.0e3;
    cardiacInput.R0 = 2.36e-2;
    cardiacInput.d0 = 1.42e-2;

    cardiacInput.Es = 3.0e5;
    cardiacInput.mu = 70.0;
    cardiacInput.eta = 70.0;
    cardiacInput.alpha = 3.0;
    cardiacInput.k0 = 1.0e5;
    cardiacInput.sigma0 = 5.0e5;

    cardiacInput.Rp = 8.0e6;
    cardiacInput.Cp = 5.0e-9;
    cardiacInput.Rd = 1.0e8;
    cardiacInput.Cd = 1.0e-8;

    cardiacInput.Kat = 8.0e-7;
    cardiacInput.Kp  = 5.0e-10;
    cardiacInput.Kar = 1.3e-5;

    cardiacInput.cavityCapacity = 5.0e-12;
    cardiacInput.localTolerance = 1e-12;
    cardiacInput.localMaxIterations = 50;
    cardiacInput.localDamping = 1.0;
    cardiacInput.absRegularization = 1e-14;

    cardiacInput.u = [](Real) { return 25.0; };
    cardiacInput.pAt = [](Real) { return 900.0; };
    cardiacInput.pSv = [](Real) { return 1000.0; };

    using PassiveEnergyType = std::decay_t<decltype(cardiacInput.passiveEnergy)>;
    typename PassiveEnergyType::Parameters passiveParameters;
    passiveParameters.mu1 = 0.0;
    passiveParameters.mu2 = 0.0;
    passiveParameters.C0 = 1.9e3;
    passiveParameters.C1 = 1.1e-1;
    passiveParameters.C2 = 1.9e3;
    passiveParameters.C3 = 1.1e-1;
    cardiacInput.passiveEnergy = PassiveEnergyType(passiveParameters);

    return cardiacInput;
  }

  Model::DenseVector makeCandidateState(Real scale = 1.0)
  {
    Model::DenseVector candidateState(CCMLC2014Vars::NumberOfVariables);
    candidateState.setZero();
    candidateState[CCMLC2014Vars::RadialDisplacement] = scale * 8e-5;
    candidateState[CCMLC2014Vars::RadialVelocity] = scale * 1.5e-3;
    candidateState[CCMLC2014Vars::VentricularPressure] = scale * 1.0e4;
    candidateState[CCMLC2014Vars::ArterialPressure] = scale * 9.0e3;
    candidateState[CCMLC2014Vars::DistalPressure] = scale * 8.0e3;
    candidateState[CCMLC2014Vars::FiberDeformation] = scale * 0.012;
    candidateState[CCMLC2014Vars::ActiveStiffness] = scale * 0.045;
    candidateState[CCMLC2014Vars::ActiveStress] = scale * 0.065;
    candidateState[CCMLC2014Vars::LoadDependentRelaxation] = 1.2;
    return candidateState;
  }

  Model::State makeCurrentState(Real scale = 1.0)
  {
    Model::State currentState;
    currentState.t = 0.1;
    currentState.y = scale * 7e-5;
    currentState.v = scale * 1.0e-3;
    currentState.pv = scale * 9.8e3;
    currentState.par = scale * 8.8e3;
    currentState.pd = scale * 7.9e3;
    currentState.ec = scale * 0.01;
    currentState.kc = scale * 0.04;
    currentState.tauc = scale * 0.06;
    currentState.gamma = std::sqrt(std::max<Real>(currentState.kc, 0.0));
    currentState.beta =
      (currentState.gamma > 0.0) ? currentState.tauc / currentState.gamma : 0.0;
    currentState.w = 1.0;
    return currentState;
  }

  Model::State makePreviousState(const Model::State& currentState, Real scale = 1.0)
  {
    Model::State previousState = currentState;
    previousState.t = currentState.t - 1e-3;
    previousState.y = scale * 6e-5;
    previousState.v = scale * 8e-4;
    previousState.ec = scale * 0.009;
    previousState.kc = scale * 0.05;
    previousState.tauc = scale * 0.07;
    previousState.gamma = std::sqrt(std::max<Real>(previousState.kc, 0.0));
    previousState.beta =
      (previousState.gamma > 0.0) ? previousState.tauc / previousState.gamma : 0.0;
    previousState.w = 0.98;
    return previousState;
  }

  Real examplePeriodicActivation(Real t)
  {
    const Real T = 0.85;
    const Real tau = t - T * std::floor(t / T);

    if (tau < 0.13)
      return 0.0;
    if (tau < 0.141)
      return 35.0 * ((tau - 0.13) / 0.011);
    if (tau < 0.281)
      return 35.0;
    if (tau < 0.361)
      return 35.0 - 55.0 * ((tau - 0.281) / 0.08);
    if (tau < 0.45)
      return -20.0;
    return 0.0;
  }

  Real exampleLoadDependentRelaxationM0(Real ec)
  {
    const Real lowEc = 0.0;
    const Real highEc = 2.0;
    const Real lowValue = 1.6;
    const Real highValue = 1.0;

    if (ec <= lowEc)
      return lowValue;
    if (ec >= highEc)
      return highValue;

    const Real s = (ec - lowEc) / (highEc - lowEc);
    return (1.0 - s) * lowValue + s * highValue;
  }

  Real exampleLoadDependentRelaxationDM0(Real ec)
  {
    const Real lowEc = 0.0;
    const Real highEc = 2.0;
    const Real lowValue = 1.6;
    const Real highValue = 1.0;

    if (ec <= lowEc || ec >= highEc)
      return 0.0;
    return (highValue - lowValue) / (highEc - lowEc);
  }

  Real exampleAtrialPressure(Real t)
  {
    const Real T = 0.85;
    const Real tau = t - T * std::floor(t / T);

    const Real minValue = 500.0;
    const Real maxValue = 1000.0;
    const Real secondThreshold = 1250.0;

    const Real t1 = 0.02;
    const Real t2 = 0.15;
    const Real t3 = 0.17;
    const Real t4 = 0.56;
    const Real t5 = 0.62;
    const Real t6 = 0.85;

    Real alpha = 0.0;
    Real value = minValue;

    if (tau < t1)
    {
      alpha = -(tau - t1) / t1;
      value = alpha * minValue + (1.0 - alpha) * maxValue;
    }
    else if (tau < t2)
    {
      value = maxValue;
    }
    else if (tau < t3)
    {
      alpha = -(tau - t3) / (t3 - t2);
      value = alpha * maxValue + (1.0 - alpha) * minValue;
    }
    else if (tau < t4)
    {
      alpha = -(tau - t4) / (t4 - t3);
      value = alpha * minValue + (1.0 - alpha) * secondThreshold;
    }
    else if (tau < t5)
    {
      value = secondThreshold;
    }
    else if (tau < t6)
    {
      alpha = -(tau - t6) / (t6 - t5);
      value = alpha * secondThreshold + (1.0 - alpha) * minValue;
    }

    return value;
  }

  Model::Input makeExampleCardiacInput()
  {
    Model::Input cardiacInput;

    cardiacInput.rho = 1.0e3;
    cardiacInput.R0 = 2.36e-2;
    cardiacInput.d0 = 1.42e-2;

    cardiacInput.Es = 3.0e7;
    cardiacInput.mu = 70.0;
    cardiacInput.eta = 70.0;
    cardiacInput.alpha = 1.5;
    cardiacInput.alphaR = 0.12;
    cardiacInput.k0 = 1.0e5;
    cardiacInput.sigma0 = 1.24e5;

    cardiacInput.Rp = 8.0e6;
    cardiacInput.Cp = 2.5e-9;
    cardiacInput.Rd = 1.0e8;
    cardiacInput.Cd = 1.0e-8;

    cardiacInput.mu_0 = 0.04868;
    cardiacInput.mu_Inf = 0.003605;
    cardiacInput.lambda = 3.39;
    cardiacInput.n = 0.198;
    cardiacInput.yasuda = 1.235;
    cardiacInput.proximalRadius = 0.015;
    cardiacInput.proximalLength = 0.4;
    cardiacInput.distalRadius = 0.0007;
    cardiacInput.distalLength = 0.004;
    cardiacInput.windkesselRheology =
      Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda;

    cardiacInput.Kat = 9.0e-6;
    cardiacInput.Kp = 5.0e-10;
    cardiacInput.Kar = 1.3e-5;

    cardiacInput.cavityCapacity = 5.0e-12;
    cardiacInput.localTolerance = 1e-12;
    cardiacInput.localMaxIterations = 50;
    cardiacInput.localDamping = 1.0;
    cardiacInput.absRegularization = 1e-14;

    cardiacInput.initFibDef = 0.0;
    cardiacInput.initActiveStiffness = 0.0;
    cardiacInput.initActiveStress = 0.0;

    cardiacInput.pSv = [](Real) { return 1.0e3; };
    cardiacInput.pAt = exampleAtrialPressure;
    cardiacInput.u = examplePeriodicActivation;
    cardiacInput.m0 = exampleLoadDependentRelaxationM0;
    cardiacInput.dm0 = exampleLoadDependentRelaxationDM0;

    using PassiveEnergyType = std::decay_t<decltype(cardiacInput.passiveEnergy)>;
    typename PassiveEnergyType::Parameters passiveParameters;
    passiveParameters.mu1 = 0.0;
    passiveParameters.mu2 = 0.0;
    passiveParameters.C0 = 1.9e3;
    passiveParameters.C1 = 1.1e-1;
    passiveParameters.C2 = 1.9e3;
    passiveParameters.C3 = 1.1e-1;
    cardiacInput.passiveEnergy = PassiveEnergyType(passiveParameters);

    return cardiacInput;
  }

  Model::State makeExampleInitialState(const Model::Input& cardiacInput)
  {
    Model::State initialState;
    initialState.t = 0.0;
    initialState.y = 0.0;
    initialState.v = 0.0;
    initialState.pv = cardiacInput.pAt(0.0) - 100.0;
    initialState.par = 11000.0;
    initialState.pd = 10000.0;
    initialState.ec = cardiacInput.initFibDef;
    initialState.gamma = std::sqrt(std::max<Real>(cardiacInput.initActiveStiffness, 0.0));
    initialState.beta = (initialState.gamma > 0.0)
      ? (cardiacInput.initActiveStress / initialState.gamma)
      : 0.0;
    initialState.kc = initialState.gamma * initialState.gamma;
    initialState.tauc = initialState.gamma * initialState.beta;
    initialState.w = cardiacInput.m0(initialState.ec);
    return initialState;
  }

  /**
   * @brief Computes Jacobian agreement error against a central finite-difference approximation.
   *
   * Builds the analytical dynamic-system Jacobian at the provided evaluation state and
   * compares it to a central finite-difference Jacobian assembled by perturbing each unknown
   * by @p relativePerturbation * max(1, |x_j|).
   *
   * @param[in] cardiacInput Model input parameters.
   * @param[in] candidateState Candidate nonlinear state vector at which to evaluate.
   * @param[in] currentState Current model state.
   * @param[in] previousState Previous model state.
   * @param[in] dt Time step used for Jacobian/residual assembly.
   * @param[in] relativePerturbation Relative perturbation factor for finite differences.
   * @returns Relative matrix error
   * @f$ \|J_{analytic} - J_{fd}\| / \max(\|J_{fd}\|, 10^{-14}) @f$.
   */
  Real computeDynamicJacobianRelativeError(
      const Model::Input& cardiacInput,
      const Model::DenseVector& candidateState,
      const Model::State& currentState,
      const Model::State& previousState,
      Real dt,
      Real relativePerturbation)
  {
    using InputType = Model::Input;
    Heart::CCMLC2014::Numerics::DynamicSystem<PassiveLaw, InputType>
        dynamicSystem(cardiacInput);
    const Real nextTime = currentState.t + dt;

    Model::EvalData evaluationData;
    dynamicSystem.buildEvalData(
        candidateState, currentState, previousState, nextTime, dt, evaluationData);

    Model::DenseMatrix analyticalJacobian;
    dynamicSystem.evaluateJacobian(evaluationData, analyticalJacobian, dt);

    Model::DenseMatrix finiteDifferenceJacobian(
        CCMLC2014Vars::NumberOfVariables, CCMLC2014Vars::NumberOfVariables);
    finiteDifferenceJacobian.setZero();

    for (Index j = 0; j < CCMLC2014Vars::NumberOfVariables; ++j)
    {
      const Real perturbation =
        relativePerturbation * std::max<Real>(1.0, std::abs(candidateState[j]));
      auto statePlus = candidateState;
      auto stateMinus = candidateState;
      statePlus[j] += perturbation;
      stateMinus[j] -= perturbation;

      Model::EvalData evaluationDataPlus;
      Model::EvalData evaluationDataMinus;
      dynamicSystem.buildEvalData(
          statePlus, currentState, previousState, nextTime, dt, evaluationDataPlus);
      dynamicSystem.buildEvalData(
          stateMinus, currentState, previousState, nextTime, dt, evaluationDataMinus);

      Model::DenseVector residualPlus;
      Model::DenseVector residualMinus;
      dynamicSystem.evaluateResidual(evaluationDataPlus, residualPlus);
      dynamicSystem.evaluateResidual(evaluationDataMinus, residualMinus);
      finiteDifferenceJacobian.col(j) =
        (residualPlus - residualMinus) / (2.0 * perturbation);
    }

    return (analyticalJacobian - finiteDifferenceJacobian).norm()
      / std::max<Real>(finiteDifferenceJacobian.norm(), 1e-14);
  }
}

/// @brief Verifies initialize uses input active defaults when initial active state is zero for CCMLC 2014 test by checking tolerance-based numerical results.
TEST(CCMLC2014Test, InitializeUsesInputActiveDefaultsWhenInitialActiveStateIsZero)
{
  auto cardiacInput = makeGenericCardiacInput();
  cardiacInput.initFibDef = 0.12;
  cardiacInput.initActiveStiffness = 0.25;
  cardiacInput.initActiveStress = 0.5;

  Model model(cardiacInput);

  Model::State initial;
  initial.t = 0.0;
  model.initialize(initial);

  const auto& state = model.getState();
  EXPECT_NEAR(state.ec, 0.12, 1e-14);
  EXPECT_NEAR(state.gamma, 0.5, 1e-14);
  EXPECT_NEAR(state.beta, 1.0, 1e-14);
  EXPECT_NEAR(state.kc, 0.25, 1e-14);
  EXPECT_NEAR(state.tauc, 0.5, 1e-14);
}

/// @brief Verifies initialize uses provided gamma and beta for CCMLC 2014 test by checking tolerance-based numerical results.
TEST(CCMLC2014Test, InitializeUsesProvidedGammaAndBeta)
{
  auto cardiacInput = makeGenericCardiacInput();

  Model model(cardiacInput);

  Model::State initial;
  initial.t = 0.0;
  initial.ec = 0.03;
  initial.gamma = 0.4;
  initial.beta = 0.2;
  initial.kc = 1.0;
  initial.tauc = 1.0;
  model.initialize(initial);

  const auto& state = model.getState();
  EXPECT_NEAR(state.ec, 0.03, 1e-14);
  EXPECT_NEAR(state.gamma, 0.4, 1e-14);
  EXPECT_NEAR(state.beta, 0.2, 1e-14);
  EXPECT_NEAR(state.kc, 0.16, 1e-14);
  EXPECT_NEAR(state.tauc, 0.08, 1e-14);
}

/// @brief Verifies initialize uses relaxation target when initial W is zero for CCMLC 2014 test by checking tolerance-based numerical results.
TEST(CCMLC2014Test, InitializeUsesRelaxationTargetWhenInitialWIsZero)
{
  auto cardiacInput = makeGenericCardiacInput();
  cardiacInput.m0 = [](Real) { return 1.4; };

  Model model(cardiacInput);

  Model::State initial;
  initial.t = 0.0;
  initial.ec = 0.2;
  initial.w = 0.0;
  model.initialize(initial);

  const auto& state = model.getState();
  EXPECT_NEAR(state.ec, 0.2, 1e-14);
  EXPECT_NEAR(state.w, 1.4, 1e-14);
}

/// @brief Verifies step converges and advances time for CCMLC 2014 test by checking tolerance-based numerical results, true predicates.
TEST(CCMLC2014Test, StepConvergesAndAdvancesTime)
{
  auto cardiacInput = makeGenericCardiacInput();
  cardiacInput.initFibDef = 0.0;
  cardiacInput.initActiveStiffness = 0.0;
  cardiacInput.initActiveStress = 0.0;

  Model model(cardiacInput);
  model.setMaxIterations(200)
       .setAbsoluteTolerance(1e-8)
       .setRelativeTolerance(1e-8)
       .setStepTolerance(1e-10)
       .setDampingFactor(1.0);

  Model::State initial;
  initial.t = 0.0;
  initial.y = 0.0;
  initial.v = 0.0;
  initial.pv = cardiacInput.pAt(0.0) - 100.0;
  initial.par = 11000.0;
  initial.pd = 10000.0;
  model.initialize(initial);

  const Real dt = 1e-3;
  const auto report = model.step(dt);
  EXPECT_TRUE(report.converged);
  EXPECT_NEAR(model.getState().t, dt, 1e-14);
}

/// @brief Verifies example setup completes three cycles with physical state for CCMLC 2014 test by checking tolerance-based numerical results, true predicates.
TEST(CCMLC2014Test, ExampleSetupCompletesThreeCyclesWithPhysicalState)
{
  auto cardiacInput = makeExampleCardiacInput();
  Model model(cardiacInput);
  model.setMaxIterations(200)
    .setAbsoluteTolerance(1e-8)
    .setRelativeTolerance(1e-8)
    .setStepTolerance(1e-10)
    .setDampingFactor(1.0);

  model.initialize(makeExampleInitialState(cardiacInput));

  const Real dt = 1e-3;
  const int nsteps = 3 * static_cast<int>(0.85 / dt);
  Real maxFinalResidual = 0.0;
  size_t maxIterations = 0;

  for (int step = 0; step < nsteps; ++step)
  {
    const auto report = model.step(dt);
    ASSERT_TRUE(report.converged)
      << "Example setup failed at step " << step << ", t = " << model.getState().t
      << ", residual = " << report.finalResidual;
    maxFinalResidual = std::max(maxFinalResidual, report.finalResidual);
    maxIterations = std::max(maxIterations, report.iterations);
  }

  const auto& state = model.getState();
  EXPECT_NEAR(state.t, nsteps * dt, 1e-12);
  EXPECT_TRUE(std::isfinite(state.y));
  EXPECT_TRUE(std::isfinite(state.v));
  EXPECT_TRUE(std::isfinite(state.pv));
  EXPECT_TRUE(std::isfinite(state.par));
  EXPECT_TRUE(std::isfinite(state.pd));
  EXPECT_TRUE(std::isfinite(state.ec));
  EXPECT_TRUE(std::isfinite(state.kc));
  EXPECT_TRUE(std::isfinite(state.tauc));
  EXPECT_TRUE(std::isfinite(state.w));
  EXPECT_GT(state.kc, 0.0);
  EXPECT_GT(state.w, 0.0);
  EXPECT_LT(maxFinalResidual, 5e-2);
  EXPECT_LT(maxIterations, 20u);
}

/// @brief Verifies example setup evolves windkessel and relaxation states for CCMLC 2014 test by checking true predicates.
TEST(CCMLC2014Test, ExampleSetupEvolvesWindkesselAndRelaxationStates)
{
  auto cardiacInput = makeExampleCardiacInput();
  Model model(cardiacInput);
  model.setMaxIterations(200)
    .setAbsoluteTolerance(1e-8)
    .setRelativeTolerance(1e-8)
    .setStepTolerance(1e-10)
    .setDampingFactor(1.0);

  const auto initialState = makeExampleInitialState(cardiacInput);
  model.initialize(initialState);

  const Real dt = 1e-3;
  const int nsteps = static_cast<int>(0.85 / dt);

  Real minPar = initialState.par;
  Real maxPar = initialState.par;
  Real minPd = initialState.pd;
  Real maxPd = initialState.pd;
  Real minW = initialState.w;
  Real maxW = initialState.w;
  Real maxActiveStress = initialState.tauc;

  for (int step = 0; step < nsteps; ++step)
  {
    const auto report = model.step(dt);
    ASSERT_TRUE(report.converged) << "Failed at step " << step;

    const auto& state = model.getState();
    minPar = std::min(minPar, state.par);
    maxPar = std::max(maxPar, state.par);
    minPd = std::min(minPd, state.pd);
    maxPd = std::max(maxPd, state.pd);
    minW = std::min(minW, state.w);
    maxW = std::max(maxW, state.w);
    maxActiveStress = std::max(maxActiveStress, state.tauc);
  }

  EXPECT_GT(maxPar - minPar, 100.0);
  EXPECT_GT(maxPd - minPd, 100.0);
  EXPECT_GT(maxW - minW, 1e-2);
  EXPECT_GT(maxActiveStress, 100.0);
}

/// @brief Verifies non newtonian example trajectory differs from newtonian for CCMLC 2014 test by checking true predicates.
TEST(CCMLC2014Test, NonNewtonianExampleTrajectoryDiffersFromNewtonian)
{
  auto nonNewtonianInput = makeExampleCardiacInput();
  auto newtonianInput = nonNewtonianInput;
  newtonianInput.windkesselRheology =
    Heart::CCMLC2014::Model::WindkesselRheology::Newtonian;

  Model nonNewtonianModel(nonNewtonianInput);
  nonNewtonianModel.setMaxIterations(200)
    .setAbsoluteTolerance(1e-8)
    .setRelativeTolerance(1e-8)
    .setStepTolerance(1e-10)
    .setDampingFactor(1.0);
  nonNewtonianModel.initialize(makeExampleInitialState(nonNewtonianInput));

  Model newtonianModel(newtonianInput);
  newtonianModel.setMaxIterations(200)
    .setAbsoluteTolerance(1e-8)
    .setRelativeTolerance(1e-8)
    .setStepTolerance(1e-10)
    .setDampingFactor(1.0);
  newtonianModel.initialize(makeExampleInitialState(newtonianInput));

  const Real dt = 1e-3;
  const int nsteps = static_cast<int>(0.85 / dt);
  for (int step = 0; step < nsteps; ++step)
  {
    const auto nonNewtonianReport = nonNewtonianModel.step(dt);
    const auto newtonianReport = newtonianModel.step(dt);
    ASSERT_TRUE(nonNewtonianReport.converged) << "Non-Newtonian failed at step " << step;
    ASSERT_TRUE(newtonianReport.converged) << "Newtonian failed at step " << step;
  }

  EXPECT_GT(
    std::abs(nonNewtonianModel.getState().par - newtonianModel.getState().par), 10.0);
  EXPECT_GT(
    std::abs(nonNewtonianModel.getState().pd - newtonianModel.getState().pd), 10.0);
}

/// @brief Verifies load dependent relaxation accelerates negative activation decay for CCMLC 2014 test.
TEST(CCMLC2014Test, LoadDependentRelaxationAcceleratesNegativeActivationDecay)
{
  auto baseInput = makeGenericCardiacInput();
  baseInput.u = [](Real) { return -20.0; };
  baseInput.m0 = [](Real) { return 1.0; };
  baseInput.alphaR = 0.12;

  auto relaxedInput = baseInput;
  relaxedInput.m0 = [](Real) { return 1.6; };

  const Real dt = 1e-3;
  Model::DenseVector baseCandidateState = makeCandidateState();
  baseCandidateState[CCMLC2014Vars::LoadDependentRelaxation] = 1.0;

  Model::DenseVector relaxedCandidateState = baseCandidateState;
  relaxedCandidateState[CCMLC2014Vars::LoadDependentRelaxation] =
    (1.0 + (dt / relaxedInput.alphaR) * 1.6) / (1.0 + dt / relaxedInput.alphaR);

  Model::State currentState = makeCurrentState();
  currentState.w = 1.0;
  Model::State previousState = makePreviousState(currentState);
  previousState.w = 1.0;

  using InputType = Model::Input;
  Heart::CCMLC2014::Numerics::DynamicSystem<PassiveLaw, InputType> baseSystem(baseInput);
  Heart::CCMLC2014::Numerics::DynamicSystem<PassiveLaw, InputType> relaxedSystem(
    relaxedInput);

  Model::EvalData baseData;
  Model::EvalData relaxedData;
  baseSystem.buildEvalData(
    baseCandidateState, currentState, previousState, currentState.t + dt, dt, baseData);
  relaxedSystem.buildEvalData(relaxedCandidateState, currentState, previousState,
    currentState.t + dt, dt, relaxedData);

  Model::DenseVector baseResidual;
  Model::DenseVector relaxedResidual;
  baseSystem.evaluateResidual(baseData, baseResidual);
  relaxedSystem.evaluateResidual(relaxedData, relaxedResidual);

  EXPECT_GT(relaxedData.active.wCurrent, baseData.active.wCurrent);
  EXPECT_GT(relaxedData.active.relaxationDrive, baseData.active.relaxationDrive);
  EXPECT_GT(relaxedResidual[CCMLC2014Vars::ActiveStiffness],
    baseResidual[CCMLC2014Vars::ActiveStiffness]);
}

/// @brief Verifies dynamic jacobian matches finite difference for CCMLC 2014 test.
TEST(CCMLC2014Test, DynamicJacobianMatchesFiniteDifference)
{
  auto cardiacInput = makeGenericCardiacInput();

  Model::DenseVector candidateState = makeCandidateState();
  Model::State currentState = makeCurrentState();
  Model::State previousState = makePreviousState(currentState);

  const Real dt = 1e-3;
  const Real relativeError = computeDynamicJacobianRelativeError(
      cardiacInput, candidateState, currentState, previousState, dt, 1e-7);
  EXPECT_LT(relativeError, 1e-3);
}

/// @brief Verifies windkessel residual and jacobian use branch flows and BDF 2 for CCMLC 2014 test by checking tolerance-based numerical results.
TEST(CCMLC2014Test, WindkesselResidualAndJacobianUseBranchFlowsAndBDF2)
{
  auto cardiacInput = makeGenericCardiacInput();

  Model::DenseVector candidateState = makeCandidateState();
  candidateState[CCMLC2014Vars::VentricularPressure] = 1.3e4;
  candidateState[CCMLC2014Vars::ArterialPressure] = 9.0e3;
  candidateState[CCMLC2014Vars::DistalPressure] = 8.0e3;

  Model::State currentState = makeCurrentState();
  currentState.par = 8.8e3;
  currentState.pd = 7.9e3;

  Model::State previousState = makePreviousState(currentState);
  previousState.par = 8.7e3;
  previousState.pd = 7.8e3;

  using InputType = Model::Input;
  Heart::CCMLC2014::Numerics::DynamicSystem<PassiveLaw, InputType> dynamicSystem(
    cardiacInput);

  const Real dt = 1e-3;
  const Real nextTime = currentState.t + dt;

  Model::EvalData evaluationData;
  dynamicSystem.buildEvalData(
    candidateState, currentState, previousState, nextTime, dt, evaluationData);

  Model::DenseVector residual;
  dynamicSystem.evaluateResidual(evaluationData, residual);

  Model::DenseMatrix jacobian;
  dynamicSystem.evaluateJacobian(evaluationData, jacobian, dt);

  const Real a0 = 1.5 / dt;
  const Real parDot = a0 * candidateState[CCMLC2014Vars::ArterialPressure] -
    2.0 / dt * currentState.par + 0.5 / dt * previousState.par;
  const Real pdDot = a0 * candidateState[CCMLC2014Vars::DistalPressure] -
    2.0 / dt * currentState.pd + 0.5 / dt * previousState.pd;

  const Real expectedOutflow = cardiacInput.Kar *
    (candidateState[CCMLC2014Vars::VentricularPressure] -
      candidateState[CCMLC2014Vars::ArterialPressure]);
  const Real expectedProximalFlow = (candidateState[CCMLC2014Vars::ArterialPressure] -
                                      candidateState[CCMLC2014Vars::DistalPressure]) /
      cardiacInput.Rp -
    expectedOutflow;
  const Real expectedDistalFlow = (candidateState[CCMLC2014Vars::DistalPressure] -
                                    candidateState[CCMLC2014Vars::ArterialPressure]) /
      cardiacInput.Rp -
    (cardiacInput.pSv(nextTime) - candidateState[CCMLC2014Vars::DistalPressure]) /
      cardiacInput.Rd;

  EXPECT_NEAR(residual[CCMLC2014Vars::ArterialPressure],
    cardiacInput.Cp * parDot + expectedProximalFlow, 1e-13);
  EXPECT_NEAR(residual[CCMLC2014Vars::DistalPressure],
    cardiacInput.Cd * pdDot + expectedDistalFlow, 1e-13);

  EXPECT_NEAR(
    jacobian(CCMLC2014Vars::ArterialPressure, CCMLC2014Vars::VentricularPressure),
    -cardiacInput.Kar, 1e-14);
  EXPECT_NEAR(jacobian(CCMLC2014Vars::ArterialPressure, CCMLC2014Vars::ArterialPressure),
    cardiacInput.Cp * a0 + 1.0 / cardiacInput.Rp + cardiacInput.Kar, 1e-14);
  EXPECT_NEAR(jacobian(CCMLC2014Vars::ArterialPressure, CCMLC2014Vars::DistalPressure),
    -1.0 / cardiacInput.Rp, 1e-14);
  EXPECT_NEAR(jacobian(CCMLC2014Vars::DistalPressure, CCMLC2014Vars::ArterialPressure),
    -1.0 / cardiacInput.Rp, 1e-14);
  EXPECT_NEAR(jacobian(CCMLC2014Vars::DistalPressure, CCMLC2014Vars::DistalPressure),
    cardiacInput.Cd * a0 + 1.0 / cardiacInput.Rp + 1.0 / cardiacInput.Rd, 1e-14);
}

/// @brief Verifies non newtonian windkessel path produces finite consistent jacobian for CCMLC 2014 test by checking true predicates.
TEST(CCMLC2014Test, NonNewtonianWindkesselPathProducesFiniteConsistentJacobian)
{
  auto cardiacInput = makeGenericCardiacInput();
  cardiacInput.windkesselRheology =
    Heart::CCMLC2014::Model::WindkesselRheology::CarreauYasuda;
  cardiacInput.proximalRadius = 0.015;
  cardiacInput.proximalLength = 0.4;
  cardiacInput.distalRadius = 0.0007;
  cardiacInput.distalLength = 0.004;
  cardiacInput.mu_0 = 0.04868;
  cardiacInput.mu_Inf = 0.003605;
  cardiacInput.lambda = 3.39;
  cardiacInput.n = 0.198;
  cardiacInput.yasuda = 1.235;

  Model::DenseVector candidateState = makeCandidateState();
  candidateState[CCMLC2014Vars::VentricularPressure] = 1.3e4;
  candidateState[CCMLC2014Vars::ArterialPressure] = 9.0e3;
  candidateState[CCMLC2014Vars::DistalPressure] = 8.0e3;

  Model::State currentState = makeCurrentState();
  Model::State previousState = makePreviousState(currentState);

  const Real relativeError = computeDynamicJacobianRelativeError(
    cardiacInput, candidateState, currentState, previousState, 1e-3, 1e-7);
  EXPECT_TRUE(std::isfinite(relativeError));
  EXPECT_LT(relativeError, 3e-3);
}

/// @brief Verifies dynamic jacobian matches finite difference across perturbation scales for CCMLC 2014 test.
TEST(CCMLC2014Test, DynamicJacobianMatchesFiniteDifferenceAcrossPerturbationScales)
{
  auto cardiacInput = makeGenericCardiacInput();

  Model::DenseVector candidateState = makeCandidateState();
  Model::State currentState = makeCurrentState();
  Model::State previousState = makePreviousState(currentState);

  const Real dt = 1e-3;
  const std::array<Real, 3> perturbations{{1e-6, 1e-7, 1e-8}};
  for (const Real relativePerturbation : perturbations)
  {
    const Real relativeError = computeDynamicJacobianRelativeError(
        cardiacInput,
        candidateState,
        currentState,
        previousState,
        dt,
        relativePerturbation);
    EXPECT_LT(relativeError, 2e-3);
  }
}

/// @brief Verifies dynamic jacobian matches finite difference across data scales for CCMLC 2014 test.
TEST(CCMLC2014Test, DynamicJacobianMatchesFiniteDifferenceAcrossDataScales)
{
  auto cardiacInput = makeGenericCardiacInput();

  const std::array<Real, 3> pressureScales{{0.2, 1.0, 5.0}};
  for (const Real pressureScale : pressureScales)
  {
    Model::DenseVector candidateState = makeCandidateState(pressureScale);
    Model::State currentState = makeCurrentState(pressureScale);
    Model::State previousState = makePreviousState(currentState, pressureScale);

    const Real relativeError = computeDynamicJacobianRelativeError(
        cardiacInput,
        candidateState,
        currentState,
        previousState,
        1e-3,
        1e-7);
    EXPECT_LT(relativeError, 3e-3);
  }
}

/// @brief Verifies the variable-step time coefficients are exact for quadratics, reduce to the uniform formula and start with backward Euler.
TEST(CCMLC2014Test, TimeCoefficientsAreConsistentOnVariableSteps)
{
  using Heart::CCMLC2014::Model::TimeScheme;
  using Heart::CCMLC2014::Numerics::getTimeCoefficients;
  using Heart::CCMLC2014::Numerics::timeDerivative;

  const auto q = [](Real t) { return 2.0 - 3.0 * t + 5.0 * t * t; };
  const auto dq = [](Real t) { return -3.0 + 10.0 * t; };
  const Real tnm1 = 0.3, tn = 0.4;
  for (const Real dt : {0.02, 0.05, 0.1, 0.15, 0.19})
  {
    const auto tc = getTimeCoefficients(TimeScheme::BDF2, tn, tnm1, dt);
    EXPECT_NEAR(timeDerivative(q(tn + dt), q(tn), q(tnm1), tc), dq(tn + dt), 1e-12)
      << "dt = " << dt;
  }

  const Real dt = tn - tnm1;
  const auto uniform = getTimeCoefficients(TimeScheme::BDF2, tn, tnm1, dt);
  EXPECT_NEAR(uniform.current * dt, 1.5, 1e-14);
  EXPECT_NEAR(uniform.previous * dt, -2.0, 1e-14);
  EXPECT_NEAR(uniform.previousPrevious * dt, 0.5, 1e-14);

  // Start-up, too large a step ratio, and the explicit choice.
  for (const auto& tc : {getTimeCoefficients(TimeScheme::BDF2, tn, tn, dt),
         getTimeCoefficients(TimeScheme::BDF2, tn, tnm1, 3.0 * dt),
         getTimeCoefficients(TimeScheme::BackwardEuler, tn, tnm1, dt)})
  {
    EXPECT_EQ(tc.previousPrevious, 0.0);
    EXPECT_EQ(tc.previous, -tc.current);
  }
}

/// @brief Verifies the trajectory stays second-order accurate when the time step changes.
TEST(CCMLC2014Test, VariableStepTrajectoryIsSecondOrder)
{
  // Smooth activation: a jump at t = 0 delays the asymptotic range.
  auto cardiacInput = makeGenericCardiacInput();
  cardiacInput.u = [](Real t) { return 25.0 * std::pow(std::sin(20.0 * t), 2); };
  const Real T = 0.08;
  const auto integrate = [&](Real dt, Real variation) {
    Model model(cardiacInput);
    Model::State initial;
    initial.pv = cardiacInput.pAt(0.0) - 100.0;
    initial.par = 11000.0;
    initial.pd = 10000.0;
    model.initialize(initial);
    const int pairs = static_cast<int>(std::lround(T / (2.0 * dt)));
    for (int i = 0; i < pairs; ++i)
    {
      EXPECT_TRUE(model.step(dt * (1.0 + variation)).converged);
      EXPECT_TRUE(model.step(dt * (1.0 - variation)).converged);
    }
    EXPECT_NEAR(model.getState().t, T, 1e-12);
    return model.getState();
  };

  // Reducing the step by 4 divides a second-order error by 16.
  const auto reference = integrate(2e-5, 0.0);
  const auto coarse = integrate(5e-4, 0.25);
  const auto fine = integrate(1.25e-4, 0.25);
  EXPECT_GT(std::abs(coarse.y - reference.y), 10.0 * std::abs(fine.y - reference.y));
  EXPECT_GT(std::abs(coarse.pv - reference.pv), 10.0 * std::abs(fine.pv - reference.pv));
}

/// @brief Verifies the stepper keeps its own copy of the input.
TEST(CCMLC2014Test, StepperOwnsItsInput)
{
  auto cardiacInput = makeGenericCardiacInput();
  Model reference(cardiacInput);
  Model modified(cardiacInput);
  Model::State initial;
  initial.par = 11000.0;
  initial.pd = 10000.0;
  reference.initialize(initial);
  modified.initialize(initial);

  EXPECT_TRUE(reference.step(1e-3).converged);
  cardiacInput.Cp *= 0.5;
  cardiacInput.pAt = [](Real) { return 5.0e3; };
  EXPECT_TRUE(modified.step(1e-3).converged);
  EXPECT_EQ(modified.getState().par, reference.getState().par);
  EXPECT_EQ(modified.getState().pv, reference.getState().pv);
}

namespace
{
  // Summary of the last simulated cycle.
  struct CycleSummary
  {
      Real strokeVolume = 0.0;
      Real endDiastolicVolume = 0.0;
      Real maxPv = -1e9;
      Real meanPar = 0.0;
  };

  CycleSummary summarizeCycle(const Model::Input& cardiacInput)
  {
    constexpr Real Period = 0.85;
    constexpr int StepsPerCycle = 425;
    constexpr int Cycles = 3;

    Model model(cardiacInput);
    model.setMaxIterations(200)
      .setAbsoluteTolerance(1e-8)
      .setRelativeTolerance(1e-8)
      .setStepTolerance(1e-10);
    model.initialize(makeExampleInitialState(cardiacInput));

    CycleSummary summary;
    Real minV = 1e9, maxV = 0.0;
    for (int step = 0; step < Cycles * StepsPerCycle; ++step)
    {
      const auto report = model.step(Period / StepsPerCycle);
      EXPECT_TRUE(report.converged) << "step " << step;
      if (!report.converged)
        break;
      if (step < (Cycles - 1) * StepsPerCycle)
        continue;
      const auto& s = model.getState();
      const Real V =
        4.0 / 3.0 * std::numbers::pi_v<Real> * std::pow(cardiacInput.R0 + s.y, 3);
      minV = std::min(minV, V);
      maxV = std::max(maxV, V);
      summary.maxPv = std::max(summary.maxPv, s.pv);
      summary.meanPar += s.par / StepsPerCycle;
    }
    summary.strokeVolume = maxV - minV;
    summary.endDiastolicVolume = maxV;
    return summary;
  }
}

/// @brief Verifies the direction of the response to each physiological parameter.
TEST(CCMLC2014Test, ParameterVariationsFollowPhysiology)
{
  const auto baseInput = makeExampleCardiacInput();
  const auto base = summarizeCycle(baseInput);
  const auto vary = [&](auto&& change) {
    auto cardiacInput = baseInput;
    change(cardiacInput);
    return summarizeCycle(cardiacInput);
  };

  // Aortic stenosis: afterload rises, ejection falls.
  const auto stenosis = vary([](auto& in) { in.Kar *= 0.005; });
  EXPECT_GT(stenosis.maxPv, base.maxPv);
  EXPECT_LT(stenosis.strokeVolume, base.strokeVolume);

  // Systemic resistance: pressure rises, ejection falls.
  const auto hypertension = vary([](auto& in) { in.distalLength *= 2.0; });
  EXPECT_GT(hypertension.meanPar, base.meanPar);
  EXPECT_LT(hypertension.strokeVolume, base.strokeVolume);

  // Contractility.
  const auto inotropy = vary([](auto& in) {
    in.k0 *= 1.5;
    in.sigma0 *= 1.5;
  });
  EXPECT_GT(inotropy.maxPv, base.maxPv);
  EXPECT_GT(inotropy.strokeVolume, base.strokeVolume);

  // Preload (Frank-Starling).
  const auto preload = vary(
    [](auto& in) { in.pAt = [](Real t) { return 1.5 * exampleAtrialPressure(t); }; });
  EXPECT_GT(preload.endDiastolicVolume, base.endDiastolicVolume);
  EXPECT_GT(preload.strokeVolume, base.strokeVolume);

  // Passive stiffness limits filling.
  const auto stiff = vary([](auto& in) {
    auto parameters = in.passiveEnergy.getParameters();
    parameters.C0 *= 2.0;
    parameters.C2 *= 2.0;
    in.passiveEnergy = std::decay_t<decltype(in.passiveEnergy)>(parameters);
  });
  EXPECT_LT(stiff.endDiastolicVolume, base.endDiastolicVolume);
}

/// @brief Verifies that every accepted step with the default tolerances satisfies the blood-volume balances.
TEST(CCMLC2014Test, DefaultTolerancesEnforceFlowBalances)
{
  const auto cardiacInput = makeExampleCardiacInput();
  Heart::CCMLC2014::Numerics::DynamicSystem<PassiveLaw, Model::Input> sys(cardiacInput);
  Model model(cardiacInput);
  model.initialize(makeExampleInitialState(cardiacInput));

  const Real dt = 1e-3;
  Real worst = 0.0;
  for (int step = 0; step < 1700; ++step)
  {
    const auto sn = model.getState();
    const auto snm1 = model.getHistory().nm1;
    ASSERT_TRUE(model.step(dt).converged) << "step " << step;

    Model::EvalData data;
    Model::DenseVector residual;
    sys.buildEvalData(model.getUnknowns(), sn, snm1, sn.t + dt, dt, data);
    sys.evaluateResidual(data, residual);
    worst = std::max({worst, std::abs(residual[CCMLC2014Vars::VentricularPressure]),
      std::abs(residual[CCMLC2014Vars::ArterialPressure]),
      std::abs(residual[CCMLC2014Vars::DistalPressure])});
  }
  // The aortic flow peaks near 1e-4 m^3/s.
  EXPECT_LT(worst, 1e-10);
}

/// @brief Verifies every scaled row of the Jacobian against central differences, for both time schemes.
TEST(CCMLC2014Test, EveryScaledJacobianRowMatchesFiniteDifference)
{
  auto cardiacInput = makeGenericCardiacInput();
  const auto x = makeCandidateState();
  const auto sn = makeCurrentState();
  const auto snm1 = makePreviousState(sn);
  const Real dt = 1e-3, t = sn.t + dt;

  // Reference magnitude of each unknown, in the order of the unknown vector.
  const std::array<Real, CCMLC2014Vars::NumberOfVariables> reference{{cardiacInput.R0,
    0.1, 1e4, 1e4, 1e4, 1.0, cardiacInput.k0, cardiacInput.sigma0, 1.0}};

  using CCMLC2014Vars::TimeScheme;
  for (const auto scheme : {TimeScheme::BackwardEuler, TimeScheme::BDF2})
  {
    cardiacInput.timeScheme = scheme;
    Heart::CCMLC2014::Numerics::DynamicSystem<PassiveLaw, Model::Input> sys(cardiacInput);
    const auto residual = [&](const Model::DenseVector& unknowns) {
      Model::EvalData data;
      Model::DenseVector r;
      sys.buildEvalData(unknowns, sn, snm1, t, dt, data);
      sys.evaluateResidual(data, r);
      return r;
    };

    Model::EvalData data;
    Model::DenseMatrix analytical;
    sys.buildEvalData(x, sn, snm1, t, dt, data);
    sys.evaluateJacobian(data, analytical, dt);
    Model::DenseMatrix differences(analytical.rows(), analytical.cols());

    // The rows have different units: each one is compared with its own largest
    // scaled entry, since a global norm only sees the active equations.
    constexpr Real RelativeStep = 1e-5;
    for (Index j = 0; j < CCMLC2014Vars::NumberOfVariables; ++j)
    {
      auto plus = x, minus = x;
      plus[j] += RelativeStep * reference[j];
      minus[j] -= RelativeStep * reference[j];
      differences.col(j) = (residual(plus) - residual(minus)) / (2.0 * RelativeStep);
      analytical.col(j) *= reference[j];
    }
    for (Index i = 0; i < CCMLC2014Vars::NumberOfVariables; ++i)
    {
      const Real scale = analytical.row(i).cwiseAbs().maxCoeff();
      ASSERT_GT(scale, 0.0);
      for (Index j = 0; j < CCMLC2014Vars::NumberOfVariables; ++j)
        EXPECT_NEAR(analytical(i, j) / scale, differences(i, j) / scale, 1e-6)
          << "row " << i << " col " << j;
    }
  }
}
