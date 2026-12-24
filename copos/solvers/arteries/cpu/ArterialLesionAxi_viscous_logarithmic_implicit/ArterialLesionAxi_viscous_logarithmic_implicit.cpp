/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file ArterialLesionAxi_viscous_logarithmic_implicit.cpp
 * @brief Driver for pulsatile sPTT/Oldroyd-B flow through an idealised
 *        stenosis or aneurysm of a pipe, axisymmetric, fully-implicit
 *        log-conformation; see the header.
 *
 * Run (from the build directory):
 *   mpirun -n 5 ./copos/solvers/arteries/cpu/ArterialLesionAxi_viscous_logarithmic_implicit/ArterialLesionAxi_viscous_logarithmic_implicit \
 *     -al_mesh ../resources/examples/viscoelastic_fluids/S75_axi_medium.mesh \
 *     -al_re 300 -al_wo 4 -al_amplitude 0.5 -al_wi 1
 *
 * Options (all prefixed -al_): those of ArterialLesion2D, plus axis_penalty,
 * fluid (sptt | cy | gsptt), eta_ref, cy_eta_zero, cy_eta_inf, cy_lambda,
 * cy_n, cy_a, inlet_developed_conformation, trace_newton (see the header).
 */
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/environment.hpp>
#include <boost/mpi/collectives.hpp>
#include <boost/mpi/operations.hpp>

#include <petscsys.h>
#include <petscvec.h>

#include <Rodin/Alert.h>
#include <Rodin/Configure.h>

#ifdef RODIN_USE_SCOTCH
#include <Rodin/Scotch/MeshPartitioner.h>
#endif

#include "ArterialLesionAxi_viscous_logarithmic_implicit.h"
#include "Copos/Flow/Backflow.h"
#include "Copos/Flow/PlanarLogConformation.h"
#include "Copos/Run/CoronaryArteryAlerts.h"
#include "Copos/Run/CoronaryArteryTiming.h"

namespace Rodin::Examples::ViscoelasticFluids
{
  using namespace Rodin;
  using namespace Rodin::Math;
  using namespace Rodin::Solver;
  using namespace Rodin::Geometry;
  using namespace Rodin::Variational;

  // Voigt operators, with (x, r) for (x, y), and the pointwise law of the psi
  // equation with its hoop component.
  using namespace Copos::Flow;
  using namespace Copos::Flow::Planar;

  using Heart::CoronaryClock;
  using Heart::KSPInfo;
  using Heart::ThreeDInfo;
  using Heart::secondsSince;

  namespace
  {
    constexpr int RootRank = 0;

    /// @brief Order of the projections: the radius times two linear functions.
    constexpr size_t MassOrder = 3;

    void setPrefixedDefault(
      const std::string& prefix, const char* suffix, const char* value)
    {
      const std::string name = "-" + prefix + suffix;
      PetscBool set = PETSC_FALSE;
      PetscErrorCode ierr =
        PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name.c_str(), &set);
      assert(ierr == PETSC_SUCCESS);
      if (!set)
      {
        ierr = PetscOptionsSetValue(PETSC_NULLPTR, name.c_str(), value);
        assert(ierr == PETSC_SUCCESS);
      }
      (void)ierr;
    }

    /// @brief e_r e_r: selects u_r in the axis penalty.
    MatrixFunction<Math::Matrix<Real>> radialProjector()
    {
      Math::Matrix<Real> P = Math::Matrix<Real>::Zero(2, 2);
      P(1, 1) = 1;
      return MatrixFunction(P);
    }

    /// @brief 1/r, at the (interior) quadrature points.
    auto inverseRadius()
    {
      return PointwiseScalar([](const Point& p) -> Real {
        return 1.0 / std::max<Real>(p.getPhysicalCoordinates()(1), 1.0e-300); });
    }

    void configureMassSolver(Rodin::Solver::KSP& ksp, const std::string& prefix)
    {
      setPrefixedDefault(prefix, "ksp_type", "cg");
      setPrefixedDefault(prefix, "pc_type", "jacobi");
      ksp.setPrefix(prefix);
    }
  }

  // ==========================================================================
  // PulsatilePipeInflow
  // ==========================================================================
  PulsatilePipeInflow::Complex PulsatilePipeInflow::besselIScaled(int nu, Complex z)
  {
    assert(nu == 0 || nu == 1);
    if (std::abs(z) <= 17.0)
    {
      // sum_m (z/2)^{2m+nu}/(m! (m+nu)!), times e^{-z}.
      const Complex q = 0.25 * z * z;
      Complex term = (nu == 0) ? Complex(1.0) : 0.5 * z;
      Complex sum = term;
      for (int m = 1; m < 200; ++m)
      {
        term *= q / (static_cast<Real>(m) * static_cast<Real>(m + nu));
        sum += term;
        if (std::abs(term) < 1e-17 * std::abs(sum))
          break;
      }
      return sum * std::exp(-z);
    }
    // Hankel expansion, -pi/2 < arg z < 3pi/2, both exponentials kept since
    // arg k -> pi/2 as the fluid becomes elastic:
    //   I_nu(z) ~ e^z/sqrt(2 pi z) sum_k (-1)^k a_k/z^k
    //           + e^{-z + i pi (nu + 1/2)}/sqrt(2 pi z) sum_k a_k/z^k.
    const Real mu = 4.0 * nu * nu;
    Complex a(1.0), s1(1.0), s2(1.0);
    for (int k = 1; k < 40; ++k)
    {
      const Complex next = a * (mu - static_cast<Real>((2 * k - 1) * (2 * k - 1))) /
        (static_cast<Real>(8 * k) * z);
      if (std::abs(next) > std::abs(a))
        break;   // asymptotic series: stop at the smallest term
      a = next;
      s1 += ((k % 2) ? -1.0 : 1.0) * a;
      s2 += a;
      if (std::abs(a) < 1e-17)
        break;
    }
    const Complex phase = std::exp(Complex(0.0, M_PI * (nu + 0.5)));
    return (s1 + std::exp(-2.0 * z) * phase * s2) / std::sqrt(2.0 * M_PI * z);
  }

  PulsatilePipeInflow& PulsatilePipeInflow::setSinusoidal(Real amplitude)
  {
    // A sin(w t) = 2 Re[(-i A/2) e^{i w t}].
    m_c.assign({ Complex(1.0, 0.0), Complex(0.0, -0.5 * amplitude) });
    m_k.clear();
    return *this;
  }

  PulsatilePipeInflow& PulsatilePipeInflow::load(const std::string& path, size_t harmonics)
  {
    std::ifstream file(path);
    if (!file)
      throw std::runtime_error("Failed to open the flow-rate file " + path);

    std::vector<Real> t, q;
    std::string line;
    while (std::getline(file, line))
    {
      const auto first = line.find_first_not_of(" \t\r\n");
      if (first == std::string::npos || line[first] == '#')
        continue;
      std::istringstream row(line.substr(first));
      Real ti = 0.0, qi = 0.0;
      if (!(row >> ti >> qi))
        throw std::runtime_error("Malformed line in " + path + ": " + line);
      if (!t.empty() && !(ti > t.back()))
        throw std::runtime_error("Non-increasing time column in " + path);
      t.push_back(ti);
      q.push_back(qi);
    }
    if (t.size() < 3)
      throw std::runtime_error("Fewer than three samples in " + path);

    // Trapezoidal Fourier coefficients over one period, time normalised by
    // the file's own period: the file fixes the shape, the run fixes T.
    const Real period = t.back() - t.front();
    Real mean = 0.0;
    for (size_t i = 0; i + 1 < t.size(); ++i)
      mean += 0.5 * (q[i] + q[i + 1]) * (t[i + 1] - t[i]);
    mean /= period;
    if (!(mean > 0.0))
      throw std::runtime_error("The flow rate in " + path + " has no positive mean.");

    m_c.assign(harmonics + 1, Complex(0.0, 0.0));
    for (size_t n = 0; n <= harmonics; ++n)
    {
      Complex c(0.0, 0.0);
      for (size_t i = 0; i + 1 < t.size(); ++i)
      {
        const auto e = [&](size_t j) {
          const Real theta = -2.0 * M_PI * static_cast<Real>(n) * (t[j] - t.front()) / period;
          return (q[j] / mean) * Complex(std::cos(theta), std::sin(theta));
        };
        c += 0.5 * (e(i) + e(i + 1)) * (t[i + 1] - t[i]);
      }
      m_c[n] = c / period;
    }
    m_c[0] = Complex(1.0, 0.0);
    m_k.clear();
    return *this;
  }

  PulsatilePipeInflow& PulsatilePipeInflow::setFluid(
    Real rho, Real etaS, Real etaP, Real lambda, Real omega, Real radius)
  {
    m_omega = omega;
    m_radius = radius;
    m_k.assign(m_c.size(), Complex(0.0, 0.0));
    for (size_t n = 1; n < m_c.size(); ++n)
    {
      // Maxwell complex viscosity of the polymer plus the solvent.
      const Real w = static_cast<Real>(n) * omega;
      const Complex eta = etaS + etaP / Complex(1.0, w * lambda);
      m_k[n] = std::sqrt(Complex(0.0, w * rho) / eta);
    }
    return *this;
  }

  PulsatilePipeInflow::Complex PulsatilePipeInflow::mode(size_t n, Real r) const
  {
    assert(n < m_k.size());
    const Complex k = m_k[n];
    const Complex kR = k * m_radius;
    // Quasi-steady limit, where the ratio below is 0/0.
    if (std::abs(kR) < 1.0e-3)
      return Complex(2.0 * (1.0 - r * r / (m_radius * m_radius)), 0.0);
    // I_0(kr)/I_0(kR) = e^{k(r - R)} Ihat_0(kr)/Ihat_0(kR), Ihat = e^{-z} I:
    // nothing overflows at large Wo (Re k > 0, r <= R).
    const Complex i0R = besselIScaled(0, kR);
    const Complex ratio = std::exp(k * (r - m_radius)) * besselIScaled(0, k * r) / i0R;
    const Complex i1Ratio = besselIScaled(1, kR) / i0R;
    return (1.0 - ratio) / (1.0 - 2.0 * i1Ratio / kR);
  }

  PulsatilePipeInflow::Real PulsatilePipeInflow::flowRate(Real t) const
  {
    Real out = m_c[0].real();
    for (size_t n = 1; n < m_c.size(); ++n)
    {
      const Real theta = static_cast<Real>(n) * m_omega * t;
      out += 2.0 * (m_c[n] * Complex(std::cos(theta), std::sin(theta))).real();
    }
    return out;
  }

  PulsatilePipeInflow& PulsatilePipeInflow::setMeanProfile(std::vector<Real> r, std::vector<Real> phi)
  {
    assert(r.size() == phi.size() && r.size() >= 2);
    m_meanR = std::move(r);
    m_meanPhi = std::move(phi);
    return *this;
  }

  PulsatilePipeInflow::Real PulsatilePipeInflow::velocity(Real r, Real t) const
  {
    assert(m_k.size() == m_c.size());
    r = std::min(std::abs(r), m_radius);
    Real phi0 = 2.0 * (1.0 - r * r / (m_radius * m_radius));
    if (!m_meanR.empty())
    {
      const auto it = std::upper_bound(m_meanR.begin(), m_meanR.end(), r);
      const size_t j = std::min<size_t>(
        std::max<std::ptrdiff_t>(it - m_meanR.begin(), 1), m_meanR.size() - 1);
      const Real w = (r - m_meanR[j - 1]) / (m_meanR[j] - m_meanR[j - 1]);
      phi0 = (1.0 - w) * m_meanPhi[j - 1] + w * m_meanPhi[j];
    }
    Real out = m_c[0].real() * phi0;
    for (size_t n = 1; n < m_c.size(); ++n)
    {
      const Real theta = static_cast<Real>(n) * m_omega * t;
      out += 2.0 * (m_c[n] * mode(n, r) * Complex(std::cos(theta), std::sin(theta))).real();
    }
    return out;
  }

  PulsatilePipeInflow::Real PulsatilePipeInflow::getPeak() const
  {
    if (!(m_omega > 0.0))
      return flowRate(0.0);
    const int samples = 2000;
    Real peak = flowRate(0.0);
    for (int i = 1; i < samples; ++i)
      peak = std::max(peak, flowRate(2.0 * M_PI * static_cast<Real>(i) / (samples * m_omega)));
    return peak;
  }

  // ==========================================================================
  // ArterialLesionAxiViscousLogImplicit
  // ==========================================================================
  ArterialLesionAxiViscousLogImplicit::AttributeSet
  ArterialLesionAxiViscousLogImplicit::makeWallSet(const Config& cfg)
  {
    return AttributeSet(cfg.labels.wall.begin(), cfg.labels.wall.end());
  }

  ArterialLesionAxiViscousLogImplicit::ArterialLesionAxiViscousLogImplicit(
    const Context::MPI& context, const Config& cfg)
    : m_cfg(cfg),
      m_mesh(makeMesh(context, m_cfg)),
      m_xdmf(context.getCommunicator(), m_cfg.xdmfBasename),
      m_wallSet(makeWallSet(m_cfg)),
      m_vh(std::integral_constant<size_t, 1>{}, m_mesh, m_mesh.getSpaceDimension()),
      m_sh(std::integral_constant<size_t, 1>{}, m_mesh),
      m_tauh(std::integral_constant<size_t, 1>{}, m_mesh, size_t(3)),
      m_ch(m_mesh),
      m_radius(m_sh),
      m_u(m_vh),
      m_p(m_sh),
      m_v(m_vh),
      m_q(m_sh),
      m_uOld(m_vh),
      m_uIt(m_vh),
      m_uNm1(m_vh),
      m_uHist(m_vh),
      m_uAdv(m_vh),
      m_pN(m_sh),
      m_pNm1(m_sh),
      m_pIt(m_sh),
      m_psi(m_tauh),
      m_chi(m_tauh),
      m_psiOld(m_tauh),
      m_psiIt(m_tauh),
      m_psiNm1(m_tauh),
      m_psiHist(m_tauh),
      m_psiT(m_sh),
      m_chiT(m_sh),
      m_psiTOld(m_sh),
      m_psiTIt(m_sh),
      m_psiTNm1(m_sh),
      m_psiTHist(m_sh),
      m_sigma(m_tauh),
      m_sigmaT(m_sh),
      m_wTrial(m_vh),
      m_wTest(m_vh),
      m_tauK(m_ch),
      m_alphaP(m_ch),
      m_alpha1(m_ch),
      m_alpha2(m_ch),
      m_alpha3(m_ch),
      m_alphaPsi(m_ch),
      m_piConv(m_vh, "al_proj_"),
      m_subscale(m_mesh),
      m_piDiv(m_sh, "al_proj_"),
      m_piGradP(m_vh, "al_proj_"),
      m_piDivSigma(m_vh, "al_proj_"),
      m_piEps(m_tauh, "al_proj_"),
      m_piAdvPsi(m_tauh, "al_proj_"),
      m_piAdvPsiT(m_sh, "al_proj_"),
      m_wss(m_vh),
      m_symRec0(m_vh),
      m_symRec1(m_vh),
      m_netShear(m_vh),
      m_absShear(m_sh),
      m_shearMagnitude(m_sh),
      m_tawss(m_sh),
      m_osi(m_sh),
      m_tawssLesion(m_sh),
      m_osiLesion(m_sh),
      m_qFlux(m_sh),
      m_one(m_sh),
      m_flux(m_qFlux),
      m_flow(m_u, m_p, m_psi, m_psiT, m_v, m_q, m_chi, m_chiT),
      m_flowKSP(m_flow),
      m_flowGN(m_u, m_p, m_v, m_q),
      m_flowGNKSP(m_flowGN),
      m_vectorProjection(m_wTrial, m_wTest),
      m_vectorProjectionKSP(m_vectorProjection),
      m_wssTrial(m_vh),
      m_wssTest(m_vh),
      m_wssProjection(m_wssTrial, m_wssTest),
      m_wssKSP(m_wssProjection)
  {
    deriveParameters();

    const auto cellCount = m_mesh.getCellCount();
    const auto vertexCount = m_mesh.getVertexCount();
    if (isRoot())
      Alert::Info() << "[mesh] " << m_cfg.meshPath << "  cells=" << cellCount
                    << " vertices=" << vertexCount << " velocity DOFs=" << m_vh.getSize()
                    << " pressure DOFs=" << m_sh.getSize() << Alert::Raise;

    // Partition quality: owned cells per rank. The internal partitioner is
    // much worse than Scotch (RODIN_USE_SCOTCH): the slowest rank sets the
    // pace of assembly and solve.
    {
      const auto& comm = m_mesh.getContext().getCommunicator();
      const auto& shard = m_mesh.getShard();
      const size_t D = shard.getDimension();
      size_t owned = 0, ghost = 0;
      for (Index i = 0; i < shard.getCellCount(); ++i)
        (shard.isOwned(D, i) ? owned : ghost) += 1;
      size_t minOwned = 0, maxOwned = 0, sumOwned = 0, maxGhost = 0;
      boost::mpi::all_reduce(comm, owned, minOwned, boost::mpi::minimum<size_t>());
      boost::mpi::all_reduce(comm, owned, maxOwned, boost::mpi::maximum<size_t>());
      boost::mpi::all_reduce(comm, owned, sumOwned, std::plus<size_t>());
      boost::mpi::all_reduce(comm, ghost, maxGhost, boost::mpi::maximum<size_t>());
      const Real mean = static_cast<Real>(sumOwned) / static_cast<Real>(comm.size());
      const Real imbalance = mean > 0.0 ? static_cast<Real>(maxOwned) / mean : 1.0;
#ifdef RODIN_USE_SCOTCH
      const char* partitioner = "Scotch";
#else
      const char* partitioner = "BalancedCompact (built without Scotch, RODIN_USE_SCOTCH=OFF)";
#endif
      if (isRoot())
      {
        Alert::Info() << "[partition] " << partitioner << ", " << comm.size() << " ranks: owned cells min/mean/max = "
                      << minOwned << "/" << static_cast<size_t>(mean) << "/" << maxOwned
                      << " (max/mean = " << imbalance << "), ghost cells max = " << maxGhost << Alert::Raise;
        if (comm.size() > 1 && imbalance > 1.2)
          Alert::Warning() << "[partition] the largest shard has " << imbalance
                           << " times the mean: rebuild Rodin with -DRODIN_USE_SCOTCH=ON" << Alert::Raise;
      }
    }
  }

  ArterialLesionAxiViscousLogImplicit::~ArterialLesionAxiViscousLogImplicit() = default;

  bool ArterialLesionAxiViscousLogImplicit::isRoot() const
  {
    return m_mesh.getContext().getCommunicator().rank() == RootRank;
  }

  void ArterialLesionAxiViscousLogImplicit::deriveParameters()
  {
    auto& ob = m_cfg.oldroydB;
    const Real D = m_cfg.diameter;
    const Real rho = m_cfg.rho;

    if (m_cfg.fluid != "sptt" && m_cfg.fluid != "cy" && m_cfg.fluid != "gsptt")
      throw std::runtime_error("fluid must be sptt, cy or gsptt.");
    if ((m_cfg.fluid == "gsptt" || m_cfg.inletDevelopedConformation) &&
        (ob.lambda0Factor != 1.0 || ob.lambda0Min > 0.0))
      throw std::runtime_error("gsptt and inlet_developed_conformation require lambda0 = lambda "
                               "(lambda0_factor 1, lambda0_min 0).");
    if (m_cfg.fluid == "cy")
      ob.etaP = 0.0;   // no polymer: the (u, p) problem is solved
    const Real eta0 = referenceViscosity();

    if (!(m_cfg.reynolds > 0.0))
      throw std::runtime_error("Re must be positive.");
    if (!(m_cfg.womersley > 0.0))
      throw std::runtime_error("Wo must be positive; steady inflow is amplitude 0.");
    if (!(m_cfg.stepsPerCycle > 0))
      throw std::runtime_error("stepsPerCycle must be positive.");

    m_meanVelocity = m_cfg.reynolds * eta0 / (rho * D);
    const Real omega = 4.0 * m_cfg.womersley * m_cfg.womersley * eta0 / (rho * D * D);
    m_period = 2.0 * M_PI / omega;
    m_dt = m_period / static_cast<Real>(m_cfg.stepsPerCycle);
    if (m_cfg.timeOrder != 1 && m_cfg.timeOrder != 2)
      throw std::runtime_error("timeOrder must be 1 (BDF1) or 2 (BDF2).");

    if (m_cfg.deborah > 0.0)
      ob.lambda = m_cfg.deborah * m_period;
    else if (m_cfg.weissenberg > 0.0)
      ob.lambda = m_cfg.weissenberg * D / m_meanVelocity;
    if (!(ob.lambda > 0.0))
      throw std::runtime_error("lambda must be positive (set lambda, Wi or De).");

    if (m_cfg.flowWaveformPath.empty())
      m_inflow.setSinusoidal(m_cfg.amplitude);
    else
      m_inflow.load(m_cfg.flowWaveformPath, static_cast<size_t>(std::max(1, m_cfg.harmonics)));
    // Developed pulsatile profile of the inlet: the Maxwell/Oldroyd-B modes
    // of the solvent at its high-shear viscosity and the polymer. For "cy" and
    // "gsptt" the exact developed profile is not available in closed form;
    // the inlet lies 10 D upstream of the lesion, where it adjusts.
    if (m_cfg.fluid == "sptt")
      m_inflow.setFluid(rho, ob.etaS, ob.etaP, ob.lambda, omega, 0.5 * D);
    else
    {
      // Mean mode: the developed steady Carreau-Yasuda profile (also the one
      // of "gsptt", whose steady shear viscosity is eta_CY). Oscillatory
      // modes: Womersley at eta_inf, a linearisation about the mean flow.
      m_inflow.setFluid(rho, m_cfg.carreauYasuda.etaInf, ob.etaP, ob.lambda, omega, 0.5 * D);
      computeDevelopedProfile();
      m_inflow.setMeanProfile(m_inletR, m_inletPhi);
    }

    if (m_cfg.fluid != "sptt")
    {
      // The solvent of "gsptt" must stay positive on the whole shear-rate range.
      for (Real gd = 1.0e-3; gd < 1.0e5; gd *= 1.5)
        if (!(solventViscosity(gd) > 0.0))
          throw std::runtime_error("gsptt: eta_CY(gd) - eta_p/f(gd) <= 0 at gd = " +
            std::to_string(gd) + " 1/s; lower eta_p or epsilon.");
    }

    if (isRoot())
    {
      const Real wi = ob.lambda * m_meanVelocity / D;
      const Real de = ob.lambda / m_period;
      Alert::Info() << "[groups] Re=" << m_cfg.reynolds << "  Wo=" << m_cfg.womersley
                    << "  Wi=lambda U/D=" << wi << "  De=lambda/T=" << de
                    << "  El=Wi/Re=" << (wi / m_cfg.reynolds)
                    << "  UT/D=" << (m_meanVelocity * m_period / D)
                    << "  beta=" << (ob.etaS / (ob.etaS + ob.etaP)) << "  epsilon=" << ob.pttEpsilon
                    << "  fluid=" << m_cfg.fluid << "  eta_ref=" << eta0 << Alert::Raise;
      if (m_cfg.fluid != "sptt")
      {
        const auto& cy = m_cfg.carreauYasuda;
        Alert::Info() << "[fluid] Carreau-Yasuda eta_0=" << cy.etaZero << " eta_inf=" << cy.etaInf
                      << " lambda=" << cy.lambda << " n=" << cy.n << " a=" << cy.a
                      << "  solvent eta_s(gd) at 1, 10, 100, 1000 1/s = " << solventViscosity(1.0)
                      << ", " << solventViscosity(10.0) << ", " << solventViscosity(100.0) << ", "
                      << solventViscosity(1000.0) << " Pa s" << Alert::Raise;
      }
      Alert::Info() << "[inflow] D=" << D << " m  Ubar=" << m_meanVelocity
                    << " m/s  T=" << m_period << " s  lambda=" << ob.lambda
                    << " s  lambda0=" << lambda0() << " s  dt=" << m_dt << " s  BDF" << m_cfg.timeOrder << "  q_peak="
                    << m_inflow.getPeak() << "  modes="
                    << (m_cfg.flowWaveformPath.empty() ? std::string("sinusoid")
                                                       : m_cfg.flowWaveformPath)
                    << Alert::Raise;
      if (m_cfg.flowWaveformPath.empty() && std::abs(m_cfg.amplitude) > 1.0)
        Alert::Warning() << "[inflow] |A| > 1: the inlet reverses, and psi = 0 is then "
                            "imposed on an outflow boundary." << Alert::Raise;
    }
  }

  ArterialLesionAxiViscousLogImplicit::MeshType ArterialLesionAxiViscousLogImplicit::makeMesh(
    const Context::MPI& context, const Config& cfg)
  {
    const auto& comm = context.getCommunicator();

    Rodin::MPI::Sharder sharder(context);
    if (comm.rank() == RootRank)
    {
      Geometry::Mesh<Context::Local> mesh;
      mesh.load(cfg.meshPath, IO::FileFormat::MEDIT);

      if (mesh.getSpaceDimension() != 2 || mesh.getDimension() != 2)
        throw std::runtime_error(
          "ArterialLesionAxi expects a triangular MEDIT mesh written as "
          "\"Dimension 2\"; generate it with "
          "copos/solvers/arteries/cpu/make_lesion_mesh.py --axi.");

      const size_t D = mesh.getDimension();
      mesh.getConnectivity().compute(D, D);
      mesh.getConnectivity().compute(D, 0);
      mesh.getConnectivity().compute(D, D - 1);
      mesh.getConnectivity().compute(D - 1, D);
      mesh.getConnectivity().compute(D - 1, 0);

#ifdef RODIN_USE_SCOTCH
      Scotch::Partitioner partitioner(mesh);
#else
      Geometry::BalancedCompactPartitioner partitioner(mesh);
#endif
      partitioner.partition(static_cast<size_t>(comm.size()));
      sharder.shard(partitioner);
      sharder.scatter(RootRank);
    }

    MeshType mesh = sharder.gather(RootRank);
    mesh.scale(cfg.diameter);

    const size_t D = mesh.getDimension();
    mesh.getConnectivity().compute(D, D);
    mesh.getConnectivity().compute(D, 0);
    mesh.getConnectivity().compute(D, D - 1);
    mesh.getConnectivity().compute(D - 1, D);
    mesh.getConnectivity().compute(D - 1, 0);
    mesh.reconcile(1);

    return mesh;
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::cellSize(const Point& p)
  {
    return std::pow(p.getPolytope().getMeasure(), 1.0 / p.getPolytope().getDimension());
  }

  bool ArterialLesionAxiViscousLogImplicit::isGeneralizedNewtonian() const noexcept
  {
    return m_cfg.fluid == "cy";
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::referenceViscosity() const
  {
    if (m_cfg.etaRef > 0.0)
      return m_cfg.etaRef;
    if (m_cfg.fluid == "sptt")
      return m_cfg.oldroydB.etaS + m_cfg.oldroydB.etaP;
    return m_cfg.carreauYasuda.etaInf;
  }

  void ArterialLesionAxiViscousLogImplicit::computeDevelopedProfile()
  {
    const Real R = 0.5 * m_cfg.diameter;
    const Real etaInf = m_cfg.carreauYasuda.etaInf;
    const size_t n = 801;
    std::vector<Real> r(n), gd(n), u(n);
    for (size_t i = 0; i < n; ++i)
      r[i] = R * static_cast<Real>(i) / static_cast<Real>(n - 1);

    // eta_CY(gd) gd is increasing in gd, and eta_CY >= eta_inf bounds gd.
    const auto shearRate = [this, etaInf](Real tau) {
      if (tau <= 0.0)
        return Real(0);
      Real lo = 0.0, hi = tau / etaInf;
      for (int it = 0; it < 200; ++it)
      {
        const Real mid = 0.5 * (lo + hi);
        if (carreauYasuda(mid) * mid < tau) lo = mid; else hi = mid;
        if (hi - lo <= 1.0e-14 * hi) break;
      }
      return 0.5 * (lo + hi);
    };
    const auto meanVelocity = [&](Real G) {
      for (size_t i = 0; i < n; ++i)
        gd[i] = shearRate(0.5 * G * r[i]);
      u[n - 1] = 0.0;
      for (size_t i = n - 1; i-- > 0;)
        u[i] = u[i + 1] + 0.5 * (gd[i] + gd[i + 1]) * (r[i + 1] - r[i]);
      Real q = 0.0;   // int u r dr
      for (size_t i = 0; i + 1 < n; ++i)
        q += 0.5 * (u[i] * r[i] + u[i + 1] * r[i + 1]) * (r[i + 1] - r[i]);
      return 2.0 * q / (R * R);
    };

    // Bisection on log G: the Newtonian gradients at eta_0 and eta_inf bracket G.
    Real lo = std::log(8.0 * etaInf * m_meanVelocity / (R * R));
    Real hi = std::log(8.0 * m_cfg.carreauYasuda.etaZero * m_meanVelocity / (R * R)) + 1.0;
    for (int it = 0; it < 200; ++it)
    {
      const Real mid = 0.5 * (lo + hi);
      if (meanVelocity(std::exp(mid)) < m_meanVelocity) lo = mid; else hi = mid;
      if (hi - lo < 1.0e-13) break;
    }
    const Real G = std::exp(0.5 * (lo + hi));
    const Real U = meanVelocity(G);

    m_inletR = r;
    m_inletPhi.resize(n);
    m_inletShear = gd;
    for (size_t i = 0; i < n; ++i)
      m_inletPhi[i] = u[i] / U;   // unit mean, exactly on this grid

    if (isRoot())
      Alert::Info() << "[inflow] developed Carreau-Yasuda profile: dp/dx=" << G
                    << " Pa/m  u_max/Ubar=" << m_inletPhi[0] << "  wall shear rate="
                    << gd[n - 1] << " 1/s  tau_w=" << 0.5 * G * R << " Pa" << Alert::Raise;
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::interpolateInlet(const std::vector<Real>& table, Real r) const
  {
    r = std::clamp<Real>(std::abs(r), m_inletR.front(), m_inletR.back());
    const auto it = std::upper_bound(m_inletR.begin(), m_inletR.end(), r);
    const size_t j = std::min<size_t>(
      std::max<std::ptrdiff_t>(it - m_inletR.begin(), 1), m_inletR.size() - 1);
    const Real w = (r - m_inletR[j - 1]) / (m_inletR[j] - m_inletR[j - 1]);
    return (1.0 - w) * table[j - 1] + w * table[j];
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::carreauYasuda(Real gammaDot) const
  {
    const auto& cy = m_cfg.carreauYasuda;
    return cy.etaInf + (cy.etaZero - cy.etaInf) *
      std::pow(1.0 + std::pow(cy.lambda * gammaDot, cy.a), (cy.n - 1.0) / cy.a);
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::steadyPTTFactor(Real gammaDot) const
  {
    const auto& ob = m_cfg.oldroydB;
    const Real c = 2.0 * ob.pttEpsilon * ob.lambda * ob.lambda * gammaDot * gammaDot;
    if (c <= 0.0)
      return 1.0;
    // f^3 - f^2 - c = 0 has one root f >= 1; Newton from above converges
    // monotonically.
    Real f = 1.0 + std::cbrt(c);
    for (int it = 0; it < 50; ++it)
    {
      const Real g = f * f * f - f * f - c;
      const Real dg = 3.0 * f * f - 2.0 * f;
      const Real step = g / dg;
      f -= step;
      if (std::abs(step) < 1.0e-13 * f)
        break;
    }
    return std::max<Real>(f, 1.0);
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::solventViscosity(Real gammaDot) const
  {
    if (m_cfg.fluid == "sptt")
      return m_cfg.oldroydB.etaS;
    const Real etaCY = carreauYasuda(gammaDot);
    if (m_cfg.fluid == "cy")
      return etaCY;
    return etaCY - m_cfg.oldroydB.etaP / steadyPTTFactor(gammaDot);
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::shearRateAt(const Point& p) const
  {
    // At u^n (BDF1) or u* (BDF2).
    const auto J = Jacobian(m_uAdv).getValue(p);
    const Real exx = J(0, 0), err = J(1, 1), exr = 0.5 * (J(0, 1) + J(1, 0));
    const Real r = p.getPhysicalCoordinates()(1);
    const Real ett = r > 1.0e-300 ? m_uAdv.getValue(p)(1) / r : err;
    return std::sqrt(2.0 * (exx * exx + err * err + ett * ett + 2.0 * exr * exr));
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::solventViscosityAt(const Point& p) const
  {
    if (m_cfg.fluid == "sptt")
      return m_cfg.oldroydB.etaS;
    return solventViscosity(shearRateAt(p));
  }

  Math::SpatialVector<ArterialLesionAxiViscousLogImplicit::Real>
  ArterialLesionAxiViscousLogImplicit::steadyShearLogConformation(Real dudr) const
  {
    const Real f = steadyPTTFactor(std::abs(dudr));
    const Real sxr = m_cfg.oldroydB.lambda * dudr / f;
    Eigen::Matrix2d cm;
    cm << 1.0 + 2.0 * sxr * sxr, sxr, sxr, 1.0;
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cm);
    const Eigen::Matrix2d lg = eig.eigenvectors() *
      eig.eigenvalues().array().log().matrix().asDiagonal() * eig.eigenvectors().transpose();
    return pack(lg);
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::tau1At(const Point& p) const
  {
    const auto uc = m_uOld.getValue(p);
    const Real h = cellSize(p);
    const Real nu = solventViscosityAt(p) / m_cfg.rho;
    return 1.0 / (4.0 * nu / (h * h) + 2.0 * std::sqrt(Math::dot(uc, uc)) / h);
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::pttFactor(Real traceExp) const
  {
    const auto& ob = m_cfg.oldroydB;
    if (ob.pttEpsilon == 0.0)
      return 1.0;
    return 1.0 + ob.pttEpsilon * (ob.lambda / lambda0()) * (traceExp - 3.0);
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::alpha3At(const Point& p) const
  {
    const auto& ob = m_cfg.oldroydB;
    const auto uc = m_uOld.getValue(p);
    const Real h = cellSize(p);
    const Real speed = std::sqrt(Math::dot(uc, uc));
    const Real gradNorm = Jacobian(m_uOld).getValue(p).norm();
    const Real f = pttFactor(
      planarExp(unpack(m_psiOld.getValue(p))).trace() + std::exp(m_psiTOld.getValue(p)));
    return 1.0 /
      (4.0 * f / (2.0 * ob.etaP) +
        0.25 *
          (ob.lambda * speed / (2.0 * ob.etaP * h) + ob.lambda * gradNorm / ob.etaP));
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::lambda0() const
  {
    const auto& ob = m_cfg.oldroydB;
    const Real l0 = std::max(ob.lambda0Factor * ob.lambda, ob.lambda0Min);
    if (!(l0 > 0.0))
      throw std::runtime_error("lambda0 = max(k lambda, lambda0_min) must be positive.");
    return l0;
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::ramp(Real t) const
  {
    const Real tr = m_cfg.rampCycles * m_period;
    if (!(tr > 0.0) || t >= tr)
      return 1.0;
    return 0.5 * (1.0 - std::cos(M_PI * t / tr));
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::inflowFactor(Real t) const
  {
    return ramp(t) * m_inflow.flowRate(t);
  }

  void ArterialLesionAxiViscousLogImplicit::updateConformation()
  {
    const Real s = m_cfg.oldroydB.etaP / lambda0();
    const auto field = [](auto f) { return VectorFunction(size_t(3), f); };

    m_sigma.project(field([&](const Point& p) -> Math::SpatialVector<Real> {
      return pack(
        s * (planarExp(unpack(m_psiIt.getValue(p))) - Eigen::Matrix2d::Identity()));
    }));
    m_sigmaT.project(RealFunction([&](const Point& p) -> Real {
      return s * std::expm1(m_psiTIt.getValue(p));
    }));
  }

  void ArterialLesionAxiViscousLogImplicit::axpy(Real a, const ::Vec& x, ::Vec& y)
  {
    PetscErrorCode ierr = VecAXPY(y, a, x);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateBegin(y, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateEnd(y, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  void ArterialLesionAxiViscousLogImplicit::combine(
    Real a, const ::Vec& x, Real b, const ::Vec& y, ::Vec& z)
  {
    // z = b y, then z += a x; z may alias neither x nor y.
    PetscErrorCode ierr = VecCopy(y, z);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecScale(z, b);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecAXPY(z, a, x);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateBegin(z, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecGhostUpdateEnd(z, INSERT_VALUES, SCATTER_FORWARD);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  }

  ArterialLesionAxiViscousLogImplicit::Real ArterialLesionAxiViscousLogImplicit::massStep() const
  {
    return m_cfg.timeOrder == 2 ? 2.0 * m_dt / 3.0 : m_dt;
  }

  void ArterialLesionAxiViscousLogImplicit::advanceHistory()
  {
    const bool psi = !isGeneralizedNewtonian();
    if (m_cfg.timeOrder == 2)
    {
      // x^{n-1} <- x^n, x^n <- x^{n+1}; history (4 x^n - x^{n-1})/3 and
      // u* = 2 u^n - u^{n-1}.
      m_uNm1.setData(m_uOld.getData());
      m_uOld.setData(m_uIt.getData());
      combine(4.0 / 3.0, m_uOld.getData(), -1.0 / 3.0, m_uNm1.getData(), m_uHist.getData());
      combine(2.0, m_uOld.getData(), -1.0, m_uNm1.getData(), m_uAdv.getData());
      m_pNm1.setData(m_pN.getData());
      m_pN.setData(m_p.getSolution().getData());
      if (psi)
      {
        m_psiNm1.setData(m_psiOld.getData());
        m_psiOld.setData(m_psiIt.getData());
        m_psiTNm1.setData(m_psiTOld.getData());
        m_psiTOld.setData(m_psiTIt.getData());
        combine(4.0 / 3.0, m_psiOld.getData(), -1.0 / 3.0, m_psiNm1.getData(), m_psiHist.getData());
        combine(4.0 / 3.0, m_psiTOld.getData(), -1.0 / 3.0, m_psiTNm1.getData(), m_psiTHist.getData());
      }
    }
    else
    {
      m_uOld.setData(m_uIt.getData());
      m_uHist.setData(m_uIt.getData());
      m_uAdv.setData(m_uIt.getData());
      if (psi)
      {
        m_psiOld.setData(m_psiIt.getData());
        m_psiHist.setData(m_psiIt.getData());
        m_psiTOld.setData(m_psiTIt.getData());
        m_psiTHist.setData(m_psiTIt.getData());
      }
    }
  }

  ArterialLesionAxiViscousLogImplicit& ArterialLesionAxiViscousLogImplicit::initialize()
  {
    setupSpaces();
    if (isGeneralizedNewtonian())
      setupFlowGN();
    else
      setupFlow();
    setupWallShear();

    if (isRoot())
    {
      m_csv.open(m_cfg.csvPath);
      if (!m_csv)
        throw std::runtime_error("Failed to open " + m_cfg.csvPath);
      writeCSVHeader();
    }

    m_initialized = true;
    return *this;
  }

  void ArterialLesionAxiViscousLogImplicit::setupSpaces()
  {
    const auto zeroVector = Math::SpatialVector<Real>{{0.0, 0.0}};
    const auto zeroTensor = Math::SpatialVector<Real>{{0.0, 0.0, 0.0}};

    m_radius.project(RealFunction([](const Point& p) -> Real {
      return std::max<Real>(p.getPhysicalCoordinates()(1), 0.0); }));

    m_uOld = zeroVector;
    m_uIt = zeroVector;
    m_uNm1 = zeroVector;
    m_uHist = zeroVector;
    m_uAdv = zeroVector;
    m_pN = Real(0);
    m_pNm1 = Real(0);
    m_pIt = Real(0);
    // The fluid starts at rest: the subscales and the projections stay at zero.
    m_psiOld = zeroTensor;
    m_psiIt = zeroTensor;
    m_psiNm1 = zeroTensor;
    m_psiHist = zeroTensor;
    m_psiTOld = Real(0);
    m_psiTIt = Real(0);
    m_psiTNm1 = Real(0);
    m_psiTHist = Real(0);
    ++m_psiRevision;
    m_wss = zeroVector;
    m_netShear = zeroVector;
    m_symRec0 = zeroVector;
    m_symRec1 = zeroVector;

    m_absShear = Real(0);
    m_shearMagnitude = Real(0);
    m_tawss = Real(0);
    m_osi = Real(0);
    m_one = Real(1);

    configureMassSolver(m_vectorProjectionKSP, "al_vproj_");
    configureMassSolver(m_wssKSP, "al_wss_");

    updateConformation();  // psi = 0: tau = I, sigma = 0

    m_u.setName("velocity");
    m_p.setName("pressure");
    m_psi.setName("logConformation");
    m_psiT.setName("logConformationTheta");
    m_sigma.setName("elasticStress");
    m_sigmaT.setName("elasticStressTheta");
    m_tawss.setName("TAWSS");
    m_osi.setName("OSI");
    m_wss.setName("shearStress");

    m_xdmf.setMesh(m_mesh);
    m_xdmf.add("velocity", m_u.getSolution());
    m_xdmf.add("pressure", m_p.getSolution());
    m_xdmf.add("logConformation", m_psi.getSolution());
    m_xdmf.add("logConformationTheta", m_psiT.getSolution());
    m_xdmf.add("elasticStress", m_sigma);
    m_xdmf.add("elasticStressTheta", m_sigmaT);
    m_xdmf.add("TAWSS", m_tawss);
    m_xdmf.add("OSI", m_osi);
    m_xdmf.add("shearStress", m_wss);

    // int r ds over the inlet is R^2/2 = D^2/8 for the meridian half-plane;
    // the planar channel gives 0 (y in [-R, R]), any other scale is wrong.
    m_inletMeasure = boundaryMeasure(AttributeSet{m_cfg.labels.inlet});
    m_outletMeasure = boundaryMeasure(AttributeSet{m_cfg.labels.outlet});
    const Real expected = m_cfg.diameter * m_cfg.diameter / 8.0;

    if (isRoot())
      Alert::Info() << "[boundary] int r ds: inlet = " << m_inletMeasure
                    << "  outlet = " << m_outletMeasure << " m^2  (D^2/8 = " << expected
                    << ")" << Alert::Raise;
    if (std::abs(m_inletMeasure / expected - 1.0) > 1.0e-2)
      throw std::runtime_error(
        "The inlet does not satisfy int r ds = D^2/8: the mesh is not the "
        "axisymmetric half-plane in units of D (make_lesion_mesh.py --axi).");
  }

  ArterialLesionAxiViscousLogImplicit::Real
  ArterialLesionAxiViscousLogImplicit::boundaryMeasure(const AttributeSet& tags)
  {
    m_flux = BoundaryIntegral(m_radius, m_qFlux).over(tags);
    m_flux.assemble();
    return std::max<Real>(m_flux(m_one), 1e-300);
  }

  void ArterialLesionAxiViscousLogImplicit::setupFlow()
  {
    const size_t dim = m_mesh.getSpaceDimension();
    const auto normal = BoundaryNormal(m_mesh);
    const Real rho = m_cfg.rho;
    const Real dt = m_dt;
    // BDF mass terms (x - x_hist)/dtM: dtM = dt (BDF1) or 2 dt/3 (BDF2).
    const Real dtM = massStep();
    const auto& ob = m_cfg.oldroydB;
    const Real eta0 = referenceViscosity();
    const Real l0 = lambda0();
    const Real s = ob.etaP / l0;                  // sigma = s (exp(psi) - I)
    // eta_s(gd(u^n)); constant (order 0) for "sptt", so that assembly is the
    // parent one.
    const auto etaS = PointwiseScalar([this](const Point& p) -> Real {
      return solventViscosityAt(p); }, m_cfg.fluid == "sptt" ? size_t(0) : size_t(2));
    const Real chiScale = 2.0;
    const LogModel model{ ob.lambda, l0, ob.pttEpsilon, 2.0 * (1.0 - l0 / ob.lambda) };
    const auto& r = m_radius;
    const auto invR = inverseRadius();

    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    const auto ur = Component(m_u, 1);
    const auto vr = Component(m_v, 1);

    const auto convU = Mult(Jacobian(m_u), m_uAdv);
    // r div u^n = r div_P u^n + u^n_r, in the skew-symmetric (Temam) term.
    const auto temam = (r * Div(m_uAdv) + Dot(m_uAdv, unit(1))) * Dot(m_u, m_v);

    const auto outletBackflow =
      0.5 * rho * m_cfg.outletBackflowStabilization * Copos::Flow::entering(m_uAdv, normal);
    const Real axisGamma = m_cfg.axisPenalty * eta0 / m_cfg.diameter;

    RealFunction pOutFn = [this](const Point&) { return m_cfg.outletPressure; };
    VectorFunction inletVelocity(dim, [this](const Point& p) -> Math::SpatialVector<Real> {
      const Real y = p.getPhysicalCoordinates()(1);
      return Math::SpatialVector<Real>{{
        m_meanVelocity * ramp(m_t) * m_inflow.velocity(y, m_t), 0.0 }};
    });

    // The streamline of S1 is u^n on both sides, also with BDF2.
    const auto streamU = Mult(Jacobian(m_u), m_uOld);
    const auto streamV = Mult(Jacobian(m_v), m_uOld);
    const Copos::Flow::SubscaleFunction subscale(m_subscale, dim);
    const auto X = tensor(m_chi);
    const auto I = MatrixFunction<Math::Matrix<Real>>(Math::Matrix<Real>::Identity(2, 2));

    // Everything pointwise is at (psi_P^k, psi_t^k, u^k).
    const LogConformation law(m_psiIt, m_uIt, model, m_psiRevision, &m_psiTIt);

    // In-plane momentum: exp(psi_P) ~ T + C at psi^k, as in 2D.
    const auto T = law.dexp(m_psi);
    const auto C = law.exp() - law.dexp(m_psiIt);
    // Hoop stress: e^{psi_t} ~ e^{psi_t^k}(1 + psi_t - psi_t^k).
    const auto expT =
      law.scalarAt(LogHoop, [](const PlanarLogPoint& q) { return q.expT; });
    const auto sigmaTKnown = law.scalarAt(
      LogHoop,
      [s](const PlanarLogPoint& q) { return s * (q.expT * (1.0 - q.psiT) - 1.0); },
      LawOrder);

    // In-plane psi equation, Newton about (psi^k, u^k), plus dN_P/dpsi_t.
    const auto JNT =
      law.tensorAt(LogNewton, [](const PlanarLogPoint& q) { return q.JNT; });
    const auto known = law.N() - law.jacobianN(m_psiIt) - JNT * m_psiTIt -
      law.velocityMap(m_uIt) - (1.0 / dtM) * tensor(m_psiHist) -
      advection(m_psiIt, m_uIt);

    // Hoop psi equation: r [d_t psi_t + u . grad psi_t + g] + a u_r = 0,
    // linearised about (psi^k, u^k); a L_t is bilinear in (psi_t, u).
    const auto aT = law.scalarAt(LogHoop, [](const PlanarLogPoint& q) { return q.a; });
    const auto daT = law.scalarAt(LogHoop, [](const PlanarLogPoint& q) { return q.da; });
    const auto gV = law.scalarAt(LogNewton, [](const PlanarLogPoint& q) { return q.g; });
    const auto gT = law.scalarAt(LogNewton, [](const PlanarLogPoint& q) { return q.gT; });
    const auto gP = [&](size_t j) {
      return law.scalarAt(LogNewton, [j](const PlanarLogPoint& q) { return q.gP[j]; });
    };
    const auto gPsi = [&](const auto& w) {
      return gP(0) * Component(w, 0) + gP(1) * Component(w, 1) + gP(2) * Component(w, 2); };
    const auto knownT =
      r * (gV - gT * m_psiTIt - gPsi(m_psiIt) - (1.0 / dtM) * m_psiTHist
        - Dot(m_uIt, Grad(m_psiTIt)))
      - daT * Dot(m_uIt, unit(1)) * m_psiTIt;

    // Full divergence for the grad-div term: div u = div_P u + u_r/r.
    const auto divU = Div(m_u) + invR * ur;
    const auto divV = Div(m_v) + invR * vr;
    const auto advT = Dot(m_uOld, Grad(m_chiT));   // u^n . grad chi_t

    const auto body =
      // ---- Momentum (weighted by r) ----------------------------------------
        (rho / dtM) * Integral(r * m_u, m_v) - (rho / dtM) * Integral(r * m_uHist, m_v)
      + rho * Integral(r * convU, m_v) + 0.5 * rho * Integral(temam)
      + 2.0 * Integral(r * (etaS * symU), symV) + 2.0 * Integral((etaS * invR) * ur, vr)
      + s * Integral(r * T, symV) + s * Integral(r * C, symV) - s * Integral(r * I, symV)
      + s * Integral(expT * m_psiT, vr) + Integral(sigmaTKnown, vr)
      - Integral(r * m_p, Div(m_v)) - Integral(m_p, vr)

      // ---- Continuity: r div u = r div_P u + u_r ----------------------------
      + Integral(r * Div(m_u), m_q) + Integral(ur, m_q)
      + m_cfg.pressurePenalty * Integral(r * m_p, m_q)

      // ---- In-plane psi equation ----------------------------------------------
      +
      Integral(r *
          ((1.0 / dtM) * tensor(m_psi) + law.jacobianN(m_psi) + advection(m_psi, m_uIt)),
        X) +
      Integral(r * (JNT * m_psiT), X) +
      Integral(r * (advection(m_psiIt, m_u) + law.velocityMap(m_u)), X) +
      Integral(r * known, X)

      // ---- Hoop psi equation --------------------------------------------------
      + Integral(r * ((1.0 / dtM) * m_psiT + gT * m_psiT + Dot(m_uIt, Grad(m_psiT))), m_chiT)
      + Integral(daT * Dot(m_uIt, unit(1)) * m_psiT, m_chiT)
      + Integral(r * gPsi(m_psi), m_chiT)
      + Integral(r * Dot(m_u, Grad(m_psiTIt)), m_chiT)
      + Integral(aT * ur, m_chiT)
      + Integral(knownT, m_chiT)

      // ---- S1, momentum ---------------------------------------------------
      + rho * rho * Integral(r * (m_tauK * streamU), streamV) -
      rho * rho *
        Integral(r * (m_tauK * (m_piConv.get() + (1.0 / dt) * subscale)), streamV) +
      m_cfg.pressureScale * Integral(r * (m_alphaP * Grad(m_p)), Grad(m_q)) -
      m_cfg.pressureScale * Integral(r * (Sqrt(m_alphaP) * m_piGradP.get()), Grad(m_q)) +
      chiScale * m_cfg.stressDivScale * s *
        Integral(r * (m_alpha1 * law.divExpDerivative(m_psi)), divergence(m_chi)) -
      chiScale * m_cfg.stressDivScale * s *
        Integral(r * (m_alpha1 * law.divExpKnown()), divergence(m_chi)) -
      chiScale * m_cfg.stressDivScale *
        Integral(r * (Sqrt(m_alpha1) * m_piDivSigma.get()), divergence(m_chi))

      // ---- S2, continuity (full axisymmetric divergence) -----------------------
      + Integral(r * (m_alpha2 * divU), divV) -
      Integral(r * (Sqrt(m_alpha2) * m_piDiv.get()), divV)

      // ---- S3: u-psi compatibility, and the psi advection -------------------
      + Integral(r * (m_alpha3 * symU), symV) -
      Integral(r * (Sqrt(m_alpha3) * tensor(m_piEps.get())), symV) +
      Integral(r * (m_alphaPsi * advection(m_psi, m_uOld)), advection(m_chi, m_uOld)) -
      Integral(
        r * (Sqrt(m_alphaPsi) * tensor(m_piAdvPsi.get())), advection(m_chi, m_uOld)) +
      Integral(r * (m_alphaPsi * Dot(m_uOld, Grad(m_psiT))), advT) -
      Integral(r * (Sqrt(m_alphaPsi) * m_piAdvPsiT.get()), advT)

      // ---- Outlet: traction p_out n and directional do-nothing ---------------
      + BoundaryIntegral(r * pOutFn * Dot(m_v, normal)).over(m_cfg.labels.outlet)
      + BoundaryIntegral(r * outletBackflow * Dot(m_u, m_v)).over(m_cfg.labels.outlet)

      // ---- Axis: u_r = 0 by penalty -------------------------------------------
      + BoundaryIntegral(RealFunction(axisGamma) * Dot(Mult(radialProjector(), m_u), m_v)).over(m_cfg.labels.axis)

      // ---- Inlet: developed pulsatile pipe profile; walls: no slip ------------
      + DirichletBC(m_u, inletVelocity).on(m_cfg.labels.inlet)
      + DirichletBC(m_u, Zero(dim)).on(m_wallSet);

    // Inlet conformation: relaxed (psi = 0), or the steady simple-shear state
    // of the mean Poiseuille profile, du_x/dr = -16 Ubar r/D^2.
    VectorFunction inletConformation(size_t(3), [this](const Point& p) -> Math::SpatialVector<Real> {
      if (!m_cfg.inletDevelopedConformation)
        return Math::SpatialVector<Real>{{0.0, 0.0, 0.0}};
      const Real r = p.getPhysicalCoordinates()(1);
      const Real D = m_cfg.diameter;
      if (!m_inletShear.empty())
        return steadyShearLogConformation(-interpolateInlet(m_inletShear, r));
      return steadyShearLogConformation(-16.0 * m_meanVelocity * r / (D * D));
    });
    if (m_cfg.inletConformation)
      m_flow = body + DirichletBC(m_psi, inletConformation).on(m_cfg.labels.inlet)
        + DirichletBC(m_psiT, RealFunction(0.0)).on(m_cfg.labels.inlet);
    else
      m_flow = body;
  }

  void ArterialLesionAxiViscousLogImplicit::setupFlowGN()
  {
    // The momentum, continuity, S1 (convection, pressure), S2, outlet, axis
    // and Dirichlet terms of setupFlow, with sigma = 0 and the Carreau-Yasuda
    // viscosity at u^n. No psi, no S3.
    const size_t dim = m_mesh.getSpaceDimension();
    const auto normal = BoundaryNormal(m_mesh);
    const Real rho = m_cfg.rho;
    const Real dt = m_dt;
    const Real dtM = massStep();
    const Real eta0 = referenceViscosity();
    const auto& r = m_radius;
    const auto invR = inverseRadius();
    const auto etaS = PointwiseScalar([this](const Point& p) -> Real {
      return solventViscosityAt(p); });

    const auto symU = 0.5 * (Jacobian(m_u) + Transpose(Jacobian(m_u)));
    const auto symV = 0.5 * (Jacobian(m_v) + Transpose(Jacobian(m_v)));
    const auto ur = Component(m_u, 1);
    const auto vr = Component(m_v, 1);

    const auto convU = Mult(Jacobian(m_u), m_uAdv);
    const auto temam = (r * Div(m_uAdv) + Dot(m_uAdv, unit(1))) * Dot(m_u, m_v);

    const auto outletBackflow =
      0.5 * rho * m_cfg.outletBackflowStabilization * Copos::Flow::entering(m_uAdv, normal);
    const Real axisGamma = m_cfg.axisPenalty * eta0 / m_cfg.diameter;

    RealFunction pOutFn = [this](const Point&) { return m_cfg.outletPressure; };
    VectorFunction inletVelocity(dim, [this](const Point& p) -> Math::SpatialVector<Real> {
      const Real y = p.getPhysicalCoordinates()(1);
      return Math::SpatialVector<Real>{{
        m_meanVelocity * ramp(m_t) * m_inflow.velocity(y, m_t), 0.0 }};
    });

    // The streamline of S1 is u^n on both sides, also with BDF2.
    const auto streamU = Mult(Jacobian(m_u), m_uOld);
    const auto streamV = Mult(Jacobian(m_v), m_uOld);
    const Copos::Flow::SubscaleFunction subscale(m_subscale, dim);
    const auto divU = Div(m_u) + invR * ur;
    const auto divV = Div(m_v) + invR * vr;

    m_flowGN =
        (rho / dtM) * Integral(r * m_u, m_v) - (rho / dtM) * Integral(r * m_uHist, m_v)
      + rho * Integral(r * convU, m_v) + 0.5 * rho * Integral(temam)
      + 2.0 * Integral(r * (etaS * symU), symV) + 2.0 * Integral((etaS * invR) * ur, vr)
      - Integral(r * m_p, Div(m_v)) - Integral(m_p, vr)

      + Integral(r * Div(m_u), m_q) + Integral(ur, m_q)
      + m_cfg.pressurePenalty * Integral(r * m_p, m_q)

      + rho * rho * Integral(r * (m_tauK * streamU), streamV) -
      rho * rho *
        Integral(r * (m_tauK * (m_piConv.get() + (1.0 / dt) * subscale)), streamV) +
      m_cfg.pressureScale * Integral(r * (m_alphaP * Grad(m_p)), Grad(m_q)) -
      m_cfg.pressureScale * Integral(r * (Sqrt(m_alphaP) * m_piGradP.get()), Grad(m_q))

      + Integral(r * (m_alpha2 * divU), divV) -
      Integral(r * (Sqrt(m_alpha2) * m_piDiv.get()), divV)

      + BoundaryIntegral(r * pOutFn * Dot(m_v, normal)).over(m_cfg.labels.outlet)
      + BoundaryIntegral(r * outletBackflow * Dot(m_u, m_v)).over(m_cfg.labels.outlet)
      + BoundaryIntegral(RealFunction(axisGamma) * Dot(Mult(radialProjector(), m_u), m_v)).over(m_cfg.labels.axis)

      + DirichletBC(m_u, inletVelocity).on(m_cfg.labels.inlet)
      + DirichletBC(m_u, Zero(dim)).on(m_wallSet);
  }

  void ArterialLesionAxiViscousLogImplicit::setupWallShear()
  {
    // The wall normal lies in the meridian plane (n_theta = 0), so the wall
    // traction is the in-plane one of the planar driver.
    const auto normal = BoundaryNormal(m_mesh);
    const auto etaS = PointwiseScalar([this](const Point& p) -> Real {
      return solventViscosityAt(p); }, m_cfg.fluid == "sptt" ? size_t(0) : size_t(2));
    const auto& sigma = m_sigma;
    const auto nx = Component(normal, 0);
    const auto ny = Component(normal, 1);

    const auto traction = VectorFunction(
      etaS * Dot(m_symRec0, normal) + Component(sigma, 0) * nx + Component(sigma, 1) * ny,
      etaS * Dot(m_symRec1, normal) + Component(sigma, 1) * nx + Component(sigma, 2) * ny);
    const auto wallStress = traction - Dot(traction, normal) * normal;

    // Twice the degree of the recovery. The traction, a VectorFunction of
    // expressions, declares none, and the load would take one point.
    auto load = BoundaryIntegral(Dot(wallStress, m_wssTest));
    load.over(m_wallSet).setOrder(2);
    const Real reg = 1.0e-3;
    m_wssProjection = BoundaryIntegral(Dot(m_wssTrial, m_wssTest)).over(m_wallSet) +
      reg * Integral(Dot(m_wssTrial, m_wssTest)) - load;
  }

  void ArterialLesionAxiViscousLogImplicit::updateParameters()
  {
    const Real rho = m_cfg.rho;
    const Real dt = m_dt;
    const Real vms = m_cfg.useVMS ? m_cfg.vmsScale : 0.0;
    const Real gradDiv = m_cfg.useVMS ? m_cfg.gradDivScale : 0.0;

    m_tauK.project(RealFunction([this, rho, dt, vms](const Point& p) {
      return vms / (rho / dt + rho / tau1At(p)); }));
    // The projection of grad p is that of the last step, which leaves
    // alphaP dt d(grad p)/dt in the continuity equation. Without the inertia this is
    // not small when dt < tau_1, and the error of the pressure does not decay with dt.
    // div sigma enters the constitutive equation, which has its own time derivative:
    // there the inertia does not lower the error.
    m_alphaP.project(RealFunction(
      [this, rho, dt](const Point& p) { return 1.0 / (rho / dt + rho / tau1At(p)); }));
    m_alpha1.project(
      RealFunction([this, rho](const Point& p) { return tau1At(p) / rho; }));
    m_alpha2.project(RealFunction([this, rho, gradDiv](const Point& p) {
      const Real h = cellSize(p);
      return gradDiv * rho * h * h / (4.0 * tau1At(p)); }));
    if (!isGeneralizedNewtonian())
    {
      m_alpha3.project(RealFunction([this](const Point& p) {
        return m_cfg.stressScale * alpha3At(p); }));
      const auto& ob = m_cfg.oldroydB;
      const Real k = ob.lambda / (2.0 * ob.etaP);
      const Real s = ob.etaP / lambda0();
      m_alphaPsi.project(RealFunction([this, k, s](const Point& p) {
        return 2.0 * k * k * s * m_cfg.stressScale * alpha3At(p); }));
    }
  }

  void ArterialLesionAxiViscousLogImplicit::advanceSubscales()
  {
    const Real rho = m_cfg.rho;
    const size_t D = m_mesh.getDimension();
    m_subscale.advance(
      m_mesh, m_radius, Mult(Jacobian(m_uIt), m_uOld) - m_piConv.get(),
      [&](Index cell) { return rho * m_tauK[m_ch.getGlobalIndex({D, cell}, 0)]; }, m_dt);
    m_piConv.project(m_radius, Mult(Jacobian(m_uIt), m_uIt), MassOrder);
    const unsigned extrapolated =
      m_cfg.timeOrder == 2 ? static_cast<unsigned>(m_cfg.bdf2Extrapolate) : 0u;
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
    if (isGeneralizedNewtonian())
      return;

    if (terms & SplitStress)
    {
      const auto& ob = m_cfg.oldroydB;
      const Real l0 = lambda0();
      const Real s = ob.etaP / l0;
      const LogModel model{ob.lambda, l0, ob.pttEpsilon, 2.0 * (1.0 - l0 / ob.lambda)};
      const LogConformation law(m_psiIt, m_uIt, model, m_psiRevision, &m_psiTIt);
      m_piDivSigma.project(r, Sqrt(m_alpha1) * (s * law.divExp(m_psiIt)), MassOrder);
    }
    if (terms & SplitStrain)
    {
      const auto twoEps = Jacobian(m_uIt) + Transpose(Jacobian(m_uIt));
      m_piEps.project(r, Sqrt(m_alpha3) * voigt(0.5 * twoEps), MassOrder);
    }
    if (terms & SplitAdvection)
      m_piAdvPsi.project(
        r, Sqrt(m_alphaPsi) * Mult(Jacobian(m_psiIt), m_uOld), MassOrder);
    if (terms & SplitHoopAdvection)
      m_piAdvPsiT.project(r, Sqrt(m_alphaPsi) * Dot(m_uOld, Grad(m_psiTIt)), MassOrder);
  }

  bool ArterialLesionAxiViscousLogImplicit::solveFlow()
  {
    const bool trace = isRoot() && (m_step < 3 || m_cfg.traceNewton);
    const auto phase = [trace](const char* what) {
      if (trace)
      {
        ThreeDInfo() << what << " ..." << Alert::Raise;
        std::cout.flush();
      }
    };

    const auto vmsStart = CoronaryClock::now();
    phase("VMS: updating the parameters of the stabilisation");
    updateParameters();
    m_timing.vms = secondsSince(vmsStart);

    ::KSPConvergedReason reason = KSP_CONVERGED_ITS;
    if (isGeneralizedNewtonian())
    {
      // One linear solve per step: convection and viscosity at u^n (Picard),
      // as the momentum equation of the viscoelastic problem.
      if (trace)
      {
        ThreeDInfo() << "Assembling the (u, p) system ("
                     << (m_vh.getSize() + m_sh.getSize()) << " unknowns) ..." << Alert::Raise;
        std::cout.flush();
      }
      // BDF2: the split terms at the extrapolation (u*, p*).
      if (m_cfg.timeOrder == 2)
      {
        m_uIt.setData(m_uAdv.getData());
        combine(2.0, m_pN.getData(), -1.0, m_pNm1.getData(), m_pIt.getData());
        projectSplitTerms(m_pIt, static_cast<unsigned>(m_cfg.bdf2Extrapolate));
      }
      const auto assemblyStart = CoronaryClock::now();
      m_flowGN.assemble();
      m_timing.assembly = secondsSince(assemblyStart);
      if (!m_flowGNFieldSplitsSet)
      {
        if (isRoot())
          ThreeDInfo() << "Creating field splits ..." << Alert::Raise;
        m_flowGN.setFieldSplits();
        m_flowGNFieldSplitsSet = true;
      }
      const auto solveStart = CoronaryClock::now();
      m_flowGN.solve(m_flowGNKSP);
      m_timing.solve = secondsSince(solveStart);
      PetscErrorCode ierr = KSPGetConvergedReason(m_flowGNKSP.getHandle(), &reason);
      assert(ierr == PETSC_SUCCESS);
      (void)ierr;
      m_conformationIts = 1;
      m_psiIncrement = 0.0;

      m_uIt.setData(m_u.getSolution().getData());
      const auto subscaleStart = CoronaryClock::now();
      advanceSubscales();
      m_timing.vms += secondsSince(subscaleStart);
      advanceHistory();
      m_speed = std::max(std::abs(m_uOld.max()), std::abs(m_uOld.min()));
      m_stress = 0.0;
      const Real guard =
        m_cfg.maxVelocityFactor * m_meanVelocity * std::max<Real>(1.0, m_inflow.getPeak());
      return reason > 0 && std::isfinite(m_speed) && m_speed <= guard;
    }

    if (trace)
    {
      ThreeDInfo() << "Assembling the flow system ("
                   << (m_vh.getSize() + 2 * m_sh.getSize() + m_tauh.getSize())
                   << " unknowns) ..." << Alert::Raise;
      std::cout.flush();
    }

    PetscErrorCode ierr = PETSC_SUCCESS;
    ::Vec increment = PETSC_NULLPTR;
    ierr = VecDuplicate(m_psiIt.getData(), &increment);
    assert(ierr == PETSC_SUCCESS);
    ::Vec incrementT = PETSC_NULLPTR;
    ierr = VecDuplicate(m_psiTIt.getData(), &incrementT);
    assert(ierr == PETSC_SUCCESS);
    ::Vec uIncrement = PETSC_NULLPTR;
    ierr = VecDuplicate(m_uIt.getData(), &uIncrement);
    assert(ierr == PETSC_SUCCESS);
    m_timing.assembly = 0.0;
    m_timing.solve = 0.0;
    m_conformationIts = 0;
    // Newton starts from x^n (BDF1) or from 2 x^n - x^{n-1} (BDF2). The
    // extrapolation of psi is skipped on the second step: the start from rest
    // with a non-zero inlet conformation makes psi^1 - psi^0 a jump, and 2 psi^1
    // a poor guess (Newton diverged for the "gsptt" fluid).
    m_uIt.setData(m_uAdv.getData());
    if (m_cfg.timeOrder == 2)
      combine(2.0, m_pN.getData(), -1.0, m_pNm1.getData(), m_pIt.getData());
    if (m_cfg.timeOrder == 2 && m_step >= 2)
    {
      combine(2.0, m_psiOld.getData(), -1.0, m_psiNm1.getData(), m_psiIt.getData());
      combine(2.0, m_psiTOld.getData(), -1.0, m_psiTNm1.getData(), m_psiTIt.getData());
      ++m_psiRevision;
    }
    for (int k = 0; k < std::max(1, m_cfg.conformationIterations); ++k)
    {
      if (m_cfg.timeOrder == 2 && k == 0)
      {
        // The split terms at the extrapolation (u*, p*, psi*).
        const auto projStart = CoronaryClock::now();
        projectSplitTerms(m_pIt, static_cast<unsigned>(m_cfg.bdf2Extrapolate));
        m_timing.vms += secondsSince(projStart);
      }
      const auto assemblyStart = CoronaryClock::now();
      m_flow.assemble();
      m_timing.assembly += secondsSince(assemblyStart);

      if (!m_flowFieldSplitsSet)
      {
        if (isRoot())
          ThreeDInfo() << "Creating field splits ..." << Alert::Raise;
        m_flow.setFieldSplits();
        m_flowFieldSplitsSet = true;
      }

      const auto solveStart = CoronaryClock::now();
      m_flow.solve(m_flowKSP);
      m_timing.solve += secondsSince(solveStart);

      ierr = KSPGetConvergedReason(m_flowKSP.getHandle(), &reason);
      assert(ierr == PETSC_SUCCESS);
      if (reason <= 0)
        break;

      // The Newton step is measured on the whole psi = (psi_P, psi_t).
      ierr = VecWAXPY(increment, -1.0, m_psiIt.getData(), m_psi.getSolution().getData());
      assert(ierr == PETSC_SUCCESS);
      ierr = VecWAXPY(incrementT, -1.0, m_psiTIt.getData(), m_psiT.getSolution().getData());
      assert(ierr == PETSC_SUCCESS);
      Real stepP = 0.0, stepT = 0.0, scaleP = 0.0, scaleT = 0.0;
      ierr = VecNorm(increment, NORM_INFINITY, &stepP);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(incrementT, NORM_INFINITY, &stepT);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(m_psiIt.getData(), NORM_INFINITY, &scaleP);
      assert(ierr == PETSC_SUCCESS);
      ierr = VecNorm(m_psiTIt.getData(), NORM_INFINITY, &scaleT);
      assert(ierr == PETSC_SUCCESS);
      const Real stepSize = std::max(stepP, stepT);
      const Real psiScale = std::max(scaleP, scaleT);
      const Real omega = (std::isfinite(stepSize) && stepSize > m_cfg.newtonMaxStep)
        ? m_cfg.newtonMaxStep / stepSize : 1.0;
      m_psiIncrement = stepSize / std::max<Real>(1.0, psiScale);
      axpy(omega, increment, m_psiIt.getData());
      axpy(omega, incrementT, m_psiTIt.getData());
      ierr = VecWAXPY(uIncrement, -1.0, m_uIt.getData(), m_u.getSolution().getData());
      assert(ierr == PETSC_SUCCESS);
      axpy(omega, uIncrement, m_uIt.getData());
      ++m_psiRevision;
      ++m_conformationIts;

      if (trace)
        KSPInfo() << "Newton " << m_conformationIts << ": max|dpsi| = " << stepSize
                  << " (hoop " << stepT << ")" << (omega < 1.0 ? " (damped)" : "")
                  << Alert::Raise;
      if (!std::isfinite(m_psiIncrement) ||
          (omega == 1.0 && m_psiIncrement < m_cfg.conformationTolerance))
        break;
    }
    ierr = VecDestroy(&increment);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecDestroy(&incrementT);
    assert(ierr == PETSC_SUCCESS);
    ierr = VecDestroy(&uIncrement);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;

    if (isRoot() && m_conformationIts >= m_cfg.conformationIterations &&
        m_psiIncrement >= 100.0 * m_cfg.conformationTolerance)
      Alert::Warning() << "[log] Newton stopped after " << m_conformationIts
                       << " iterations with max|dpsi| = " << m_psiIncrement << Alert::Raise;

    const auto subscaleStart = CoronaryClock::now();
    advanceSubscales();
    m_timing.vms += secondsSince(subscaleStart);
    advanceHistory();
    m_u.getSolution().setData(m_uIt.getData());
    m_psi.getSolution().setData(m_psiIt.getData());
    m_psiT.getSolution().setData(m_psiTIt.getData());
    ++m_psiRevision;
    updateConformation();

    m_speed = std::max(std::abs(m_uOld.max()), std::abs(m_uOld.min()));
    m_stress = std::max({ std::abs(m_sigma.max()), std::abs(m_sigma.min()),
      std::abs(m_sigmaT.max()), std::abs(m_sigmaT.min()) });

    const Real guard =
      m_cfg.maxVelocityFactor * m_meanVelocity * std::max<Real>(1.0, m_inflow.getPeak());
    return reason > 0 && std::isfinite(m_speed) && m_speed <= guard;
  }

  void ArterialLesionAxiViscousLogImplicit::computeWallShear()
  {
    const auto shearStart = CoronaryClock::now();
    const auto& uSol = m_u.getSolution();

    const auto jac = Jacobian(uSol);
    const auto offDiagonal = Component(jac, 0, 1) + Component(jac, 1, 0);
    projectVector(VectorFunction(2.0 * Component(jac, 0, 0), offDiagonal), m_symRec0);
    projectVector(VectorFunction(offDiagonal, 2.0 * Component(jac, 1, 1)), m_symRec1);

    m_wssProjection.assemble();
    m_wssProjection.solve(m_wssKSP);

    const size_t dim = m_mesh.getSpaceDimension();
    const size_t faceDim = m_mesh.getDimension() - 1;
    const auto onWall = [this, faceDim](const Polytope& facet) {
      const auto a = m_mesh.getAttribute(faceDim, facet.getIndex());
      return a && m_wallSet.count(*a);
    };

    const auto& wssSol = m_wssTrial.getSolution();
    m_wss = Math::SpatialVector<Real>{{0.0, 0.0}};
    m_wss.project(Region::Boundary,
      VectorFunction(dim,
        [&wssSol, dim](const Point& p) -> Math::SpatialVector<Real> {
          const auto w = wssSol.getValue(p);
          Math::SpatialVector<Real> out(dim);
          for (Index c = 0; c < static_cast<Index>(dim); ++c)
            out(c) = w(c);
          return out;
        }),
      onWall);

    axpy(m_dt, m_wss.getData(), m_netShear.getData());
    m_shearMagnitude.project(Sqrt(Dot(m_wss, m_wss)));
    axpy(m_dt, m_shearMagnitude.getData(), m_absShear.getData());

    m_timing.shear = secondsSince(shearStart);
  }

  void ArterialLesionAxiViscousLogImplicit::closeCycle(Real elapsed)
  {
    if (elapsed <= 0.0)
      return;

    const size_t faceDim = m_mesh.getDimension() - 1;
    const auto onWall = [this, faceDim](const Polytope& facet) {
      const auto a = m_mesh.getAttribute(faceDim, facet.getIndex());
      return a && m_wallSet.count(*a);
    };

    m_tawss = Real(0);
    m_osi = Real(0);

    m_tawss.project(Region::Boundary,
      RealFunction([this, elapsed](const Point& p) -> Real {
        return m_absShear.getValue(p) / elapsed;
      }),
      onWall);

    m_osi.project(Region::Boundary, RealFunction([this](const Point& p) -> Real {
      const Real abs = m_absShear.getValue(p);
      if (abs <= 0.0)
        return 0.0;
      const auto net = m_netShear.getValue(p);
      const Real mag = std::sqrt(Math::dot(net, net));
      return std::clamp<Real>(0.5 * (1.0 - mag / abs), 0.0, 0.5);
    }),
      onWall);

    const auto zeroWithGhosts = [](::Vec& v) {
      PetscErrorCode e = VecZeroEntries(v);
      assert(e == PETSC_SUCCESS);
      e = VecGhostUpdateBegin(v, INSERT_VALUES, SCATTER_FORWARD);
      assert(e == PETSC_SUCCESS);
      e = VecGhostUpdateEnd(v, INSERT_VALUES, SCATTER_FORWARD);
      assert(e == PETSC_SUCCESS);
      (void)e;
    };

    // The same indices on the lesion wall only.
    const auto onLesion = [this, faceDim](const Polytope& facet) {
      const auto a = m_mesh.getAttribute(faceDim, facet.getIndex());
      return a && *a == m_cfg.labels.lesion;
    };
    m_tawssLesion = Real(0);
    m_osiLesion = Real(0);
    m_tawssLesion.project(Region::Boundary,
      RealFunction([this](const Point& p) -> Real { return m_tawss.getValue(p); }), onLesion);
    m_osiLesion.project(Region::Boundary,
      RealFunction([this](const Point& p) -> Real { return m_osi.getValue(p); }), onLesion);

    zeroWithGhosts(m_netShear.getData());
    zeroWithGhosts(m_absShear.getData());
  }

  void ArterialLesionAxiViscousLogImplicit::computeFluxes()
  {
    const auto normal = BoundaryNormal(m_mesh);
    const auto& uSol = m_u.getSolution();
    const auto& r = m_radius;

    // Q = 2 pi int u . n r ds (m^3/s); n is outward, so the inlet is negated.
    m_flux = BoundaryIntegral(r * Dot(uSol, normal), m_qFlux).over(m_cfg.labels.inlet);
    m_flux.assemble();
    m_qIn = -2.0 * M_PI * m_flux(m_one);

    m_flux = BoundaryIntegral(r * Dot(uSol, normal), m_qFlux).over(m_cfg.labels.outlet);
    m_flux.assemble();
    m_qOut = 2.0 * M_PI * m_flux(m_one);

    // Area-averaged pressures: int p r ds / int r ds.
    m_flux = BoundaryIntegral(r * m_p.getSolution(), m_qFlux).over(m_cfg.labels.inlet);
    m_flux.assemble();
    m_inletPressure = m_flux(m_one) / m_inletMeasure;

    m_flux = BoundaryIntegral(r * m_p.getSolution(), m_qFlux).over(m_cfg.labels.outlet);
    m_flux.assemble();
    m_outletMeanPressure = m_flux(m_one) / m_outletMeasure;
  }

  void ArterialLesionAxiViscousLogImplicit::writeCSVHeader()
  {
    m_csv << "t,cycle,qTarget,qIn,qOut,pInletMean,pOutletMean,dp,maxU,maxSigma,"
          << "newtonIts,dpsi,maxTAWSS,maxOSI,maxTAWSSLesion,maxOSILesion\n";
  }

  void ArterialLesionAxiViscousLogImplicit::writeCSVRow(int cycle)
  {
    const Real tawss = m_tawss.max();
    const Real osi = m_osi.max();
    const Real tawssLesion = m_tawssLesion.max();
    const Real osiLesion = m_osiLesion.max();

    if (!isRoot())
      return;

    const Real area = 0.25 * M_PI * m_cfg.diameter * m_cfg.diameter;
    const Real qTarget = m_meanVelocity * area * m_inflowNow;
    m_csv << m_t << ',' << cycle << ',' << qTarget << ',' << m_qIn << ',' << m_qOut << ','
          << m_inletPressure << ',' << m_outletMeanPressure << ','
          << (m_inletPressure - m_outletMeanPressure) << ',' << m_speed << ',' << m_stress
          << ',' << m_conformationIts << ',' << m_psiIncrement << ',' << tawss << ',' << osi
          << ',' << tawssLesion << ',' << osiLesion << '\n';
    m_csv.flush();
  }

  int ArterialLesionAxiViscousLogImplicit::run()
  {
    if (!m_initialized)
      initialize();

    const int stepsPerCycle = m_cfg.stepsPerCycle;
    const int totalSteps = m_cfg.cycles * stepsPerCycle;

    if (isRoot())
      Alert::Info() << "[run] " << m_cfg.cycles << " cycles of " << stepsPerCycle
                    << " steps (" << totalSteps << " total), inflow ramped over "
                    << m_cfg.rampCycles << " cycle(s); XDMF every " << m_cfg.outputEvery
                    << " steps and at every cycle boundary" << Alert::Raise;

    Real cycleElapsed = 0.0;
    const auto runStart = CoronaryClock::now();

    for (int step = 0; step < totalSteps; ++step)
    {
      m_step = step;
      m_timing = Timing{};
      const auto stepStart = CoronaryClock::now();

      m_t += m_dt;
      const int cycle = step / stepsPerCycle;
      const bool endOfCycle = (step % stepsPerCycle == stepsPerCycle - 1);
      m_inflowNow = inflowFactor(m_t);

      if (!solveFlow())
      {
        Alert::Exception() << "[flow] diverged at step " << (step + 1)
                           << ": max|u| = " << m_speed << " m/s = "
                           << (m_speed / m_meanVelocity) << " Ubar" << Alert::Raise;
        return 1;
      }

      computeWallShear();
      cycleElapsed += m_dt;

      const auto fluxStart = CoronaryClock::now();
      computeFluxes();
      m_timing.fluxes = secondsSince(fluxStart);

      if (endOfCycle)
      {
        closeCycle(cycleElapsed);
        cycleElapsed = 0.0;

        const Real maxTawss = m_tawss.max();
        const Real maxOsi = m_osi.max();
        const Real lesionTawss = m_tawssLesion.max();
        const Real lesionOsi = m_osiLesion.max();
        if (isRoot())
          Alert::Info() << "[cycle " << (cycle + 1) << "/" << m_cfg.cycles
                        << "] maxTAWSS=" << maxTawss << " Pa  maxOSI=" << maxOsi
                        << "  lesion: maxTAWSS=" << lesionTawss << " Pa  maxOSI=" << lesionOsi
                        << Alert::Raise;
      }

      writeCSVRow(cycle);

      const bool output =
        endOfCycle || (m_cfg.outputEvery > 0 && step % m_cfg.outputEvery == 0);
      if (output)
      {
        const auto outputStart = CoronaryClock::now();
        m_xdmf.write(m_t).flush();
        m_timing.output = secondsSince(outputStart);
      }

      m_timing.total = secondsSince(stepStart);

      if (isRoot() && (m_step < 3 || step % 20 == 0 || endOfCycle))
      {
        const Real elapsed = secondsSince(runStart);
        const Real perStep = elapsed / static_cast<Real>(step + 1);

        Alert::Info() << "---- Step " << (step + 1) << "/" << totalSteps << "  cycle "
                      << (cycle + 1) << "/" << m_cfg.cycles << "  t = " << m_t << " s"
                      << Alert::Raise;
        Alert::Info() << "[axi] q=" << m_inflowNow << "  qIn=" << m_qIn << "  qOut=" << m_qOut
                      << " m^3/s  max|u|=" << m_speed << " m/s  max|sigma|=" << m_stress
                      << " Pa  dp=" << (m_inletPressure - m_outletMeanPressure)
                      << " Pa  newton=" << m_conformationIts << " (|dpsi|=" << m_psiIncrement
                      << ")" << Alert::Raise;
        Alert::Info() << "[timing] vms=" << m_timing.vms << "  asm=" << m_timing.assembly
                      << "  ksp=" << m_timing.solve << "  wss=" << m_timing.shear
                      << "  flux=" << m_timing.fluxes << "  out=" << m_timing.output
                      << "  total=" << m_timing.total << " s  |  ETA "
                      << (perStep * (totalSteps - step - 1) / 60.0) << " min" << Alert::Raise;
        std::cout.flush();
      }
    }

    m_xdmf.close();
    if (isRoot())
      m_csv.close();

    return 0;
  }
}

int main(int argc, char** argv)
{
  PetscInitialize(&argc, &argv, PETSC_NULLPTR, PETSC_NULLPTR);

  const auto setPETScDefault = [](const char* name, const char* value) {
    PetscBool set = PETSC_FALSE;
    PetscErrorCode ierr = PetscOptionsHasName(PETSC_NULLPTR, PETSC_NULLPTR, name, &set);
    if (ierr == PETSC_SUCCESS && !set)
      ierr = PetscOptionsSetValue(PETSC_NULLPTR, name, value);
    assert(ierr == PETSC_SUCCESS);
    (void)ierr;
  };

  setPETScDefault("-ksp_type", "preonly");
  setPETScDefault("-pc_type", "lu");
  setPETScDefault("-pc_factor_mat_solver_type", "mumps");
  setPETScDefault("-mat_mumps_icntl_20", "0");
  setPETScDefault("-mat_mumps_icntl_21", "0");

  boost::mpi::environment env(argc, argv);
  boost::mpi::communicator world(PETSC_COMM_WORLD, boost::mpi::comm_attach);
  Rodin::Context::MPI context(env, world);

  try
  {
    int status = 0;

    {
      using Simulation = Rodin::Examples::ViscoelasticFluids::ArterialLesionAxiViscousLogImplicit;
      Simulation::Config cfg;

      const auto getString = [](const char* name, std::string& out) {
        char buffer[1024];
        PetscBool set = PETSC_FALSE;
        PetscOptionsGetString(PETSC_NULLPTR, PETSC_NULLPTR, name, buffer, sizeof(buffer), &set);
        if (set)
          out = buffer;
      };
      const auto getReal = [](const char* name, Rodin::Real& out) {
        PetscBool set = PETSC_FALSE;
        PetscReal value = 0.0;
        PetscOptionsGetReal(PETSC_NULLPTR, PETSC_NULLPTR, name, &value, &set);
        if (set)
          out = value;
      };
      const auto getInt = [](const char* name, int& out) {
        PetscBool set = PETSC_FALSE;
        PetscInt value = 0;
        PetscOptionsGetInt(PETSC_NULLPTR, PETSC_NULLPTR, name, &value, &set);
        if (set)
          out = static_cast<int>(value);
      };
      const auto getBool = [](const char* name, bool& out) {
        PetscBool set = PETSC_FALSE;
        PetscBool value = PETSC_FALSE;
        PetscOptionsGetBool(PETSC_NULLPTR, PETSC_NULLPTR, name, &value, &set);
        if (set)
          out = (value == PETSC_TRUE);
      };

      getString("-al_mesh", cfg.meshPath);
      getString("-al_xdmf", cfg.xdmfBasename);
      getString("-al_csv", cfg.csvPath);
      getString("-al_waveform", cfg.flowWaveformPath);

      getReal("-al_diameter", cfg.diameter);
      getReal("-al_rho", cfg.rho);
      getReal("-al_eta_s", cfg.oldroydB.etaS);
      getReal("-al_eta_p", cfg.oldroydB.etaP);
      getReal("-al_lambda", cfg.oldroydB.lambda);
      getReal("-al_lambda0_factor", cfg.oldroydB.lambda0Factor);
      getReal("-al_lambda0_min", cfg.oldroydB.lambda0Min);
      getReal("-al_ptt_epsilon", cfg.oldroydB.pttEpsilon);

      getReal("-al_re", cfg.reynolds);
      getReal("-al_wo", cfg.womersley);
      getReal("-al_amplitude", cfg.amplitude);
      getReal("-al_wi", cfg.weissenberg);
      getReal("-al_de", cfg.deborah);
      getReal("-al_ramp_cycles", cfg.rampCycles);
      getInt("-al_harmonics", cfg.harmonics);
      getInt("-al_steps_per_cycle", cfg.stepsPerCycle);
      getInt("-al_cycles", cfg.cycles);
      getInt("-al_time_order", cfg.timeOrder);
      getInt("-al_bdf2_extrapolate", cfg.bdf2Extrapolate);
      getInt("-al_output_every", cfg.outputEvery);

      getReal("-al_outlet_pressure", cfg.outletPressure);
      getReal("-al_axis_penalty", cfg.axisPenalty);
      getReal("-al_vms_scale", cfg.vmsScale);
      getReal("-al_graddiv_scale", cfg.gradDivScale);
      getReal("-al_pressure_scale", cfg.pressureScale);
      getReal("-al_stress_div_scale", cfg.stressDivScale);
      getReal("-al_stress_scale", cfg.stressScale);
      getInt("-al_conformation_its", cfg.conformationIterations);
      getReal("-al_conformation_tol", cfg.conformationTolerance);
      getReal("-al_newton_max_step", cfg.newtonMaxStep);
      getReal("-al_max_velocity_factor", cfg.maxVelocityFactor);
      getString("-al_fluid", cfg.fluid);
      getReal("-al_eta_ref", cfg.etaRef);
      getReal("-al_cy_eta_zero", cfg.carreauYasuda.etaZero);
      getReal("-al_cy_eta_inf", cfg.carreauYasuda.etaInf);
      getReal("-al_cy_lambda", cfg.carreauYasuda.lambda);
      getReal("-al_cy_n", cfg.carreauYasuda.n);
      getReal("-al_cy_a", cfg.carreauYasuda.a);
      getBool("-al_vms", cfg.useVMS);
      getBool("-al_inlet_conformation", cfg.inletConformation);
      getBool("-al_inlet_developed_conformation", cfg.inletDevelopedConformation);
      getBool("-al_trace_newton", cfg.traceNewton);

      Simulation simulation(context, cfg);
      status = simulation.initialize().run();
    }

    PetscFinalize();
    return status;
  }
  catch (const std::exception& e)
  {
    std::cerr << "Fatal error: " << e.what() << "\n";
    PetscFinalize();
    return 1;
  }
}
