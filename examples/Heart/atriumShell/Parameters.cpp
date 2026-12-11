/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Parameters.h"

#include <cmath>

#include <Rodin/PETSc.h>

#include <Rodin/Alert.h>

#include "Solid/ProblemData.h"

namespace Rodin::Examples::Heart::AtriumShell
{
  Atrium::SolidParameters Parameters::wallDefaults()
  {
    // Table 3 of Ruz et al., A 3D-shell model of left atrial electromechanics,
    // in kPa and s, with kappa = 2 mu_v. The stiffness scales are multiplied
    // by 1.5, the ratio of its wall thickness (about 1.5 mm) to that of this
    // mesh; the contractility is raised from 2000 kPa to an active emptying
    // of about 15 mL (11 % of the volume).
    Atrium::SolidParameters wall;
    wall.passive.matrixScale = 9;
    wall.passive.matrixExponent = 5.5;
    wall.passive.fiberScale = 18;
    wall.passive.fiberExponent = 11.75;
    wall.passive.volumePenalty = 200;
    wall.viscosity = 1;
    wall.activeStiffness = 50;
    wall.crossBridgeStiffness = 100;
    wall.contractility = 12000;
    wall.activeDamping = 0.1;
    wall.destructionRate = 3;
    wall.speed = 800;
    return wall;
  }

  size_t Parameters::getStepCount() const
  {
    return steps > 0 ? steps
                     : static_cast<size_t>(std::llround(cycles * period / timeStep));
  }

  Parameters Parameters::fromOptions()
  {
    Parameters out;
    PetscErrorCode ierr = PETSC_SUCCESS;
    const PetscErrorCode optionError = [&]() -> PetscErrorCode {
      PetscFunctionBeginUser;
      PetscOptionsBegin(PETSC_COMM_WORLD, nullptr,
        "AtriumShell: electromechanical atrial wall coupled to the 0D circulation",
        nullptr);
      // A PETSc error while parsing an option is fatal.
      const auto check = [&](const char* name) {
        if (ierr != PETSC_SUCCESS)
        {
          Alert::Exception() << "Cannot parse " << name << " (PETSc error " << ierr
                             << ")" << Alert::Raise;
        }
      };
      const auto real = [&](const char* name, const char* description, Real& value) {
        ierr = PetscOptionsReal(name, description, nullptr, value, &value, nullptr);
        check(name);
      };
      const auto size = [&](const char* name, const char* description, size_t& value) {
        PetscInt parsed = static_cast<PetscInt>(value);
        ierr = PetscOptionsInt(name, description, nullptr, parsed, &parsed, nullptr);
        check(name);
        if (parsed < 0)
          Alert::Exception() << name << " must be nonnegative" << Alert::Raise;
        value = static_cast<size_t>(parsed);
      };
      const auto boolean = [&](const char* name, const char* description, bool& value) {
        PetscBool parsed = value ? PETSC_TRUE : PETSC_FALSE;
        ierr = PetscOptionsBool(name, description, nullptr, parsed, &parsed, nullptr);
        check(name);
        value = parsed == PETSC_TRUE;
      };
      const auto string = [&](const char* name, const char* description,
                            std::string& value) {
        char buffer[PETSC_MAX_PATH_LEN];
        PetscBool set = PETSC_FALSE;
        ierr = PetscOptionsString(
          name, description, nullptr, value.c_str(), buffer, sizeof(buffer), &set);
        check(name);
        if (set)
          value = buffer;
      };

      string("-shell_mesh", "MEDIT wedge mesh of the wall (mm)", out.meshPath);
      string("-shell_output", "Output directory", out.outputDirectory);
      real("-shell_dt", "Time step (s)", out.timeStep);
      real("-shell_cycles", "Cardiac cycles, when -shell_steps is zero", out.cycles);
      size("-shell_steps", "Time steps; zero selects the cycles", out.steps);
      size("-shell_output_every", "Field output interval in steps", out.outputEvery);
      real("-shell_period", "Cardiac period (s)", out.period);
      size(
        "-shell_quadrature_order", "Order of the volume quadrature", out.quadratureOrder);

      auto& wall = out.wall;
      real(
        "-shell_matrix_scale", "Demiray matrix scale a (kPa)", wall.passive.matrixScale);
      real("-shell_matrix_exponent", "Demiray matrix exponent b",
        wall.passive.matrixExponent);
      real("-shell_fiber_scale", "Fiber scale a_f (kPa)", wall.passive.fiberScale);
      real("-shell_fiber_exponent", "Fiber exponent b_f", wall.passive.fiberExponent);
      real("-shell_volume_penalty", "Volume penalty mu_v of the compressible wall (kPa)",
        wall.passive.volumePenalty);
      boolean("-shell_incompressible", "Impose J = 1 with the pressure as multiplier",
        out.incompressible);
      real("-shell_viscosity", "Kelvin-Voigt viscosity (kPa s)", wall.viscosity);
      real("-shell_density", "Reference density (kg/m^3)", wall.density);
      real("-shell_active_stiffness", "Serial stiffness E_s (kPa)", wall.activeStiffness);
      real("-shell_active_damping", "Contractile damping (kPa s)", wall.activeDamping);
      real("-shell_cross_bridge_stiffness", "Cross-bridge stiffness source k_0 (kPa)",
        wall.crossBridgeStiffness);
      real("-shell_contractility", "Contractility sigma_0 (kPa)", wall.contractility);
      real("-shell_destruction_rate", "Cross-bridge destruction factor",
        wall.destructionRate);
      real("-shell_wave_speed", "Speed of the plane activation wave (mm/s)", wall.speed);
      real("-shell_activation_onset",
        "Time of the cycle of the earliest activation (s)", out.activationOnset);
      auto& conduction = out.conduction;
      const char* const models[] = {"plane", "eikonal"};
      PetscInt model = static_cast<PetscInt>(conduction.model);
      ierr = PetscOptionsEList("-shell_activation_model", "Activation sequence", nullptr,
        models, 2, models[model], &model, nullptr);
      check("-shell_activation_model");
      conduction.model = static_cast<ActivationModel>(model);
      real("-shell_cv_longitudinal", "Conduction velocity along the fibers (mm/s)",
        conduction.longitudinalSpeed);
      real("-shell_cv_transverse", "Conduction velocity across the fibers (mm/s)",
        conduction.transverseSpeed);
      const auto site = [&](const char* name, const char* description, Atrium::Vec& value) {
        PetscReal x[3] = {value(0), value(1), value(2)};
        PetscInt components = 3;
        PetscBool given = PETSC_FALSE;
        ierr = PetscOptionsRealArray(name, description, nullptr, x, &components, &given);
        check(name);
        if (given && components != 3)
          Alert::Exception() << name << " requires x,y,z" << Alert::Raise;
        value = Atrium::Vec(x[0], x[1], x[2]);
      };
      site("-shell_bachmann_site", "Insertion of Bachmann's bundle x,y,z (mm)",
        conduction.bachmannSite);
      site("-shell_septal_site", "Posterior septal breakthrough x,y,z (mm)",
        conduction.septalSite);
      real("-shell_septal_delay", "Septal breakthrough after Bachmann's bundle (s)",
        conduction.septalDelay);
      real("-shell_site_radius", "Radius of the breakthrough sites (mm)",
        conduction.siteRadius);
      real("-shell_apex_radius", "Appendage apex patch radius (mm)", wall.apexRadius);
      PetscReal apex[3] = {
        wall.appendageApex(0), wall.appendageApex(1), wall.appendageApex(2)};
      PetscInt count = 3;
      PetscBool set = PETSC_FALSE;
      ierr = PetscOptionsRealArray(
        "-shell_apex", "Appendage apex x,y,z (mm)", nullptr, apex, &count, &set);
      check("-shell_apex");
      if (set && count != 3)
        Alert::Exception() << "-shell_apex requires x,y,z" << Alert::Raise;
      for (size_t i = 0; i < 3; ++i)
        wall.appendageApex(i) = apex[i];

      auto& stabilization = out.stabilization;
      real("-shell_c1", "tau_1 = c1 h^2 / mu", stabilization.c1);
      real("-shell_c2", "tau_2 = c2 mu", stabilization.c2);
      real("-shell_c3", "Factor of tau_3 (u-p-S)", stabilization.c3);
      const char* const sizes[] = {"min_edge", "max_edge"};
      PetscInt choice = static_cast<PetscInt>(stabilization.elementSize);
      ierr = PetscOptionsEList("-shell_element_size", "Element size of tau_1", nullptr,
        sizes, 2, sizes[choice], &choice, nullptr);
      check("-shell_element_size");
      stabilization.elementSize = static_cast<ElementSize>(choice);
      const char* const forms[] = {"constant", "slenderness"};
      choice = static_cast<PetscInt>(stabilization.stress);
      ierr = PetscOptionsEList("-shell_tau3", "Form of tau_3", nullptr, forms, 2,
        forms[choice], &choice, nullptr);
      check("-shell_tau3");
      stabilization.stress = static_cast<StressStabilization>(choice);

      auto& veins = out.veins;
      real("-shell_vein_base", "Venous pressure floor (mmHg)", veins.base);
      real("-shell_vein_a", "Venous a wave amplitude (mmHg)", veins.aAmplitude);
      real("-shell_vein_a_time", "Centre of the a wave (s)", veins.aTime);
      real("-shell_vein_a_width", "Width of the a wave (s)", veins.aWidth);
      real("-shell_vein_v", "Venous v wave amplitude (mmHg)", veins.vAmplitude);
      real("-shell_vein_v_time", "Centre of the v wave (s)", veins.vTime);
      real("-shell_vein_v_width", "Width of the v wave (s)", veins.vWidth);
      real("-shell_vein_resistance", "Venous resistance (mmHg s/mL)", veins.resistance);
      // No default value: PETSc rejects a NaN one, so the flag tells if it is given.
      Real initialPressure = 0;
      PetscBool given = PETSC_FALSE;
      ierr = PetscOptionsReal("-shell_initial_pressure",
        "Initial cavity pressure (mmHg); default: balanced venous and mitral flows",
        nullptr, initialPressure, &initialPressure, &given);
      check("-shell_initial_pressure");
      if (given)
        out.initialPressure = initialPressure;

      real("-shell_ring_stiffness", "Mitral ring spring (kPa/mm)", out.ring.stiffness);
      real("-shell_ring_damping", "Mitral ring dashpot (kPa s/mm)", out.ring.damping);

      boolean("-shell_prestress", "Inflate statically to the initial pressure",
        out.prestress.enabled);
      size("-shell_prestress_steps", "Inverse of the largest prestress load increment",
        out.prestress.steps);
      real("-shell_prestress_min_increment", "Smallest prestress load increment",
        out.prestress.minimumIncrement);

      real("-shell_atol", "Newton absolute residual tolerance",
        out.newton.absoluteTolerance);
      real("-shell_rtol", "Newton relative residual tolerance",
        out.newton.relativeTolerance);
      size("-shell_newton_max_it", "Newton iterations per step",
        out.newton.maximumIterations);
      size("-shell_rebuild_iterations",
        "Krylov iterations above which the kept preconditioner is rebuilt",
        out.newton.preconditionerIterations);
      size("-shell_jacobian_lag",
        "Newton iterations between assemblies of the matrix in the dynamics",
        out.newton.jacobianLag);
      boolean("-shell_check_jacobian",
        "Taylor test of the Newton matrix after the prestress, then stop",
        out.checkJacobian);
      PetscOptionsEnd();
      PetscFunctionReturn(PETSC_SUCCESS);
    }();
    if (optionError != PETSC_SUCCESS)
    {
      Alert::Exception() << "Cannot parse the -shell_ options (PETSc error "
                         << optionError << ")" << Alert::Raise;
    }
    (void)ierr;

    out.wall.baseLabel = 6;
    out.wall = Atrium::validateParameters(out.wall);
    const auto positive = [](Real value) { return std::isfinite(value) && value > 0; };
    const auto nonnegative = [](
                               Real value) { return std::isfinite(value) && value >= 0; };
    if (!positive(out.timeStep) || !positive(out.period) || out.getStepCount() == 0 ||
      out.meshPath.empty() || out.outputDirectory.empty() || out.quadratureOrder == 0)
      Alert::Exception() << "Invalid -shell_ run parameters" << Alert::Raise;
    if (!nonnegative(out.stabilization.c1) || !nonnegative(out.stabilization.c2) ||
      !nonnegative(out.stabilization.c3))
    {
      Alert::Exception() << "The stabilization constants must be nonnegative"
                         << Alert::Raise;
    }
    if (!positive(out.veins.resistance) || !positive(out.veins.aWidth) ||
      !positive(out.veins.vWidth))
    {
      Alert::Exception() << "The venous resistance and wave widths must be positive"
                         << Alert::Raise;
    }
    const auto& conduction = out.conduction;
    if (!positive(conduction.longitudinalSpeed) || !positive(conduction.transverseSpeed) ||
      !positive(conduction.siteRadius) ||
      !nonnegative(conduction.septalDelay) || !conduction.bachmannSite.allFinite() ||
      !conduction.septalSite.allFinite())
      Alert::Exception() << "Invalid eikonal activation parameters" << Alert::Raise;
    if (!nonnegative(out.ring.stiffness) || !nonnegative(out.ring.damping))
      Alert::Exception() << "The ring support must be nonnegative" << Alert::Raise;
    if (out.prestress.steps == 0 || !positive(out.prestress.minimumIncrement) ||
      out.prestress.minimumIncrement > 1)
      Alert::Exception() << "Invalid prestress load stepping" << Alert::Raise;
    if (!out.incompressible && !positive(out.wall.passive.volumePenalty))
    {
      Alert::Exception() << "The compressible wall needs a positive volume penalty"
                         << Alert::Raise;
    }
    return out;
  }
}
