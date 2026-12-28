# Study log of the FSI examples

Working record of the review of the fluid--structure examples. Read it before
analysing or changing any of them, and append what each review establishes.
Entries state what was measured and what was not.

## Codes and formulations

| Driver | Scheme | Mesh of the equations |
| --- | --- | --- |
| `PETSc/PDEs/{Seq,MPI}_BDF1_ALE_FSI_Monolithic` | Monolithic, backward Euler | Reference |
| `PETSc/PDEs/Seq_BDF1_ALE_FSI` | Semi-implicit projection, Dirichlet--Neumann (Fernández, Gerbeau, Grandmont) | Fluid on \(\Omega^{n+1}\), solid on reference |
| `fsi/CoronaryArtery_FSI_Explicit_*` | Robin--Robin with lagged traction (Burman, Durst, Fernández, Guzmán, Ruz) | Fluid on \(\Omega^{n+1}\), solid on reference |
| `fsi/CoronaryArtery_FSI_PETSc_MPI` | Monolithic, Carreau--Yasuda | Reference |
| `poroelastic/CoronaryArtery_Explicit_PoroElastic*` | Robin--Robin, prestressed wall, lumped circulation | Fluid on \(\Omega^{n+1}\), solid on reference |
| `poroelastic/CoronaryArtery_Monolithic_PoroElastic_MPI` | Newton--GMRES on the interface, same models | Fluid on \(\Omega^{n+1}\), solid on reference |

`fsi` and `poroelastic` are in `copos/solvers/coronary/cpu/`, `PETSc` in
`examples/` and `Copos` in `copos/include/`. Shared pieces:

- `PETSc/PDEs/ReferenceALEFluid.h`: pulled-back fluid and its exact tangent.
- `PETSc/PDEs/MeshStepGeometry.h`: exact geometric conservation law on a moved mesh.
- `Copos/Flow/FlowIntegrator.h`: velocity block in one cell integrator.
- `Copos/Flow/SplitSubscales.h`: orthogonal subscales on a moving mesh.
- `Copos/Flow/MeshTransport.h`: mesh velocity averaged over the step, for the
  boundary terms that balance the convective flux.
- `Copos/Flow/PressureTraction.h`: traction with the load of a pressure, for the
  start of the coupling.
- `Copos/Coronary/Mesh.h` and `DistributedMesh.h`: loading, clamped ring and motion of
  the meshes.
- `Copos/Coronary/StartLoad.h`, `Newmark.h` and `MeshLift.h`: equilibrium of the wall
  before the first step, its scheme in time, and the motion of the mesh of the blood.
- `Copos/Coronary/Interface.h` and `InterfaceScatter.h`: twins of the faces and vertices
  of the interface, and the transfer of nodal values between processes.
- `Copos/Coronary/TwinInterface.h`: the Robin terms of the blood and of the wall on two
  meshes with twin faces, and the traction that both share.
- `Copos/Coronary/WallStep.h`: Newton of the wall in the coupling iterations of a step.
- `Copos/Coronary/ArteryLabels.h`: labels of the meshes of the coronary drivers.
- `Copos/Coronary/Ventricle.h`: ventricle and waveforms of the drivers.
- `Copos/Coronary/Windkessel.h` and `TissueOutlet.h`: the two laws of the outlets.
- `Copos/Coronary/TubeViscosity.h`: apparent viscosity of the small vessels.
- `Copos/Coronary/PoroelasticArtery.h`: parameters, options and circulation of the
  poroelastic drivers.

## Rules established

1. The two sides of an interface use one velocity. The fluid boundary moves with
   \((d^{n+1}-d^n)/\Delta t\); a Newmark velocity on either side leaves a slip that
   does not vanish when the coupling converges.
2. Exchange the variational reaction, not a nodal projection of
   \(\sigma n\). With Robin data the reaction is
   \(\lambda^{k}=\lambda^{k-1}+\alpha(u^{k}-\dot d^{k})\). A traction that is
   integrated again comes from a load through the mass matrix of the interface. A
   division by the lumped area changes the load.
3. The geometric conservation law needs the mesh flux averaged over the step.
   Lagging \(\operatorname{div}w\) on \(\Omega^{n+1}\) is first order only.
4. A callable declares no polynomial degree. In a bilinear form the automatic
   quadrature then uses the trial and test orders, and in a linear form only the
   test order. A tangent and its residual written with the same callable are
   integrated differently. Set the order of both with `setOrder`.
5. Read grid functions through `std::as_const` inside callables. The mutable
   `operator[]` marks pending writes and the next assembly rejects them.
6. A SNES state holds one contiguous block per process. Read fields with
   `Problem::getFieldOffset`, not with global offsets.
7. A subscale is orthogonal to the finite element space. Projecting it onto that
   space discards it; store it per cell. The load of a step uses \(\tilde u^n\).
8. The lagged projections of the split terms carry \(\sqrt\tau\) on both sides, so
   the energy telescopes.
9. A stabilization with a lagged projection needs the inertia \(\rho/\Delta t\) in its
   parameter. Without it the pressure relaxes over \(\tau_1\), not over the step.
10. A neo-Hookean tube has a limit pressure close to \(\mu h/R\). Check it before
    blaming the solver for a failed inflation.

## Mandatory Jacobian check

Run it on every driver that is analysed, before and after a change.

```bash
python3 dev/fsi/coronary_tube.py RUN/resources/examples/Heart/CoronaryArtery merged 1 6 3 1
DRIVER ... -snes_max_it 2 -snes_test_jacobian -snes_test_err 1.5e-8 \
  -snes_test_jacobian_view binary:J.bin
python3 dev/fsi/compare_jacobian.py J.bin
```

Repeat with `-snes_test_err 1.5e-10`. PETSc's own norm is dominated by the
eliminated Dirichlet columns and is not the criterion. An exact tangent gives a
mismatch proportional to the step.

## Review of December 2026

Synthetic meshes only: the coronary meshes need Git LFS and were not available.

| Quantity | Before | After |
| --- | --- | --- |
| RR P2/P1, solid tangent mismatch | 1.3e-3 | 3.3e-5, proportional to the step |
| RR MPI, solid tangent mismatch | 1.1e-3 | 2.7e-5 |
| RR P1/P1, slip after 15 corrections (m/s) | 8.1e-3 | 2.3e-5 |
| RR MPI, change after 15 corrections | 6.0e-4 | 9.2e-7 |
| RR P2/P1, 20 steps (s) | 42.0 | 13.1 |
| RR P1/P1, 20 steps (s) | 18.5 | 11.1 |
| RR MPI, 6 steps with 15 corrections (s) | 70.8 | 30.2 |
| DN, 100 steps (s) | 8.4 | 3.7 |
| DN, 200 steps, before raising the quadrature order (s) | 15.3 | 6.0 |
| Reference ALE fluid, residual and tangent assembly (s) | 1.02, 4.11 | 0.49, 2.72 |
| Coronary monolithic | fails at step 1 | tangent exact, 1 = 2 = 3 processes |

The times are wall times of single runs executed next to other runs. The
reference ALE results before and after differ by 4e-15. The Robin--Robin times
also include a change of scheme: a P1 mesh motion and subscales per cell.

The sequential Robin--Robin drivers aborted at their first step before the
review; their baseline is the original code with that access fixed.

Known limits:

- The DN scheme needs \(\rho_sH_s\ge C\rho_fh\). With 6 fluid layers and 200
  steps it fails; with 12 layers it runs.
- The coronary monolithic driver changed scheme: backward Euler replaces Newmark,
  the Oseen mode is gone, and the default wall is the one of the explicit driver.

## Review of the poroelastic drivers

Synthetic tubes again, with the default options. The fluid step of the three
drivers is now the one of `OseenStep` and `SplitSubscales`. Before, it took the
change of volume from the divergence at the new time, projected the subscale onto
the velocity space, loaded the step with the new subscale and stabilized the whole
pressure gradient.

| Quantity | Before | After |
| --- | --- | --- |
| Uniform flow on a moving mesh, acceleration, \(\Delta t=0.02\) | 7.0e-2, order 1.03 | 3.5e-14 |
| Robin pair with a callable coefficient at \(u=w\) | 2.0e-2 | 3.1e-16 |
| Pressure of an accelerated plug, 40 and 80 steps | 0.0732, 0.0542 | 0.0116, 0.0058 |
| Load of the traction at the hand-off, relative defect on a moved cube | 0.16 | 5.0e-13 |
| Explicit, inlet flow at step 1 (mL/min) | -105.8 | 4e-11 |
| The same on a mesh with 1.5 and 2 times the divisions | -59.9, -35.9 | 3e-11, 1e-11 |
| Explicit, slip in 20 steps, largest and root mean square (m/s) | 2.8e-2, 9.4e-3 | 4.6e-3, 2.5e-3 |
| Explicit, largest displacement in 20 steps (m) | 8.33e-5 | 8.07e-5 |
| Explicit, 2 processes | blows up | equal to 1e-6 |
| Monolithic, largest displacement in 20 steps (m) | 7.45e-5 | 8.07e-5 |
| Monolithic, inlet flow at steps 1 and 20 (mL/min) | 2.0, -61.6 | 4e-12, -62.7 |
| Monolithic, pressure drop and inertia at step 6 (Pa) | 9, 348 | 418, 318 |
| Monolithic, 2 processes | 25 Pa at step 1 instead of 1.07e4, fails at step 3 | equal to 1e-11 |

The fluid and the wall are in equilibrium at the hand-off, so the first flow must be
zero. Three errors moved it in the explicit drivers. The common quadrature order of
the Robin pair takes it from -105.8 to -79.1 mL/min, the fluid step to -48.5 and the
traction with the load of the pressure to zero.

The monolithic driver divided the reaction of the fluid by the lumped area of the
nodes and integrated the result again. The load of the wall is now the reaction. The
two couplings give the same largest displacement to 0.03 %; they differed by 11 %.

Errors in time, against the same driver in its new form with a quarter of the step
and a tenth of the pressure stabilization (root mean square over 20 ms). The
middle column has the new drivers with the parameter \(\tau_1/\rho\) of the pressure.

| Error | Before | \(\tau_1/\rho\) | Rule 9 |
| --- | --- | --- | --- |
| Explicit, pressure drop (Pa) | 237 | 240 | 161 |
| Explicit, inlet flow (mL/min) | 38.1 | 10.0 | 11.1 |
| Explicit, inlet flow, a quarter of the step | 15.5 | 2.9 | 0.1 |
| Monolithic, pressure drop (Pa) | 225 | 233 | 127 |
| Monolithic, inlet flow (mL/min) | 4.7 | 4.8 | 5.2 |
| Monolithic, inlet flow, a quarter of the step | 1.5 | 0.9 | 0.03 |

The rows with a quarter of the step have the step of their reference: their last two
columns measure the stabilization alone. A reference with \(\tau_1/\rho\) and a hundredth of the
stabilization gives the same errors to 10 Pa and 0.05 mL/min. At the default step
rule 9 improves the pressure and does not improve the flows. The ramp of the
prestress counts steps, so a run with a quarter of the step needs
`-coronary_prestress_ramp_steps 40` in place of the default 10.

The solid tangent of the three drivers is exact: the mismatch is 2.3e-6 and 2.3e-8
with the two values of the check. The options of the distributed drivers have the
prefix `coronary_solid_`.

The parameter of rule 9 is shared by `CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq`.
Its errors against the same kind of reference, with \(\tau_1/\rho\) and with rule 9:

| Error | \(\tau_1/\rho\) | Rule 9 |
| --- | --- | --- |
| Pressure drop (Pa) | 121 | 108 |
| Inlet flow (mL/min) | 10.3 | 12.7 |
| Velocity (m/s) | 2.4e-2 | 2.0e-2 |
| Pressure drop, a quarter of the step | 75 | 31 |
| Inlet flow, a quarter of the step | 5.7 | 0.6 |
| Velocity, a quarter of the step | 1.2e-2 | 2.4e-3 |

The element length is now \(|K|^{1/3}\) in the poroelastic drivers instead of the
longest edge.

## Review of the explicit drivers of `fsi`

Synthetic tube, 40 steps with the default options unless the row says another thing.
The controls restore one of the old formulas.

| Quantity | Old | New |
| --- | --- | --- |
| Power that leaves the blood and power that enters the wall, difference, P1/P1 | 26 % | 0 in 6 digits |
| The same, P2/P1 | 2 % | 0 in 6 digits |
| Change of the wall in the first step, which starts in equilibrium, P1/P1 | 1.1e-2 | 0 |
| The same, P2/P1 | 2.0e-2 | 0 |
| Gap between the meshes at the outlets over the displacement, P1/P1 | 1.2 | 1.6e-16 |
| Error of the volume of the lumen in 12 steps with 1, 2, 4 and 8 corrections, P2/P1 | | 2.1e-1, 8.7e-2, 2.2e-2, 1.9e-3 |

- A point of the interface passes to the other mesh with its barycentric coordinates.
  The nearest point in space slides when the interface moves along its own surface.
- The outlets of the mesh of the blood follow the wall where the wall is on springs.
- The spring of the contact with the heart measures the displacement from the end of the
  prestress. The outward normal of the contact points to the heart, so a heart that grows
  pushes the wall along minus the normal.
- The resistance of an outlet acts on the new flow. With the flow of the last step the
  pressures of the outlets jump at every step: 98 % of each change is undone by the next.
- The programs converge with order one in time. The error of the flows of P2/P1 after
  0.02 s, against a run with 1.25e-4 s, is 7.4e-2, 3.1e-2 and 1.0e-2 of the flow of the
  inlet with 1, 0.5 and 0.25 ms. A scheme of order one gives the ratios 2.33 and 3.
- On `Prismatic80.mesh` the prestress of P1/P1 does not converge with 25 increments.
  With the default 50 the residual fell only 0.6 % per iteration in the two that were
  seen. The springs of the outlets of the wall, 1e5 Pa/m, hardly hold it. With 1e9 Pa/m, the
  value of the poroelastic programs, Newton converges with 10 increments. Without
  prestress and with `-coronary_ramp_steps 40` the program reaches the whole pressure,
  but the wall has moved 3.3 mm after 60 steps and still moves.
- On `FSISolid.mesh` the prestress of P2/P1 stops at 4826 Pa with 60 increments. With
  the default 80 it reached 8445 of 10725 Pa in 25 minutes, the end of the test.
- `copos/benchmarks/fsi/coronary_tube.py` checks these points in a few seconds. The
  controls are options of the programs.

## Open items

1. Run every driver on the real meshes and compare pressures and flows.
2. Convergence in time of the Robin--Robin scheme against the monolithic one on
   one geometry. Only the convergence of the corrections was measured.
3. `Assembly/OpenMP`: sorting the triplets of a PETSc matrix takes 15 % of the
   instructions of a monolithic run on a small mesh. Consider a fixed pattern.
4. `Atrium.cpp` uses \(-\rho\operatorname{div}w\) on \(\Omega^{n+1}\) in the branch
   `model/AtriumFSI-VMS`; see rule 3. The Kokkos variants were not reviewed.
5. `ProteinTest.cpp` lags \(\sqrt{\tau_c}\) in one factor of the grad-div load.
6. Parallel version of the explicit interface exchange, which needs one process.
