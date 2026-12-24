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

## Rules established

1. The two sides of an interface use one velocity. The fluid boundary moves with
   \((d^{n+1}-d^n)/\Delta t\); a Newmark velocity on either side leaves a slip that
   does not vanish when the coupling converges.
2. Exchange the variational reaction, not a nodal projection of
   \(\sigma n\). With Robin data the reaction is
   \(\lambda^{k}=\lambda^{k-1}+\alpha(u^{k}-\dot d^{k})\).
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
| Explicit, inlet flow at step 1 (mL/min) | -105.8 | -48.5 |
| The same on a mesh with 1.5 and 2 times the divisions | -59.9, -35.9 | -26.5, -16.1 |
| Explicit, slip at steps 1 and 20 (m/s) | 2.8e-2, 1.7e-3 | 1.7e-2, 3.5e-5 |
| Explicit, largest displacement in 20 steps (m) | 8.33e-5 | 8.06e-5 |
| Explicit, 2 processes | blows up | equal to 1e-6 |
| Monolithic, flow at step 20 (mL/min) | -61.6 | -61.9 |
| Monolithic, pressure drop and inertia at step 6 (Pa) | 9, 348 | 424, 296 |
| Monolithic, 2 processes | no first step in 100 s | equal to 1e-11 |

The quadrature order of the Robin load alone moves the first inlet flow of the
explicit driver from -105.8 to -79.1 mL/min and the last slip from 1.7e-3 to
2.7e-4 m/s.

Errors in time, against the same driver in its new form with a quarter of the step
and a tenth of the pressure stabilization (root mean square over 20 ms). The
middle column has the new step with the parameter \(\tau_1/\rho\) of the pressure.

| Error | Before | \(\tau_1/\rho\) | Rule 9 |
| --- | --- | --- | --- |
| Explicit, inlet flow (mL/min) | 29.4 | 14.1 | 17.1 |
| Explicit, a quarter of the step | 12.6 | 8.0 | 1.1 |
| Monolithic, pressure drop (Pa) | 228 | 253 | 126 |
| Monolithic, inlet flow (mL/min) | 3.4 | 4.5 | 4.8 |

The second row has the step of its reference: it measures the effect of the
stabilization alone. At the default step rule 9 does not improve the flows, and
the monolithic flow is slightly worse than before the review.

The solid tangent of the three drivers is exact: the mismatch is 2.3e-6 and 2.3e-8
with the two values of the check. The options of the distributed drivers have the
prefix `coronary_solid_`.

The parameter of rule 9 is shared by `CoronaryArtery_FSI_Explicit_P1P1_PETSc_Seq`.
In ten steps its displacement changes by 0.1 %, its pressure by 0.8 % and its
velocity by up to 45 % of the maximum, during the start.

The element length is now \(|K|^{1/3}\) in the poroelastic drivers instead of the
longest edge.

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
7. The monolithic poroelastic driver divides the reaction of the fluid by the
   lumped area of its nodes and integrates it again on the solid; see rule 2.
   Its solid keeps Robin terms with a zero coefficient.
8. The explicit poroelastic drivers start with an inlet flow of -48.5 mL/min where
   the monolithic one has 1.8. It decays with the mesh size. Its cause was not
   analysed.
