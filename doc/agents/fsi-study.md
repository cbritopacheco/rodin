# Study log of the FSI examples

Working record of the review of the fluid--structure examples. Read it before
analysing or changing any of them, and append what each review establishes.
Entries state what was measured and what was not.

## Codes and formulations

| Driver | Scheme | Mesh of the equations |
| --- | --- | --- |
| `PETSc/PDEs/{Seq,MPI}_BDF1_ALE_FSI_Monolithic` | Monolithic, backward Euler | Reference |
| `PETSc/PDEs/Seq_BDF1_ALE_FSI` | Semi-implicit projection, Dirichlet--Neumann (Fernández, Gerbeau, Grandmont) | Fluid on \(\Omega^{n+1}\), solid on reference |
| `Heart/CoronaryArtery_FSI_Explicit_*` | Robin--Robin with lagged traction (Burman, Durst, Fernández, Guzmán, Ruz) | Fluid on \(\Omega^{n+1}\), solid on reference |
| `Heart/CoronaryArtery_FSI_PETSc_MPI` | Monolithic, Carreau--Yasuda | Reference |

Paths are relative to `examples/`. Shared pieces:

- `PETSc/PDEs/ReferenceALEFluid.h`: pulled-back fluid and its exact tangent.
- `PETSc/PDEs/MeshStepGeometry.h`: exact geometric conservation law on a moved mesh.
- `Heart/CoronaryArtery/FlowIntegrator.h`: velocity block in one cell integrator.
- `Heart/CoronaryArtery/SplitSubscales.h`: orthogonal subscales on a moving mesh.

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
9. A neo-Hookean tube has a limit pressure close to \(\mu h/R\). Check it before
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

## Open items

1. Run every driver on the real meshes and compare pressures and flows.
2. Convergence in time of the Robin--Robin scheme against the monolithic one on
   one geometry. Only the convergence of the corrections was measured.
3. `Assembly/OpenMP`: sorting the triplets of a PETSc matrix takes 15 % of the
   instructions of a monolithic run on a small mesh. Consider a fixed pattern.
4. `Atrium.cpp` uses \(-\rho\operatorname{div}w\) on \(\Omega^{n+1}\) in the branch
   `model/AtriumFSI-VMS`; see rule 3. The poroelastic and Kokkos variants were
   not reviewed.
5. `ProteinTest.cpp` lags \(\sqrt{\tau_c}\) in one factor of the grad-div load.
6. Parallel version of the explicit interface exchange, which needs one process.
