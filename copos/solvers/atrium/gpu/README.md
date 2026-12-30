# Atrium on the device

`KokkosAtriumFlow` advances a Newtonian fluid in the fixed atrial volume over
cardiac cycles, with the assembly and the linear solve on the device and one
process. In this page, the CPU driver is the viscoelastic one of the branch
`model/Atrium` (`examples/Heart/Atrium/Viscoelastic`), which is not in this
repository. `Atrium` (`../cpu/Atrium.cpp`) solves the same domain with one fluid
(Carreau-Yasuda), backward Euler and a fixed step.

The same source builds two executables that differ only in the linear algebra:

| Executable | Assembly | Linear solver |
|---|---|---|
| `KokkosAtriumFlow` | native Kokkos sparse matrix | cuDSS (`RODIN_USE_CUDSS`), else Kokkos-Kernels GMRES with Jacobi |
| `KokkosAtriumFlowPETSc` | one kernel per cell into a PETSc matrix of the Kokkos type (`rheology/fused.inc`) | PETSc KSP on the device: BiCGStab(4) with Jacobi, or `solver=schur`; any PETSc option on the command line |

`KokkosAtriumFlowPETSc` is built when Rodin finds a PETSc configured with
Kokkos (`Rodin::Kokkos::PETSc`). Each solve starts from the previous step.

`KokkosAtriumRheologyPETSc` (`AtriumRheology.cpp`, PETSc path only) adds the
fluids of the CPU driver: see [Rheology](#rheology). The PETSc flow is its case
`fluid=N order=1 stab=split` with the term of the time step in $\tau$, and both
use the same pieces (see [Source](#source)). With one CPU thread on 2 261
vertices, a step takes 0.030 s with `solver=schur` in the solve and 0.021 s in
the assembly; with an integrator per term, BiCGStab and Jacobi, it took 0.127
and 0.113 s, for the same printed digits.

## Source

Each program reads as its scheme: the spaces, the time loop and what it writes.
The pieces are in `rheology/`, one subject per file, and the three programs call
the same ones:

| file | what it has |
|---|---|
| `base.inc` | labels of the mesh, vertex data on the device, sums of a step |
| `run.inc` | settings of a run, mesh, openings, `Circulation` (veins, ventricle and valve), balance of a step, `FieldRecorder` (XDMF) and CSV |
| `fused.inc`, `problem.inc`, `solver.inc` | system of a step: one kernel per cell, the same with the integrators of Rodin (the weak form as it is written), and `FlowSolver`, which assembles and solves it; also the checkpoint |
| `owens.inc`, `flow.inc`, `transport.inc` | fluids and their local updates, kernels by vertex, advection |
| `blood.inc` | settings of the blood, and the order of those kernels in a step: `predictBlood`, `correctBlood` |
| `statistics.inc`, `indices.inc`, `walltraction.inc`, `verify.inc` | statistics of the region and the cycle, wall indices, wall shear stress, checks |

A fluid is added in `owens.inc` and `blood.inc`, a key that every program takes in
`run.inc`.

## Domain and openings

- The domain: a tetrahedral MEDIT mesh of the fluid in millimetres
  (`resources/examples/Heart/Atrium/Coarse.mesh`), labels 1, 2, 3, 5 veins,
  6 mitral plane, 4 wall.
- The openings of the CPU driver: venous traction $-p_{pv}(t)\,n$ with
  impedance, mitral traction $-(p_v+Z\,u\cdot n)\,n$ with the lumped ventricle
  `Rodin::Heart::CCMLC2014` and its valve law, no slip on the wall. The
  ventricle runs on the host.
- The time loop, the flow rates and mean pressures of the openings, CSV and
  XDMF output.

## Electromechanics of the wall

`KokkosAtriumElectromechanics` (`AtriumElectromechanics.cpp`) solves the wall without
the flow: an eikonal activation, the active stress of the fibres, and a cavity of
incompressible blood between the veins and the lumped ventricle. It needs neither PETSc
nor cuDSS. It takes the membrane, the fibres and the prestress from the FSI
(`fsi/membrane.inc`, `fsi/prestress.inc`), and the activation, the active law, the
constants and the circulation from the shell of wedges on the CPU (branch `atriumShell`,
`examples/Heart/atriumShell`). The pieces are in `electromechanics/`:

| file | what it has |
|---|---|
| `surface.inc` | faces of the mesh, the wall as a closed cavity, its volume |
| `eikonal.inc` | arrival times on the wall, with the anisotropy of the fibres |
| `fiber.inc` | the active law in a triangle: three internal variables and its exact slope |
| `element.inc`, `bending.inc` | forces and matrix of a triangle and of a pair of triangles |
| `dynamics.inc` | a step of the wall: assembly, Newton, BiCGStab with the pressure of the cavity |
| `circulation.inc`, `output.inc` | veins, valve and ventricle; the surfaces for ParaView |

```sh
build-cuda/copos/bin/KokkosAtriumElectromechanics /path/to/AtriumShell_Wedges_1mm.mesh \
  cycles=3 steps=850 output=atrium_em
```

The header of the program lists the keys. The mesh is that of the flow programs or that
of the wedges; only its faces are read. `reference=unloaded` (default) takes the mesh as
the wall without load and inflates it first, as `atriumShell` does: 104.5 to 156.8 mL
there. `reference=image` takes it as the wall under the first pressure, as the FSI does,
with a prestretch; what the prestretch cannot balance is held by a constant force, and on
that mesh it is 0.83 of the force of the pressure. The program prints that share.

**Against the shell of wedges.** On `AtriumShell_Wedges_1mm.mesh`, against the figures of
the README of `atriumShell` (mL):

| $a$, $a_f$ (kPa) | $\sigma_0$ (kPa) | at the onset, shell | here | smallest, shell | here | active emptying, shell | here |
|---|---|---|---|---|---|---|---|
| 6, 12 | 12000 | 151.7 | 151.0 | 133.2 | 132.0 | 18.4 | 18.9 |
| 9, 18 | 12000 | 143.5 | 142.6 | 127.9 | 126.7 | 15.6 | 15.9 |
| 9, 18 | 3000 | 143.5 | 142.6 | 138.6 | 137.8 | 4.9 | 4.7 |
| 12, 24 | 2000 | 137.7 | 136.7 | 135.0 | 134.1 | 2.7 | 2.6 |

The inflated cavity has 156.8 mL here and 157.7 mL there. `Fine15M.mesh`, the same atrium
with 27 115 vertices in place of 5 551, gives 156.7 mL, 150.9 mL at the onset, 132.0 mL and
18.9 mL.

A mesh that comes from an image already holds a pressure, and `reference=unloaded` inflates
it once more: the cavities of `Atrium_TCS1_3`, `TCS3_11` and `TCS4_11` grow from 144.8,
100.5 and 88.0 mL to 223.7, 151.3 and 130.0 mL. Their volumes are then not those of the
image.

**Bending.** A membrane that contracts folds at the size of its triangles, and Newton's
method stops there. The wall keeps the stiffness in bending that its thickness gives,
$4a\,h^3/12$ (`wall_bending=1`); it is not a parameter to fit.

**Viscosity.** The viscous stress is that of $\nu\dot E$ in three dimensions, with the
pressure that holds the volume of the wall eliminated by plane stress, as in the shell
of wedges. The passive membrane of the FSI (`fsi/membrane.inc`) keeps $\nu\dot E$ in the
plane alone: with the same $\nu$ it dissipates up to three times less where the area of
the wall changes, so its $\nu$ is not the same constant.

**Activation sites.** The defaults are those of the atrium of `atriumShell`, and the
program stops if they are not on the wall. `activation_sites.py` proposes sites for
another atrium, by laying the first one over it:

```sh
python3 activation_sites.py AtriumShell_Wedges_1mm.mesh Atrium_TCS1_3.mesh --picture sites.png
```

Look at the picture: they are carried by the shape, not taken from the patient.

**Campaign.** `campaign/lanzar_electromecanica.sh` builds the program apart from the other
builds, runs its test on the device and then the atria of its list.

**Not in the model.** The electrical diffusion between cells (it is the reaction-eikonal
model without diffusion), the effect of the deformation on the activation, the shear and
the change of thickness across the wall, and the flow.

**Cost.** On that mesh (5 551 vertices) a step takes three iterations of Newton and about
190 of BiCGStab in all; on 23 000 to 27 000 vertices, 740 to 1 700 of the second, since the
preconditioner is that of the vertices alone. The tolerances change the volume by 1e-4 mL, and halving the step by 0.1 mL. Not measured on
a GPU yet.

## Different from the CPU driver

- One linear Oseen step per time step (backward Euler, $w=u^n$), not Newton
  with BDF2 and step control.
- Skew-symmetric convection in place of the backflow term: energy neutral for
  either direction of the flow through an opening. The natural condition then
  carries $\tfrac12\rho(w\cdot n)u$, so the opening tractions are not
  identical to those of the CPU driver.
- Streamline diffusion and a pressure Laplacian with the cellwise
  $\tau=[(2/\Delta t)^2+(2|w|/h)^2+(4\nu/h^2)^2]^{-1/2}$, evaluated on the device.
  They are not residual based: no orthogonal projection, no dynamic subscale,
  and a consistency error of order $\tau$.
- Venous impedance on the whole velocity; the CPU driver uses equal normal and
  tangential coefficients, so the two coincide at its defaults.

- The ventricle reads $p_v+Q/K$ as its atrial pressure, the mean of the
  balance that the natural condition imposes on the mitral plane, and not the
  mean of $p$: with the skew-symmetric convection that balance holds for
  $p+\tfrac12\rho(u\cdot n)^2$, so the mean of $p$ falls below $p_v$ at the
  peak of the filling, which would close the valve in mid-diastole and leave the
  ventricle with less than the volume that crosses the plane. On the test mesh
  $p_v$ at the end of the first cycle is 220 Pa (CPU driver: 218 Pa; mean
  of $p$: 20 Pa).

## Rheology

`KokkosAtriumRheologyPETSc mesh.mesh fluid=N|CY|VE|TVE|PTT|GNP` runs the four
fluids of the CPU driver and a multimode one (PTT, GNP, below). The first four
share the steady shear viscosity of Carreau-Yasuda: Newtonian, Carreau-Yasuda,
Owens with the aggregate size at equilibrium (VE) and Owens with transported
aggregate size (TVE). The file header states the
scheme and its references. For the elastic fluids, $\tau_p=G(c-I)$ and
$\psi=\log c$ is stored at the vertices; per time step:

1. velocity gradient $L^n$ of $u^n$ at the vertices: mean of the cell
   gradients, trace free, and $(\partial_n u)\,n^T$ on the wall;
2. $\psi$ and $n$ at the feet of the characteristics, $x-\Delta t\,u^{n+1/2}$,
   located by a walk through the cells and interpolated linearly: monotone,
   no linear system; developed blood enters by the veins;
3. prediction at every vertex with $L^n$: $n$ by the exact solution of its
   Riccati equation, $c$ by the exact solution of its equation with the
   gradient frozen;
4. momentum and continuity (BDF2, convection by $u^*=2u^n-u^{n-1}$, algebraic
   subgrid scales with quasi-static subscales) with the predicted stress in
   weak form and two terms that vanish for a resolved steady flow:
   $\eta_a(\nabla u^{n+1}-L^n)$, $\eta_a=G\lambda$ (DEVSS-G), and
   $\eta_d(\nabla u^{n+1}-\nabla u^n)$,
   $\eta_d=2G\lambda(1-e^{-\Delta t/\lambda})\lambda_{\max}(c)$, the implicit
   response of the stress to the velocity of the step;
5. correction: step 3 again with the gradient of $(u^n+u^{n+1})/2$.

Steps 1-3 and 5 are Kokkos kernels of the example; step 4 is one PETSc
matrix of the Kokkos type. There is no transport matrix. N and CY assemble
only their own terms. The elastic part is first order in time and space.

**Multimode fluid.** `fluid=PTT` replaces the single tensor by four linear
Phan-Thien-Tanner modes, $\tau_p=\sum_k G_k(c_k-I)$, with the constants of whole
blood of Campo-Deano et al. (2013), `modes_eta`, `modes_lambda` and
`modes_epsilon`; the scheme is the one above, mode by mode. `fluid=GNP` is the
generalised Newtonian fluid with the same steady viscosity, so that the pair
PTT, GNP isolates the memory of the blood as VE, CY does for Owens.

**Blood.** `blood=legacy` (default) keeps the Carreau-Yasuda constants of the
CPU driver; `blood=ref` takes the set of whole blood at 37 °C of Boyd et al.
(2007). Every constant also has its key, and a run writes those it used to
`<output>.params`.

**Second-order transport.** `transport=2` adds to the interpolation at the foot
of step 2 the fraction `blend` (0.8) of its quadratic term, limited to the values
of the cell. The first order erases $n$, $\psi$ and the age over a few cycles
where the flow is slow. `init=steady` starts $\psi$ and $n$ from the steady state
of the first velocity gradient.

**Statistics.** The CSV has the stagnant fraction of the volume (shear rate below
`stasis_rate`) and the means of the region; `<output>.cycles.csv` one row per
complete cycle with TAWSS, OSI and ECAP on the wall, and `<output>.wall.xdmf`
their fields.

**Wall shear stress.** By default (`wall_shear=gradient`) it comes from the mean
velocity gradient of the cells of each vertex, which is that of a point inside
the blood: in a tube of radius $R$ it is low by about $h/(2R)$, 10 % with five
cells in the radius, and TAWSS with it. `wall_shear=balance` takes the stress that
balances the momentum of those cells (`rheology/walltraction.inc`). It is of
second order: 0.3 to 0.7 % on the same mesh, for the four fluids tested. The flow
is the same. Compare runs only if they use the same option.
`KokkosAtriumThrombosisPETSc` has it too, with a rigid or a moving wall; there
it changes TAWSS, OSI, ECAP and RRT, and the activation of the wall, which depends
on TAWSS. In the campaign scripts it is `EXTRA="wall_shear=balance"`.

**The wall layer.** `KokkosAtriumThrombosisPETSc` resolves it by default
(`layer=column`): every vertex of the wall carries a column of
`layer_r` + 2 `layer_k` quadrature levels along its inward normal, with the
regulation of the formulation on the levels inside $\delta_c$ and the volume's
law beyond, implicit normal diffusion, the dose at $s = 0$ and the contact to
the trace in the fluid. `layer=film` is the lumped film of the earlier runs,
one value per vertex and only where the mesh does not resolve $\delta_c$;
`layer=none` lumps the dose into the fluid. The column reduces to the film
exactly when it is given one level at $\delta_c/2$ (`TestPTAGX_layer`), so the
two differ by what the levels resolve, not by the model. The levels are
advected along the wall unless `layer_advect=0`, and their feet are kept by
phase in `layer_cache` megabytes; past that budget they are traced at every
step, which is slower but gives the same numbers.

**Built-in checks.** `verify=rheology` compares the steady shear of every mode
with its closed form; `verify=transport transport=2` carries a Gaussian one turn
inside the mesh, at both orders. Both exit with an error if they fail.

**Numbering.** The data of a P1 grid function are indexed by degree of
freedom, which the space numbers by cell: on the test mesh 1099 of 1100
vertices have a degree of freedom that is not their index. The tables of the
kernels are built by degree of freedom, and the run stops if the numbering is
not the expected one.

**Checks**, all on the 3983-cell test mesh (2.2 mm) or scaled copies of it,
Kokkos Serial:

| check | result |
|---|---|
| steady flow at Wi 0.2 (`scale=1e-4 lv=0 p_in=5`), VE against CY | flow rate -1.4 %; +20 % with `devss=0` |
| the same without the wall form of the gradient | +1.9 %, and $\mathrm{tr}\,c$ to 3e5 on the wall in the test below |
| small cells, `scale=1e-4 lv=0` (0.22 mm, Wi to 28), 200 steps | VE and TVE run, velocity within 20 % of N; $\mathrm{tr}\,c$ peaks at 5.4e6 (VE, one transient) and 1.8e4 (TVE); `implicit=0` diverges at step 194 |
| `scale=5e-5 lv=0` (0.11 mm, Wi to 33), 200 steps | VE and TVE run, $\mathrm{tr}\,c$ to 2.1e3; `implicit=0` diverges at step 145 |
| 1.1 mm refinement (31 864 cells), TVE to 0.25 s | runs, $\mathrm{tr}\,c$ to 39 |
| one cycle with the ventricle, VE and TVE | run; valve closes and reopens as with N |
| time step, TVE, `lv=0`, 0.1 s, 2, 1, 0.5 ms against 0.25 ms | flow rate 3.0e-3, 1.3e-3, 4.3e-4: first order |
| N and CY before and after the split of the forms | equal digits |

Against the CPU driver on the test mesh (BDF2 at 10 ms, orthogonal
subscales), at $t$ = 0.15 s: flow rate 1.01e-4 against 0.95e-4 m^3/s for the
three fluids; Wi 1.6 against 1.8 (VE) and 2.3 against 3.1 (TVE); stress
$G(\mathrm{tr}\,c-3)$ 3.1 against 3.7 Pa (VE) and 7.1 against 8.1 Pa (TVE).

Not run with CUDA, nor on `Coarse.mesh`.

**Checkpoints.** Every `checkpoint_every` steps (by default at the end of
every cycle) and at its last step, a run writes `<output>.restart`
($u^n$, $u^{n-1}$, $\psi$, $n$, the state of the ventricle and the step).
`restart=<file>` continues from it on the same mesh and time step: time,
cycle numbers and the ventricle go on, and `cycles`/`t_end` count from there.
$\psi$ and $n$ come from the file only if the same fluid wrote it, otherwise
they start from $c=I$ and `n_init`, so that the four fluids can start from
one developed Newtonian flow. A run split at a checkpoint reproduces the
continuous run to the last digit (test mesh, N and TVE, 100 steps).

**Numbering of the mesh.** The programs number the vertices and the cells along
a Morton curve, so that those near in space are near in memory: the mesher
leaves them in an order that has little to do with their positions. The fields
follow the mesh that the run writes, not the `.mesh` file;
`campaign/run_vertices.py` takes the labelled triangles of the file to the
vertices of the run. `renumber=0` keeps the order of the file. The first bytes
of a checkpoint and of a stored cycle say which order they hold (`…1`: the
file, `…2`: the curve), and a run takes that of the file that it reads, so the
old ones are still good.

**Stabilisation parameters.** $\tau$ has no $(2/\Delta t)^2$ term: with it
the stabilised problem changes with the time step and the time
discretisation does not converge on a mesh that needs the stabilisation
(Bochev, Gunzburger & Shadid 2004). Without it the time derivative cannot
stay in the residual of the subscales (John & Novo 2011), so they are
quasi-static: consistency error of order $\tau$, spatial. `stab=split` keeps
the two diagonal terms alone.

**Time-scheme dissipation.** The CSV column `timeDissipation` is the kinetic
energy removed by the time scheme per unit time,
$\rho/(4\Delta t)\,\lVert u^{n+1}-2u^n+u^{n-1}\rVert^2$ for BDF2.

**Unbounded stress.** Owens' dumbbells are Hookean and their stress is
unbounded where $\lambda$ times the extension rate exceeds 1/2 (`tr(c)_max`
in the log); `ptt=0.01`, say, bounds it with a linear Phan-Thien-Tanner
factor that is not part of Owens' model.

**Linear solver.** BiCGStab(4) with Jacobi by default (by vertex with a
moving wall). `solver=schur`, in `AtriumRheology` and `AtriumThrombosis`, is
FGMRES with an upper Schur factorisation and algebraic multigrid on the
pressure (`Copos/Run/SchurSolver.h`). The velocity block takes Jacobi by vertex
and, on the vertices that the closed mitral valve or a moving wall couple with
each other, conjugate gradients on their matrix (`fsi/wallblock.inc`). It starts
each step from the projection on the last four solutions, keeps the
preconditioner for up to `pc_lag=50` steps, and renews it when the valve
switches or the iterations grow by half. Its residual is not preconditioned, so
its tolerance is 1e-10: at 1e-8 the flow rates carried a hundred times the error
of Jacobi at 1e-8. With one CPU thread, at the same error of the flow rates:

| case | iterations, jacobi | iterations, schur | s per solve, jacobi | s per solve, schur |
| --- | --- | --- | --- | --- |
| rigid wall, 16 665 vertices, 30 steps | 206 | 27 | 1.03 | 0.36 |
| moving wall, 16 665 vertices, 20 steps | 144 | 16 | 0.75 | 0.18 |
| moving wall, 2 261 vertices, one cycle | 95 | 15 | 0.077 | 0.022 |
| rigid wall, 140 259 vertices, valve open | 565 | 43 | 33.6 | 7.0 |
| rigid wall, 140 259 vertices, valve closed | 1736 | 36 | 102 | 6.9 |
| moving wall, 140 259 vertices, steps 2 to 4 | 1461 | 21 | 118 | 7.8 |

Not measured on a GPU yet, so Jacobi stays the default there;
`run_surrogado_pared.sh` tries both and keeps the faster one.

## Not ported

gsPTT, the Eulerian age, wall shear indices, probes, the appendage metrics,
the periodic initialisation of the aggregate size (`resetCycle`), orthogonal
subscales with dynamic subscales, BDF2 with step control, and MPI.

## Memory

On an RTX 3060 (12 GB) the native path ran meshes of up to 113 104
unknowns (4.9 GB with GMRES, 5.6 GB with cuDSS) and ran out of memory on
`Coarse.mesh` (561 036 unknowns) in its symbolic assembly
(`"Rodin symbolic ranks"`), with either solver: about 43 kB per unknown. The
PETSc path assembled through the COO pattern of the Kokkos PETSc module,
before the fused kernel, sorted by ranges of rows to bound its memory: `KokkosAtriumFlowPETSc`
peaked at 6.3 GB on `Coarse.mesh` on that card (6.7 GB with ILU(0)).

## Status

`KokkosAtriumFlowPETSc` was compiled with Kokkos 5.2.2 (Serial) and PETSc
3.26.0 configured with Kokkos, and run on the same test mesh: with BiCGStab
and Jacobi (80-130 iterations per step at a relative tolerance of 1e-8) it
reproduces the native run to six digits at the end of the cycle.

`KokkosAtriumFlow` was compiled with Kokkos 5.2.2, Serial backend, and run on
a 3983-cell test mesh with the labels above for one cycle of 85 steps: the
flow rates through the veins and the mitral plane agree to within 0.5 % with
GMRES at every step, the valve closes and reopens with the ventricular
pressure, and areas and volume equal those of the CPU driver. With CUDA, on
an RTX 3060, it ran test meshes of 8 908 to 113 104 unknowns with cuDSS (flow
rates equal to all digits) and with GMRES and Jacobi; see Memory for
`Coarse.mesh`.

`KokkosAtriumFlowPETSc` with CUDA (PETSc 3.26.0, RTX 3060) on `Coarse.mesh`:
BiCGStab with Jacobi broke down at the first step; `-ksp_type bcgsl
-ksp_bcgsl_ell 4 -pc_type jacobi` takes about 420 iterations and 1.8 s per
step, plus 0.44 s of assembly; GMRES(100) with ILU(0)
(`-pc_factor_mat_solver_type kokkos`) about 340 iterations and 3 s. These
runs gave the ventricle the mean of $p$ as its atrial pressure.

## Run

```sh
cmake --build build-cuda --target KokkosAtriumFlow
build-cuda/copos/bin/KokkosAtriumFlow /path/to/Coarse.mesh \
  cycles=2 steps=850 output=atrium
```

Keys: `cycles`, `steps` (per cycle), `period`, `rho`, `mu`, `p_in`,
`p_in_amplitude`, `ramp`, `z_in`, `lv` (0: prescribed `p_out`), `output`,
`output_every`, `scale`, `t_end` and, for the iterative solvers, `tolerance`,
`max_iterations` and `restart`. The last one belongs to the native GMRES: with
PETSc it is `-ksp_gmres_restart`. PETSc adds `solver` (`jacobi`, `schur`),
`pc_lag` and `check_assembly`, the step whose system is compared with that of
the generic assembly. An unknown key stops the program.

```sh
build-cuda/copos/bin/KokkosAtriumFlowPETSc /path/to/Coarse.mesh \
  cycles=2 steps=850 output=atrium solver=schur
build-cuda/copos/bin/KokkosAtriumRheologyPETSc /path/to/Coarse.mesh \
  fluid=TVE cycles=2 steps=850 output=atrium_TVE
```

Keys of `KokkosAtriumRheologyPETSc`, besides those above: `fluid`, `stab`,
`order`, `inlet`, `n_in`, `n_init`, `devss`, `implicit`, `ptt`,
`eta_plasma`, `lambda_h`, `restart`, `checkpoint_every`, and those of the
paragraphs above. Its flow solver is BiCGStab(4) with Jacobi unless PETSc
options say otherwise; `solver=schur` sets FGMRES with a Schur factorisation and
algebraic multigrid on the pressure.

## Campaigns

The scripts next to the programs run whole campaigns with
`KokkosAtriumThrombosisPETSc` and take up a run that fell where it stopped.

| script | what it sweeps |
|---|---|
| `run_thrombosis.sh` | one flow, then the species for several doses and rhythms |
| `run_surrogado.sh` | 20 flows on a fixed wall: venous pressure, stiffness of the ventricle, haematocrit (`diseno_surrogado.py`) |
| `run_surrogado_pared.sh` | 20 flows per geometry on the moving wall (`wall=membrane`, no contraction): those three, the period, the stiffness of the wall and the degree of mitral stenosis, `mitral_scale` (`diseno_surrogado_pared.py`, geometries in `mallas_surrogado.txt`) |
| `campaign/relanzar_surrogado_pared.sh` | takes up that campaign with `solver=schur` where Jacobi did not converge: builds the branch in a folder of its own and tries one case first |
| `campaign/lanzar_capa_columna.sh` | one flow per geometry and then the ten plasma cases of `campaign/casos_plasma.csv` on the resolved wall layer (`layer=column`): prothrombin, antithrombin and fibrinogen at the levels an assay reports |

Both surrogate campaigns keep the indices of the last cycle (TAWSS, OSI, ECAP,
RRT, activation and residence time) in one table; the one of the moving wall
also keeps the cycle itself (`cycle_out`), the largest displacement of the wall
and the change of volume of the cavity.
