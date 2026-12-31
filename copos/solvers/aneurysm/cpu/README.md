# Artery with an aneurysm on the CPU

`AneurysmFSI` couples the blood of an artery that carries an aneurysm to its wall
with Robin-Robin conditions, on one process. The wall is the shell of
`include/Copos/Aneurysm` (wedges with displacement and pressure, neo-Hookean in the
parent artery, Mooney-Rivlin with the term C11 in the sac, `H` the stiffer one or
`S`), preloaded so that the mesh is the lumen observed under the reference pressure.
The blood is the stabilised P1/P1 flow of COPOS on a mesh that follows the wall,
with three laws: Newtonian (`N`), Carreau-Yasuda (`CY`) and viscoelastic (`VE`).
The inlet has the arterial pressure of the reduced ventricle and each outlet a
windkessel of three elements. This is numerical mechanics only: no biological or
biochemical model is in it.

Every number of this page was measured on the development server (CPU, one thread,
reference BLAS), with the meshes `bif_h090` (1 541 vertices), `bif_h060` (3 920) and
`tube_h080` (1 625), and `tube_h050` (5 230) for the convergence.

## Run

```
cmake --build <build> --target AneurysmFSI
AneurysmFSI -aneurysm_mesh <build>/copos/solvers/aneurysm/meshes/bif_h060.mesh \
  -aneurysm_sac H -aneurysm_rheology N -aneurysm_results results/aneurysm
```

The six cases are `-aneurysm_sac H|S` with `-aneurysm_rheology N|CY|VE`, all with
the same `-aneurysm_results`. The first run of a sac recovers its unloaded shape and
writes `<results>/preload_<sac>.bin`; the runs of the other two laws read it and
start from the same wall. A state is refused when the reference pressure of the run
is not the one that it balances. `run_studies.sh <bin> <meshes> <results> beat` runs
the six.

A state, computed or read, is accepted by the two goals of the protocol: the lumen
within 0.01 D of the observed one (root mean square, D the diameter of the inlet) and
the volume of the sac within 1 %. The search of the unloaded shape has its own
tolerance, a thousand times tighter (`-aneurysm_preload_tolerance`). When it uses all
its corrections above that tolerance and within the goals, the run warns with the
numbers and goes on; when a goal is missed the run stops, says which one and whether
the search converged, and writes no state.

It writes `<results>/history_<sac>_<law>.csv` (one line per step, the columns of
`History` in `Copos/Aneurysm/Case.h`), `energy_<sac>_<law>.csv` (every term of the
balance below) and, every `-aneurysm_save_every` steps, the fields of the blood as
XDMF (`fields_<sac>_<law>_fluid.xdmf`: `FluidVelocity`, `FluidPressure`, `ALEDisp`,
and `ConformationTrace` for `VE`) and the lumen face of the wall as legacy VTK
(`fields_<sac>_<law>_wall_<step>.vtk`: displacement from the observed lumen, pressure
of the wall, region).

A step solves the wall and the blood in turn until the wall changes by less than
`-aneurysm_coupling_tolerance` (`Copos/Aneurysm/CouplingSweeps.h`, which the device
program uses too). A beat of 850 steps on `bif_h090` (sac `S`, `N`) took 9.2
minutes with other runs on the server, 27 % of it in the wall, 11 % in the motion of the
mesh and 62 % in the blood, with 4.7 iterations per step on average and 14 at most.

## A geometry of SimVascular, its cases and the sensitivity to the mesh

`mesh_lumen_surface.py` turns the surface of a mesh or a model of SimVascular (the
`.vtp` with `ModelFaceID`; its `.msh` has only the options of the mesher) into the mesh
of the solvers, in millimetres and with their labels. The unit of the file must be
given, because SimVascular works in cgs and in mm:

```
pip install numpy scipy vtk mmgpy gmsh
mesh_lumen_surface.py model.vtp --unit cm --inlet 4 --outlets 3 2 \
  --neck X Y Z NX NY NZ --h 0.28 --out medium.mesh
```

The sac has no face of its own in such a file: `--neck` is a point of the plane of the
neck and its normal towards the dome, in the unit of the file. The wall is smoothed
between the vertices of the file before it is meshed, so meshes of several sizes
approach the same wall and share the same neck.

`meshes/anr106` has the three meshes of a bifurcation of 2.7 mm made so, with `--h`
0.395, 0.283 and 0.20 (14 841, 35 887 and 96 399 tetrahedra) and their reports. It is the
default of the script that follows.

`run_cases.sh` runs the six cases on `medium.mesh`, and one of them on `coarse.mesh`
and `fine.mesh` for the sensitivity (sac S with the blood VE; `MESH_SACS` and
`MESH_LAWS` choose others), in a folder for each mesh, because the state of the
wall under the reference pressure belongs to a mesh. On a server `JOBS` runs several
cases at once and `THREADS` gives threads to each. `summarise_cases.py` makes the
tables, with the observed order and the grid convergence index. Its windkessels are for
an artery of 2.7 mm and not the defaults of the program, which give 5.2e-6 m^3/s, too
much for that inlet; `WINDKESSELS` changes them.

## Options

Those of `Case::readOptions` (`Copos/Aneurysm/Case.h`), which both programs share:
`-aneurysm_mesh`, `-aneurysm_mesh_scale`, `-aneurysm_outlet_count`, `-aneurysm_sac`,
`-aneurysm_rheology`, `-aneurysm_density`, `-aneurysm_viscosity`, `-aneurysm_dt`,
`-aneurysm_steps`, `-aneurysm_warm_up_beats`, `-aneurysm_reference_pressure`,
`-aneurysm_ramp`, `-aneurysm_outlet<k>_proximal|distal|compliance|venous`, the
options of the wall, `-aneurysm_robin_alpha`, `-aneurysm_robin_gamma`,
`-aneurysm_preload`, `-aneurysm_results`, `-aneurysm_save_every`, and:

| Option | Default | Meaning |
|---|---|---|
| `-aneurysm_coupling` | `robin` | `robin`, or `theta` for the theta scheme |
| `-aneurysm_coupling_tolerance` | 1e-3 | A step ends when the wall changes less than this, over its motion |
| `-aneurysm_coupling_iterations` | 20 | Most iterations of a step. The end of the run warns with the number of steps that did not reach the tolerance |
| `-aneurysm_coupling_iqn` | 1 | Quasi-Newton step after each solve of the blood (`Copos/Coupling/InterfaceQuasiNewton.h`); 0 leaves the plain iterations. `_reuse` (4) and `_columns` (40) as in the coronary programs |
| `-aneurysm_coupling_largest_change` | 1 | The run stops when the last iteration of a step changes the wall by more than this fraction of its largest motion in a step so far |
| `-aneurysm_outlet_profile_correction` | 1 | Divides the resistance of each outlet by the factor of its profile, see [Outlets](#outlets) |
| `-aneurysm_preload_corrections` | 200 | Most corrections of the search of the unloaded shape of the wall. Each one is a static solve of the wall |
| `-aneurysm_preload_tolerance` | 1e-5 | Distance to the observed lumen, root mean square over D, at which that search stops; at most 0.01, the goal of the protocol |

And those of this program:

| Option | Default | Meaning |
|---|---|---|
| `-aneurysm_inlet_tangential_damping` | 1e3 Pa s/m | Damping of the velocity along the inlet, relative to the mesh |
| `-aneurysm_mesh_stiffening` | 0.75 | Exponent that stiffens the small cells in the motion of the mesh |
| `-aneurysm_cy_mu0`, `_cy_lambda`, `_cy_n`, `_cy_a` | 0.0720 Pa s, 6.1529 s, 0.2081, 1.4173 | Carreau-Yasuda, the set that the atrium programs use; the plateau is `-aneurysm_viscosity` |
| `-aneurysm_ve_model` | `owens` | `owens` or `oldroyd` |
| `-aneurysm_ve_solvent_viscosity` | 1.2e-3 Pa s | Plasma (Owens) or solvent (Oldroyd-B) |
| `-aneurysm_ve_cell_relaxation` | 0.005 s | Relaxation time of a single cell, Owens |
| `-aneurysm_ve_polymer_viscosity`, `_ve_relaxation` | 2.3e-3 Pa s, 0.01 s | Oldroyd-B |
| `-aneurysm_ve_ptt` | 0 | Parameter of the linear PTT term |
| `-aneurysm_ve_devss`, `_ve_implicit` | 1, 2 | Factors of the two terms that stabilise the elastic stress |

Linear solvers: `aneurysm_fluid_` (blood) and `aneurysm_ale_` (motion of the mesh).
An option that starts with `-aneurysm_` and that nobody has read after the first step
stops the run.

## Scheme

- **Wall side**: `WallCoupling` with `P n + alpha w = alpha u + lambda`, and
  `lambda += alpha (u - w)` after each solve of the blood. `alpha` is
  `-aneurysm_robin_alpha`, or `-aneurysm_robin_gamma` times `rho c` of the parent
  artery (22 099 Pa s/m for D = 4 mm).
- **Blood** (`Blood.cpp`): backward Euler on the moving mesh with the exact
  geometric conservation of `Copos/Flow/MeshTransport.h`, split orthogonal
  subscales, `sigma n + alpha u = alpha w - lambda` on the wall with the traction
  and the wall velocity as P1 fields of the shared vertices, which are matched by
  their coordinates.
- **Mesh** (`CapLift.h`): the lift of `Copos/Coronary/MeshLift.h` with the wall
  displacement on the labels 4 and 5 and a penalty on the normal displacement of the
  caps, which therefore move in their planes only.
- **Inlet**: traction `-p n` with the arterial pressure of the ventricle
  (`getInletPressure`), the backflow term of `Copos/Flow/Backflow.h` and the
  tangential damping. The backflow term acts on the blood that enters, so the blood
  just inside has the pressure of the inlet less its dynamic pressure.
- **Viscoelastic blood** (`BloodElasticity.cpp`): the scheme of the device program
  `solvers/atrium/gpu/AtriumRheology.cpp` and its local functions (`owens.inc` is
  included as it is): logarithm of the conformation at the vertices, gradient of the
  velocity recovered at the vertices, semi-Lagrangian transport, local update, and
  the stress in the momentum equation with the two stabilising terms. On the moving
  mesh the foot of a characteristic is `x - dt (u - w)`: the values ride with the
  vertices. Vertices of the wall are not transported.

## Outlets

Each outlet has `p = b + Z Q` of `Windkessel::getLaw`, in the form that the brief
asked for and COPOS uses for resistances, `Z A (u.n)(v.n)` on the flux relative to
the mesh. This form acts on the normal velocity of each point, not on the flow. The
power that it takes is `beta Z Q^2` with `beta = A int(u_n^2) / Q^2`, the factor of
the profile, which is 1 only for a flat profile. The velocity is zero on the rim, so
`beta` is 1.18 on `tube_h080` and 1.12 on `tube_h050`: **the blood feels the
resistance of the windkessel times `beta`**, and the mean pressure of the blood on
the outlet is above the outlet pressure of the windkessel by 21 % of its swing
(13 % on `tube_h050`). In the same 40 ms of the elastic tube the outflow is 1.415e-6
m^3/s (1.491e-6 on the finer mesh).

So the program divides the resistance by the `beta` of the end of the step before
(`-aneurysm_outlet_profile_correction 1`, the default here and in the device program).
Then the mean pressure of the blood on the outlet is that of the windkessel within
0.4 % of its swing (0.14 % on the finer mesh) and the outflow is 1.622e-6 m^3/s
(1.645e-6). With 0 the program has the plain resistance and the errors above.

## Checks

`ctest -L aneurysm` runs the three checks of the wall and these ten, each a whole
run of the program (`TestAneurysmFSI <check> <meshes> <results>`), with the controls
that must fail. The errors in brackets are the bounds.

| Test | What it checks | Measured | Control |
|---|---|---|---|
| `AneurysmFSI_rest` | Inlet and both venous pressures at the reference pressure: nothing moves, so the reference pressure is not applied twice (10 steps, `bif_h090`, sac S) | velocity 1.5e-10 m/s (1e-7), flow 3.4e-16 m^3/s (1e-12), drift of the wall 3.6e-14 m (1e-10), wall 1.5e-7 m from the observed lumen (1e-6) | blood started at zero pressure: 1.3e-5 m^3/s |
| `AneurysmFSI_motion` | The blood alone in a tube that moves as one body: sideways, and turning about its axis, where the pressure rises as `rho Omega^2 r^2 / 2` | sideways exact; turning, velocity 1.2 % of that of the wall (15 %), rise of the pressure 0.967 of the exact one (15 %), 0.994 with half the time step | mesh that does not move: 104 % |
| `AneurysmFSI_energy` | The balance of a pulsatile run, 60 steps, with unlike outlets: see [Energy](#energy). The inlet has the pressure of a ventricle run alone, and each outlet that of its windkessel run alone with the same flow | defect of the blood 4e-12 of the largest power of the inlet (1e-6); windkessels 2e-13 of their work; scheme of the wall 0.89 % of the work that it receives (5 %); energy of the coupling -1.8e-5 of the work of the inlet; inlet 0 Pa, outlets 0.10 and 0.06 Pa (5) | each of six terms left out or with the other sign: 0.7 to 98 %; half the swing of the ventricle 1 108 Pa; the windkessel of the other outlet 183 and 190 Pa |
| `AneurysmFSI_coupling` | Slip and change fall with the iterations; the default run and the theta scheme against eight iterations (step 10) | plain: slip falls 21 times in 8 iterations; quasi-Newton: slip falls 3.7e4 times, change to 7e-4; default 1.9e-4 from 8 iterations (2e-3); theta 2.1e-5; three iterations 1.2 % (3 %) | one iteration: 96 % |
| `AneurysmFSI_wave` | A pressure pulse in the elastic tube: compliance and inertance of the wave, from its impedance and its speed | compliance 0.90 of that of the free wall (between 0.84, held along the axis, and 1, +-5 %); inertance 1.19 of a flat profile (1 to 1.4); ratio of the speeds with a wall ten times stiffer 1.010 sqrt(10) (5 %) | the compliance of the stiffer wall: 0.088 |
| `AneurysmFSI_tube` | Steady flow in the stiff tube against Poiseuille; outlet against the windkessel alone | flow -15.2 % (20 %), largest velocity -1.6 % (8 %), power that no term explains 2e-9; windkessel alone 6e-5 of the swing (1e-3); pressure of the blood on the outlet 0.41 % (3 %) | half the viscosity -58 %; without the viscous power 84 %; twice the compliance 8.5 %; no proximal resistance 116 %; without the factor of the profile 21 % |
| `AneurysmFSI_laws` | N computes the preload of sac S, CY and VE read it; H against S (16 steps); a search of the unloaded shape cut at two corrections | CY and VE: read, 0 corrections, file not rewritten, same elastic energy of the start to the last digit; displacement of the sac 2.7 times larger in S than in H, growth of its volume 3.8 times; two corrections end at 1.5e-3 D, above the tolerance of the search and within the goal of 0.01 D, and the run starts | a run with another reference pressure refuses the state; without corrections the lumen is 0.042 D away and the volume of the sac 26 % off: the run stops and writes no state |
| `AneurysmFSI_elastic` | Transport on a moving mesh; steady shear; steady Oldroyd-B flow in the stiff tube against the exact conformation (Weissenberg number 1 at the wall) | transport 1e-10; shear 2.9e-7 (1e-5); inside the tube, shear component 13.6 % (25 %) and component along the flow 15.6 % (40 %); on the wall 34 % (45 %) and 56 % (70 %), component across it 0.25 % (10 %) | transport with `u` alone 33 %; lower convected derivative 2.8; twice the relaxation time 40 % inside, 67 % on the wall |
| `AneurysmFSI_owens` | Steady flow of Owens' blood against Carreau-Yasuda, whose viscosity it has by construction | -1.7 % (3 %) | against the Newtonian blood: -15.5 % |
| `AneurysmFSI_limit` | Oldroyd-B with a relaxation time of a twentieth of the time step against the Newtonian blood of the sum of the viscosities (elastic tube, 20 steps, ten times the viscosities) | flow and displacement 1.9 % (3 %); energy that the stress takes +8.7 % (15 %) | Newtonian blood of the solvent: 11.5 % |

`AneurysmPrograms_{N,CY,VE}` compare this program with that of the device, see
`../gpu/README.md`.

To know that the checks see what they should, five errors were put into the program one
at a time. The velocity of the mesh left out of the convection, half the viscosity, half
the swing of the inlet, an outlet with the elements of the other and the transposed
gradient on the wall each made at least one check fail.
One error is not seen: the velocity of the mesh left out of the stabilisation alone, whose
effect is of the order of the stabilisation itself. Some checks only guard against a
gross failure and say little about accuracy: E1 and E5 (identities that follow from the
others), K2, G8 and T8.

Notes on the numbers:

- **Wave.** The references are Lame's thick tube, free to shorten (17.96 m/s for
  E = 3 MPa, nu = 0.49, Ri = 2 mm, e = 0.6 mm) or held along its axis (19.58 m/s); the
  thin free wall of Moens and Korteweg gives 20.6 m/s. The speed alone is a poor check,
  because it falls with the time step and crosses 17.96 m/s on the way:

  | Time step | `tube_h080` | `tube_h050` |
  |---|---|---|
  | 0.05 ms | 18.20 m/s | 18.54 m/s |
  | 0.025 ms (the check) | 17.31 m/s | 17.64 m/s |
  | 0.0125 ms | 16.75 m/s | 17.06 m/s |

  Below the free wall the pulse is slowed by the blood: its profile is not flat, and the
  inertance is about 1.2 times that of a flat one. So the check takes the
  compliance, which belongs to the wall, apart from the inertance.
- **Poiseuille.** `tube_h080` has two cells and a half in the radius. On
  `tube_h050` the flow is -5.8 %, the largest velocity +0.4 % and the power of the
  stabilisation falls from 4.9 to 1.8 %: second order. The fall of the pressure is the slope along the middle
  half of the tube, because of the dynamic pressure at the inlet.
- **Viscoelastic tube.** On `tube_h050`: flow -5.9 %, shear component 7.9 %,
  component along the flow 12.7 %. The shear on the wall is
  low, 34 % on `tube_h080`: a wall vertex takes the mean of the gradients of its cells,
  which is first order in the size of the cell. It is
  20 % on `tube_h050`.
- **Limit.** The energy is above the Newtonian one because the implicit stabilising
  term is a viscosity `eta_d` on the change of the strain rate in a step,
  `eta_d (D(u) - D(u_old))`: first order in time, zero in a steady flow. It is 8.4 %
  on `tube_h050`, so it does not come from the mesh. It was not checked against the
  time step.

`run_studies.sh` has what is too long for ctest: `robin`, `fine` (the tube checks
on `tube_h050`) and `beat`.

### Energy

With `E` the kinetic energy of the blood, the kinetic and elastic energies of the
wall and the energy of the compliances, each step has

```
dE/dt = P_in - D_profile - D_0D - D_mu - D_dt - K_out - D_t - P_stab - P_slip - R_w
```

Every term is computed after the solve by a loop of its own (`BloodBalance.h`,
`Blood::getStabilizationPower`) or by the wall and the windkessels. `R_w` is what the
wall receives less what it stores, which its time scheme takes; `P_slip` is the power
that the blood gives through the wall less the one that the wall receives, and vanishes
when the coupling iterations converge. The balance of the blood closes at every step to
the round-off of the solver. In the 60 steps of the check, of a work of the inlet of
1.678e-3 J: viscous 9.8e-6 J, stabilisation 9.6e-6 J, `R_w` 9.4e-7 J, profile of the
outlets 2.5e-9 J, coupling -3.1e-8 J.

The bound is relative to the largest power of the inlet, which is mostly the mean
pressure times the flow. A bound of 2 % would let the whole viscous power be missing,
so it is 1e-6 and two controls leave out the viscous and the stabilising power.

**The stabilisation is not small on these meshes.** On `bif_h090` it takes about as much
energy as the viscosity over the run of the check, 1.5 times as much over a whole beat
and 1.8 times at the peak of the inflow. It is not positive by construction either: it can give energy back when the flow
slows down.

## Robin coefficient

These studies have a fixed number of iterations, to compare the values of `gamma`; the
default iterates to a tolerance instead. Default: `alpha = gamma rho c` with
`gamma = 1`. Pressure wave of the tube
(`run_studies.sh ... robin`, time step 0.05 ms); the run with 10 quasi-Newton iterations gives
18.20 m/s and a slip of 1.7e-9 m/s against a wall that moves at 1e-3 m/s.

| gamma | Iterations | Speed (m/s) | Slip (m/s) |
|---|---|---|---|
| 0.1 | plain, 3 | the pulse is lost before the second section | 2.7e-3 |
| 0.1 | quasi-Newton, 3 | 16.01 | 4.2e-4 |
| 1 | plain, 3 | 16.86 | 1.1e-4 |
| 1 | quasi-Newton, 3 | 18.20 | 6.2e-6 |
| 10 | plain, 3 | 18.25, growth of the radius 11 % lower | 1.5e-5 |
| 10 | quasi-Newton, 3 | 18.22 | 6.4e-7 |

Start of a beat on `bif_h090`, step 20, against 14 quasi-Newton iterations
(inlet flow 1.0405e-6 m^3/s, displacement 1.1607e-5 m):

| gamma | Iterations | Error of the inlet flow | Error of the displacement |
|---|---|---|---|
| 1 | plain, 3 | +39 % | -18 % |
| 1 | plain, 12 | +3.3 % | -1.6 % |
| 3 | plain, 3 | +9.1 % | -6.1 % |
| 10 | plain, 3 | +1.0 % | -5.3 % |
| 30 | plain, 3 | +0.4 % | -3.7 % |
| 0.1 | quasi-Newton, 3 | -0.5 % | +6.9 % |
| 0.3 | quasi-Newton, 3 | -0.1 % | -0.1 % |
| 1 | quasi-Newton, 3 | -1.4 % | -0.1 % |
| 3 | quasi-Newton, 3 | -0.03 % | -0.1 % |
| 10 | quasi-Newton, 3 | +0.2 % | +13.7 % |

The plain iterations contract by 0.78 per iteration with `gamma = 1` and more slowly
below it: three of them are far from converged, and no single coefficient is good
for every mode of the wall. **Recommended: keep `gamma = 1` with the quasi-Newton
step, which this program has on by default; a program with plain iterations should
take `gamma` about 10.** Three quasi-Newton iterations still
let 1.4 % of the volume that enters cross the wall on `bif_h090` with a step of 1 ms;
iterating to 1e-3 takes 7.9 iterations on average at the start of a beat, lets 0.06 %
across, and costs 2.3 times as much. That is why the default is a tolerance and not three
iterations.

## Known limits

- One process. The wall is solved in it with Eigen's SparseLU; a PETSc backend for
  it was not written, because the wall is 30 % of a step on `bif_h060` and the blood
  60 %.
- **Bending of thick wedges.** The wedges are linear: with one through the thickness, a
  strip is too stiff in bending when its cells are longer than about its thickness
  (`Aneurysm_wall_law`, W9). Its deflection is 0.55 of the exact one with h/t = 2, 0.83
  with 1, 0.95 with 0.5. The sac works mostly in membrane, where the wall is exact to
  1 %, but a study of its stresses should have cells of 0.38 mm or less on it.
- The preload was refined on three meshes: the largest displacement from the unloaded
  shape is 0.353, 0.393 and 0.413 mm for H, and 0.471, 0.508 and 0.524 mm for S, on
  `bif_h090`, `bif_h060` and a mesh of 0.4 mm. The growth of the volume of the sac
  changes by less than 0.6 %.
- **Preload of a thinner wall.** The search of the unloaded shape corrects the whole
  shape with one relaxation factor (Aitken). With the artery of 0.6 mm it takes 5 to 8
  corrections. With 0.3 mm and the sac S on `meshes/anr106` it takes 112 on the coarse
  mesh (176 s for the run of one step) and 196 on the medium one (8 minutes for the
  search alone), near the default limit of 200. The distance does not oscillate: it
  falls by a half every eight corrections, with the factor between 0.2 and 0.9, and
  what is left is on the body of the sac, 2 mm from its neck. After 60 corrections the
  lumen is 3.2e-4 D from the observed one, thirty times inside the goal, so the run of
  a limit of 60 starts with a warning. On the medium mesh one correction with the
  factor 2 leaves a shape on which Newton finds no equilibrium; it is halved. The sac H
  with that artery takes 23 corrections.
- The ventricle drives the artery and does not feel it.
- The reference pressure is the mean of the warm-up of the ventricle unless
  `-aneurysm_reference_pressure` gives it: the phase of the acquisition is not known.
- The stabilisation of the blood takes as much energy as the viscosity on
  `bif_h090`: the viscous losses are not resolved there.
- The viscoelastic stress is first order in time and in space; on `tube_h080` the
  exact conformation of a steady tube flow is matched to 14 to 16 % of its value at
  the wall inside the tube, and the shear on the wall itself is 34 % low. Vertices of the wall keep only the shear across the wall.
- The fields of the wall are legacy VTK files, one per step written, not XDMF.
