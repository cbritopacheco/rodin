# Artery with an aneurysm, blood on the device (Kokkos)

`KokkosAneurysmFSI` is the device program of the aneurysm solver: the blood is
assembled and solved with Kokkos (CUDA on a card, OpenMP on a server), the wall is
the shell of `copos/include/Copos/Aneurysm` and is solved on the host. The two are
coupled with Robin conditions by `Copos::Aneurysm::CouplingSweeps`, the same class as
in the program of the host (`../cpu`): it iterates until the wall changes by less than
`-aneurysm_coupling_tolerance` and accelerates the iterations with a quasi-Newton step.
Options, preload and the history file are those of that program; no code is shared with
it beyond the headers of `copos/include/Copos`.

Every number below was measured on the build server (CPU, 4 cores, Kokkos with the
**OpenMP** backend, one thread). Nothing here has been compiled or run with CUDA.

## Build and run

    cmake --build <build> --target KokkosAneurysmFSI
    <build>/copos/bin/KokkosAneurysmFSI -aneurysm_mesh <build>/copos/solvers/aneurysm/meshes/bif_h090.mesh \
        -aneurysm_sac S -aneurysm_rheology VE -aneurysm_results results/S

The target exists only with `RODIN_USE_KOKKOS` and PETSc built with Kokkos
(`Rodin::Kokkos::PETSc`), as the device programs of the atrium. It runs on one
process. On a server set `OMP_NUM_THREADS` to the cores that are free: with more
threads than free cores the linear solver was some thirty times slower here.

`../run_cases.sh` runs the six cases and their sensitivity to the mesh with this
program (see the README of the host program).

The run writes into the folder of the results

- `history_<sac>_<law>.csv`, the columns of `Copos::Aneurysm::History` (same file as
  the host program);
- `energy_<sac>_<law>.csv`, every term of the energy balance of the blood, of the
  wall and of the windkessels per step (this file is of this program);
- `preload_<sac>.bin`, the state of the wall under the reference pressure. The first
  run of a sac computes and writes it; the runs of the other laws read it
  (`Copos::Aneurysm::prepareWall`). A file made for another mesh, wall or reference
  pressure is refused, and so is a state that misses a goal of the protocol (0.01 D
  and 1 % of the volume of the sac), read or computed;
- `fields_<sac>_<law>_fluid_<step>.vtk` every `-aneurysm_save_every` steps (legacy
  VTK: velocity, pressure, displacement of the mesh, viscosity, and the trace of the
  conformation for VE).

## Options

Those of `Copos::Aneurysm::Case` (`-aneurysm_mesh`, `mesh_scale`, `outlet_count`,
`sac`, `rheology`, `density`, `viscosity`, `dt`, `steps`, `warm_up_beats`,
`reference_pressure`, `ramp`, `outlet<k>_proximal|distal|compliance|venous`,
`wall_density`, `artery_thickness`, `artery_young`, `artery_poisson`, `sac_thickness`,
`external_pressure`,
`external_stiffness`, `wall_stabilization`, `wall_stabilization_across`, `wall_beta`,
`wall_gamma`, `coupling`, `coupling_iterations`, `coupling_tolerance`, `robin_alpha`,
`robin_gamma`, `coupling_iqn`, `coupling_iqn_reuse`, `coupling_iqn_columns`,
`coupling_largest_change`, `outlet_profile_correction`, `preload`,
`preload_corrections`, `preload_tolerance`, `results`, `save_every`), which the README
of the host program explains, and, with its names:

| Option (`-aneurysm_`) | Default | Meaning |
|---|---|---|
| `cy_mu0`, `cy_lambda`, `cy_n`, `cy_a` | 0.072 Pa s, 6.1529 s, 0.2081, 1.4173 | Carreau-Yasuda; `-aneurysm_viscosity` is the plateau of high shear |
| `ve_model` | `owens` | `owens` (structure model, log-conformation) or `oldroyd` |
| `ve_solvent_viscosity` | 1.2e-3 Pa s | plasma |
| `ve_cell_relaxation` | 0.005 s | Owens |
| `ve_polymer_viscosity`, `ve_relaxation` | 2.3e-3 Pa s, 0.01 s | Oldroyd-B |
| `ve_ptt`, `ve_devss`, `ve_implicit` | 0, 1, 2 | Phan-Thien-Tanner factor, DEVSS-G viscosity, implicit increment of the stress |
| `inlet_tangential_damping` | 1e3 Pa s/m | damping of the tangential velocity at the inlet, relative to the mesh |

`-aneurysm_mesh_stiffening` of the host program is **not** read here (the mesh is
moved with the harmonic extension of the atrium device solvers); the program warns of
any option that nobody read. The linear solver of the blood is BiCGStab(4) with a
Jacobi preconditioner by vertex blocks, relative tolerance 1e-10; if it fails it is
tried again with GMRES(100), and the run stops with a message if that fails too.

## What the blood solves

Linear tetrahedra with equal order for velocity and pressure, stabilised with the
subgrid scales of the fused kernel of `solvers/atrium/gpu/rheology/fused.inc`, on a
mesh that moves with `WallCoupling::getMeshDisplacement`: the vertices of the wall
take the displacement of the wall, those inside the caps a harmonic extension in the
plane of the cap, those inside the lumen a harmonic extension. Backward Euler with the
geometric conservation of the volumes of the cells (old mass on the old volume).
Convection by the velocity relative to the mesh, in the skew-symmetric form, with
the term `rho/2 ((u - w).n)^+ u.v` on the openings: the kinetic energy leaves with the
outflow and none enters with the inflow, which is what the stabilisation of the
backflow does. Wall: `sigma n + alpha u = alpha w - lambda`. Inlet: the pressure of
the ventricle (`getInletPressure`) as a normal traction, with the tangential damping.
Outlets: `p = base + impedance Q` of `Windkessel::getLaw`, in the local form
`R A / beta (u.n)(v.n)` with the flux relative to the mesh and the factor `beta` of the
profile (`OutletProfile`, see the README of the host program), and `Windkessel::advance` after the step. Laws: `N`, `CY` and `VE` (Owens, or
Oldroyd-B, log-conformation carried along the velocity relative to the mesh, DEVSS-G).

## Tests

`ctest --test-dir <build>/copos -L aneurysm` runs them (`AneurysmDevice_*`, one thread
each, and `AneurysmPrograms_*`, which need the host program too). Every check has a
control inside that must fail and does. The seconds are those of the last run of ctest,
on a server shared with other work.

In `rest` the velocity is exactly zero because the state of rest already solves the
assembled system to the tolerance of the linear solver, which then takes no
iteration; the check of the residual (6.9e-11 of the right-hand side) is what shows
that every term of the system is balanced there.

For Carreau-Yasuda the control "without stress power" is not run: the explicit part
of its stress is `eta (grad u)^T`, whose power vanishes with the divergence of the
velocity (3.5e-6 of the largest term when it was measured), so leaving it out is not
seen.

| Test | Mesh | Seconds | What it checks | Measured | Control (must fail) |
|---|---|---|---|---|---|
| `rest` | bif_h090 | 21 | Ramp 1e30 and venous pressures at the reference: 20 steps stay at rest | velocity 0 m/s, slip 4.4e-12 m/s, pressure deviation 0 Pa, wall motion 4.5e-15 m, flow 1.4e-21 m^3/s, residual of the start 6.9e-11 | blood started at zero pressure: it moves and crosses the openings |
| `robin` | bif_h090 | 10 | The Robin term of the wall assembled on the device against the same integral on the host, on the moved mesh | matrix action and residual 3.0e-16 (relative, per vertex); pressure rows and vertices off the wall exactly 0 | `-lambda` on either side: 1.2; mesh not moved: 5.1e-3 |
| `translation` | bif_h090 | 6 | Blood, wall and mesh move together along no axis of the openings, with N, CY and VE: the uniform velocity and pressure are the solution | velocity 1.6e-12 to 8.6e-12 m/s of 0.1, pressure 4e-8 Pa, flow through the openings 1e-17 m^3/s | velocity of the mesh left out: 0.071 m/s, 9.6e-7 m^3/s |
| `energy_N`, `_CY`, `_VE` | bif_h090 | 43, 28, 29 | 32 steps of the beat: every term of the balance of the blood integrated from the fields against solution times residual; windkessels; interface; whole system | identity 1e-13; defect 2.4e-10 to 3.5e-10 of the largest term (tolerance 1e-5); windkessels 2e-10; power that the blood gives the wall against that which the wall receives 1.9e-4 to 4.1e-4; the whole system loses 0.11 to 0.12 % of the work of the inlet, which is what the scheme of the wall takes | no interface power 0.15; no subgrid power 2.9e-3; no viscous power 5.9e-3; three plain iterations: whole-system remainder 19 % |
| `wave` | tube_h080 | 35 | Pressure step of 1000 Pa, matched outlet: speed by time of flight (15 to 35 mm), compliance and inertance of the wave | see below | wall ten times stiffer: 53.7 m/s, out of the band; ratio to the nominal speed sqrt(10) + 3.8 % |
| `elastic` | tube_h080 | 61 | VE: short relaxation time against Newtonian of the total viscosity; positive conformation; uniform conformation on a moving mesh; translation | see below | see below |
| `preload` | bif_h090 | 19 | N computes and writes `preload_S.bin`; CY and VE read it; a search of the unloaded shape cut at two corrections | file byte for byte the same, same positions and elastic energy of the wall, the runs advance; two corrections end at 1.5e-3 D, within the goal of 0.01 D, and the run starts | reference pressure times 1.1: the run is refused; no correction: 0.042 D and 26 % of the volume of the sac, the run stops and writes no state |
| `AneurysmPrograms_N`, `_CY`, `_VE` | bif_h090 | 180 | This program against that of the host, see [below](#against-the-program-of-the-host) | see below | the other sac |

### Pressure wave (`wave`)

| | m/s |
|---|---|
| Moens-Korteweg, `sqrt(E e / (rho D))`, thin wall, flat profile | 20.67 |
| Bramwell-Hill from the static inflation of the same shell, ends held along the axis | 19.35 |
| the same wall free along the axis (thick incompressible tube, factor `1/sqrt(1 + a^2/(3 b^2))`) | 17.69 |
| measured, tube_h080 (five cells across the diameter) | 16.35 |
| measured, tube_h050 (eight cells across; run by hand before the last changes, not in ctest) | 16.82 |

The measured speed is 0.79 of Moens-Korteweg. The test does not compare with the
formula alone: the wave gives its speed `c` and its impedance `Z` at the inlet, hence
its compliance `1/(Z c)` and its inertance `Z/c` per length, and each is checked:

- compliance 3.32e-11 m^2/Pa, inside the band of the wall held (3.09e-11) and free
  (3.70e-11) along the axis, with 5 % of tolerance;
- inertance 1.31 times `rho/A` (bound 1.4). The blood sticks to the wall and the
  mesh has five cells across the diameter, so the discrete flow is slower to start
  than a flat profile. This is a discretisation error, not a correction of the
  physics: the real Stokes layer of this wave is some 0.05 mm and would give a few
  per cent;
- speed over that of the wall free along the axis 0.924 (window 0.845 to 1.05).

On tube_h050 the same test gives 16.82 m/s (0.81 of Moens-Korteweg), compliance
3.45e-11 inside its band (3.17e-11 to 3.79e-11), inertance 1.20 and a control of
55.6 m/s. So the gap to Moens-Korteweg is explained by the wall (6 to 14 %, computed,
not fitted) and by the mesh across the section (12 % of the speed on tube_h080, 9 %
on tube_h050). The second part falls with the mesh but is **not** converged on either
mesh, and no finer mesh was run.

### Viscoelastic blood (`elastic`)

| Check | Measured | Control |
|---|---|---|
| Oldroyd-B with relaxation time `dt/10` (solvent 0.012, polymer 0.023 Pa s) against Newtonian 0.035 Pa s, 30 steps of a pulse | velocity 2.3 %, inlet flow 2.4 % (tolerance 5 %) | Newtonian of the solvent alone: 46.4 %, and 33.2 % from the elastic run (threshold 25 %) |
| Owens blood, pulse of 6000 Pa, `dt |grad u|` up to 2.43: conformation positive definite | smallest eigenvalue 0.245, largest trace 249 | explicit update of the conformation in place of the logarithm: 199 vertex-steps not positive, smallest eigenvalue -2.07 |
| Uniform conformation, blood at rest, vertices inside the lumen moving (30 of them): it stays uniform and relaxes as the exact solution | spread 4.4e-15, error 1.7e-11 | the law fed with `u - w` in place of `u`: 1.1e-2 |
| Blood and mesh translate together: the values ride with the vertices | 1.7e-11 | carried by `u` in place of `u - w`: 0.68 |

The first row is an agreement of 2.3 %, not to rounding: the elastic law takes the
polymer stress explicitly with the implicit increment `ve_implicit`, the Newtonian
one is fully implicit.

## Measured runs (server CPU, OpenMP backend, one thread)

One beat on bif_h090 (1541 vertices of blood, 1167 of wall), 850 steps of 1 ms, with the
defaults. The reference pressure was 15670.2 Pa, the mean of the warm-up. Two runs shared
the server.

| | S, N | S, CY | S, VE | H, N | H, CY | H, VE |
|---|---|---|---|---|---|---|
| seconds in the wall (host) | 171 | 158 | 161 | 120 | 94 | 155 |
| seconds in the blood | 189 | 190 | 193 | 145 | 121 | 200 |
| mean and largest coupling iterations of a step | 4.8, 15 | 4.7, 15 | 4.7, 15 | 3.7, 17 | 3.7, 17 | 3.8, 17 |
| largest inflow (1e-6 m^3/s) | 5.457 | 5.452 | 5.456 | 5.456 | 5.451 | 5.456 |
| largest displacement of the sac (um) | 36.3 | 36.2 | 36.2 | 12.8 | 12.8 | 12.7 |
| change of the volume of the sac in the beat | 3.59 % | 3.59 % | 3.59 % | 0.92 % | 0.92 % | 0.92 % |
| largest slip on the wall (m/s) | 1.6e-5 | 3.6e-6 | 1.0e-5 | 2.9e-6 | 2.3e-6 | 9.7e-6 |
| volume that crossed the wall over the volume that entered | 3.9e-5 | 3.3e-5 | 3.9e-5 | 2.4e-5 | 2.2e-5 | 3.0e-5 |
| power of the blood on the wall less that of the wall, over the work of the inlet | 7.6e-6 | 4.7e-6 | 9.0e-6 | 6.7e-6 | 9.6e-6 | 1.8e-5 |
| largest defect of the balance of the blood (W) | 1.8e-11 | 1.8e-11 | 1.5e-11 | 1.9e-11 | 1.8e-11 | 1.4e-11 |

Every step reached the tolerance of the coupling (1e-3). The sac S moves 2.8 times as
much as H and its volume changes 3.9 times as much; the three laws of the blood change
these numbers by less than 1 %. A single beat is not yet periodic: a windkessel of the
defaults has a time constant of 1.4 s. The stabilisation takes 0.76 % of the work of the
inlet and the viscosity 0.87 %: on this mesh the viscous losses of the blood are not
resolved, and a study of them needs a finer one.

### Against the program of the host

Both programs have the same wall, coupling, circulation and conditions, but they
stabilise the pressure of the blood in two ways, which differ at first order in the time
step. `compare_programs.py` runs both on the start of a beat with two time steps and
unlike outlets. For each column of the history it asks for a distance that falls with
the step (but for the largest displacements, see the script), and for less than 2 % of the largest change of the column between the results
extrapolated to a step of zero (twice the shorter step less the longer one). In a study
with three steps (N, sac S, ramp of 0.01 s):

| Distance | 1 ms | 0.5 ms | 0.25 ms | extrapolated from the first two | from the last two (the test) |
|---|---|---|---|---|---|
| flow of the inlet | 6.0 % | 3.1 % | 1.6 % | 2.0 % | 0.50 % |
| flow of outlet 1 | 7.7 % | 4.3 % | 2.3 % | 1.7 % | 0.60 % |
| pressure of outlet 1 | 6.7 % | 3.7 % | 2.0 % | 1.5 % | 0.52 % |
| volume of the sac | 3.7 % | 1.9 % | 1.0 % | 1.7 % | 0.50 % |
| displacement of the sac | 4.6 % | 1.7 % | 1.0 % | 2.2 % | 0.88 % |
| kinetic energy of the blood | 11.3 % | 6.0 % | 2.8 % | 1.8 % | 0.44 % |
| elastic energy of the wall | 3.2 % | 1.7 % | 0.9 % | 1.3 % | 0.38 % |

The distance is of first order in the step and what the extrapolation leaves, of second
order: the two programs have the same limit. The ramp of the test is short on purpose;
the other sac is 69 % away in the displacement of the sac.

Over a whole beat with a step of 1 ms (sac S, N), the largest inflow is 5.46e-6 m^3/s here
and 5.34e-6 in the program of the host, the sac moves 36.26 and 36.23 um, and its volume
never differs by more than 1.3 % of its change; the largest differences are 4.9 % of the
swing of the pressure of an outlet and 3.8 % of the kinetic energy.

## Known limits

- The wall is solved on the host (Eigen, sparse direct factorisation of
  `Copos::Aneurysm::ShellWall`); only the blood, the motion of the mesh and the
  stress of the blood are on the device. On the coarse mesh the wall takes almost
  half of the time of a run, which a card does not shorten.
- Time integration of the blood is backward Euler (first order).
- The viscous term is the Laplacian form of the atrium kernel, with the transposed
  part of the stress taken explicitly for CY and VE.
- The relaxation time of the elastic law must be at least `dt/32`; the run stops
  with a message below that.
- One process only.
- It does not write yet the shear stress of the wall, its indices of a beat nor the
  rheology of the blood that the host program writes (`rheology_*.csv`, `beats_*.csv`,
  `indices_*_beat*.vtk`, see its README); it reads `-aneurysm_indices_steps` and
  `-aneurysm_low_shear` and does nothing with them. `Copos/Aneurysm/WallShear.h` and
  `RheologyOutput.h` are made for both programs.
- The mesh is moved by a harmonic extension without stiffening; the run stops if a
  cell falls under 5 % of its volume.

## To be measured on a CUDA card

- That the program compiles with NVCC at all: the kernels follow the rules of the
  device programs of the atrium (functors and `KOKKOS_LAMBDA`, no host calls inside),
  but they have only been compiled with GCC and OpenMP.
- `dev/check_device_kernels.sh <build>/copos/bin/KokkosAneurysmFSI`: on this build it
  reports "0 kernels" because the binary has no CUDA kernels.
- The tests, and the equality of the history files of the OpenMP and the CUDA
  builds to the tolerance of the linear solver.
- Times of assembly, linear solver and copies; on the server the copies between the
  host and the device are free because both are the same memory.
