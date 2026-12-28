# Coronary FSI coupled to the reduced poroelastic ventricle

The [ventricular layer benchmark](wall-layers/README.md) includes the Figure 7 comparison, prescribed pressure histories and build commands.

`CoronaryArtery_Explicit_PoroElastic` couples the coronary ALE FSI to
`Rodin::Heart::PoroelasticSphereT` (Ruz et al., *A multiscale formulation for
non-Newtonian coronary FSI coupled to reduced myocardial poromechanics*).

## Reduced ventricle (Sec. 3)

| Paper | Code |
|---|---|
| (20)–(22) shell kinematics, `h = h0 λr` | `PoroelasticSphere/Physics/Kinematics.h` |
| (4), (27)–(30) skeletal stress, `λ̄`, pressure law, `p̃` | `Physics/WallStress.h`, `Physics/Perfusion.h` |
| (33)–(34), (B.3)–(B.6) Usyk energy | `UsykSphericalEnergy` (`PassiveLaw.h`) |
| (35)–(38) exponential storage | `PerfusionEvaluator::storage` |
| (31), (40)–(41) blood-volume balance, drainage, pore shear | `PerfusionEvaluator::evaluate`, `DynamicSystem.h` |

Viscous skeleton: `S^v = η Ė`, i.e. `P^v_RR = η λr² λ̇r`, `P^v_θθ = η λθ² λ̇θ`.
Active: in-plane average of the CCMLC2014 fiber stress, `P^act_θθ = σ1D λθ / 2`.
The Jacobian is exact (checked entrywise against finite differences in
`tests/unit/Rodin/Heart/PoroelasticSphereTest.cpp`).

## Interface (Sec. 4.3, 5.2)

Robin–Robin on the conforming interface, transferred node by node:

```
solid : P n_s + α v_Γ = α u_f + T          v_Γ = (d^{n+1} − d^n)/δt
fluid : J_Γ σ n_f + α u_f = α v_Γ − T      (v_Γ = ALE mesh velocity on Γ)
T ← T + α (u_f − v_Γ)                      (variational fluid reaction)
```

`T` is the traction per reference area and `J_Γ = dS/dS_0`. Both sides use the
same BDF1 interface rate, so the fixed point has `u_f = v_Γ` and
`P n_s = −J_Γ σ n_f`. The recovered velocity gradient is only used for WSS.
At the hand-off `T` is the traction with the load of the prestress pressure
(`Copos::Flow::setPressureTraction`), so fluid and wall start in equilibrium.

## Scenarios

`-coronary_scenario` (shared with `PoroelasticSphere_0D <scenario>`):

| name | change | path to the 3D model |
|---|---|---|
| `healthy` | reference | — |
| `aortic_stenosis` | aortic valve conductance ×0.05 (severe, gradient ~61 mmHg) | higher LV pressure → higher `p̃` (pv/2 term) and lower `p_ar` at the ostium |
| `hyperviscosity` | blood viscosity ×1.6 (both plateaus) | 3D stresses/WSS, outlet χ, pore drainage `ν_eff`, Windkessel |
| `lvh` | `h0` ×1.35, `c0` ×2.5, `C0` ×0.6, `K` ×0.5 | stiffer, thicker wall: `p̃`, storage and attachment motion |

The distal network (`R_a`, `R_v`, `C`) is calibrated on the healthy hand-off
for every scenario, so only the scenario differs between runs.

## Geometries

`meshes/` holds the two FSI pairs as plain gzip files (no Git LFS):

| key | fluid / solid | notes |
|---|---|---|
| `nostenosis` | `NoStenosisFluid` / `NoStenosisSolid` | built by `meshes/make_nostenosis_mesh.py` |
| `stenosis80` | `Stenosis80Fluid` / `Stenosis80Solid` | = `Stenosis80.mesh` / `Prismatic80.mesh` |

The stenotic pair is the healthy `FSIFluid`/`FSISolid` pair scaled by 25/66 and
deformed at the lesion. The stenosis-free solid is the stenotic solid with only
its 832 lesion vertices replaced (same wedges, labels, wall thickness and
contact patch); away from the lesion both pairs agree to 1e-7 mm.

```sh
CORES_PER_CASE=50 CYCLES=4 copos/solvers/coronary/cpu/poroelastic/run_poroelastic_scenarios.sh
# batch 1: nostenosis x {healthy, aortic_stenosis, hyperviscosity}, 3 x 50 cores
# batch 2: stenosis80 x {...} when batch 1 ends; results/coronary_poroelastic/<geometry>/<scenario>
```

## How the programs are built

The three programs of the artery share their model. Each file has its options, its
coupling and its time loop, and takes the rest from these classes:

| class | content |
|---|---|
| `Copos/Coronary/PoroelasticArtery.h` | parameters, options, labels of the meshes, common columns of the CSV |
| `Copos/Coronary/ClosedLoop.h` | 0D ventricle, small vessels, pressures of the open faces |
| `Copos/Coronary/ArteryBlood.h` | spaces and weak form of the blood, motion of its mesh, flows |
| `Copos/Coronary/ArteryWall.h` | spaces and weak form of the wall, Newmark, prestress |
| `Copos/Coronary/RobinInterface.h` | Robin condition of each side, in the two explicit programs |
| `DirichletBlood.h` | load of the blood for a given velocity of the wall, in the monolithic one |
| `Copos/Coupling/InterfaceQuasiNewton.h` | IQN-ILS acceleration, in the explicit one with MPI |
| `Copos/Run/MatrixFreeSolver.h` | GMRES for the coupled tangent, in the monolithic one |
| `Copos/Coronary/ArteryOutput.h` | XDMF files |

The blood and the wall have no term on the interface: the coupling adds its own.

## Options added

`-coronary_scenario`, `-coronary_results_dir`, `-coronary_fluid_mesh`,
`-coronary_solid_mesh`, `-coronary_lumped_supply` (0D lumped supply
conductance, default 0), `-coronary_heart_disp_epicardial` (attachment target
with `y + (h − h0)/2` instead of `y`).

## MPI version

`CoronaryArtery_Explicit_PoroElastic_MPI` (needs `-DRODIN_USE_MPI=ON`) is the
same model with distributed meshes, assembly and solvers. Fluid and solid are
partitioned independently (Scotch if available, otherwise
`BalancedCompactPartitioner`); the interface fields (wall displacement, Robin
datum `T + alpha u_f`) go through one PETSc `VecScatter` built from the
reference coordinates of the conforming interface nodes. With the default
solvers one rank and the sequential run agree to 1e-5: the sequential fluid
system uses LU and this one GMRES with rtol 1e-8.

| prefix | problem | default |
|---|---|---|
| `coronary_fluid_` | Oseen/VMS saddle point | GMRES(200) + ASM(1)/ILU(1), rtol 1e-8 |
| `coronary_solid_` | wall Newton (SNES) | LU, MUMPS |
| `coronary_ale_` | harmonic ALE lift | CG + GAMG, rtol 1e-10 |
| `coronary_aux_` | contact weight, transmural xi | CG + GAMG |
| `coronary_mass_` | gradient recovery, load of the monolithic wall | CG + Jacobi, rtol 1e-10 |
| `split_subscales_` | projections of the subscales | CG + Jacobi, rtol 1e-10 |
| `pressure_traction_` | traction of the hand-off | CG + Jacobi, rtol 1e-12 |

`-coronary_output_every N` (default 10) sets the XDMF stride (one HDF5 file per
rank, field and snapshot); the CSV is written every step.

```sh
RANKS_PER_CASE=30 CYCLES=4 copos/solvers/coronary/cpu/poroelastic/run_poroelastic_scenarios_mpi.sh
# all 6 cases (2 geometries x 3 scenarios) at once, 6 x 30 = 180 ranks
# BATCH=geometry: one geometry at a time (3 cases together)
# results/coronary_poroelastic_mpi/<geometry>/<scenario>
```

## Studies of the 0D ventricle

These studies need no mesh and no MPI. The three `run_*.sh` use `PoroelasticSphere_0D` and at the end draw their
figures with a script of `postprocess/`.

| script | question | figures |
|---|---|---|
| `run_0d_study.sh` | one healthy beat, prescribed inflow, load laws, one change at a time | `plot_0d_study.py` |
| `run_radial_benchmark.sh` | the shell against the wall resolved in its thickness, `PoroelasticWall_Radial` | `plot_radial_benchmark.py` |
| `run_storage_tavi.sh` | effect of the blood stored in the wall; before and after a new aortic valve | `plot_storage_tavi.py` |
| [`wall-layers/compare_layers.py`](wall-layers/README.md) | wall of several layers, `PoroelasticWall_Layers` | none, `volumes.csv` |

## Post-processing (CMAME figures)

```sh
python3 -m pip install numpy scipy matplotlib h5py pyvista pillow   # once
copos/solvers/coronary/cpu/poroelastic/postprocess/compare_poroelastic_results.sh results/coronary_poroelastic_mpi
```

The same script reads the runs of `run_poroelastic_scenarios.sh` (`results/coronary_poroelastic`) and of the
monolithic solver, `run_fsi3d_cases.sh` (`results/coronary_fsi3d`). The figures go to `<results>/figures`;
`SKIP_3D=1` leaves out those of the 3D fields.

The last complete cycle of every `<geometry>/<scenario>` case is analysed.
0D / coupling (`plot_poroelastic.py`): `fig_lv_poroelastic` (p_v, h, Φ, p̃,
Q_ar, ν_CY), `fig_coronary_coupling` (Q_in, outlet pressure, p_tm, φ_a, φ_v,
distal volume), `fig_phase_loops` (Φ–p̃ and Q_ar–p̃), `fig_scenario_changes`
(% change vs healthy, and the stenosis effect), `metrics_poroelastic.{csv,tex}`.
3D (`render_3d.py`, off-screen PyVista): `fig3d_wss_diastole`, `fig3d_tawss`
(log scale), `fig3d_osi`, `fig3d_streamlines`, `fig3d_wall_motion` (cyclic wall
displacement amplitude, exaggerated), `fig3d_lesion_{tawss,osi,streamlines}`
(close-up located where the stenotic wall departs from the stenosis-free one),
`metrics_3d.csv` (area-weighted TAWSS, low-TAWSS area, OSI, ...).
Sections (`sections_3d.py`): `fig3d_sections_<geometry>_<scenario>` (velocity on cuts
along the main vessel and its branches). PDF (vector,
colour bars drawn by matplotlib) and 600 dpi PNG, widths 90/140/190 mm.

XDMF wedges: Rodin writes the middle nodes of quadratic wedges in the order of
VTK. In files with the other order ParaView shows twisted faces and holes:
`postprocess/fix_xdmf_wedges.py RESULTS` rewrites their wedges in place and leaves
correct files alone. `render_3d.py` reads both orders. Linear wedges keep the order
of Rodin: ParaView shows them well in either order, and only the sign of their
volume depends on it and on the version of VTK.
