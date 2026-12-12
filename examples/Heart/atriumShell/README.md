# AtriumShell

Electromechanics of the left atrial wall in two stabilized mixed formulations,
coupled to a lumped circulation. The wall is a single layer of six-node wedges
with the passive, viscous and active constitutive model of the
[Atrium solid](../Atrium/Solid/README.md) and the coefficients of the
3D-shell model of Ruz et al., *A 3D-shell model of left atrial
electromechanics*. Two drivers share every ingredient
except the unknowns of the wall:

| Driver | Unknowns | Mixed treatment |
|---|---|---|
| `AtriumShellUP` | $u$, $p$, active fields | Stabilized treatment of the incompressibility constraint |
| `AtriumShellUPS` | $u$, $p$, $S$, active fields | The same, with the passive stress as an unknown of the thin wall |

| Ingredient | Choice |
|---|---|
| Discretization | Continuous linear $u$, $p$ and $S$ on wedges; cellwise constant active fields |
| Passive law | Isochoric Demiray–Holzapfel–Gasser–Ogden with Kelvin–Voigt viscosity |
| Active law | `Rodin::Solid::ActiveFiberLaw` with the three active fields as unknowns |
| Stabilization | Split algebraic subgrid scales; the stress subscale acts on the passive stress only |
| Time integration | Newmark average acceleration; backward Euler for the cavity balance |
| Cavity | Uniform pressure from the balance of venous inflow and mitral outflow |
| Pulmonary veins (1, 2, 3, 5) | Clamped rims; prescribed periodic pressure behind a resistance |
| Mitral ring (6) | Clamped in the prestress; viscoelastic support in the dynamics |
| Mitral valve and ventricle | Valve law and lumped ventricle of `Rodin::Heart::CCMLC2014` |
| Epicardium (7) | Traction free |

Units are mm, kPa and s. Circulation pressures are given in mmHg and volumes in mL.

## Wall equations

Let $F=I+\nabla_Xu$, $J=\det F$ and $C=F^TF$. The second Piola–Kirchhoff stress
is split into four parts,

$$
S_\mathrm{tot}=S_m+\pi JC^{-1},\qquad
S_m=\theta\,S_p(u)+(1-\theta)\,S+S_a .
$$

The passive stress $S_p=S_\mathrm{iso}+\nu\dot E$ collects the isochoric law and
the tissue viscosity, with $\dot E=\mathrm{sym}(F^T\nabla_Xv)$:

$$
W=\frac{a}{2b}\left[e^{b(\bar I_1-3)}-1\right]
 +\frac{a_f}{2b_f}\left[e^{b_f(\bar I_4-1)^2}-1\right],\qquad
S_\mathrm{iso}=2\frac{\partial W}{\partial C},
$$

with $\bar I_1=J^{-2/3}\mathrm{tr}\,C$ and $\bar I_4=J^{-2/3}f_0\cdot Cf_0$. The
active stress is $S_a=\sigma_{1D}f_0\otimes f_0$, and $S$ is the stress unknown
of the u-p-S formulation. The weight $\theta$ and the effective pressure $\pi$
come from the stabilization below; without it $\theta=0$ in u-p-S, $\theta=1$ in
u-p and $\pi=p$.

With test functions $(w,q,T,\chi_i)$, mass density $\rho_0$, cavity pressure $P$
on the endocardium $\Gamma$ and ring support on $\Gamma_m$, the equations are

$$
\begin{aligned}
&(\rho_0\ddot u,w)+(FS_m+\pi JF^{-T},\nabla_Xw)
 -P\int_{\Gamma}n\cdot w\,da+(ku+c\dot u,w)_{\Gamma_m}=0,\\
&\left(\frac{p}{\kappa}-g(J),q\right)
 +\sum_K\tau_1\left(JF^{-T}\nabla_Xp,\gamma F^{-T}\nabla_Xq\right)_K=0,\\
&s\,(S-S_p(u),T)=0\qquad\text{(u-p-S)},\\
&(R_i(e_f(u),e_c,\gamma_c,\beta_c),\chi_i)=0,\qquad i=1,2,3 .
\end{aligned}
$$

The wall is incompressible by default: $g(J)=J-1$, $1/\kappa=0$, and $p$ is
the multiplier of $J=1$. `-shell_incompressible false` selects the volumetric
energy $\mu_v(\log J)^2$, for which $g=G'(J)=\log J/J$ and $\kappa=2\mu_v$. In
both cases $\gamma=Jg'(J)$. The scaling $s=1/(2\mu)$ uses the small-strain
shear modulus $\mu=a$. The residuals $R_i$ of the active extension $e_c$ and of
the cross-bridge variables $\gamma_c$ and $\beta_c$, the fiber strain
$e_f=f_0\cdot Ef_0$ and the fibers are those of the
[Atrium solid](../Atrium/Solid/README.md); the electrical drive of $R_i$ is
that of [Activation](#activation). The stress and extension equation
are evaluated at the mean of the current and previous strains and extensions,
as in `Rodin::Solid::ActiveContraction`.

## Stabilization

Equal-order $u$, $p$ and $S$ do not satisfy the compatibility conditions of
the Galerkin mixed problem. The formulations add the split variant of the
algebraic subgrid scales, with one parameter per equation:

$$
\tau_1=c_1\frac{h_K^2}{\mu},\qquad \tau_2=c_2\mu,\qquad
\tau_3=c_3\mu .
$$

The parameter $\tau_1$ multiplies the pressure gradient of the momentum
residual and gives the last term of the pressure equation. The parameter
$\tau_2$ multiplies the volumetric residual and acts as
$\pi=p+\tau_2\,(g(J)-p/\kappa)$. The parameter $\tau_3$ multiplies the residual
of the stress equation, $s\,(S_p(u)-S)$, tested with $F^T\nabla_Xw$. Its effect
is the weight

$$
\theta=\tau_3\,s=\frac{\tau_3}{2\mu}
$$

of $S_m$: the momentum equation sees a convex combination of the stress
unknown and of the stress computed from the displacement.

The stress unknown and its subscale hold the passive stress only. The active
stress depends on the internal variables, which are not approximated in the
continuous stress space, and its residual is not part of the stress equation.
It therefore enters the momentum equation through the Galerkin term alone, in
both formulations, and no stabilization term contains it.

The element size $h_K$ is the shortest edge (`-shell_element_size max_edge`
selects the longest). `-shell_tau3 slenderness` multiplies $\tau_3$ by
$(h_\mathrm{min}/h_\mathrm{max})^2$, which lowers $\theta$ to 0.03 in the
thinnest wedges. A small $\theta$ leaves the momentum equation with little
of the stiffness of $S_p(u)$, and the static matrix of u-p-S becomes nearly
singular under the prestress: it stops at 20 % of the load with
$\theta=0.1$, at 26 % with the slenderness factor, and at 78 % with
$\theta=0.25$, while $\theta=0.375$ ($c_3=0.75$, the default) and
$\theta=0.45$ complete it. The adjoint factors of the three terms are evaluated at the current
state and their derivatives enter the Newton matrix, which is then the exact
derivative of the residual.

## Activation

The electrical drive of the active law is the transmembrane potential,
$u_e=\alpha V_m+\beta$ with $\alpha=1$ and $\beta=0$ ($V_m$ in mV read as
1/s), as in the 3D-shell model. Every point repeats the action potential of
an isolated Courtemanche–Ramirez–Nattel cell, delayed by the arrival time
$T(X)$ of the activation:

$$
u_e(X,t)=V_{\mathrm{AP}}(t-t_0-T(X)),
$$

with the argument taken modulo the period and the onset $t_0$. The cell
(`Courtemanche1998.h`, from the `feature/AnisotropicEikonal` branch) is paced
for ten beats at the period with 20 pA/pF during 2 ms, and its last beat is
kept: it peaks at 25 mV 2.5 ms after the stimulus, is positive for 4.7 ms and
returns to −81 mV within about 0.35 s. The drive is thus a short positive
source of cross-bridges followed by a negative one that sets their decay.
The arrival time $T$ solves the anisotropic eikonal equation

$$
\sqrt{\nabla T\cdot M\nabla T}=1,\qquad
M=c_t^2I+(c_l^2-c_t^2)\,f_0\otimes f_0 ,
$$

with the conduction velocities $c_l=1200$ and $c_t=500$ mm/s along and across
the fibers, from two breakthrough sites of the left atrium: the insertion of
Bachmann's bundle on the anterior roof, medial to the right superior vein, at
$T=0$, and the posterior septal connection, in front of the right inferior
vein, at $T=\delta=20$ ms. With $T_k$ the arrival from site $k$ alone,
$T=\min(T_1,T_2+\delta)$. A site is the set of vertices within 2 mm of its
point. The whole wall is activated in 109 ms, last at the tip of the appendage.
`-shell_activation_model plane` selects instead the plane wave of the Atrium
solid, $T=s/v$ from the basal plane with $\tau=w/v$.

The fast iterative method of `Rodin::Eikonal::FIM` (from the
`feature/AnisotropicEikonal` branch) solves the equation once, on the root
rank, on the wall refined once: its vertices are the nodes of the quadratic
wedges (vertices, edge midpoints and centres of the quadrilateral faces), and
its cells, split into conforming tetrahedra, carry the tensor of their parent.
The quadratic `H1` field of the wall interpolates this solution, and the
linear field of the mechanics interpolates the quadratic one on the same
cells; the vertex values are thus those of the eikonal on a mesh of half the
size. The activation does not depend on the deformation.

## Cavity and circulation

The blood of the cavity is incompressible and at a uniform pressure $P$. Its
volume $V(u)$ is bounded by the endocardial facets, by fixed caps on the
pulmonary veins and by the cone from the fixed centre of the mitral rim to the
moving rim; the facets alone determine its changes exactly. Over a time step,

$$
\frac{V(u^{n+1})-V(u^n)}{\Delta t}
 =\frac{p_{pv}(t^{n+1})-P}{R_{pv}}-K(P)\,(P-p_v),\qquad
K(P)=\begin{cases}K_{at},&P\ge p_v,\\K_p,&P<p_v.\end{cases}
$$

The mitral valve follows the law of the ventricular model: conductance
$K_{at}$ when the atrium is above the ventricle and the leakage $K_p$
otherwise. The outflow is continuous and increasing in $P$, so the balance has
one solution, which is evaluated in closed form together with the valve state.
The ventricle is the lumped model of the other atrial solvers
(`Atrium::Fluid::makeInput`) with its default parameters. It is advanced once
per step, before the wall, with the cavity pressure of the last accepted step,
and $p_v$ is fixed during the Newton iterations of the wall.

The venous pressure is periodic with the cardiac period $T$,

$$
p_{pv}(t)=p_b+A_a\,G(t;t_a,w_a)+A_v\,G(t;t_v,w_v),\qquad
G=\exp\left[-\frac{(t-t_k)^2}{2w_k^2}\right]\ \text{(periodic)},
$$

with the a wave of the atrial contraction and the v wave of the venous return
during ventricular systole. The centres $t_a$ and $t_v$ are times of the cycle
and do not scale with the period. The defaults are $p_b=8$, $A_a=2$ and $A_v=4$ mmHg
at $t_a=0.10$ and $t_v=0.42$ s, for the ventricular activation of the model
between 0.15 and 0.45 s of a period of 0.85 s; the mean is about 9 mmHg. The
wall is first activated at `-shell_activation_onset` (0.06 s) of every cycle.

The pressure makes the residual depend on all the endocardial displacements at
once. With the load vector $g=\int_\Gamma n\cdot w\,da$ and the volume gradient
$c=\partial V/\partial u$, the Jacobian is the rank-one correction

$$
\mathcal J=A-\frac{1}{\Delta t}\frac{dP}{d\dot V}\,g\,c^T,\qquad
\frac{dP}{d\dot V}=-\frac{1}{1/R_{pv}+K},
$$

of the matrix $A$ assembled at fixed pressure, which includes the load
stiffness of the follower pressure. The vectors coincide at the vertices
interior to $\Gamma$; on the mitral rim $c$ also holds the volume swept by the
cone.

## Prestress and ring support

The reference configuration is unloaded. The prestress inflates it statically
to the initial cavity pressure $P_0$, with the
pulmonary veins and the mitral ring clamped, no inertia, viscosity or dashpot,
and the active branch at rest: no cross-bridges, and the extension given by
the unloaded serial element in the mean of each cell. The load is applied in
increments of at most $1/$`-shell_prestress_steps` of it. They start at a
quarter of that size, double after every converged increment, and are halved
when Newton does not converge in 15 iterations
(`-shell_prestress_snes_max_it`). By default
$P_0$ is the pressure at which the venous inflow equals the mitral outflow at
$t=0$, with the ventricle at its initial offset below the atrium, so that the
cavity starts with a stationary volume.

The dynamics release the ring onto the support
$t=-(ku+c\dot u)+t_0$. The pretension $t_0$ is the reaction of the clamp: the
residual of the unclamped problem at the prestressed state, restricted to the
ring unknowns. The prestressed state is then an equilibrium of the dynamic
problem, and $u=0$ on the ring is the rest position of the spring.
`-shell_prestress false` starts the dynamics from the unloaded reference.

The mesh geometry is taken as the unloaded configuration. With the default
coefficients and the 1 mm wall, the prestress to the default $P_0=6.6$ mmHg
raises the cavity volume from 104.5 to 157.7 mL (u-p). The first increments
need the most Newton iterations: the line search shortens the steps that would
invert the thinnest wedges of the mesh.

## Nonlinear and linear solvers

Every step solves all the unknowns with Newton and a backtracking line search
(PETSc SNES, option prefix `-shell_`; `-shell_prestress_` for the prestress).
Inverted wedges and inadmissible active states are reported as domain errors,
which the line search rejects.

The Krylov method is flexible GMRES on $\mathcal J$, with the rank-one term
applied and not assembled. The preconditioner is built from $A$ as a Schur
field split. The active fields, whose equations are local to a cell, are
eliminated with the diagonal of their block, and the resulting approximate
Schur complement of the nodal fields is factorized (MUMPS by default). The
factorization is kept across Newton iterations and time steps. It is rebuilt
once a solve needs more than `-shell_rebuild_iterations` Krylov iterations, and
a step that fails with a kept factorization is repeated with a new one. SNES
resets the reuse flag of the KSP after the Jacobian callback, so the callback
passes its decision as the lag of the preconditioner.

The assembly of $A$ takes most of the time of a Newton iteration. In the
dynamics $A$ is therefore kept for `-shell_jacobian_lag` (3) iterations,
counted across steps, and assembled again with every new factorization: a
modified Newton method, with $\mathcal J$ applied from the kept $A$. The
converged states are those of Newton's method to the tolerance; on 4 ranks
of an Apple M4, the first ten steps from rest take 3.4 s per step instead of
6.4 s with a new $A$ and a new factorization at every iteration (5 instead
of 3 iterations per step). The prestress uses Newton's method.

The right-hand side of MUMPS is centralized (`ICNTL(20) = 0`): with the
distributed one, the PETSc default, MUMPS 5.8 aborts in the solve of this
Schur complement on more than one rank.

All of these are PETSc defaults of the solver and may be replaced, for
example by a factorization of the whole matrix:

```sh
-shell_pc_type lu -shell_pc_factor_mat_solver_type mumps
```

## Verification of the Newton matrix

`-shell_check_jacobian` compares the residual with its linearization after the
prestress and stops. For random directions $d$ and $\varepsilon=2^{-k}$ it
reports

$$
R_0=\|\mathcal F(x+\varepsilon d)-\mathcal F(x)\|,\qquad
R_1=\|\mathcal F(x+\varepsilon d)-\mathcal F(x)-\varepsilon\mathcal Jd\|,
$$

for all the equations and for those of each field, with the observed order
between consecutive $\varepsilon$. The state is the prestressed one displaced
randomly, and the directions vanish on the clamped unknowns. The static
equations are tested first. The dynamic equations are tested one step after
the prestress at the onset of the activation, with formed
cross-bridges, an increasing active extension and the circulation coupled, so
that every term is active away from the kinks of the active law. An exact
matrix gives $R_1=O(\varepsilon^2)$.

The table lists $R_1$ for all the equations at the two ends of the range, on
`AtriumShell_Wedges_1mm.mesh` with two ranks and PETSc 3.25, after a prestress
to 0.2 mmHg (`-shell_initial_pressure 0.2 -shell_prestress_steps 1`) and with
the other parameters at their defaults. The observed order is 2.00 between
every pair of consecutive $\varepsilon$, for all the equations and for those
of each field.

| Driver | Equations | $R_1(2^{-1})$ | $R_1(2^{-10})$ | Order |
|---|---|---:|---:|---:|
| u-p | static | $2.03\times10^{-1}$ | $7.73\times10^{-7}$ | 2.00 |
| u-p | dynamic | $2.22\times10^{1}$ | $8.47\times10^{-5}$ | 2.00 |
| u-p-S | static | $1.38\times10^{-1}$ | $5.27\times10^{-7}$ | 2.00 |
| u-p-S | dynamic | $8.33\times10^{0}$ | $3.18\times10^{-5}$ | 2.00 |

In the static equations the cross-bridge fields keep their previous values, so
their rows are linear and their remainders are at rounding level.

## Mesh

`AtriumShell_Wedges_1mm.mesh` (MEDIT, mm) has 11,102 vertices and 10,917
wedges of material 4, with the endocardial (4) and epicardial (7) triangles
and 191 rim quadrilaterals (pulmonary veins 1, 2, 3 and 5, mitral ring 6). The
inner triangle of every wedge holds its first three vertices. The wall is the
1 mm outward extrusion of the repaired label-4 surface of the atrial geometry;
the repair closes a handle of the surface and changes the local anatomy. The
reference cavity volume with cone caps is 104.5 mL.

## Build and run

```sh
cmake --build build --target AtriumShellUP AtriumShellUPS -j4
mpirun -n 4 build/examples/Heart/atriumShell/AtriumShellUPS \
  -shell_mesh examples/Heart/atriumShell/AtriumShell_Wedges_1mm.mesh \
  -shell_output output/atriumShell-ups -shell_dt 0.001 -shell_cycles 1 \
  -shell_output_every 10 -shell_snes_converged_reason
```

`AtriumShellUP` takes the same options. `-help` lists them with their defaults.

| Option | Default | Meaning |
|---|---:|---|
| `-shell_dt` | 0.001 | Time step (s) |
| `-shell_cycles` / `-shell_steps` | 1 / 0 | Run length; steps override cycles |
| `-shell_period` | 0.85 | Cardiac period (s) |
| `-shell_quadrature_order` | 2 | Order of the volume quadrature |
| `-shell_c1`, `-shell_c2`, `-shell_c3` | 0.1, 0, 0.75 | Stabilization constants |
| `-shell_element_size`, `-shell_tau3` | `min_edge`, `constant` | Forms of $h_K$ and $\tau_3$ |
| `-shell_incompressible` | true | $J=1$ with $p$ as multiplier |
| `-shell_matrix_scale`, `-shell_matrix_exponent` | 6, 5.5 | $a$ (kPa), $b$ |
| `-shell_fiber_scale`, `-shell_fiber_exponent` | 12, 11.75 | $a_f$ (kPa), $b_f$ |
| `-shell_volume_penalty` | 200 | $\mu_v=\kappa/2$ of the compressible wall (kPa) |
| `-shell_viscosity`, `-shell_density` | 1, 1060 | $\nu$ (kPa s), $\rho_0$ (kg/m³) |
| `-shell_active_stiffness`, `-shell_active_damping` | 50, 0.1 | $E_s$ (kPa), $\mu_c$ (kPa s) |
| `-shell_cross_bridge_stiffness`, `-shell_contractility` | 100, 12000 | $k_0$, $\sigma_0$ (kPa) |
| `-shell_destruction_rate` | 3 | $\alpha_d$ |
| `-shell_activation_model` | `eikonal` | Activation sequence, `eikonal` or `plane` |
| `-shell_cv_longitudinal`, `-shell_cv_transverse` | 1200, 500 | Conduction velocities along and across the fibers (mm/s) |
| `-shell_bachmann_site`, `-shell_septal_site` | see [Activation](#activation) | Breakthrough sites x,y,z (mm) |
| `-shell_septal_delay`, `-shell_site_radius` | 0.02, 2 | Delay of the septal site (s), radius of the sites (mm) |
| `-shell_wave_speed` | 800 | Plane wave (mm/s) |
| `-shell_activation_onset` | 0.06 | Earliest activation, time of the cycle (s) |
| `-shell_vein_base`, `-shell_vein_a`, `-shell_vein_v` | 8, 2, 4 | Venous floor and wave amplitudes (mmHg) |
| `-shell_vein_a_time`, `-shell_vein_a_width` | 0.10, 0.04 | a wave (s) |
| `-shell_vein_v_time`, `-shell_vein_v_width` | 0.42, 0.07 | v wave (s) |
| `-shell_vein_resistance` | 0.015 | $R_{pv}$ (mmHg s/mL) |
| `-shell_initial_pressure` | balanced flows | Initial cavity pressure (mmHg) |
| `-shell_ring_stiffness`, `-shell_ring_damping` | 2, 0.05 | $k$ (kPa/mm), $c$ (kPa s/mm) |
| `-shell_prestress`, `-shell_prestress_steps` | true, 20 | Static inflation and its load increments |
| `-shell_atol`, `-shell_rtol`, `-shell_newton_max_it` | 1e-8, 1e-9, 30 | Newton |
| `-shell_rebuild_iterations` | 25 | Krylov iterations that trigger a new factorization |
| `-shell_jacobian_lag` | 3 | Newton iterations between assemblies of $A$ in the dynamics |
| `-shell_check_jacobian` | false | Taylor test of the Newton matrix |

The wall coefficients are those of Table 3 of the 3D-shell model, in kPa and
s, with one change. Its contractility, $\sigma_0=2000$ kPa, empties the 1 mm wall
of this mesh by only a few mL during the atrial contraction, while that of
the article is about 1.5 mm thick. $\sigma_0$ is raised to 12000 kPa: from the
prestressed state at 157.7 mL, the volume falls from 151.7 mL at the onset
of the activation to 133.2 mL at 0.16 s, an active emptying of 18.4 mL
(12 %; 21 mL in the article). With the stiffness ×1.5, the same
contractility gives 15.6 mL:

| $a$, $a_f$ (kPa) | $\sigma_0$ (kPa) | Volume at 0.06 s | Smallest volume | Active emptying |
|---:|---:|---:|---:|---:|
| 12, 24 | 2000 | 137.7 mL | 135.0 mL | 2.7 mL |
| 9, 18 | 3000 | 143.5 mL | 138.6 mL | 4.9 mL |
| 9, 18 | 12000 | 143.5 mL | 127.9 mL | 15.6 mL |
| 6, 12 | 12000 | 151.7 mL | 133.2 mL | 18.4 mL |

The conduction velocities, the sites, the venous waveform and the resistance
are demonstration values; they are not calibrated against measurements.

## Output

`AtriumShell.xdmf` holds the displacement, velocity, wall pressure, the stress
unknown (u-p-S), the active fields and the static fibers and arrival time. `AtriumShell.csv`
holds one row per step: cavity pressure and volume, venous, ventricular and
aortic pressures, venous and mitral flows, valve state, largest displacement
component, mean excursion of the ring along the normal of the basal plane,
smallest wedge Jacobian, and Newton and Krylov iterations with the number of
factorizations. The pressure and volume columns give the atrial
pressure–volume loop.
