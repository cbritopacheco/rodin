# AtriumShell

Passive left-atrial wall inflated and deflated by a follower pulmonary-venous
pressure. Solid-only port of the [Atrium](../Atrium/README.md) wall model with
the active contraction removed.

| Ingredient | Choice |
|---|---|
| Discretization | One layer of six-node P1 wedges, 1 mm thick |
| Passive law | Demiray–HGO (single fiber family) + Kelvin–Voigt tissue viscosity, `Atrium::Solid` defaults |
| Fibers | Harmonic landmark frame of `Atrium::ProblemData` (base = mitral rim 6, LAA apex landmark) |
| Time integration | Newmark average acceleration ($\beta=1/4$, $\gamma=1/2$) |
| Load | Follower pressure on the endocardium (label 4), `Rodin::Solid::FollowerPressureForce/Tangent` |
| Pulmonary veins (1, 2, 3, 5) | Dirichlet $u=0$ on the rim quads |
| Mitral ring (6) | Viscoelastic Robin support $t=-(k_m u+c_m\dot u)$ |
| Epicardium (7) | Traction free |

Units: mm, kPa, s.

## Pressure

Characteristic pulmonary-venous (= left-atrial) pressure with $a$ and $v$
waves, period $T$:

$$
p(t)=p_b+A_v\,G(\tau;t_v,\sigma_v)+A_a\,G(\tau;t_a,\sigma_a),\qquad
\tau=t\bmod T,\qquad G=\exp\!\left[-\tfrac{(\tau-t_k)^2}{2\sigma_k^2}\right]\ \text{(periodic)}.
$$

Defaults: $T=0.8$ s, $p_b=5$, $A_v=7$ ($t_v=0.40$ s, $\sigma_v=0.06$ s),
$A_a=5$ ($t_a=0.72$ s, $\sigma_a=0.04$ s) mmHg, i.e. $v\approx12$ mmHg,
$a\approx10$ mmHg, mean $\approx7$ mmHg. The load is
$\delta W=-p\int_{\Gamma(t)}n\cdot w\,da$ on the current endocardium, with its
exact (nonsymmetric) load stiffness.

The run starts from the unloaded reference at rest and multiplies $p(t)$ by a
smoothstep ramp over `-shell_ramp_time` (0.2 s). A static load-stepped
inflation from $p=0$ (coronary-style prestress) was tried and is not
Newton-robust for this thin, exponentially stiffening wall; with inertia the
Newton solves converge in 2–3 iterations.

## Mitral support

With the Newmark velocity $\dot u=v^*+\frac{\gamma}{\beta\Delta t}(u-u^*)$,

$$
\int_{\Gamma_6}\Big(k_m u+c_m\dot u\Big)\cdot w\,dA
$$

enters the residual and $(k_m+c_m\gamma/(\beta\Delta t))\int_{\Gamma_6}\delta u\cdot w$
the tangent. Defaults $k_m=10$ kPa/mm, $c_m=0.1$ kPa s/mm.

## Mesh

`AtriumShell_Wedges_1mm.mesh` (MEDIT, mm): 11,102 vertices, 10,917 wedges
(material 4), 10,917 endocardial (4) and epicardial (7) triangles, 191 rim
quadrilaterals (PV 1/2/3/5: 23/28/31/37, mitral 6: 72). Built from the label-4
surface of `~/Atrium/atriumfinal.mesh`:

1. The surface had genus 1 (handle near $(45.2,191.5,-193.5)$ mm, as noted in
   `Atrium`). Triangles with centroid within 3 mm of that point were removed,
   which cuts the handle into two nearly planar, star-shaped loops; each loop was
   closed with a centroid fan. Result: genus 0 with the five openings.
2. MMGS: `-hsiz 1.6 -hmin 0.8 -hmax 2.5 -hausd 0.3 -hgrad 1.3 -nr`, rim edges
   carrying the opening labels.
3. Outward extrusion by exactly 1 mm along area-weighted vertex normals; the
   normals of a 2-ring around three folded wedges in the appendage were averaged
   once. Minimum reference scaled Jacobian 0.057 mm; no outer vertex lies within
   1.2 mm of a non-neighbouring inner vertex.

Reference cavity volume (cone caps on the openings): about 104 mL. The repair
changes the local anatomy; inspect it before anatomical conclusions.

## Build and run

```sh
cmake --build build --target AtriumShell -j4
mpirun -n 4 build/examples/Heart/atriumShell/AtriumShell \
  -shell_mesh examples/Heart/atriumShell/AtriumShell_Wedges_1mm.mesh \
  -shell_output output/atriumShell -shell_dt 0.001 -shell_cycles 2 \
  -shell_output_every 5
```

| Option | Default | Meaning |
|---|---:|---|
| `-shell_dt` | 0.001 | Time step (s) |
| `-shell_cycles` / `-shell_steps` | 2 / 0 | Run length (steps override cycles) |
| `-shell_period` | 0.8 | Cardiac period (s) |
| `-shell_p_base`, `-shell_p_v`, `-shell_p_a` | 5, 7, 5 | Pressure floor and wave amplitudes (mmHg) |
| `-shell_t_v`, `-shell_w_v`, `-shell_t_a`, `-shell_w_a` | 0.40, 0.06, 0.72, 0.04 | Wave times and widths (s) |
| `-shell_pressure_scale` | 1 | Multiplies $p(t)$ |
| `-shell_mitral_stiffness` | 10 | $k_m$ (kPa/mm) |
| `-shell_mitral_damping` | 0.1 | $c_m$ (kPa s/mm) |
| `-shell_ramp_time` | 0.2 | Start-up smoothstep ramp of $p$ (s) |
| `-shell_atol`, `-shell_rtol`, `-shell_newton_max_it` | 1e-8, 1e-10, 50 | Newton |
| `-atrium_solid_*` | Atrium defaults | Passive coefficients, viscosity, density, LAA apex |

Output: `AtriumShell.xdmf` (displacement, velocity, acceleration, static fibers
and harmonic coordinates) and `AtriumShell.csv` (time, pressure, cavity volume,
max displacement, mean mitral-ring displacement, minimum deformed Jacobian,
Newton data). The pressure–volume pair of the CSV gives the passive P–V loop.
