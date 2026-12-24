# Agent knowledge base — index

Rodin is a modular C++20 finite element framework for shape and topology
optimization, with a variational form language, meshing and remeshing, level
sets, and PETSc/MMG integrations.

Hierarchical: read top-down, stop at the depth your task needs.

## Level 1 — always

- [philosophy.md](philosophy.md) — the design philosophy: the typed graded
  expression algebra the library models, node patterns, minimality rules,
  surface style. **Read before writing any code.**
- [conventions.md](conventions.md) — hard rules: scope discipline, error
  handling, design preferences, testing conventions.
- [writing.md](writing.md) — problem-driven mathematical exposition, terminology,
  claim status, numerical reporting, and editing.
- [reasoning.md](reasoning.md) — reasoning and reflection: problem framing,
  dependencies, comparisons, independent checks, simplifications, and limits.

## Level 2 — orientation

- [architecture.md](architecture.md) — the module map: every directory under
  `src/Rodin/`, what it is, how the layers stack.
- [workflows.md](workflows.md) — build and repository procedures, plus
  operational checklists for extending nodes, finite element spaces,
  assembly, solvers, IO, and Solid terms.
- [backend-support.md](backend-support.md) — what "supported" means across
  local Eigen, OpenMP, MPI, and PETSc code paths.
- [numerical-contracts.md](numerical-contracts.md) — interpolation vs `L2`
  projection, problem signs, linear-system lifetimes, quadrature, and
  residual/tangent consistency.

## Level 3 — per-domain detail (open the one your task touches)

- [core.md](core.md) — root vocabulary and infrastructure: `Types.h`
  aliases, Copyable/Moveable/Identifiable, Alert, Threads, Utility
  metaprogramming, Context, configuration macros.
- [geometry.md](geometry.md) — the mesh model: polytopes, connectivity,
  transformations, Point evaluation, mesh algebra (skin/trim/keep/trace),
  SubMesh, builders, partitioning, classification utilities.
- [quadrature.md](quadrature.md) — quadrature families, exactness ranges,
  positive conical-product fallbacks, dispatch, caching, and verification.
- [variational.md](variational.md) — the form language in depth: operator
  taxonomy, shape-function grading, finite element spaces (P0, P0g, P1,
  high-order H1), GridFunction, integrals, boundary conditions, Problem.
- [solvers-assembly.md](solvers-assembly.md) — assembly backends and inputs,
  constraint expansion, the linear-solver catalogue, NewtonSolver.
- [physics.md](physics.md) — domain modules: Solid mechanics, the Heart 0D
  model, the level-set toolkit (Distance/Eikonal/Advection/Hilbert),
  Adaptation.
- [integrations.md](integrations.md) — MMG, Scotch, MPI, IO formats,
  Serialization, Python bindings, Blender plugin.
- [petsc.md](petsc.md) — PETSc backend: idioms, CI version skew, known traps.
- [kokkos-performance.md](kokkos-performance.md) — protocol for changing a
  device kernel: finite differences, tests, before/after benchmarks, GPU runs.
- [gpu-maintenance.md](gpu-maintenance.md) — keeping the device code from one
  session to the next: recovering context, scanning branches, checks, cleaning,
  delivery, and the state of the work. **Read before continuing GPU work.**
- [fsi-study.md](fsi-study.md) — study log of the fluid--structure examples:
  formulations, established rules, the mandatory Jacobian check, measurements
  and open items.
- [testing.md](testing.md) — test-suite layout, test patterns
  (FD-consistency, manufactured solutions, benchmarks), CI workflows.
  For test registration or lane changes, also read the actionable
  [CI extension guide](../../dev/ci-testing.md) and
  [shared-build and coverage architecture](../../.github/workflows/README.md).
- [model-audit.md](model-audit.md) — how to audit a reduced or coupled model:
  sources, search across branches, finite differences, balances, parameter
  sweeps, coupling checks, performance; record of the 0D ventricle audit.

## Level 4 — foundations (theory ↔ code)

The mathematics the library implements, each anchored to the classes that
embody it. Open when a task requires understanding *why* the code is
shaped the way it is, or when writing new formulations:

- [theory/variational-formulation.md](theory/variational-formulation.md) —
  weak forms, Galerkin projection, conformity, well-posedness, essential
  vs natural BCs, constraints (elimination/identification/multipliers),
  DG facet terms, Newton linearization.
- [theory/finite-elements.md](theory/finite-elements.md) — the Ciarlet
  triple, reference→physical pullback, DOF distribution over the
  incidence complex, nodal vs modal bases (Fekete/GLL/Dubiner),
  interpolation vs projection, quadrature exactness.
- [theory/meshes-and-geometry.md](theory/meshes-and-geometry.md) — the
  incidence-complex mesh model, charts and metric factors, element
  quality, discrete vs continuous mesh improvement, level sets and
  implicit domains, partitioning.
- [theory/shape-optimization.md](theory/shape-optimization.md) — shape
  derivatives and the Hadamard structure, boundary vs distributed
  gradients, the Hilbertian descent framework, level-set evolution and
  its maintenance obligations, body-fitted vs ersatz discretization.
- [theory/continuum-mechanics.md](theory/continuum-mechanics.md) —
  finite-strain kinematics, hyperelasticity and consistent tangents,
  active contraction and internal variables, 0D reduced models, frame
  conventions.

Detailed procedural how-tos also live in `.claude/skills/*/SKILL.md` as plain
markdown, readable by any agent.
