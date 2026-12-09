# GPU shape optimisation with SWIFT

The fitting and shape-optimisation examples still run on the CPU. The first
device component is `Rodin::Kokkos::View<Adaptation::SWIFT::Loss>`. It copies
the fixed scale once and evaluates the same cost, weight, influence and
curvature as the host loss inside a kernel. It does not dispatch the fitting
solver or transfer residuals.

For discrete targets on a local resident mesh, point location and field
evaluation are now available independently of SWIFT and characteristic tracing:

```cpp
Rodin::Location::AABB locator(mesh);
auto hits = locator.locate(points);
locator.evaluate(hits, targetView, values);
locator.evaluate(hits, gradientView, gradients);
```

Include `Rodin/Kokkos/Location/AABB.h` (or `Rodin/Kokkos.h`). The mesh
selects the resident specialization and supplies its execution instance.
Here `points` is a resident array of physical coordinate vectors. The field
views and output arrays use the same mesh and execution space. A miss leaves
its output entries untouched: inspect `hits(i).found()` on the device before
using them. A point on a shared face selects the lowest containing cell index,
including for one-sided gradients. This rule does not prescribe a flow
boundary policy or an extension of the target.

The index currently handles full-dimensional affine segments, triangles and
tetrahedra. Geometry order and field order are independent: a quadratic field
does not require a quadratic geometric map. Rebuild the index and discard
old locations after changing the geometry or topology. Box order follows cell
numbering; pruning efficiency depends on its spatial locality. MPI location,
curved geometry and integration into the fitting and transport loops are not
implemented here.

## What should stay resident?

Start with a fixed-connectivity shape step. Keep the mesh, finite-element
coefficients, state, descent field, level set and fitting increment on the
device. Host control of Newton and Armijo needs scalar reductions, not a copy
of each trial mesh. Distinguish a coordinate update from a topology change:
the former invalidates geometric factors and search bounds but need not
invalidate incidence, degree-of-freedom numbering or the matrix pattern.

| Stage | Existing Rodin implementation | Work needed |
|---|---|---|
| State, adjoint and descent field | Kokkos variational forms, assembly, sparse solvers and PETSc COO assembly. The CPU cantilever solves elasticity and extends its derivative to the volume. | Express the objective, boundary loads, derivative and extension in supported device forms. Reuse state operators where the adjoint permits it. Verify the directional derivative of the complete objective. |
| Distance and classification | The cantilever uses `Distance::Eikonal`; SWIFT uses a classified interface. | Distance reconstruction needs its own backend or an explicit transfer. The host graph cut may remain: transfer cell evidence to it and return labels and selected faces once per classification. |
| Transport | `Variational::Flow` traces characteristics; `Advection::Lagrangian` evaluates the transported field and projects it. | Batch starting points on the resident mesh. Preserve signed time, integration stages, face crossings, boundary policy, correction and exit status. Port the projection too. In MPI, continue traces on the owning rank; a partition face is not a physical boundary. |
| Fitting observations | SWIFT evaluates the target and its gradient at displaced interface points. Kokkos can now locate batches on affine simplices and evaluate both views. | Connect the resident queries to SWIFT, including analytic targets, extension and trace conventions. Reuse cell inversion and basis evaluation with transport, **not** its time integrator. Extend location to curved geometry. |
| Newton and line search | `SWIFT::Problem`, `Distribution`, `Hinge::Problem` and `LinearSolver` currently own the host path. | Reuse resident assembly and solver storage. Preserve the global centered-strain correction, including global moment sums in MPI. Cache frozen hinge data within an outer step. Reduce trial energy, minimum Jacobian and maximum distortion on their original point sets. Check solver status before accepting an increment. |

Accelerating a fluid state equation is not the same as accelerating
`Variational::Flow`. A useful independent test of transport is constant
advection across several cells in both time directions, followed by a boundary
hit. Compare the terminal cell, physical point, exit status and projected
field to the host tracer before coupling transport to fitting.

## MMG can be a separate CPU process

Fixed-connectivity fitting needs no remesher. An example that prepares a
graded background or reconstructs a new interface can invoke MMG at that
explicit step. Keep the existing in-process CPU path; a worker is an optional
deployment choice, not a dependency of the Kokkos module.

1. Export an accepted host snapshot in a worker-supported mesh and field
   format. Include boundary and material tags, required entities, level-set or
   size data and remeshing options. Reject unsupported geometry orders rather
   than silently dropping curved nodes.
2. Run the CPU worker in a private working directory. Return mesh, labels and
   status; do not exchange device pointers or process-local mesh handles.
3. Before replacing the accepted mesh, validate the returned topology, tags
   and orientation and transfer the fields needed for the next shape step.
   Rebuild topology-dependent device data only on success. A failed worker
   or field transfer leaves the previous mesh and fields intact.

Start with one local mesh. Running independent serial remeshers on MPI
partitions would not preserve shared faces. Distributed remeshing needs an
explicit gather/repartition strategy or a partition-aware worker. Measure
export, worker, import and field transfer separately before adopting process
isolation; a remesh at every shape step can still dominate wall time.

## First end-to-end checks

1. Compare device reductions of SWIFT energy, first variation and sampled
   quality against the host on identical linear and quadratic meshes. Include
   an inverted trial, an active hinge, and a backtracked step. Compare decisions
   away from tolerance boundaries; do not require bitwise-identical reductions.
2. Fit an analytic circle, then repeat with a discrete transported level set.
   Record geometric error, quality, accepted steps, time and host/device
   transfer counts. Test the device linear solver on the actual centered system,
   not just the uncentered sparse block.
3. Run a fixed-connectivity compliance step, initially without MMG. Measure
   state solve, derivative and extension, transport and fitting separately.
   Add a remesh checkpoint only after this path agrees with the CPU reference.
