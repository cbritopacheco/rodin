# Performance protocol for the Kokkos kernels

Follow this protocol for every change that aims at a faster or simpler device
kernel (`src/Rodin/Kokkos`). It answers three questions in order: is the
derivative right, are the numbers unchanged, is it faster. A change that fails
one step is reverted, not tuned until it passes.

The work around a kernel (what earlier sessions did, other branches, cleaning,
delivery) is in [gpu-maintenance.md](gpu-maintenance.md).

## 1. Check the Jacobians by finite differences

```sh
ctest --test-dir build/tests -R 'Kokkos_Variational_InternalVirtualWork.FiniteDifferences'
```

`InternalVirtualWorkTangentTest.cpp` compares the action of the assembled
tangent, `A(u) w`, with the central difference of the assembled residual,
`(R(u + h w) - R(u - h w)) / 2h`, for every device law, on P1 and quadratic
spaces of triangles, tetrahedra and a mixed mesh, and on cubic hexahedra. It
requires

- a relative error below `1e-8` at a small step, stricter than the `1e-6` of
  [testing.md](testing.md);
- an error that decreases as the square of the step at larger ones;
- the rejection of a tangent whose material parameter is wrong by one percent.

A new law or a new kernel is added to this test before it is optimized.

The atrial solvers have their own checks: `TestAtriumFSI_ale` compares the wall
terms with finite differences of the membrane, and `TestAtriumFSI_membrane`,
`TestAtriumFSI_wall` and `TestAtriumRheology_owens` check the laws without a
device.

## 2. Run the tests between two trials

```sh
ctest --test-dir build/tests -R Kokkos
```

Change one thing at a time, and run the whole Kokkos suite after each change.
The tests compare the device forms with the host ones at a relative tolerance
of `1e-12`.

## 3. Measure before and after

```sh
cmake --build build --target RodinKokkosInternalVirtualWorkBenchmarks RodinKokkosBiCGSTABBenchmarks
build/tests/benchmarks/RodinKokkosBiCGSTABBenchmarks --benchmark_repetitions=5 --benchmark_enable_random_interleaving=true
```

- Build both versions with the same compiler, options and Kokkos installation,
  and run them alternately on an otherwise idle machine. Compare the medians.
- Compare the counters first: `entry_norm`, `solver_iterations` and
  `relative_residual` must agree, up to rounding when the change alters the
  order or the number of the operations. A faster solve with another iteration
  count is another algorithm, not an optimization.
- Keep the change only when the gain exceeds the spread of the repetitions.
  Explain a gain that has no known cause before claiming it.

## 4. Repeat on the GPU

The host backends run the same source, so they check the numerics and the
amount of arithmetic. They tell nothing about registers, occupancy, launches
or synchronizations. A gain on a GPU is claimed only from a measurement on
that GPU, and a change is verified on CUDA, HIP or SYCL only after
`dev/docker/kokkos/ci-test.sh` has run on that backend.

## 5. Review every week

First scan the remote branches for changes worth taking, before optimizing
anything already improved elsewhere:

```sh
git fetch origin '+refs/heads/*:refs/remotes/origin/*'
git for-each-ref --sort=-committerdate --format='%(committerdate:short) %(refname:short)' refs/remotes/origin
git log --oneline HEAD..origin/<branch> -- src/Rodin/Kokkos src/Rodin/Heart examples/Kokkos
git merge-tree --write-tree --name-only HEAD origin/<branch>
```

A correction of a model that a device solver uses (blood rheology, 0D
ventricle, wall) counts as much as a faster kernel.

Then run steps 1 to 3 on the current `develop` and on the revision of the
previous review, compare, and take the next candidate below. Record the configuration
and the measurements in the pull request or the review report, not in the
repository.

## Rules that made kernels faster

- **Fuse the work between two synchronizations.** A reduction returning to the
  host waits for the device. A vector update can carry the preconditioning and
  the reductions following it (`Solver::CG`, `Solver::BiCGSTAB`). The
  conjugate gradient of Chronopoulos and Gear needs one reduction per iteration
  (`copos/solvers/atrium/gpu/fsi/mesh.inc`).
- **Integrate a constant once.** The gradients of a P1 function are constant on
  a simplex, so a hyperelastic integrand takes one point there
  (`getConstitutiveOrder()`).
- **Keep what does not depend on the point.** `IntegrationPointView::setPoint()`
  keeps the Jacobian and the gradients of a simplex.
- **Do not evaluate a basis twice.** Trial and test spaces of one type share
  their gradients and pullbacks.
- **Give the compiler the sizes.** Cells of one geometry take kernels whose
  dimension and vertex count are constants
  (`Quadrature::visitStaticGeometry()`).
- **Reserve teams for the devices that need them.** A host team has few
  threads and repeats the evaluation of the points for every block of entries
  (`LocalCapacity`).
- **Locate once.** Fields carried by the same velocity share the feet of the
  characteristics: one walk through the mesh, then one interpolation per field
  (`copos/solvers/atrium/gpu/rheology/transport.inc`).
- **Reduce on the device.** The statistics of a step are one reduction, not
  copies of the fields to the host (`copos/solvers/atrium/gpu/rheology/statistics.inc`).
- **Keep the values of a team between its passes** when a single group of points
  holds the whole quadrature rule.

## Candidates

Each needs steps 1 to 4 before it is adopted.

- Compute one triangle of the hyperelastic tangents, which are symmetric for a
  single space, and mirror it. Half the contractions, more complex kernels.
- Store the positions of the entries of a cell in the matrix of the fused atrial
  assembly (`copos/solvers/atrium/gpu/rheology/fused.inc`), which searches the
  columns of each row for every entry. Faster, for more device memory.
- Tabulate the reference gradients of the H1 bases once per quadrature point.
  Every cell evaluates the same reference basis again, 343 times on a quadratic
  hexahedron.
- Lower the default order on tensor cells. Twice the total degree gives seven
  Gauss points per axis on quadratic hexahedra. This changes the results, so it
  needs a convergence study, not only a benchmark.
- Integrate linear simplices with one point on the host too, so that both
  sides keep the same default rule.
- Keep the SpMV handle of `BiCGSTAB` and `CG` between solves whose matrix keeps
  its sparsity, as every Newton step does.
- Keep the entry buffers of a repeated assembly. This is faster and doubles the
  memory held, which the assembly avoids on purpose, so it must be optional.
- Offer a pipelined or communication-reducing Krylov variant for distributed
  runs, whose reductions dominate at scale.
