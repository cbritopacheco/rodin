# PETSc backend notes

Read [backend-support.md](backend-support.md) and
[numerical-contracts.md](numerical-contracts.md) before changing PETSc-backed
assembly, storage, or solver behavior. PETSc is a mirror of Rodin's finite
element contracts, not a separate semantic path.

## Version skew: CI is the real gate

CI (Ubuntu gcc-14 "Unit"/"Manufactured" jobs) builds against **PETSc 3.19.6**;
local dev machines are typically newer (e.g. MacPorts 3.22). Semantics differ.
Concrete example: `MatZeroRowsColumns(..., diag=1, ...)` on 3.19 **aborts** if
a zeroed row has no preallocated diagonal entry ("Matrix is missing diagonal
entry"), while 3.22 tolerates it. Any change under `src/Rodin/PETSc/Assembly/`
must be reasoned against 3.19 behavior, not just pass locally.

## Error-handling idiom

`assert(ierr == PETSC_SUCCESS)` after each call — see
doc/agents/conventions.md. Remember asserts compile out under `-DNDEBUG`
(Release/RelWithDebInfo), so a swallowed failure surfaces later as a
confusing downstream error (historically: "Row too large" long after a failed
resize). When debugging such symptoms, suspect an earlier silently-failed
PETSc call. The user-driven calls of `KSP::solve` and `SNES::solve` are the
exception and raise in every build (see conventions.md).

## No in-place resize — LinearSystem lifetime contract

A PETSc `LinearSystem` is bound to fixed finite element spaces; its global
sizes never change over its lifetime. PETSc has no in-place resize for an
assembled `Mat`/`Vec` (`MatSetSizes`/`VecSetSizes` are pre-layout only).
`MatrixSetup` therefore: reuses on size match, sets up virgin objects, and
**raises** on an assembled-but-different-size request. `VectorSetup.h`
mirrors this for `b`/`x`/`res`, with `zeroOnReuse=true` for `b`/`res` and
`false` for `x` (preserves the solver's warm start). A different mesh/space
means a new `LinearSystem` — do not "fix" size mismatches by resizing.

Pattern-stability regression tests:
`tests/manufactured/Rodin/PETSc/TargetedAssemblyTest.cpp` (reuse keeps the
sparsity pattern with 0 mallocs; structural zeros stay allocated).

## Insertion of element matrices

`PETSc::Assembly::ElementMatrix` writes an element matrix in the rows and
columns of the system: it applies the constraints and the field layout once per
degree of freedom and inserts the whole element with one call.

`PETSc::Assembly::MatrixWriter` receives the element matrices. In a sequential
AIJ matrix that is already assembled it adds the values in the arrays of the
matrix: the columns of an element are sorted once, and each row is walked once.
An entry outside the pattern is kept and inserted by `MatSetValue` in
`close()`, which must run before `MatAssemblyBegin`. For any other matrix, and
in the first assembly, it calls `MatSetValues`.

The OpenMP backend collects the elements of each thread in `MatrixEntries`. Then
each thread writes its own range of rows, in the order of the elements, so the
result does not depend on the schedule. Do not insert the entries one by one:
each call checks the state of the matrix and searches its row again.

## Named bilinear forms

`Rodin::Variational::MassForm`, `DiffusionForm`, `HelmholtzForm`, and
`LinearElasticityForm` select `Mat` when their trial solution uses PETSc `Vec`
storage. The mathematical kernels are shared with the Eigen implementation;
PETSc Sequential, OpenMP, and MPI assemblers handle insertion and ownership.
Include `Rodin/PETSc.h` before constructing a PETSc-backed named form, and
include `Rodin/Solid/Linear/LinearElasticityForm.h` for elasticity.

A named form owns its matrix. Copies duplicate its entries; moves transfer the
handle. Trial/test functions and field coefficients remain borrowed and must
outlive the form. Constructors assemble immediately. After changing a live
coefficient, call `assemble()` to refresh the operator. The mesh connectivity
and finite element spaces must remain fixed.

Assembly retains every cell DOF pair, including zero contributions on excluded
attributes, so changing coefficients or `.over(...)` reuses the sparsity graph.
OpenMP evaluates worker-local kernels, buffers contributions, and writes them
by ranges of rows. MPI evaluates owned cells and inserts
contributions to globally numbered DOFs, including off-process rows.

Regression coverage is in `tests/unit/Rodin/PETSc/NamedFormTest.cpp` and
`MPIFormTest.cpp`: integral comparisons, reassembly/re-interpolation, matrix
ownership, graph stability, and constrained `Problem` composition.

## Solver factor reuse depends on the sparsity pattern

PETSc-backed direct solvers reuse factorizations only while the matrix
sparsity pattern is unchanged (`MatGetNonzeroState` /
`SAME_NONZERO_PATTERN`). Assembly changes that perturb the nonzero
pattern silently invalidate factor reuse — treat pattern stability as
part of the assembly contract (the regression tests above pin it).

Note: further PETSc-backed adaptation solvers (e.g. for SWIFT in 3D)
live on the `module/Adaptation` lineage, not on `develop` — verify
presence before citing them.

## Grid-function write completion

Mutable `sync()` completes coefficient writes and refreshes ghosts under its
existing collective contract. Const synchronization releases read access only;
it diagnoses pending writes instead of committing them. A caller borrowing a
const grid function must first complete writes through the mutable owner.
Mutable reductions synchronize before delegating to read-only reductions.

## Run to run variation of distributed solves on CUDA

On CUDA, a distributed Krylov solve can take a different number of
iterations from one run to the next on the same system, while the same
solve on one process, on the host or on HIP does not. The assembly is not
the cause: the matrix and the right-hand side are bitwise identical between
runs. `MatMult` of an MPIAIJ matrix adds the off-diagonal block with
`MatMultAdd`, which Kokkos Kernels hands to `cusparseSpMV` with
`CUSPARSE_SPMV_ALG_DEFAULT` and beta = 1. For beta != 0 that algorithm, as
`CUSPARSE_SPMV_CSR_ALG1`, changes the last bit of some entries between calls;
`CUSPARSE_SPMV_CSR_ALG2` and beta = 0 are deterministic. A long BiCGStab
solve amplifies these differences into several percent of iterations
(456 to 513 on the Oseen atrium Coarse mesh at 2 processes). Kokkos Kernels
selects `ALG_DEFAULT` for every CUDA spmv and PETSc passes it no handle, so
Rodin cannot change it: compare iteration counts on CUDA as ranges, not
exact values.
