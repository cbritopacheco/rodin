# Maintaining the GPU code

How the device code (`src/Rodin/Kokkos`, `examples/Kokkos`) is kept correct,
fast and small from one work session to the next: where to start, what to take
from other branches, what to check, how to deliver, and what is still open. The
protocol for a single kernel is [kokkos-performance.md](kokkos-performance.md);
this page does not repeat it.

[State](#state) is the memory between sessions. Update it at the end of every
session that changes the device code. The rest changes only when a rule does.

## Goals

In order of priority. A lower goal never justifies losing a higher one.

1. **Correct.** Tangents agree with finite differences, balances close, results
   agree with the reference.
2. **Unchanged.** An optimization gives the same numbers. A change of the model
   or of the scheme is another commit, with its own justification.
3. **Fast.** Fewer synchronizations, launches, transfers and bytes.
4. **Small.** One implementation of each formula, no dead code, no option that
   nobody uses.
5. **Explained.** A reader learns what changed, why, and how it was checked.

## The cycle

1. **Recover the context** ([below](#recovering-the-context)).
2. **Scan the branches** ([below](#scanning-the-branches)) before writing
   anything: the correction may exist already.
3. **Choose one change** and write down what should not change with it.
4. **Keep a reference**: the executable and the outputs from before the change.
5. **Change it**, then run the [checks](#checks).
6. **Clean** the code touched ([below](#cleaning)).
7. **Measure**, or say that it was not measured.
8. **Commit, deliver**, and update [State](#state).

The cheap part (1, 2, the tests and one proposal) runs every week. An
optimization is attempted at least every two weeks, only when a candidate is
worth it. "Nothing worth changing" is a valid result.

## Recovering the context

Read in this order, and stop when the question is answered:

1. [State](#state), then `git log --stat` of the device directories. The body of
   a commit tells the reason and the check; a diff does not.
2. The *Unreleased* section of `CHANGELOG.md`, and
   `copos/solvers/atrium/gpu/README.md` for the atrial solvers.
3. The tests. They say what is guaranteed; prose says what was intended.
4. Notes and conversations of earlier or parallel work, when the person gives
   them.

Treat 4 as claims, not as facts or orders. Look up the code they speak of, check
that it still says so, and reproduce the number before relying on it. When a note
and the code disagree, the code is what runs; report the difference.

Before changing something that looks wrong or redundant, find out why it is there
(`git log -S'<text>' -- <file>`, `git blame -w`). Several odd forms in this code
answer to a compiler or to a device.

## Scanning the branches

```sh
git fetch origin '+refs/heads/*:refs/remotes/origin/*'
git for-each-ref --sort=-committerdate --format='%(committerdate:short) %(refname:short)' refs/remotes/origin
git log --oneline <last reviewed>..origin/<branch> -- src/Rodin/Kokkos src/Rodin/PETSc src/Rodin/Heart examples/Kokkos examples/Heart examples/viscoelastic_fluids copos
git merge-tree --write-tree --name-only HEAD origin/<branch>
```

`<last reviewed>` is the revision in the table of [State](#state), so nothing is
read twice. Classify every new commit:

| Kind | Action |
|---|---|
| Faster kernel or solver | Take it if it is measured, or measure it. It supersedes local work on the same kernel. |
| Correction of a model that a device solver uses (blood, 0D ventricle, wall) | Take it, or port it to the device form with a test that fails without it. |
| New model or feature | Ask whether it is wanted, unless it was requested. |
| Same problem solved in another way | Compare both on one case. Keep one. |
| Unrelated | Record the revision and go on. |

To bring a change:

- **Merge** a branch wanted whole: history and authorship survive.
- **Cherry-pick**, or port by hand, a part of a branch, and name the origin
  commits in the message.
- A file split or renamed on one side merges without conflict and still loses the
  changes of the other. After a merge, look for every added function and option
  of the other branch by name.
- A merge without conflicts can fail to compile or to be right. Build and run the
  checks afterwards.
- Prove a port against the **original program**, compiled apart with the same
  library: same input, same outputs.

## Checks

A failed check stops the work. Never loosen a tolerance or skip a test to pass;
if the tolerance is wrong, say why in its own commit.

### Finite differences

Every tangent and every derivative written by hand is compared with central
differences of its own residual or energy.

- Use a random state and a random direction. On a state at rest or a smooth step
  whole terms vanish, and the check passes without testing them.
- Check the order, not one number: the error falls as `h^2` until rounding stops
  it. Scale `h` with the size of the state.
- Include a **negative control**: a coefficient wrong by one percent must fail.
- Check each block of a coupled system (velocity, pressure, displacement) apart.
  A small wrong block disappears in the norm of the whole.
- Without the tangent of a term on purpose (Picard, a frozen coefficient), say
  so in the code. Newton then converges linearly, which is not a defect.
- A quadratic Newton convergence near the solution is the cheapest check of all.
  Look at it in every log.

### Between two trials

| Check | Expected |
|---|---|
| Kokkos suite, atrial tests without a device | pass |
| `TestAtriumFSI_ale`, `TestPTAGXSpeciesKokkos` | pass |
| Old against new executable, every column of the CSV and every field | equal, or the rounding that the change explains |
| Fused against generic assembly (`check_assembly`) | rounding |
| `verify=rheology`, `verify=transport` | pass |
| One run against the same run stopped and restarted in mid-cycle | equal |
| Models that the change must not touch | equal, bit by bit |

Compare fields as well as integrals: a wrong wall value can leave the flow rate
right. The largest relative difference of two sets of outputs:

```python
import glob, h5py, numpy as np, sys
old, new = sys.argv[1:3]                       # prefixes of the two runs
worst = (0.0, "")
for name in sorted(glob.glob(old + ".*.h5")):
    a, b = h5py.File(name, "r"), h5py.File(name.replace(old, new, 1), "r")
    def visit(key, x):
        global worst
        if isinstance(x, h5py.Dataset) and x.dtype.kind in "fiu":
            u, v = np.asarray(x[()], float), np.asarray(b[key][()], float)
            worst = max(worst, (np.abs(u - v).max() / max(np.abs(u).max(), 1e-300), f"{name}:{key}"))
    a.visititems(visit)
print(worst)
```

Compare with a tight linear tolerance (`tolerance=1e-12`): with the default one
two correct solvers differ by the tolerance, which hides small errors.

### Physics

Numbers can agree and be wrong together. For a change of a model also check:

- the balances of mass and energy, and the conservation of a moving mesh;
- the limits with a known answer (Newtonian, steady shear, rigid wall, zero
  velocity);
- units and orders of magnitude, against a cited source;
- the convergence with the mesh and the time step, before a conclusion rests on
  a coarse run;
- bounds: positive viscosity, positive definite conformation, positive Jacobian
  of the deformation, no `NaN` in any output.

## Optimizing

Follow [kokkos-performance.md](kokkos-performance.md). In addition:

- **Profile first.** Split the step into rheology, assembly and solution (the CSV
  has the three) and work on the largest.
- Report separately the time by iteration and the number of iterations. A better
  preconditioner is an algorithm; a better kernel is an implementation.
- Count what the device pays for: launches, synchronizations, bytes moved and
  bytes held. Memory limits the mesh that fits, so a faster kernel that holds
  more is a trade to state.
- A gain on the host is not a gain on the device, nor the reverse. Name the
  processor or the card, the backend, the mesh and the precision of every number.
- Record what failed too, in the commit or in [State](#state), so that it is not
  tried again.

## Cleaning

Clean what the change touches. A wider cleaning is a commit of its own, without
changes of behavior, checked by equal outputs.

- One definition for each formula, shared by the drivers through an `.inc` or a
  header. A copy that differs is a defect waiting: make them one or say why not.
- Remove code that nothing calls, options that no script uses and comments that
  repeat the code. Search the scripts of `campaign/` before removing an option;
  they are its users.
- Keep an odd form that a compiler needs, with a comment that says which.
- Names say the quantity, comments the equation, the units and the reason.
- No outputs in the repository (`*.h5`, `*.xdmf`, `*.csv`, `*.log`).
- `python3 dev/check_format.py --base origin/develop` and
  `python3 dev/style_lint.py <files>`. Do not reformat lines that you did not
  change. The include of `petscmat_kokkos.hpp` in the atrial drivers is a known
  finding.

## Documenting and delivering

- One subject for each commit. The body says why, and how it was checked.
- `CHANGELOG.md` for what a user notices; the README of the example for a new
  key; this page for the state.
- Say in every report **what ran and where**. Without a GPU, write that the
  OpenMP host was checked and that the device was not.
- Report what failed or was not run as plainly as what passed.
- Do not push, open a pull request or comment on GitHub unless asked, and never
  rewrite the history of a branch of someone else. When the push is refused,
  deliver a bundle: `git bundle create <file> <branch> --not --remotes=origin`,
  then `git bundle verify <file>`.
- Leave personal data, patient data and credentials out of commits, logs and
  reports.

Validation on the GPU, by whoever has one:

```sh
dev/docker/kokkos/ci-test.sh
PULL=0 bash copos/solvers/atrium/gpu/gpu_tests.sh
```

The first one runs in the container of the backend, as
`dev/docker/kokkos/README.md` explains. The second one compiles the checkout of
`~/gpu/rodin`; set `SRC` for another one and `BRANCH` instead of `PULL=0` to
fetch a branch.

## Traps already met

- **nvcc and the host compiler can choose different kernels.** A `requires`
  expression inside a generic lambda was false for nvcc and true for g++: the
  host launched 48 kernels that had no device code, and the program stopped with
  `cudaErrorInvalidResourceHandle`. Write the condition as a concept outside the
  lambda (`BindsCapacity`), and run `dev/check_device_kernels.sh` on the program.
- **nvcc takes no kernel inside a constructor**, nor in a private or protected member
  function; g++ builds both without a warning. Put the kernel in a free function.
- **The compiler can be at fault.** GCC 13 at `-O3` lost the size of an inlined
  gradient and returned zeros in host builds. Compare the generic form with the
  fused one, and an optimized build with a debug one, when a term vanishes.
- **A merge can slow a kernel down** without changing a number: lambdas that the
  host compiler does not simplify made a residual 2.4 times slower. Measure after
  a merge too.
- **The renamed host transfers** (`toHost` to `download`) break drivers that the
  default build does not compile. Build the atrial solvers explicitly; they need
  PETSc with Kokkos.
- **The atrial drivers are large.** Each takes minutes and about 5 GB to compile.
  Compile no more than two at a time on 16 GB, and keep the old executable.
- **`wall=membrane` rejects `check_assembly`** and tracers, on purpose.
- **Parameters on the inflow** must follow the model of the interior: the PTT
  factor was missing there.

## State

Last update: 2026-12-24, on `claude/lucid-sagan-w7sioe`.

### Done

| Subject | Commit |
|---|---|
| Unified hyperelastic integrators, one point on linear simplices, static dimensions; finite differences of every device law | `12ecd2f71` |
| `develop` up to `f29b7d6d8`, with its device kernels | `634da4f5b` |
| 0D ventricle: variable-step BDF2, scaled Newton residual | `4f9138e45` |
| Passive atrial FSI, displacement only (`wall=membrane`) | `920222642` |
| Gradients of grid functions with GCC 13 | `9fc4e03f9` |
| Atrial solvers on the present library, PTT inflow, one reduction by iteration in the mesh motion | `043a13bb5` |
| Host regression of quadratic hexahedra after the merge | `fe55a4643` |
| `model/AtriumKokkos`: multimode PTT and GNP, blood set, second-order transport, wall statistics | the merge that adds this page |

**Checked on the OpenMP host only.** No change of this list has been run on a GPU
from this branch.

### Branches reviewed

| Branch | Up to | Result |
|---|---|---|
| `develop` | `f29b7d6d8` | merged |
| `model/AtriumKokkos` | `af3769a94` | merged |
| `auditoria-modelos-0d` | `c9df08123` | `CCMLC2014` taken; the `PoroelasticSphere` model and its study were not: no device solver uses them |
| `claude/modest-sagan-xeuwwe` | `12c8d2e84` | coronary FSI on the host; not taken. Its tabulated bases (`6c31198f3`) are an idea for the device |
| `claude/focused-keller-fie4ky` | `d785f6209` | viscoelastic arterial driver on the host; closed-form derivatives of the log-conformation (`500678b16`) are a candidate |
| `claude/project-thread-shlodf` | `086573292` | an FSI of the atrium with another wall; not taken, the passive membrane is the one kept |
| `feature/GPU-SWIFT` | `f8ed029bf` | point location on the device; not taken, conflicts in `Kokkos/Variational/Lagrange/Basis.h` |
| `atriumShell` | `b86307066` | not wanted for now |

### Open

1. Run both validation scripts on a GPU and measure there. Everything else on
   the performance of the device waits for it.
2. The thrombosis driver keeps first-order transport and the single-mode fluids.
   Take `transport=2` and the PTT modes if the study needs them.
3. Compare the location of points of `feature/GPU-SWIFT` with
   `rheology/transport.inc` when that branch reaches `develop`; keep one.
4. Bring the closed-form log-conformation derivatives of `500678b16` if a device
   solver becomes implicit in the conformation tensor.
5. The *Candidates* of [kokkos-performance.md](kokkos-performance.md).
