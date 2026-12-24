# Model audit: procedure, checks and record

Procedure for auditing a reduced or coupled model of Rodin, written from the
December 2026 audit of the 0D ventricles (`CCMLC2014`, `PoroelasticSphere`) and
of the 3D coronary drivers that use them. Sections 1–9 are the reusable method;
section 10 is the record of that audit, with reference values and open items.

The general rules are not repeated here: see [conventions.md](conventions.md),
[testing.md](testing.md), [numerical-contracts.md](numerical-contracts.md) and
[reasoning.md](reasoning.md).

## Checklist

1. [ ] Sources read, active branch identified, baseline saved (sections 2, 3).
2. [ ] Equations re-derived by hand, with units and signs (section 4).
3. [ ] Every residual row checked by finite differences (section 5).
4. [ ] Balances, convergence order and an independent solution (section 6).
5. [ ] Parameter sweep with the expected sign written **before** running.
6. [ ] Both directions of every coupling checked on recorded data (section 7).
7. [ ] Each fix has a test seen failing on the previous code.
8. [ ] Code cleaned; performance measured (section 8).
9. [ ] Unchanged cases compared with the baseline, differences quantified.
10. [ ] Commits delivered, and the report states what was not verified.

## 1. What an audit has to deliver

Standing expectations for these models:

- The equations, the code and the documentation agree with each other.
- Parameters are varied and the results follow physiology, not only converge.
- Every coupled model receives and returns the quantities the physics requires.
- Derivatives are verified by finite differences.
- The code is as clean as possible: no duplicates, dead code or stale comments.
- Performance is reviewed from time to time (section 8).
- Modelling choices are reported to the author of the model, not silently changed.

## 2. Sources of information, and what persists

An agent does not remember previous sessions by itself. Within a long session
the older messages are replaced by a summary, so exact values and commands may
be lost. Only these sources persist:

| Source | Use it for | Limit |
| --- | --- | --- |
| Code of the active branch | What the model does today | Not why |
| `git log`, `git blame`, commit bodies | Why a tolerance, sign or default is as it is | Only as good as the message |
| `CLAUDE.md`, `doc/agents/` | Rules, procedures, records such as this one | Goes stale: check it against the code |
| README and script headers | Intended parameter sets and studies | Same |
| Tests | Behavior considered correct | A weak test proves little (section 5) |
| Scratch directory, containers | Temporary results | Deleted with the session |

Consequences:

- Anything worth reusing is committed: a finding becomes a test, a procedure or
  a reference value becomes documentation.
- When sources disagree, the code that runs is the fact, and the disagreement is
  itself a finding. In this audit `physics.md` described a former wall model and
  three scripts named the wrong parameter set.
- Intermediate results are written to files with the command that produced them,
  so they survive a summary of the conversation.
- Before continuing earlier work, re-read the files to be edited and rerun
  `git status`; do not rely on the summary for file contents.

## 3. Searching across branches

`master` may not contain the model at all, and branch names may differ only in
case (`model/CoronaryPoroelastic` is an older version of
`model/coronaryPoroelastic`). Establish the active branch first.

```sh
# Server state; local origin/* refs can be stale or absent
git ls-remote origin 'refs/heads/*'
# Branches by last activity
git for-each-ref --sort=-committerdate refs/remotes/origin \
  --format='%(committerdate:short) %(refname:short)'
# Where a concept exists, and when it appeared
git grep -l PoroelasticSphereT origin/<branch> -- src examples
git log --all --oneline -S'qPerfusionExternal' -- '*State.h'
# Which branches contain a commit
git branch -r --contains <commit>
# What a branch adds since it diverged (three dots), and one of its files
git diff --stat origin/<base>...origin/<branch>
git show origin/<branch>:path/to/file
```

- Read files of other branches with `git show` or `git grep`; switching branches
  disturbs builds and unfinished work.
- The active branch is decided from the date, the author and the content of the
  tips, not from the name. State which one was chosen.
- In a shallow clone (`git rev-parse --is-shallow-repository`) ahead/behind
  counts and merge bases may be wrong; fetch the history before merging.
- Do not merge branches as part of an audit. Report useful work found elsewhere.

## 4. Reading the model

1. Write the unknowns, equations, units and sign conventions on one page from
   the source, then compare with the header comment and the paper.
2. Follow each quantity from the equation to the residual, the Jacobian, the
   state exposed to the user and the output file. Errors gather at these borders:
   a field not initialized, a column with a misleading name.
3. Compare the sibling models. A defect found in one is looked for in the other.
4. Separate three classes of finding, which are treated differently:
   - **defect**: contradicts the model's own equations; fixed, with a test;
   - **modelling choice**: consistent but debatable; reported;
   - **suspicion**: read but not run; reported as such.

## 5. Finite-difference verification

For an assembled `Problem` or `LinearSystem` use `Rodin::Test::FDProbe`
(`src/Rodin/Test/FDProbe.h`). A small dense system such as the 0D models is
checked entry by entry, as in `EveryScaledJacobianRowMatchesFiniteDifference`.

- Use central differences with a step relative to the reference magnitude
  `x_ref,j` of each unknown: `h_j = h x_ref,j`.
- **Compare row by row in scaled form**, `J_ij x_ref,j / max_j |J_ij x_ref,j|`.
  A global Frobenius norm over rows with different units only sees the largest
  row. Removing the distal-resistance term from the `p_d` row, or the relaxation
  term from the `w` row, left the five earlier finite-difference tests green; the
  scaled test rejects both.
- Sweep `h` once. The error must fall as `h²` and then rise by roundoff; a
  plateau is a wrong derivative or a kink. Measured for `PoroelasticSphere`:

  | `h` | 1e-3 | 1e-4 | 1e-5 | 1e-6 | 1e-7 | 1e-8 | 1e-10 |
  | --- | --- | --- | --- | --- | --- | --- | --- |
  | central | 5e-4 | 5e-6 | 5e-8 | 5e-10 | 1e-9 | 8e-9 | 8e-7 |
  | forward | 4e-3 | 3e-4 | 3e-5 | 3e-6 | 3e-7 | 3e-8 | 1e-6 |

- Check every branch of the model: time schemes, rheologies, open and closed
  valves, algebraic limits (`alphaR = 0`).
- Stay away from kinks (valve switching, `|x|`, piecewise-linear laws): a
  difference taken across one does not approximate either derivative.
- Validate the test itself by deleting a term of the Jacobian in a copy of the
  sources. The test must fail in that row.
- A consistent pair proves that `J` is the derivative of `R`, **not that `R` is
  the right physics**. Section 6 covers the residual.

## 6. Verification of the residual

| Check | What it detects | Criterion |
| --- | --- | --- |
| Volume balances over a cycle | Lost or duplicated flow | Exact in the discrete time derivative |
| Power balance | Non-conjugate stresses, wrong signs | `p_v dV/dt` equals the sum of the wall terms; viscous part ≥ 0 |
| Refinement in `dt` | Inconsistent time scheme | Order 1 (BE), 2 (BDF2), also with changing `dt` |
| Raw residual of accepted steps | Newton tolerance blind to some rows | Small in the unit of **each** row |
| Independent implementation | Shared misreading of the equations | Written from the equations, not from the code |
| Limiting cases | Wrong coefficients | Closed form |
| Parameter sweep | Compensating errors, wrong scenario scaling | Sign written in advance |

- Take the order in the asymptotic range. A jump in the activation at `t = 0`
  delayed it below `dt = 5e-4`; the uniform step behaved in the same way, which
  excluded the variable-step formula as the cause.
- A default tolerance must converge over whole cycles, not only one step.

Expected response of the ventricle to an increase of each parameter:

| Parameter | Expected |
| --- | --- |
| Aortic conductance `Kar` | Valve gradient ↓, peak `p_v` ↓, ejection ↑ |
| Systemic resistance `Rd` | Arterial pressure ↑, ejection ↓ |
| Arterial compliance `Cp` | Peak `p_v` ↓ |
| Contractility `k0`, `sigma0` | Peak `p_v` ↑, ejection ↑, porosity swing ↑ |
| Atrial pressure (preload) | End-diastolic volume ↑, ejection ↑ |
| Passive stiffness, thickness | End-diastolic volume ↓ |
| Blood viscosity | Arterial pressure ↑, ejection ↓, coronary flow ↓ |
| Venous conductance `Gven` | Pore pressure ↓, porosity ↓, coronary flow ↑ |
| Venous pressure `pSv` | Pore pressure ↑, porosity ↑, coronary flow ↓ |
| Vascular compliance `C0` | Mean porosity ↑, porosity swing ↑ |

## 7. Verification of the couplings

Write the exchange as a table, one line per quantity and direction, with its
sign and time level. For the 3D coronary tree and `PoroelasticSphere`:

| Direction | Quantity | Applied as | Time level |
| --- | --- | --- | --- |
| 0D → 3D | `p_ar` | Inlet pressure | `n+1` |
| 0D → 3D | `p_c = p_tm + p̃` | Outlet pressure; `R_a χ_a Q` implicit in 3D | `p_tm` at `n`, `p̃` at `n+1` |
| 0D → 3D | `y` | Target `−l y` of the myocardial attachment (relative to the prestressed state) | `n+1` |
| 3D → 0D | `−q_in` | `qArterialExternal`, drawn from the proximal node | `n` |
| 3D → 0D | `Σ q_v` | `qPerfusionExternal`, delivered to the wall | `n` |

- Check each line on the output of a short 3D run by recomputing the 0D balances
  from the recorded 3D flows. A few tens of steps suffice: the identities hold
  at every step.
- A missing line is a finding: the coupling is one-way for that quantity.
- Compare the variants of a driver (sequential, MPI, monolithic) on their
  coupling lines only; they should differ in the solvers alone.
- Quantify a neglected feedback with the cheap model before proposing to add it.

## 8. Cleaning and performance

Cleaning, in the same change as the audit but in reviewable commits:

- Merge code duplicated between sibling models; one formula, one place.
- Remove what is unused after a tree-wide search, including examples and tests.
  Public headers of another author are reported, not removed.
- Correct comments, defaults and documentation that no longer match the code.
- Name every constant and state its reason.

Performance is reviewed at natural points: after an audit, when a feature is
finished, and before a long 3D campaign. The rules of
[conventions.md](conventions.md) apply: propose separately, identical numerics.

1. Measure where the time goes before changing anything (`valgrind
   --tool=callgrind`, `-log_view` for PETSc).
2. Weigh the part against the whole. One 0D step takes about 0.4 ms; the
   prestressed 3D run took 20 minutes for 25 steps in a small container. Hence
   accelerating the 0D model does not shorten a coupled run; it only helps
   sweeps and fits.
3. Repeat each timing. Identical runs differed by 30 % in a shared container.
4. Keep the change only with the same trajectories and a gain above that noise.

## 9. Working and delivering

- Save the original binaries and outputs before the first edit.
- Build only the affected targets. Run independent cases in parallel, within the
  number of cores.
- Show each regression test failing on the previous sources, in a separate copy.
- Commit related changes together; the message states the defect and its measured
  effect. Stage explicit paths.
- If the push is refused, verify that a patch reproduces the tree and hand it
  over: the commits in a container are temporary.
- Report first what is blocked, then defects, results, limits and open choices.
  Distinguish what was run from what was only read.

Traps met so far:

| Symptom | Cause |
| --- | --- |
| Two meshes always appear modified | `LCA_volumen_v22_smooth*.mesh` are stored in full although declared LFS. Do not commit them |
| CMake refuses to configure | LFS files not hydrated: `-DRODIN_INSTALL_RESOURCES=OFF` |
| `ctest -N` finds no test | Use the subdirectory: `ctest --test-dir build/tests` |
| Two MPI runs at 50 % CPU | Both bound to the same cores: `mpirun --bind-to none` |
| Coronary inflow of 2000 mL/min in 3D | Prestress disabled: the wall inflates |
| `origin/<branch>` exists but the push says otherwise | Stale tracking reference: use `git ls-remote` |

## 10. Record: 0D ventricles, December 2026

Base: `model/coronaryPoroelastic` at `0fd8e764`.

**Defects fixed**

| Defect | Evidence | Guarded by |
| --- | --- | --- |
| BDF2 with constant coefficients when `dt` changes (both models) | Error of about 1 % that refinement did not remove | `VariableStepTrajectoryIsSecondOrder` |
| Newton norm mixing units (both) | Unbalanced arterial flow up to 3e-6 m³/s accepted; default tolerances failed in the first cycle | `DefaultTolerancesEnforceFlowBalances` |
| Pore pressure, thickness and flows null after `initialize()` | Direct inspection | `InitializeEvaluatesExplicitQuantities` |
| `CCMLC2014` stepper bound to the input of the caller | Reading | `StepperOwnsItsInput` |
| Lumped coronary supply independent of the viscosity | Coronary flow rose under hyperviscosity | Not covered: the fix is in `PoroelasticLV.h` (example) |

The regression tests were run against the previous sources and failed there.

**Agreement obtained**

- Independent integration of the poroelastic equations: maximum difference below
  1e-4 of the range of each variable over two cycles.
- `PoroelasticWall_Radial mode=shell` with prescribed pressures: coronary flow
  94.660 against 94.668 mL/min.
- 3D run of 25 steps: tissue, outlet and proximal balances closed to the
  precision of the output file.
- Fixed `dt`: results within 1.4e-4 of the range of each variable of the former
  ones.

**Reference values**, `PoroelasticSphere_0D <scenario> 6 out.csv
calibration=physiological`, `dt = 1e-3`:

| Scenario | SV (mL) | EF (%) | Peak `p_v` (mmHg) | `p_ar` (mmHg) | Coronary flow (mL/min) |
| --- | --- | --- | --- | --- | --- |
| `healthy` | 70.5 | 59.9 | 121.3 | 119/79 | 114.3 |
| `aortic_stenosis` | 60.8 | 51.7 | 177.7 | 104/73 | 94.0 |
| `hyperviscosity` | 57.3 | 48.7 | 144.3 | 143/111 | 92.8 |
| `lvh` | 61.0 | 62.1 | 109.1 | 107/71 | 101.1 |

**Open modelling choices**

- The permeability `K` enters only the pore shear rate, while the drainage
  depends on `Gven`. Doubling `K` lowers the coronary flow by 1 %, so the ×0.5 of
  `lvh` has almost no effect. Both should probably vary together.
- `lvh` has no pressure overload, hence its peak pressure below the healthy one.
- The drivers built on `CCMLC2014` do not return the coronary flow to the 0D
  aorta. Estimated effect with the poroelastic model: +1.3 mmHg of mean arterial
  pressure and −0.5 mL of stroke volume.
- In `Atrium.cpp` the 0D ventricle fills from a prescribed atrial pressure and
  not from the mitral flow computed in 3D.
- The cavity volume uses the mid-surface radius.

**Performance.** The quadrature of the Cross flow law took 81 % of the
instructions of the 0D driver. `Rheology::tubeFlow` now applies Simpson's rule
with one evaluation of the law per node, instead of RK4, which repeats it: the
same weights and the same flow to rounding. Three cycles of `CCMLC2014_0D` call
`std::pow` 3.4 million times instead of 31.7 million. The law is not tabulated:
a table would change the results. `copos/benchmarks/ventricle/CirculationTest.cpp`
checks the kernel against closed forms.

**Not verified**

- Complete 3D cycles, and 3D scenarios other than `healthy`.
- The MPI-monolithic and `CCMLC2014` couplings were read and compiled, not run.
- No comparison with patient or experimental data.
