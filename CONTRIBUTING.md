# Contributing to Rodin

This document describes the code style, how it is enforced, and how to run
the checks locally. The style is not aspirational — it is derived from the
existing code, and the tooling is configured to match it.

## Creating files and copyright

Every new file must have a significant, justifiable purpose within Rodin's
existing architecture. Explain its responsibility and why it warrants a separate
file in the pull-request description. Reuse an existing file when it already
owns that responsibility.

The author creating a file must add their own name and the year to its copyright
notice. Every new file must be distributed under the **Boost Software License,
Version 1.0 (BSL-1.0)**, using the license notice and comment format of the
surrounding files. Preserve existing copyright notices when moving or adapting
code.

## The style in five layers

| Layer | What | Enforced by |
|-------|------|-------------|
| 1. Formatting | Indentation, braces, wrapping, documentation spacing | [`.clang-format`](.clang-format) + [`dev/format_cpp.py`](dev/format_cpp.py) — CI checks **changed lines only** |
| 2. Naming | Identifier conventions | [`.clang-tidy`](.clang-tidy) + [`dev/check_clang_tidy.py`](dev/check_clang_tidy.py) — ratchet against a findings baseline |
| 3. House rules | Include guards, license blocks, header docs, loop braces, PETSc containment | [`dev/style_lint.py`](dev/style_lint.py) |
| 4. Documentation | No new Doxygen warnings | [`dev/check_doxygen_warnings.py`](dev/check_doxygen_warnings.py) |
| 5. Design | The semantic style | Review, guided by [`doc/agents/philosophy.md`](doc/agents/philosophy.md) |

All four mechanical layers run in CI ([Style workflow](.github/workflows/Style.yml))
and report failures as inline pull-request annotations with the exact file,
line, offending source, and suggested fix.

## Quick reference: the style itself

- **Formatting**: 2-space indent and Allman braces. Access labels are indented
  two spaces beyond the class or struct brace; members and their documentation are indented two
  spaces beyond `public:`, `protected:` or `private:`. Plain structs retain
  one two-space member level. Constructor initializers are one per
  line starting with `: ` on their own line, empty bodies as `{}` on their
  own line, pointers/references bind left (`Base* copy()`), includes are
  **never reordered** (order is load-bearing).
- **For loops**: A loop body may omit braces only when its entire statement
  occupies one physical line. A statement wrapped across multiple lines must
  use Allman braces, even if it is a single statement. An outer loop containing
  a nested loop on subsequent lines must therefore be braced; the inner loop
  may omit braces when its body fits on one line. The loop header's line count
  does not affect this rule. StyleLint enforces it in library sources, tests,
  examples, bindings, and development utilities.
- **Naming**: types/namespaces/template parameters `CamelCase`;
  functions/methods `camelBack` (accessors `getX`/`setX`, chainable setters
  return `*this`); private/protected members `m_camelBack`; parameters,
  locals, public members `camelBack`; macros `RODIN_UPPER_CASE`.
  **Mathematical notation is welcome** where an identifier denotes a
  mathematical object: `F`, `Jinv`, `I1`, `m_I4` are all conformant.
- **Files**: one header = one concept; include guard `RODIN_<PATH>_H`
  derived from the file path (never `#pragma once`); Boost license block at
  the top; a `/** @file ... @brief ... */` documentation block; a class's
  `FormLanguage::Traits` specialization, its definition, its
  specializations, and its deduction guides live together in that header.
- **Documentation**: Use `/** ... */` for multiline Doxygen documentation
  and `///` for single-line documentation. Use `///<` for trailing member documentation.
  Leave a blank line between a declaration or definition and the next standalone
  documentation block, including documented aliases and data members. Keep each
  documentation block attached to its own declaration.
  Integrate API contracts and explanatory prose into the relevant Doxygen block;
  remove redundant ordinary comments beside it.
  Document every parameter and non-void return, including unused inputs,
  deduction guides, and internal helpers. The Doxygen check audits the generated
  XML to enforce coverage beyond Doxygen's ordinary warnings.
  Follow the [scientific writing guide](doc/agents/writing.md) for the prose
  in API descriptions, examples, and tutorials.
- **Boundaries**: PETSc calls only under `src/Rodin/PETSc/`
  (`assert(ierr == PETSC_SUCCESS)` after each call — no checking macros);
  third-party integrations stay in their own directories; the core never
  includes them.
- **Design** (layer 5, reviewed not linted): the program text reads as the
  mathematics; expression nodes are cloned, not shared; behavior varies by
  template parameter, not by subclass or flag; constraints inside
  optimization solves are smooth penalties, never hard projections; changes
  are minimal and behavior-preserving — no speculative fast paths. The full
  statement lives in [`doc/agents/philosophy.md`](doc/agents/philosophy.md)
  and [`doc/agents/conventions.md`](doc/agents/conventions.md).

## Running the checks locally

```sh
# 1. Formatting — check, then fix, the lines you changed:
python3 dev/check_format.py --base origin/master
python3 dev/check_format.py --base origin/master --fix  # changed regions only
# For a new file, or an intentional complete-file formatting pass:
python3 dev/format_cpp.py -i <file>

# 2. Naming — full-tree ratchet over the aggregate TU:
python3 dev/check_clang_tidy.py --flags "-std=c++20 -Isrc -Ibuild/src \
    -Ithird-party/termcolor/include -isystem /usr/include/eigen3"

# 3. House rules:
python3 dev/style_lint.py                       # full tree
python3 dev/style_lint.py src/Rodin/Geometry    # one subtree

# 4. Documentation ratchet (requires doxygen 1.14.0, the pinned version):
python3 dev/check_doxygen_warnings.py
```

Requirements: clang-format ≥ 16 and clang-tidy ≥ 16 (CI uses 18),
Python ≥ 3.8, doxygen 1.14.0 for the ratchet.

## The ratchet principle

The existing tree is not fully conformant, and wholesale cleanup commits
are deliberately avoided (they poison `git blame` and conflict with every
open branch). Instead every check is a **ratchet**:

- clang-format applies to **changed lines only**;
- clang-tidy compares against `dev/clang_tidy.baseline` — new naming
  violations fail, old ones are tracked until fixed;
- `dev/style_lint.baseline` records pre-existing house-rule violations —
  new ones fail, old ones are reported dimmed. Fixing files shrinks the
  baseline (`--update-baseline`); growing it to silence a finding is not
  acceptable;
- `dev/doxygen_warnings.baseline` records pre-existing documentation
  warnings under the same contract.

Touch a file, leave it cleaner than you found it — the baselines only move
in one direction.

## Tests

A change is not done until the tests for the touched module pass, and, for
assembly/solver changes, the relevant `tests/manufactured` suites pass too.
Scope the run with the same labels CI uses:

```sh
ctest --test-dir build/tests -L unit -LE "slow|distributed" --output-on-failure
ctest --test-dir build/tests -L manufactured -LE "slow|distributed" --output-on-failure
```

Unit tests may be built `Debug`; manufactured tests must be `Release` or
`RelWithDebInfo` (they verify convergence rates and are impractically slow
otherwise). Numerical claims are made with measurements (see
`doc/agents/testing.md` for the house test patterns).

## Housekeeping

- Run examples from a scratch directory — they write `*.h5`/`*.xdmf`/logs
  into the CWD; never commit these artifacts.
- Every file under `resources/` must be checked in through Git LFS. When adding
  or replacing a resource, run `git check-attr filter -- <path>` before
  committing and verify `git lfs status` shows the file as an LFS object.
- Branches: `master` is the default; development happens on `module/*`,
  `model/*` topic branches off `develop`.
