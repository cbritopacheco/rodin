#!/usr/bin/env python3
"""Compare a SNES Jacobian with finite differences away from Dirichlet columns.

Rodin eliminates the columns of constrained unknowns and finite differences do
not, so the norm printed by PETSc is dominated by entries that never matter. This
script reads the matrices of

  -snes_test_jacobian -snes_test_jacobian_view binary:FILE

and reports the mismatch between unconstrained unknowns. Differences have a
truncation error proportional to -snes_test_err. Repeat the run with two values:
an exact tangent gives a mismatch that scales with them, a wrong one does not.
"""
import sys

import numpy as np

MATRIX_CLASS = 1211216


def read(path):
    data, offset, matrices = open(path, "rb").read(), 0, []

    def take(kind, count):
        nonlocal offset
        values = np.frombuffer(data, kind, count, offset)
        offset += values.nbytes
        return values

    while offset < len(data):
        magic, rows, columns, count = take(">i4", 4)
        if magic != MATRIX_CLASS:
            raise ValueError("not a PETSc binary matrix")
        if count < 0:
            matrices.append(take(">f8", rows * columns).reshape(rows, columns).astype(float))
            continue
        lengths, indices = take(">i4", rows), take(">i4", count)
        dense = np.zeros((rows, columns))
        dense[np.repeat(np.arange(rows), lengths), indices] = take(">f8", count)
        matrices.append(dense)
    return matrices


def main():
    matrices = read(sys.argv[1])
    for k in range(0, len(matrices) - 2, 3):
        exact, difference = matrices[k], matrices[k + 1]
        free = np.abs(exact - np.diag(np.diag(exact))).sum(1) > 0
        block = np.ix_(free, free)
        error = np.linalg.norm((exact - difference)[block])
        print(f"unknowns {len(free)}, constrained {np.count_nonzero(~free)}, "
              f"relative mismatch {error / np.linalg.norm(exact[block]):.3e}")


if __name__ == "__main__":
    main()
