#!/usr/bin/env python3
"""Corner vortex of a planar 4:1 contraction, in a creeping flow of an Oldroyd-B fluid.

  planar_contraction.py PROGRAM DIRECTORY [--deborah DE ...] [--cells N ...]
                        [option of the program ...]

The solvent has 1/9 of the viscosity, and De = lambda U2/H2 with the mean velocity U2 and
the half width H2 of the narrow channel. The vortex goes from the corner of the wide
channel to the point of its wall where the shear stress changes sign, and its length is
given over H2. It is the problem of

  M. A. Alves, P. J. Oliveira, F. T. Pinho, Benchmark solutions for the flow of Oldroyd-B
  and PTT fluids in planar contractions, J. Non-Newtonian Fluid Mech. 110 (2003), 45-75.

Their tables could not be read, so the script checks two facts only. With De = 0 the
length is 1.500, computed apart with P2/P1 elements (1.4998 and 1.5008 in two meshes).
With De up to 3 it decreases, as that paper and later ones say. De = 0 stands for 0.01,
because the solver needs a relaxation time. Those elements with a discontinuous stress
give a length 0.048 shorter with De = 0.5, so 1.452; this solver gives 1.436 with N = 8
and 1.480 with N = 16. They did not converge with De = 1.

The flow must also stay steady: with N = 8 and De = 3 it does so for 70 relaxation times,
then loses its symmetry and Newton fails. Use --cycles 16 to see it. A cycle lasts ten.

N is the number of cells in the length 0.4 of the wide channel, away from the lip, where
they are 8 times smaller. A mesh with N = 4 fails: there the vortex grows with De.
"""

import argparse
import os
import sys

import numpy as np

import creeping

SOLVENT = 1 / 9
HALF = 0.125  # width of the narrow half channel, over that of the wide one
UPSTREAM, DOWNSTREAM = 2.0, 2.5
NEWTONIAN_LENGTH, TOLERANCE = 1.500, 0.05
SMALLEST_DEBORAH = 0.01
MAXIMUM_SPEED = 80  # over U, so 20 times U2: the solver stops above it


def get_lines(length, first, growth, largest, near):
    """Coordinates from 0 on. The cells grow to a size, and past `near` to its double."""
    x, size = [0.0], first
    while x[-1] < length:
        x.append(x[-1] + size)
        size = min(size * growth, largest * (1 if x[-1] < near else 2))
    return np.array(x) * length / x[-1]


def get_mesh(n):
    """A grid with its smallest cells at the lips, without the corners of the step."""
    size = 0.4 / n
    data = size / 8, 1 + 1.2 / n, size
    inner = get_lines(HALF, *data, 1)
    outer = get_lines(0.5 - HALF, *data, 1)
    y = np.concatenate([inner - HALF, (HALF - inner)[::-1]])
    y = np.unique(np.concatenate([y, HALF + outer, -HALF - outer]).round(12))
    x = np.concatenate([-get_lines(UPSTREAM, *data, 0.3)[:0:-1],
                        get_lines(DOWNSTREAM, *data, 0.05)])
    column, row = np.meshgrid(np.arange(len(x) - 1), np.arange(len(y) - 1),
                              indexing="ij")
    inside = (x[column] < 0) | (np.abs(y[row] + y[row + 1]) < 2 * HALF)
    column, row = column[inside], row[inside]
    corner = column * len(y) + row
    cells = np.stack([corner, corner + len(y), corner + len(y) + 1, corner + 1,
                      column + row], axis=-1)

    def get_label(x_edge, _):
        if x_edge == x[0]:
            return creeping.INLET
        if x_edge == x[-1]:
            return creeping.OUTLET
        return creeping.LESION if x_edge == 0 else creeping.WALL

    return np.stack(np.meshgrid(x, y, indexing="ij"), -1).reshape(-1, 2), cells, get_label


def get_length(points, velocity):
    """Length of the vortex of the upper wall, over H2."""
    wide = points[:, 0] <= 0
    x = np.unique(points[wide, 0])
    y = np.unique(points[wide, 1])[:-4:-1]  # the wall and the next two rows
    rows = [velocity[wide & (points[:, 1] == height), 0]
            [np.argsort(points[wide & (points[:, 1] == height), 0])] for height in y[1:]]
    near, far = y[0] - y[1:]
    shear = (rows[0] * far / near - rows[1] * near / far) / (far - near)
    # It is positive before the vortex. In the corner itself it is almost zero.
    last = np.flatnonzero(shear <= 0)[0] - 1
    part = shear[last] / (shear[last] - shear[last + 1])
    return -(x[last] + part * (x[last + 1] - x[last])) / HALF


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--deborah", type=float, nargs="+", default=[0, 1, 2])
    parser.add_argument("--cells", type=int, nargs="+", default=[8])
    parser.add_argument("--cycles", type=int, default=3)
    args, options = parser.parse_known_args()

    wrong = failed = False
    for n in args.cells:
        lengths = []
        for deborah in sorted(args.deborah):
            # U2 = 4 U, and a cycle lasts ten relaxation times.
            relaxation = max(deborah, SMALLEST_DEBORAH) * HALF / 4
            period = max(10 * relaxation, 0.2)
            run = os.path.join(args.directory, f"{deborah:g}_{n}")
            points, _, velocity, _, psi = creeping.run(
                args.program, run, get_mesh(n), SOLVENT, relaxation, period,
                ["-al_cycles", str(args.cycles), "-al_steps_per_cycle", "10",
                 "-al_max_velocity_factor", str(MAXIMUM_SPEED), *options])
            steps = [get_length(points, step) for step in velocity]
            lengths.append(steps[-1])
            stalled = creeping.count_stalled_steps(run)
            failed |= stalled > 0
            print(f"De {deborah}, {len(points)} vertices: length {steps[-1]:.3f}, "
                  f"change in the last cycle {steps[-1] - steps[-2]:.2g}, "
                  f"largest psi {np.abs(psi[-1]).max():.2f}, "
                  f"steps without convergence {stalled}", flush=True)
        wrong |= not np.all(np.diff(lengths) < 0)
        if min(args.deborah) == 0:
            wrong |= not abs(lengths[0] - NEWTONIAN_LENGTH) < TOLERANCE
    if failed:
        print("SOME STEPS DID NOT CONVERGE")
    if wrong:
        print(f"THE VORTEX IS WRONG: it must have a length of {NEWTONIAN_LENGTH} "
              f"+- {TOLERANCE} with De = 0 and decrease with De")
    return int(wrong or failed)


if __name__ == "__main__":
    sys.exit(main())
