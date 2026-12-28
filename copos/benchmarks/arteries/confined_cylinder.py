#!/usr/bin/env python3
"""Drag of a cylinder in a channel, in a creeping flow of an Oldroyd-B fluid.

  confined_cylinder.py PROGRAM DIRECTORY [--weissenberg WI ...] [--cells N ...]
                       [option of the program ...]

The radius R of the cylinder is a quarter of the channel, and the solvent has 0.59 of the
viscosity. The drag per unit of length over eta U, with U the mean velocity, depends on
Wi = lambda U/R. It has no closed form. The references are the usual ones of

  Y. Fan, R. I. Tanner, N. Phan-Thien, Galerkin/least-square finite-element methods for
  steady viscoelastic flows, J. Non-Newtonian Fluid Mech. 84 (1999), 233-256,

as later papers quote them: the ones of Wi 0 to 0.4 in the drag table of "Stabilized
hybrid DGFEM for Oldroyd-B viscoelastic creeping flows with stress representation", J.
Non-Newtonian Fluid Mech. (2026), S0377025726000911, and those of 0.5 and 0.7 in Fluids
11 (2026), 255. These tables were read in the extracts of a search engine, not in the
papers. They were also computed apart, with another method: P2/P1 elements, a
discontinuous stress without logarithms and Newton steps to the steady flow. With 7425
vertices in half the channel it gives 132.34, 130.34, 123.17, 118.81 and 117.31 for
Wi = 0, 0.1, 0.3, 0.5 and 0.7, all within 0.02 % of the published ones.

The drag is the weak form of the momentum with a field that is e_x on the cylinder and
zero on the walls, without the stabilization: its part is of the order of the error.

N is the number of cells in half the width of the channel. The error must be below
0.64/N^2, which is 1 % with N = 8, so it must decay with order two. The control adds the
extension of the sPTT fluid (-al_ptt_epsilon 0.1), whose drag is lower.
"""

import argparse
import os
import sys

import numpy as np

import creeping

SOLVENT = 0.59
RADIUS = 0.25  # over the width of the channel
UPSTREAM, DOWNSTREAM = 2.0, 3.0  # from the centre to the ends of the channel
DRAG = {0.1: 130.36, 0.2: 126.62, 0.3: 123.19, 0.4: 120.59, 0.5: 118.83, 0.7: 117.32}
LARGEST_ERROR = 0.64  # times 1/N^2
PERIOD = 2.5  # of a cycle, in D/U: ten times R/U


def get_mesh(n):
    """Rays from the circle to a square of the width of the channel, and two grids."""
    rays, rings, columns = 8 * n, 3 * n // 2, 2 * n
    s = np.arange(2 * n) / (2 * n) - 0.5
    side = np.full_like(s, 0.5)
    square = np.concatenate([np.c_[side, s], np.c_[-s, side], np.c_[-side, -s],
                             np.c_[s, -side]])
    angle = 2 * np.pi * np.arange(rays) / rays - np.pi / 4
    circle = RADIUS * np.c_[np.cos(angle), np.sin(angle)]

    def stretch(cells, rate):
        return np.expm1(rate * np.arange(cells + 1) / cells) / np.expm1(rate)

    vertices = [((1 - t) * circle + t * square) for t in stretch(rings, 1.8)]
    ring, ray = np.meshgrid(np.arange(rings), np.arange(rays), indexing="ij")
    following = (ray + 1) % rays
    cells = [np.stack([ring * rays + ray, (ring + 1) * rays + ray,
                       (ring + 1) * rays + following, ring * rays + following,
                       ring + ray], axis=-1)]

    # The first column of each grid is a side of the square.
    y = np.linspace(-0.5, 0.5, 2 * n + 1)
    count = (rings + 1) * rays
    for sign, length, first in ((1, DOWNSTREAM, np.arange(2 * n + 1)),
                                (-1, UPSTREAM, np.arange(6 * n, 4 * n - 1, -1))):
        x = 0.5 + (length - 0.5) * stretch(columns, 1.2)[1:]
        vertices.append(np.stack(np.meshgrid(sign * x, y, indexing="ij"), -1)
                        .reshape(-1, 2))
        node = np.vstack([rings * rays + first,
                          count + np.arange(columns * len(y)).reshape(columns, -1)])
        count += columns * len(y)
        column, row = np.indices((columns, 2 * n))
        corners = [node[:-1, :-1], node[1:, :-1], node[1:, 1:], node[:-1, 1:]]
        cells.append(np.stack([*corners[::sign], column + row], axis=-1))

    def get_label(x, y):
        if np.hypot(x, y) <= RADIUS:
            return creeping.LESION
        if abs(y) < 0.5 * (1 - 1e-9):
            return creeping.INLET if x < 0 else creeping.OUTLET
        return creeping.WALL

    return (np.concatenate(vertices),
            np.concatenate([part.reshape(-1, 5) for part in cells]), get_label)


def get_drag(points, triangles, velocity, pressure, psi, relaxation):
    """Drag over eta U. All the fields are linear in each triangle."""
    corners = points[triangles]
    edges = corners[:, 1:] - corners[:, :1]
    area = 0.5 * np.abs(np.linalg.det(edges))

    def get_gradient(field):  # d_i f_j
        values = field[triangles]
        return np.linalg.solve(edges, values[:, 1:] - values[:, :1])

    # A quadrature of order four for exp(psi).
    a, b = 0.445948490915965, 0.091576213509771
    weights = np.repeat([0.223381589678011, 0.109951743655322], 3)
    nodes = np.vstack([c + (1 - 3 * c) * np.eye(3) for c in (a, b)])
    tensor = np.einsum("qn,cnk->cqk", nodes, psi[triangles])[..., [[0, 1], [1, 2]]]
    values, axes = np.linalg.eigh(tensor)
    conformation = np.einsum("q,cqik,cqk,cqjk->cij", weights, axes, np.exp(values), axes)

    gradient = get_gradient(velocity)
    identity = np.eye(2)
    stress = (SOLVENT * (gradient + gradient.transpose(0, 2, 1))
              + (1 - SOLVENT) / relaxation * (conformation - identity)
              - pressure[triangles].reshape(-1, 3).mean(axis=1)[:, None, None] * identity)
    field = np.clip((0.5 - np.hypot(*points.T)) / (0.5 - RADIUS), 0, 1)
    test = get_gradient(field[:, None])[:, :, 0]
    return -np.einsum("c,ci,ci->", area, stress[:, 0], test) / creeping.REYNOLDS


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--weissenberg", type=float, nargs="+", default=[0.5])
    parser.add_argument("--cells", type=int, nargs="+", default=[8])
    parser.add_argument("--cycles", type=int, default=3)
    args, options = parser.parse_known_args()

    wrong = failed = False
    for weissenberg in args.weissenberg:
        for n in args.cells:
            relaxation = weissenberg * RADIUS / creeping.REYNOLDS
            run = os.path.join(args.directory, f"{weissenberg:g}_{n}")
            points, triangles, *fields = creeping.run(
                args.program, run, get_mesh(n), SOLVENT, weissenberg * RADIUS, PERIOD,
                ["-al_cycles", str(args.cycles), "-al_steps_per_cycle", "10", *options])
            drags = [get_drag(points, triangles, *step, relaxation)
                     for step in zip(*fields)]
            line = (f"Wi {weissenberg}, {len(points)} vertices: drag {drags[-1]:.2f}, "
                    f"change in the last cycle {drags[-1] - drags[-2]:.2g}")
            stalled = creeping.count_stalled_steps(run)
            if stalled:
                failed = True
                line += f", {stalled} steps without convergence"
            if weissenberg in DRAG:
                error = drags[-1] / DRAG[weissenberg] - 1
                line += f", reference {DRAG[weissenberg]}, error {100 * error:.2f} %"
                wrong |= not abs(error) < LARGEST_ERROR / n**2  # nor a number
            print(line, flush=True)
    if failed:
        print("SOME STEPS DID NOT CONVERGE")
    if wrong:
        print("THE DRAG IS WRONG: the error must be below 0.64/N^2")
    return int(wrong or failed)


if __name__ == "__main__":
    sys.exit(main())
