#!/usr/bin/env python3
"""Pathlines3D in a velocity whose trajectories are known.

  pathlines_shear.py PROGRAM MESH DIRECTORY [option of the program ...]

The velocity is parallel to the pipe and linear in the section, u = g(t) (1 + y), so
the P1 field is exact and a particle keeps its y. With G the integral of g, it goes
from x0 to x at the time t of G(t) - G(t0) = (x - x0) / (1 + y). The snapshots are
those of the solver of the artery: equal intervals, and one more output shortly after
the start of the cycle. A widening of the pipe makes the lesion.
"""

import csv
import os
import shutil
import subprocess
import sys

import h5py
import numpy as np

TETRAHEDRON = 6  # of a mixed topology of XDMF
INTERVALS = 20  # snapshot intervals in the cycle, of duration one
SUBSTEP = 1 / INTERVALS / 4  # with the default options


def read_mesh(name):
    """Vertices and tetrahedra of a MEDIT file."""
    with open(name, encoding="ascii") as mesh:
        words = mesh.read().split()

    def block(title, columns, kind):
        first = words.index(title) + 2
        count = int(words[first - 1])
        return np.array(words[first:first + count * columns], kind).reshape(count, columns)

    return block("Vertices", 4, float)[:, :3], block("Tetrahedra", 5, int)[:, :4] - 1


def write_case(directory, points, cells, times, g):
    """The files that Pathlines3D reads, in the layout of the solver."""
    with h5py.File(os.path.join(directory, "case.h5"), "w") as data:
        data["points"] = points
        data["cells"] = np.insert(cells, 0, TETRAHEDRON, axis=1).ravel().astype(np.uint64)
        for i, value in enumerate(g):
            data[f"u{i}"] = np.outer(value * (1 + points[:, 1]), (1.0, 0.0, 0.0))
    grids = "".join(
        f'<Grid GridType="Collection" CollectionType="Spatial"><Time Value="{t:.17g}"/><Grid>'
        '<Topology TopologyType="Mixed"><DataItem>case.h5:/cells</DataItem></Topology>'
        "<Geometry><DataItem>case.h5:/points</DataItem></Geometry>"
        f'<Attribute Name="velocity"><DataItem>case.h5:/u{i}</DataItem></Attribute></Grid></Grid>'
        for i, t in enumerate(times))
    with open(os.path.join(directory, "case.xdmf"), "w", encoding="ascii") as xdmf:
        xdmf.write('<Xdmf><Domain><Grid GridType="Collection" CollectionType="Temporal">'
                   f"{grids}</Grid></Domain></Xdmf>")


def main():
    program, mesh, directory, *options = sys.argv[1:]
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    points, cells = read_mesh(mesh)
    lesion = np.abs(points[:, 0]) < 0.6
    points[lesion, 1:] *= 1.3
    times = np.sort(np.append(np.linspace(1, 2, INTERVALS + 1), 1 + 0.1 / INTERVALS))
    g = 1 + 0.5 * np.sin(2 * np.pi * times)
    write_case(directory, points, cells, times, g)
    subprocess.run([os.path.abspath(program), "-pl_case", directory, "-pl_period", "1",
                    "-pl_seeds", "100", "-pl_releases", "3", *options],
                   stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, check=True)
    with open(os.path.join(directory, "pathlines.csv"), encoding="utf-8") as table:
        rows = list(csv.DictReader(table))
    if any(row["exit"] != "outlet" for row in rows):
        sys.exit("WRONG: a particle does not reach the outlet")
    start, x, y, residence, span, samples = np.array(
        [[float(row[name]) for name in ("releaseTime", "x0", "y0", "residence", "lesionSpan",
                                        "samples")] for row in rows]).T

    fine = np.linspace(1, 12, 220001)
    speed = np.interp(1 + (fine - 1) % 1, times, g)
    integral = np.append(0, np.cumsum(0.5 * (speed[1:] + speed[:-1]) * np.diff(fine)))

    def arrival(plane):
        return np.interp(np.interp(start, fine, integral) + (plane - x) / (1 + y), integral,
                         fine)

    error = np.abs(residence - arrival(points[:, 0].max()) + start).max()
    ends = points[lesion, 0].min(), points[lesion, 0].max()
    bias = (span - arrival(ends[1]) + arrival(ends[0])).mean() / SUBSTEP
    extra = (samples - residence / SUBSTEP).max()
    print(f"{len(rows)} trajectories: largest error of the residence {error:.2g} cycles, mean "
          f"error of the time in the lesion {bias:.2g} sub-steps, at most {extra:.2g} samples "
          "more than sub-steps")
    if not (error < 5e-4 and abs(bias) < 0.1 and extra < 3):
        sys.exit("THE RESIDENCE IS WRONG")


if __name__ == "__main__":
    main()
