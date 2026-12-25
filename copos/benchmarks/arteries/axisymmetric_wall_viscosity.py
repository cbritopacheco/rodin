#!/usr/bin/env python3
"""Compares the wall shear stress of the axisymmetric solver with eta(g) g.

  axisymmetric_wall_viscosity.py PROGRAM DIRECTORY [--extrapolated]
                                 [option of the program ...]

The solver runs a pulsatile Carreau-Yasuda flow in a straight pipe, with BDF2. The
stress of the wall that it writes must be the viscosity of the velocity u^{n+1} of the
step times its shear rate g, in every step after the first one. The solver projects the
gradient onto the nodes, and here g is the one of the cells next to the wall: the two
differ by the mesh. The flow is slow, so that the viscosity changes much in a step. The
control takes the viscosity of 2 u^{n+1} - u^n, the velocity that advects the next
step.

The outlet has a pressure of 10 kPa. A constant pressure must not move the fluid. If the
quadrature of its traction is not exact, the fluid moves and the solver stops.
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys

import h5py
import numpy as np

LENGTH, RADIUS = 3.0, 0.5  # in diameters
CELLS_Z, CELLS_R = 18, 16
INLET, OUTLET, WALL, AXIS = 1, 2, 3, 4
TOLERANCE = 0.1  # of the stress; the mesh gives half of it


def write_mesh(name):
    """The meridian half plane of the pipe, with the axis at r = 0."""
    def node(i, j):
        return j * (CELLS_Z + 1) + i + 1

    vertices = [(LENGTH * i / CELLS_Z, RADIUS * j / CELLS_R, 0)
                for j in range(CELLS_R + 1) for i in range(CELLS_Z + 1)]
    edges = [(node(i, 0), node(i + 1, 0), AXIS) for i in range(CELLS_Z)]
    edges += [(node(i + 1, CELLS_R), node(i, CELLS_R), WALL) for i in range(CELLS_Z)]
    edges += [(node(0, j + 1), node(0, j), INLET) for j in range(CELLS_R)]
    edges += [(node(CELLS_Z, j), node(CELLS_Z, j + 1), OUTLET) for j in range(CELLS_R)]
    triangles = []
    for j in range(CELLS_R):
        for i in range(CELLS_Z):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            triangles += [(a, b, d, 1), (b, c, d, 1)]
    with open(name, "w", encoding="ascii") as mesh:
        mesh.write("MeshVersionFormatted 2\nDimension 2\n")
        for title, rows in (("Vertices", vertices), ("Edges", edges),
                            ("Triangles", triangles)):
            mesh.write(f"{title}\n{len(rows)}\n")
            mesh.writelines(" ".join(map(repr, row)) + "\n" for row in rows)
        mesh.write("End\n")


def get_viscosity(shear):
    """The Carreau-Yasuda law of the solver, with its default values."""
    zero, infinite, time, n, a = 0.056, 0.00345, 1.902, 0.22, 1.25
    return infinite + (zero - infinite) * (1 + (time * shear) ** a) ** ((n - 1) / a)


def get_shear_rate(velocity, points, cells):
    """sqrt(2 eps:eps) of an axisymmetric velocity, at the centre of each cell."""
    corners = points[cells]
    edges = corners[:, 1:] - corners[:, :1]
    differences = velocity[cells[:, 1:]] - velocity[cells[:, :1]]
    gradient = np.linalg.solve(edges, differences)  # d_i u_j
    hoop = velocity[cells][:, :, 1].mean(1) / corners[:, :, 1].mean(1)
    strain = 0.5 * (gradient + gradient.transpose(0, 2, 1))
    return np.sqrt(2 * ((strain**2).sum(axis=(1, 2)) + hoop**2))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--extrapolated", action="store_true",
                        help="compare with the viscosity of 2 u^{n+1} - u^n")
    args, options = parser.parse_known_args()
    program = os.path.abspath(args.program)
    directory = os.path.join(args.directory, "run")
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    write_mesh(os.path.join(directory, "pipe.mesh"))
    log = os.path.join(directory, "run.log")
    with open(log, "w", encoding="utf-8") as output:
        code = subprocess.run(
            [program, "-al_mesh", "pipe.mesh", "-al_fluid", "cy", "-al_time_order", "2",
             "-al_re", "20", "-al_wo", "2", "-al_amplitude", "0.9", "-al_cycles", "1",
             "-al_steps_per_cycle", "10", "-al_output_every", "1",
             "-al_outlet_pressure", "10000",
             *options],
            cwd=directory, stdin=subprocess.DEVNULL, stdout=output,
            stderr=subprocess.STDOUT, check=False).returncode
    if code != 0:
        sys.exit(f"the solver stopped with code {code}: see {log}")

    def read(field):
        steps = []
        for name in sorted(glob.glob(os.path.join(directory, f"*.{field}.r0.*.h5"))):
            with h5py.File(name) as file:
                steps.append(file["GridFunction/Values/Data"][:])
        return np.array(steps)

    with h5py.File(glob.glob(os.path.join(directory, "*.r0.mesh.h5"))[0]) as file:
        points = file["Mesh/Geometry/Vertices"][:]
        cells = file["Mesh/XDMF/Topology"][:].reshape(-1, 4)[:, 1:].astype(int)
    # The cells with an edge on the wall, away from the two ends.
    z, r = points[:, 0] / points[:, 0].max(), points[:, 1]
    on_wall = (r > r.max() * (1 - 1e-9)) & (z > 0.3) & (z < 0.9)
    cells = cells[on_wall[cells].sum(axis=1) == 2]
    stress = np.linalg.norm(read("shearStress")[:, on_wall], axis=2).mean(axis=1)
    velocity = read("velocity")

    worst = 0.0
    for step in range(1, len(velocity)):
        shear = get_shear_rate(velocity[step], points, cells)
        advecting = shear if not args.extrapolated else get_shear_rate(
            2 * velocity[step] - velocity[step - 1], points, cells)
        ratio = stress[step] / (get_viscosity(advecting) * shear).mean()
        worst = max(worst, abs(ratio - 1))
        print(f"step {step + 1}: stress of the solver over eta(g) g = {ratio:.4f}")
    if worst > TOLERANCE:
        print(f"THE VISCOSITY OF THE WALL IS WRONG: the limit is {TOLERANCE}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
