"""Runs the solvers of the arteries on a plane mesh in a straight vessel."""

import glob
import os
import shutil
import subprocess
import sys

import h5py
import numpy as np

LENGTH, RADIUS = 3.0, 0.5  # in diameters
INLET, OUTLET, WALL, AXIS = 1, 2, 3, 4


def write_mesh(name, cells_z, cells_r, is_channel=False):
    """The meridian half plane of a pipe, with the axis at r = 0, or a channel."""
    bottom, side = (-RADIUS, WALL) if is_channel else (0.0, AXIS)

    def node(i, j):
        return j * (cells_z + 1) + i + 1

    vertices = [(LENGTH * i / cells_z, bottom + (RADIUS - bottom) * j / cells_r, 0)
                for j in range(cells_r + 1) for i in range(cells_z + 1)]
    edges = [(node(i, 0), node(i + 1, 0), side) for i in range(cells_z)]
    edges += [(node(i + 1, cells_r), node(i, cells_r), WALL) for i in range(cells_z)]
    edges += [(node(0, j + 1), node(0, j), INLET) for j in range(cells_r)]
    edges += [(node(cells_z, j), node(cells_z, j + 1), OUTLET) for j in range(cells_r)]
    triangles = []
    for j in range(cells_r):
        for i in range(cells_z):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            triangles += [(a, b, d, 1), (b, c, d, 1)]
    write_medit(name, vertices, edges, triangles)


def write_medit(name, vertices, edges, triangles):
    """A plane mesh. The last number of each row is its label."""
    with open(name, "w", encoding="ascii") as mesh:
        mesh.write("MeshVersionFormatted 2\nDimension 2\n")
        for title, rows in (("Vertices", vertices), ("Edges", edges),
                            ("Triangles", triangles)):
            mesh.write(f"{title}\n{len(rows)}\n")
            mesh.writelines(" ".join(map(repr, row)) + "\n" for row in rows)
        mesh.write("End\n")


def run(program, directory, options, cells_z=18, cells_r=16, is_channel=False):
    """Runs the solver in a pipe or a channel. It writes the fields of every step."""
    run_on(program, directory, lambda name: write_mesh(name, cells_z, cells_r, is_channel),
           ["-al_output_every", "1", *options])


def run_on(program, directory, write, options, launcher=()):
    """Runs a solver in an empty directory, on the mesh that write(name) writes.

    The launcher goes before the program, for a run with several processes.
    """
    program = os.path.abspath(program)
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    write(os.path.join(directory, "case.mesh"))
    log = os.path.join(directory, "run.log")
    with open(log, "w", encoding="utf-8") as output:
        code = subprocess.run(
            [*launcher, program, "-al_mesh", "case.mesh", *options],
            cwd=directory, stdin=subprocess.DEVNULL, stdout=output,
            stderr=subprocess.STDOUT, check=False).returncode
    if code != 0:
        sys.exit(f"the solver stopped with code {code}: see {log}")


def read_mesh(directory):
    """The vertices and the triangles of the output."""
    with h5py.File(glob.glob(os.path.join(directory, "*.r0.mesh.h5"))[0]) as file:
        return (file["Mesh/Geometry/Vertices"][:],
                file["Mesh/XDMF/Topology"][:].reshape(-1, 4)[:, 1:].astype(int))


def read_field(directory, field):
    """The nodal values of a field in every step."""
    steps = []
    for name in sorted(glob.glob(os.path.join(directory, f"*.{field}.r0.*.h5"))):
        with h5py.File(name) as file:
            steps.append(file["GridFunction/Values/Data"][:])
    return np.array(steps)
