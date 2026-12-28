#!/usr/bin/env python3
"""Wall shear of the artery in three dimensions, with one and with two processes.

  wall_shear_processes.py MPIEXEC PROGRAM MESH DIRECTORY [option of the second run ...]

The time average of the wall shear stress (TAWSS) belongs to the vertices of the
wall. A vertex between two processes has facets in both, so a process that adds
only its own facets writes a wrong value there. The CSV file has the maximum only
and may not show it. The test compares every copy of every vertex with the run of
one process.
"""

import glob
import os
import shutil
import subprocess
import sys

import h5py
import numpy as np

# Of the largest TAWSS. The two runs number the unknowns in another order, and the
# partition changes from run to run: 24 runs gave 4.3e-11 or 1.5e-10. The control gives 0.6.
TOLERANCE = 1e-9


def run(command, directory):
    """One cycle of five steps of a Carreau-Yasuda fluid."""
    # The fields of an earlier run would enter the comparison.
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    subprocess.run([*command, "-al_xdmf", "case", "-al_csv", "case.csv", "-al_fluid", "cy",
                    "-al_steps_per_cycle", "5", "-al_cycles", "1"],
                   cwd=directory, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                   check=True)


def read(directory):
    """The last TAWSS as pairs (vertex, value), a vertex once per process that has it."""
    pairs = []
    for mesh in glob.glob(os.path.join(directory, "case.r*.mesh.h5")):
        rank = mesh.split(".")[-3]
        field = max(glob.glob(os.path.join(directory, f"case.TAWSS.{rank}.*.h5")))
        with h5py.File(mesh) as geometry, h5py.File(field) as values:
            pairs += zip(map(tuple, geometry["Mesh/Geometry/Vertices"][()]),
                         values["GridFunction/Values/Data"][()].ravel())
    return pairs


def main():
    mpiexec, program, mesh, directory, *options = sys.argv[1:]
    command = [os.path.abspath(program), "-al_mesh", os.path.abspath(mesh)]
    one, two = (os.path.join(directory, name) for name in ("one", "two"))
    run(command, one)
    run([mpiexec, "-n", "2", *command, *options], two)
    exact, pairs = dict(read(one)), read(two)
    shared = len(pairs) - len(exact)
    error = (np.max([abs(value - exact[x]) for x, value in pairs])
             / np.max(list(exact.values())))
    print(f"{len(exact)} vertices, {shared} in both processes, "
          f"largest difference {error:.3g} of the maximum")
    if shared <= 0 or not error < TOLERANCE:
        sys.exit("The wall shear DEPENDS ON THE PROCESSES")


if __name__ == "__main__":
    main()
