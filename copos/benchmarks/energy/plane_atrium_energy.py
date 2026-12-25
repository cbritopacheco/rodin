#!/usr/bin/env python3
"""Runs a plane atrium solver for one cycle and checks its energy.

  plane_atrium_energy.py PROGRAM DIRECTORY [--refine N] [--amplitude PA]
                         [--time-step S] [option of the program ...]

The domain is a straight channel with the labels of the plane atrium. The inlet
pressure is a sine and the outlet one is zero, so the flow starts from rest and
crosses both boundaries in both directions: the case in which a fluid that enters
without damping brings in energy. The verdict is that of solver_energy.py; a
program that stops, for a speed above its limit, fails as well.
"""

import argparse
import csv
import math
import os
import shutil
import subprocess
import sys

import solver_energy

PERIOD = 0.8  # s, that of the solvers
WALL, APPENDAGE, INLET, OUTLET = 1, 2, 6, 14


def write_mesh(name, nx, ny):
    """A channel of 8 x 1 from x = -2, with the appendage on the walls of (0, 2)."""
    def node(i, j):
        return j * (nx + 1) + i + 1

    def wall(i):
        return APPENDAGE if 0 < -2 + 8 * (i + 0.5) / nx < 2 else WALL

    vertices = [(-2 + 8 * i / nx, -0.5 + j / ny, 0)
                for j in range(ny + 1) for i in range(nx + 1)]
    edges = [(node(i, 0), node(i + 1, 0), wall(i)) for i in range(nx)]
    edges += [(node(i + 1, ny), node(i, ny), wall(i)) for i in range(nx)]
    edges += [(node(0, j + 1), node(0, j), INLET) for j in range(ny)]
    edges += [(node(nx, j), node(nx, j + 1), OUTLET) for j in range(ny)]
    triangles = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            triangles += [(a, b, d, 1), (b, c, d, 1)]
    with open(name, "w", encoding="ascii") as mesh:
        mesh.write("MeshVersionFormatted 2\nDimension 2\n")
        for title, rows in (("Vertices", vertices), ("Edges", edges),
                            ("Triangles", triangles)):
            mesh.write(f"{title}\n{len(rows)}\n")
            mesh.writelines(" ".join(map(repr, row)) + "\n" for row in rows)
        mesh.write("End\n")


def write_wave(name, amplitude, samples=40):
    """A table of time and pressure over one period."""
    with open(name, "w", encoding="ascii") as wave:
        for i in range(samples + 1):
            pressure = amplitude * math.sin(2 * math.pi * i / samples)
            wave.write(f"{PERIOD * i / samples:.10g} {pressure:.10g}\n")


def get_last_time(directory):
    """Time of the last step that the solver wrote."""
    name = next(name for name in os.listdir(directory) if name.endswith(".csv"))
    with open(os.path.join(directory, name), encoding="utf-8") as table:
        return float(list(csv.DictReader(table))[-1]["t"])


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--refine", type=int, default=1,
                        help="the channel has 48 N x 8 N cells")
    parser.add_argument("--amplitude", type=float, default=600.0,
                        help="Pa; 600 gives about 0.7 m/s, and the solvers stop at 1 m/s")
    parser.add_argument("--time-step", type=float, default=0.02)
    args, options = parser.parse_known_args()
    program = os.path.abspath(args.program)
    # The fields of an earlier run would enter the balance.
    directory = os.path.join(args.directory, "run")
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    write_mesh(os.path.join(directory, "channel.mesh"), 48 * args.refine, 8 * args.refine)
    write_wave(os.path.join(directory, "inlet.dat"), args.amplitude)
    write_wave(os.path.join(directory, "outlet.dat"), 0.0)
    log = os.path.join(directory, "run.log")
    with open(log, "w", encoding="utf-8") as output:
        code = subprocess.run(
            [program, "-la2d_mesh", "channel.mesh", "-la2d_mesh_scale", "0.02",
             "-la2d_pv", "inlet.dat", "-la2d_mv", "outlet.dat",
             "-la2d_dt", str(args.time_step), "-la2d_flow_cycles", "1",
             "-la2d_species_cycles", "0", "-la2d_output_every", "1", *options],
            cwd=directory, stdin=subprocess.DEVNULL, stdout=output,
            stderr=subprocess.STDOUT, check=False).returncode
    # A run that stops early is still measured: the control has to gain energy.
    verdict = solver_energy.main([directory, "--pressures", "pPV", "pMV"])
    if code != 0:
        print(f"the solver stopped with code {code}: see {log}")
    elif get_last_time(directory) < PERIOD * (1 - 1e-6):
        sys.exit(f"the solver ended before one cycle: see {log}")
    return code or verdict


if __name__ == "__main__":
    sys.exit(main())
