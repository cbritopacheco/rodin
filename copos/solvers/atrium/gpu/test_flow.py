#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Runs a device flow program of the atrium in a small box and checks its steps.

The box has veins at one end and the mitral plane at the other. The program runs once
with each linear solver and compares its fused assembly with the generic one. Checks:

- both assemblies give the same matrix and right hand side;
- both solvers give the same flow rates, pressures and speeds;
- the blood that enters leaves;
- the numerical dissipation of the time scheme is not negative, for AtriumFlow.

Usage: test_flow.py PROGRAM DIRECTORY [KEY=VALUE...]
"""
import argparse
import csv
import itertools
import os
import re
import subprocess
import sys

CELLS = (6, 6, 10)           # of the box, each one of six tetrahedra
SIDES = (12.0, 12.0, 24.0)   # mm
VEIN, WALL, MITRAL = 1, 4, 6
STEPS = 30
ASSEMBLY = 1e-12  # largest relative difference between the assemblies
SOLVERS = 1e-6    # the same between the solvers, over the largest value of the run
MASS = 1e-6       # largest difference between the flow rates over the largest one


def write_mesh(path, vertices, cells, faces):
    """Writes a MEDIT mesh. The vertices count from one and a face ends in its label."""
    with open(path, "w", encoding="utf-8") as mesh:
        mesh.write("MeshVersionFormatted 2\nDimension 3\n")
        for name, rows, tail in (("Vertices", vertices, " 0"), ("Tetrahedra", cells, " 1"),
                                 ("Triangles", faces, "")):
            mesh.write(f"{name}\n{len(rows)}\n")
            mesh.writelines(" ".join(map(str, row)) + tail + "\n" for row in rows)
        mesh.write("End\n")


def write_box(path):
    """Kuhn's division of each cube: a tetrahedron per order of the three axes."""
    size = [n + 1 for n in CELLS]

    def number(i, j, k):
        return 1 + i + size[0] * (j + size[1] * k)

    vertices = [[SIDES[a] * v[a] / CELLS[a] for a in range(3)]
                for v in ((i, j, k) for k in range(size[2]) for j in range(size[1])
                          for i in range(size[0]))]
    cells, faces = [], []
    for cube in itertools.product(*map(range, CELLS)):
        for order in itertools.permutations(range(3)):
            corner, path_of_cell = list(cube), [tuple(cube)]
            for axis in order:
                corner[axis] += 1
                path_of_cell.append(tuple(corner))
            odd = sum(order[a] > order[b] for a in range(3) for b in range(a + 1, 3)) % 2
            if odd:
                path_of_cell[1:3] = path_of_cell[2:0:-1]
            cells.append([number(*v) for v in path_of_cell])
            for face in itertools.combinations(path_of_cell, 3):
                for axis in range(3):
                    values = {v[axis] for v in face}
                    if values in ({0}, {CELLS[axis]}):
                        label = WALL if axis < 2 else VEIN if values == {0} else MITRAL
                        faces.append([number(*v) for v in face] + [label])
    write_mesh(path, vertices, cells, faces)


def execute(program, directory, arguments, output):
    """Runs a program in a directory. Returns its log and the columns of its table."""
    result = subprocess.run(
        [os.path.abspath(program), *arguments], cwd=directory, stdin=subprocess.DEVNULL,
        capture_output=True, text=True, check=False)
    if result.returncode != 0:
        sys.exit(f"the program stopped with code {result.returncode}:\n"
                 + result.stdout[-2000:] + result.stderr[-2000:])
    with open(os.path.join(directory, output + ".csv"), encoding="utf-8") as table:
        rows = list(csv.DictReader(table))
    return result.stdout, {name: [float(row[name]) for row in rows] for name in rows[0]}


def run(program, directory, solver, options):
    """Returns the columns of the run and the difference between the assemblies."""
    log, table = execute(program, directory, [
        "box.mesh", "cycles=1", f"steps={STEPS}", f"period={STEPS / 1000}", "ramp=1",
        f"output_every={STEPS}", f"solver={solver}", f"output={solver}",
        "check_assembly=5", *options], solver)
    difference = max(map(float, re.findall(r"relative ([\d.e+-]+)\)", log)),
                     default=float("inf"))
    return table, difference


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    args, options = parser.parse_known_args()
    os.makedirs(args.directory, exist_ok=True)
    write_box(os.path.join(args.directory, "box.mesh"))
    jacobi, first = run(args.program, args.directory, "jacobi", options)
    schur, second = run(args.program, args.directory, "schur", options)

    def distance(name):
        size = max(map(abs, schur[name]))
        return max(abs(a - b) for a, b in zip(jacobi[name], schur[name])) / size

    speed = next(name for name in schur if name.startswith("maxSpeed"))
    entering, leaving = schur["qIn"], schur["qOut"]
    checks = [
        ("fused against generic assembly", max(first, second), ASSEMBLY),
        ("Jacobi against Schur", max(map(distance, ("qIn", "qOut", "pInletMean", speed))),
         SOLVERS),
        ("blood that enters and does not leave",
         max(abs(a - b) for a, b in zip(entering, leaving)) / max(map(abs, entering)), MASS)]
    if "timeDissipation" in schur:
        checks.append(("energy that the time scheme adds",
                       max(0.0, -min(schur["timeDissipation"])), 0.0))
    failures = 0
    for name, value, limit in checks:
        passes = value <= limit  # not a number fails
        failures += not passes
        print(f"{'ok  ' if passes else 'FAIL'} {name}: {value:.2e}, limit {limit:.0e}")
    return failures


if __name__ == "__main__":
    sys.exit(main())
