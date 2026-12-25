#!/usr/bin/env python3
"""Runs the atrium with a thick wall on a small chamber and checks blood against wall.

  atrium_chamber.py PROGRAM DIRECTORY [--steps N] [--volume LIMIT] [--launcher COMMAND]
                    [option of the program ...]

The chamber is the tube of dev/fsi/coronary_tube.py, ten times larger, with a bulge in the
middle. The pulmonary veins share one end and the mitral valve has the other one. After
some time steps

- the volume that the lumen gains must be the blood that enters through the openings.
  The difference crosses the wall, because the two sides exchange data once per step;
- the difference must be the flow through the wall that the program writes;
- the wall must move, and less than a tenth of the radius. A whole beat also shows that
  the wall does not buckle when the pressure falls below its mean.

A program that stops fails as well.
"""

import argparse
import csv
import math
import os
import shlex
import shutil
import subprocess
import sys

import numpy as np

TUBE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "../../../dev/fsi/coronary_tube.py")
DIVISIONS = ("3", "12", "8", "1")
SIZE = 10            # radius over that of the tube
RADIUS, LENGTH = 1.5, 12.0  # of the tube, mm
BULGE = 0.6          # growth of the radius in the middle
VEINS = (1, 2, 3, 5)
BALANCE = 1e-2       # largest error of the volume without the flow through the wall


def write_chamber(source, target):
    """Bends the tube and gives it the labels of the atrium."""
    with open(source, encoding="utf-8") as file:
        lines = file.read().splitlines()

    start = lines.index("Vertices") + 2
    rows = range(start, start + int(lines[start - 1]))
    x = np.array([lines[i].split()[:3] for i in rows], float)
    x[:, :2] *= 1 + BULGE * np.sin(np.pi * x[:, 2:] / LENGTH)**2
    x *= SIZE
    for i, vertex in zip(rows, x):
        lines[i] = " ".join(f"{value:.12g}" for value in vertex) + " 0"

    start = lines.index("Triangles") + 2
    for i in range(start, start + int(lines[start - 1])):
        *corners, label = (int(word) for word in lines[i].split())
        if label == 2:
            label = 4
        elif label == 4:
            a, b = x[np.array(corners) - 1].mean(axis=0)[:2]
            quarter = math.atan2(b, a) % (2 * math.pi) // (math.pi / 2)
            label = VEINS[int(quarter) % len(VEINS)]
        else:
            label = 6
        lines[i] = " ".join(map(str, (*corners, label)))
    with open(target, "w", encoding="utf-8") as file:
        file.write("\n".join(lines) + "\n")


def check(table_name, steps, volume_limit):
    """Prints the checks and returns the number of them that fail."""
    with open(table_name, encoding="utf-8") as table:
        rows = list(csv.DictReader(table))
    if len(rows) != steps:
        sys.exit(f"the program made {len(rows)} steps of {steps}")
    column = {name: np.array([float(row[name]) for row in rows]) for name in rows[0]}
    gain = np.diff(column["volume"]) / np.diff(column["t"])
    leaving = (column["q_veins"] + column["q_mitral"])[1:]
    moved = np.abs(column["q_veins"]) + np.abs(column["q_mitral"])
    error = np.linalg.norm(gain + leaving) / np.linalg.norm(moved[1:])
    unexplained = np.linalg.norm(gain + leaving + column["q_slip"][1:]) / \
        np.linalg.norm(moved[1:])
    motion = column["wall_max"].max() / (RADIUS * (1 + BULGE) * SIZE * 1e-3)

    failures = 0
    for name, value, low, high in (
            ("error of the volume over the flow", error, 0, volume_limit),
            ("largest displacement of the wall over the radius", motion, 1e-4, 0.1),
            ("part of that error that does not cross the wall", unexplained, 0, BALANCE)):
        passes = low <= value <= high  # not a number fails
        failures += not passes
        print(f"{'ok  ' if passes else 'FAIL'} {name}: {value:.2e}, "
              f"limits {low:.0e} and {high:.0e}")
    return failures


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--steps", type=int, default=40)
    parser.add_argument("--volume", type=float, default=0.05,
                        help="largest error of the volume over the flow")
    parser.add_argument("--launcher", default="", help="such as 'mpirun -n 2'")
    args, options = parser.parse_known_args()
    directory = os.path.join(os.path.abspath(args.directory), "run")
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    subprocess.run([sys.executable, TUBE, directory, "p1p1", *DIVISIONS],
                   stdout=subprocess.DEVNULL, check=True)
    write_chamber(os.path.join(directory, "Stenosis80.mesh"),
                  os.path.join(directory, "Chamber.mesh"))
    log = os.path.join(directory, "run.log")
    with open(log, "w", encoding="utf-8") as output:
        code = subprocess.run(
            [*shlex.split(args.launcher), os.path.abspath(args.program), "-atrium_mesh", "Chamber.mesh",
             "-atrium_results_dir", ".", "-atrium_steps", str(args.steps), *options],
            cwd=directory, stdin=subprocess.DEVNULL, stdout=output,
            stderr=subprocess.STDOUT, check=False).returncode
    if code != 0:
        with open(log, encoding="utf-8") as output:
            print(*[line for line in output if "error" in line.lower()], sep="")
        sys.exit(f"the program stopped with code {code}: see {log}")
    return check(os.path.join(directory, "AtriumFSI_Theta.csv"), args.steps, args.volume)


if __name__ == "__main__":
    sys.exit(main())
