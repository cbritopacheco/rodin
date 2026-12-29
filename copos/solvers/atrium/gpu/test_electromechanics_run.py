#!/usr/bin/env python3
# Copyright Oscar RUZ NUNES 2026. Distributed under the Boost Software License,
# Version 1.0. (See accompanying file LICENSE or copy at
# https://www.boost.org/LICENSE_1_0.txt)
"""Runs KokkosAtriumElectromechanics on a sphere with two openings and checks it.

    test_electromechanics_run.py <program> <folder> [key=value ...]

The sphere has the volume of an atrium, a vein at a pole and the mitral ring at the
other. The checks: the blood is conserved, the energy the scheme adds is small and falls
with the square of the step, the wall contracts after the onset, and the wall inflated
from its unloaded shape is in equilibrium without help. The keys are added to every run: with
contractility=0, the control, the wall does not contract.
"""
import csv
import math
import pathlib
import re
import subprocess
import sys

RADIUS = 29.0  # mm
RINGS, SECTORS = 14, 24
VEIN, MITRAL = 2, 11  # the rings of vertices where the openings end
STEPS = 200           # of a cycle
END = 0.2             # s: through the contraction

failures = 0


def check(name, passed, detail):
    global failures
    failures += not passed
    print(f"{'ok  ' if passed else 'FAIL'} {name}: {detail}")


def write_sphere(path):
    """The boundary of the sphere, with the labels of an atrium."""
    vertices, triangles = [(0, 0, RADIUS)], []
    for i in range(1, RINGS):
        polar = math.pi * i / RINGS
        for j in range(SECTORS):
            angle = 2 * math.pi * (j + 0.5 * (i % 2)) / SECTORS
            vertices.append((RADIUS * math.sin(polar) * math.cos(angle),
                             RADIUS * math.sin(polar) * math.sin(angle),
                             RADIUS * math.cos(polar)))
    vertices.append((0, 0, -RADIUS))
    south = len(vertices) - 1

    def at(i, j):
        return 1 + (i - 1) * SECTORS + j % SECTORS

    for j in range(SECTORS):
        triangles.append((0, at(1, j), at(1, j + 1), 1))
        triangles.append((south, at(RINGS - 1, j + 1), at(RINGS - 1, j), 6))
    for i in range(1, RINGS - 1):
        label = 1 if i < VEIN else 6 if i >= MITRAL else 4
        for j in range(SECTORS):
            a, b, c, d = at(i, j), at(i, j + 1), at(i + 1, j), at(i + 1, j + 1)
            if i % 2:
                triangles += [(a, c, d, label), (a, d, b, label)]
            else:
                triangles += [(a, c, b, label), (b, c, d, label)]
    with open(path, "w") as f:
        f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % len(vertices))
        f.writelines("%.12g %.12g %.12g 0\n" % v for v in vertices)
        f.write("Triangles\n%d\n" % len(triangles))
        f.writelines("%d %d %d %d\n" % (a + 1, b + 1, c + 1, l) for a, b, c, l in triangles)
        f.write("End\n")


def site(polar, angle):
    return ",".join("%.6f" % x for x in (
        RADIUS * math.sin(polar) * math.cos(angle), RADIUS * math.sin(polar) * math.sin(angle),
        RADIUS * math.cos(polar)))


def run(name, *settings):
    """Runs a case and returns the columns of its table."""
    output = folder / name
    command = [program, str(mesh), f"output={output}", "output_every=0", "cycles=1",
               f"bachmann_site={site(0.7, 0)}", f"septal_site={site(1.6, 0.3)}",
               "site_radius=6e-3", f"wall_apex=0,{RADIUS},0,8", *settings]
    global log
    done = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log = done.stdout
    if done.returncode:
        print(done.stdout[-3000:])
        sys.exit(f"{name}: the program stopped with {done.returncode}")
    with open(f"{output}.csv") as f:
        rows = list(csv.DictReader(f))
    return {key: [float(row[key]) for row in rows] for key in rows[0]}


program, folder, extra = sys.argv[1], pathlib.Path(sys.argv[2]), sys.argv[3:]
folder.mkdir(parents=True, exist_ok=True)
mesh = folder / "sphere.mesh"
write_sphere(mesh)

period = 0.85
coarse = run("coarse", "reference=image", f"steps={STEPS}", f"t_end={END}", *extra)
fine = run("fine", "reference=image", f"steps={2 * STEPS}", f"t_end={END}", *extra)

check("the steps", len(fine["time"]) == 2 * len(coarse["time"]), len(fine["time"]))
blood = [(v1 - v0) * 2 * STEPS / period - (a - b) for v0, v1, a, b in zip(
    fine["volume_mL"], fine["volume_mL"][1:], fine["venousFlow_mLs"][1:],
    fine["mitralFlow_mLs"][1:])]
largest = max(map(abs, fine["venousFlow_mLs"]))
worst = max(map(abs, blood)) / largest
check("the blood is conserved", worst < 1e-3, f"{worst:.2e} of the flow of the veins")

defects = [max(map(abs, t["energyDefect_J"])) for t in (coarse, fine)]
stored = max(map(abs, fine["storedEnergy_J"]))
check("the scheme keeps the energy", defects[1] < 0.02 * stored,
      f"{defects[1] / stored:.2e} of what the wall stores")
order = math.log2(defects[0] / defects[1])
check("with its second order", order > 1.6, f"order {order:.2f}")

at_onset = fine["volume_mL"][round(0.06 * 2 * STEPS / period)]
emptied = 1 - min(fine["volume_mL"]) / at_onset
check("the wall contracts", emptied > 0.02 and max(fine["largestActiveStress_Pa"]) > 1e4,
      f"empties {100 * emptied:.1f} %, largest stress {max(fine['largestActiveStress_Pa']):.0f} Pa")

unloaded = run("unloaded", f"steps={STEPS}", f"t_end={END}", *extra)
grown = unloaded["volume_mL"][0] / coarse["volume_mL"][0]
check("the unloaded wall is inflated", 1.30 < grown < 1.42, f"{grown:.3f} times the volume")
held = float(re.search(r"constant force: (\S+)", log).group(1))
check("to an equilibrium", held < 1e-5, f"{held:.2e} of the pressure is held by a constant force")

# The table of the cycles, on a whole one: the active emptying is that of the steps.
whole = run("whole", f"steps={STEPS}", *extra)
with open(folder / "whole_cycles.csv") as f:
    row = next(csv.DictReader(f))
first = round(0.06 * STEPS / period)
closed = next(i for i in range(first, STEPS) if not whole["valveOpen"][i])
least = min(whole["volume_mL"][first:closed])
start = float(row["onsetVolume_mL"])
check("the table of the cycles", abs(float(row["activeEmptying"]) - (1 - least / start)) < 1e-4
      and abs(start / whole["volume_mL"][first - 1] - 1) < 1e-2,
      f"active emptying {100 * float(row['activeEmptying']):.2f} %")

print("all passed" if not failures else f"{failures} FAILED")
sys.exit(1 if failures else 0)
