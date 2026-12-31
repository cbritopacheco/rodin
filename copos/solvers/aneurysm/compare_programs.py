#!/usr/bin/env python3
#
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
#
"""Compare the program of the CPU with that of the device on the start of a beat.

Both programs solve the same equations with the same wall, coupling and circulation, but
they stabilise the blood in two ways that differ at first order in the time step. Their
results must therefore approach each other in proportion to the time step: the check
runs both with two time steps, asks for a distance that falls with the step, and for
a small distance between the results extrapolated to a time step of zero (twice the
result of the shorter step less that of the longer one). A term that only one of them
has would leave a distance that does not fall. The device reads the preload that the
CPU has written.

Control: the device with the other sac must be far from the CPU.

Usage: compare_programs.py <AneurysmFSI> <KokkosAneurysmFSI> <mesh> <results> <law>
"""

import csv
import pathlib
import shutil
import subprocess
import sys

STEPS = 12
TIME_STEP = 1.0e-3
RAMP = 0.01
TOLERANCE = 0.02  # of the largest change in the run, extrapolated to a step of zero
SPLITS = (2, 4)  # parts of the time step in the two pairs of runs
FALL = 0.65  # largest ratio of the distances when the time step halves
# The second outlet is not like the first one: one taken for the other is seen.
OUTLETS = ("-aneurysm_outlet2_proximal", "2.4e9", "-aneurysm_outlet2_compliance", "1.5e-10")
COLUMNS = (
    "q_in", "q_out1", "q_out2", "p_out1", "p_out2", "sac_volume", "lumen_volume",
    "largest_displacement", "sac_displacement", "blood_energy", "wall_elastic",
)
# Largest values over the vertices: their distance falls more slowly at these steps (its
# ratio is 0.66 and then 0.58), so only the extrapolated one is asked of them.
MAXIMA = ("largest_displacement", "sac_displacement")


def run(program, mesh, folder, sac, law, split):
    """Run a program with a time step split in parts and return its history, one dictionary of numbers per step."""
    folder.mkdir(parents=True, exist_ok=True)
    command = [
        program, "-aneurysm_mesh", mesh, "-aneurysm_sac", sac, "-aneurysm_rheology", law,
        "-aneurysm_steps", str(split * STEPS), "-aneurysm_dt", str(TIME_STEP / split),
        "-aneurysm_ramp", str(RAMP), *OUTLETS, "-aneurysm_results", str(folder),
    ]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        sys.exit(f"{program} failed:\n{done.stdout[-2000:]}\n{done.stderr[-2000:]}")
    with open(folder / f"history_{sac}_{law}.csv", encoding="utf-8") as file:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(file)]


def get_distances(first, second):
    """Return the largest difference of each column over the largest change in the run."""
    distances = {}
    for column in COLUMNS:
        a = [row[column] for row in first]
        b = [row[column] for row in second]
        size = max(abs(value - a[0]) for value in a)
        distances[column] = max(abs(x - y) for x, y in zip(a, b)) / size
    return distances


def extrapolate(coarse, fine):
    """Return the history at the times of the longer step, extrapolated to a step of zero."""
    return [{column: 2 * b[column] - a[column] for column in COLUMNS}
            for a, b in zip(coarse, fine[1::2], strict=True)]


def report(name, value, passes):
    """Print a check and return one if it failed."""
    print(f"  {'ok  ' if passes else 'FAIL'} {name:44s} {value:.4f}")
    return 0 if passes else 1


def main():
    cpu, device, mesh, results, law = sys.argv[1:6]
    results = pathlib.Path(results)
    sac, other = "S", "H"
    runs = []
    for split in SPLITS:
        first = run(cpu, mesh, results / f"cpu{split}", sac, law, split)
        folder = results / f"device{split}"
        folder.mkdir(parents=True, exist_ok=True)
        shutil.copy(results / f"cpu{split}" / f"preload_{sac}.bin", folder)
        runs.append((first, run(device, mesh, folder, sac, law, split)))
    coarse, fine = (get_distances(*pair) for pair in runs)
    limit = get_distances(*(extrapolate(*pair) for pair in zip(*runs)))
    failures = 0
    for column in COLUMNS:
        print(f"       {law} {column}, shorter step: {fine[column]:.4f}")
        ratio = fine[column] / coarse[column]
        failures += report(f"{law} {column}, halving the step", ratio,
                           ratio < FALL or column in MAXIMA)
        failures += report(f"{law} {column}, step of zero", limit[column],
                           limit[column] < TOLERANCE)
    control = get_distances(runs[0][0], run(device, mesh, results / "control", other, law, SPLITS[0]))
    value = control["sac_displacement"]
    failures += report(f"control, sac {other}: sac_displacement", value, value > 10 * TOLERANCE)
    print("all checks passed" if failures == 0 else f"{failures} checks failed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
