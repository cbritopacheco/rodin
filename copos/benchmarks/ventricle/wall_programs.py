"""Compare the two programs of the ventricular wall, which share few lines.

usage: wall_programs.py <PoroelasticWall_Layers> <PoroelasticWall_Radial>

Both take the pressures of the healthy beat and give the mean flow of the coronary bed.
The shells must agree to 1e-6 and the walls of 16 cells to 2e-5. The control is the
flow of the shell against the one of the wall: they must differ by more than 1e-3.
"""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

FORCING = (Path(__file__).parents[2] / "solvers/coronary/cpu/poroelastic/wall-layers"
           / "healthy_forcing.csv")
RESISTANCE = 7574990765.171287  # Pa s/m3, of which the arteries have 87 %
STEP = "0.0005"


def run_layers(program, cells, folder):
    """Return the mean flow (mL/min) of the last beat."""
    wave = folder / "layers.csv"
    subprocess.run([program, cells, STEP, str(RESISTANCE), "-1", FORCING, wave,
                    folder / "diagnostics.csv"], check=True, stdout=subprocess.DEVNULL)
    with wave.open(newline="") as stream:
        flows = [float(row["inflow_m3_s"]) for row in csv.DictReader(stream)]
    return 60e6 * sum(flows) / len(flows)


def run_radial(program, mode, folder):
    """Return the mean flow (mL/min) of the last beat."""
    history = folder / "history.csv"
    with FORCING.open(newline="") as stream, history.open("w") as out:
        print("t,pv,par", file=out)
        for row in csv.DictReader(stream):
            print(row["phase_s"], row["lv_Pa"], row["aortic_Pa"], sep=",", file=out)
    summary = folder / f"{mode}.csv"
    subprocess.run([program, f"mode={mode}", f"history={history}", "cells=16",
                    f"dt={STEP}", f"bed_Ra={0.87 * RESISTANCE}",
                    f"bed_Rv={0.13 * RESISTANCE}", f"summary={summary}"],
                   check=True, stdout=subprocess.DEVNULL)
    with summary.open(newline="") as stream:
        return float(next(csv.DictReader(stream))["Qcor_mean_mLmin"])


layers, radial = sys.argv[1:]
with tempfile.TemporaryDirectory() as name:
    folder = Path(name)
    shell = run_layers(layers, "0", folder), run_radial(radial, "shell", folder)
    wall = run_layers(layers, "16", folder), run_radial(radial, "radial", folder)
print("shell: %.9f %.9f mL/min\nwall:  %.9f %.9f mL/min" % (*shell, *wall))
passed = (abs(shell[0] / shell[1] - 1) < 1e-6 and abs(wall[0] / wall[1] - 1) < 2e-5
          and abs(wall[0] / shell[0] - 1) > 1e-3)
sys.exit(not passed)
