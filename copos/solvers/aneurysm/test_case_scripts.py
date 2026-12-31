#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Checks of run_cases.sh and summarise_cases.py with programs that only write files.

  test_case_scripts.py <folder>

The two programs of the artery with an aneurysm are replaced by one script that reads
their options and writes, in a moment, the files that each of them leaves: both the
history and the energy, and the host one also the files of the wall shear stress. The
numbers in them are made up and known, so what is checked is what the scripts do with
the files: which ones are left after a case is run again, which program writes what,
which window of the wall shear stress the summary takes, and its tables. Each check
has a control that must fail.
"""
import csv
import os
import shutil
import stat
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PERIOD = 0.85  # length of a beat (s)
FILE_MEDIAN = 777.0  # median RRT that the program writes in its file (1/Pa)
WALL_MEDIAN = 1000.0  # median RRT over the area of the sac of its indices (1/Pa)
PLAIN_MEDIAN = 20.0  # the same with every vertex weighing the same
ALL_MEDIAN = 5.0  # the same with the artery in it

# The program: a host one when its name is AneurysmFSI. The wall of its indices has
# three faces of the sac, of areas 1, 1 and 6, with RRT 10, 20 and 1000 and ECAP 1, 2
# and 3, and a face of the artery of area 100 with RRT 5.
PROGRAM = r'''#!/usr/bin/env python3
import math, os, sys
names = sys.argv[1::2]
option = dict(zip((name.replace("-aneurysm_", "") for name in names), sys.argv[2::2]))
folder, sac, law = option["results"], option["sac"], option["rheology"]
steps, dt, save = int(option["steps"]), float(option["dt"]), int(option.get("save_every", 0))
window = int(option.get("indices_steps", 0)) or math.floor(0.85 / dt + 0.5)
case = sac + "_" + law
is_host = os.path.basename(sys.argv[0]) == "AneurysmFSI"
os.makedirs(folder, exist_ok=True)
state = os.path.join(folder, "preload_" + sac + ".bin")
if not os.path.exists(state):
    open(state, "w").write("state\n")
with open(os.path.join(folder, "history_" + case + ".csv"), "w") as out:
    out.write("t,q_in,q_out1,q_out2,p_out1,sac_displacement,sac_volume,wall_elastic,"
              "blood_energy,viscous_power\n")
    for step in range(1, steps + 1):
        wave = math.sin(2 * math.pi * step * dt / 0.85)
        out.write(f"{step * dt:.12g},{2e-6 + 1e-6 * wave},1.2e-6,0.8e-6,{12000 + 900 * wave},"
                  f"{1e-5 * (1 + wave)},{3e-8 * (1 + 0.01 * wave)},{1e-6 * (2 + wave)},"
                  f"{1e-7 * (1 + wave)},1e-6\n")
with open(os.path.join(folder, "energy_" + case + ".csv"), "w") as out:
    out.write("t,stabilization_power\n")
    for step in range(1, steps + 1):
        out.write(f"{step * dt:.12g},2e-6\n")
if save:
    for step in range(0, steps + 1, save):
        open(os.path.join(folder, f"fields_{case}_wall_{step}.vtk"), "w").write("wall\n")
    open(os.path.join(folder, f"fields_{case}_fluid.xdmf"), "w").write(f"{steps}\n")
if not is_host:
    sys.exit(0)
with open(os.path.join(folder, "rheology_" + case + ".csv"), "w") as out:
    out.write("t,wss_sac_mean\n")
    for step in range(1, steps + 1):
        out.write(f"{step * dt:.12g},0.5\n")
elastic = 1.0 if law == "VE" else 0.0
medians = os.environ.get("STUB_MEDIANS", "1") == "1"
with open(os.path.join(folder, "beats_" + case + ".csv"), "w") as out:
    out.write("beat,seconds,complete,tawss_sac,tawss_artery,osi_sac,osi_artery,rrt_sac,"
              "rrt_artery,ecap_sac,ecap_artery,tawss_sac_min,tawss_sac_max,"
              "low_shear_area,viscosity_mean,shear_rate_mean,elastic_energy_mean,"
              "elastic_energy_max,elastic_share"
              + (",rrt_sac_median,rrt_sac_p90,ecap_sac_median,ecap_sac_p90" if medians else "")
              + "\n")
    beats = steps // window
    rows = [(k, window, 1) for k in range(1, beats + 1)] or [(1, steps, 0)]
    for beat, length, complete in rows:
        out.write(f"{beat},{length * dt:.12g},{complete},{0.1 * beat},1.5,0.05,0.01,753.75,2,"
                  f"1.5,0.1,0.01,0.9,0.25,0.004,100,{1e-9 * elastic},{2e-9 * elastic},"
                  f"{0.3 * elastic}" + (",777,1500,2.5,3.5" if medians else "") + "\n")
        if not complete:
            break
        points = []
        for face, side in enumerate((1.0, 1.0, math.sqrt(6.0), 10.0)):
            points += [(3 * face, 0, 0), (3 * face + side * math.sqrt(2), 0, 0),
                       (3 * face, side * math.sqrt(2), 0)]
        with open(os.path.join(folder, f"indices_{case}_beat{beat}.vtk"), "w") as wall:
            wall.write("# vtk DataFile Version 3.0\nIndices of the wall shear stress\nASCII\n"
                       "DATASET POLYDATA\nPOINTS 12 double\n")
            wall.writelines(f"{x} {y} {z}\n" for x, y, z in points)
            wall.write("POLYGONS 4 16\n3 0 1 2\n3 3 4 5\n3 6 7 8\n3 9 10 11\n"
                       "CELL_DATA 4\nSCALARS region int 1\nLOOKUP_TABLE default\n1\n1\n1\n0\n"
                       "POINT_DATA 12\n")
            for name, values in (("tawss", (1, 1, 1, 1)), ("osi", (0, 0, 0, 0)),
                                 ("rrt", (10, 20, 1000, 5)), ("ecap", (1, 2, 3, 0.5))):
                wall.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
                wall.writelines(f"{value}\n" for value in values for _ in range(3))
            wall.write("VECTORS wss_mean double\n" + "1 0 0\n" * 12)
'''

failures = 0


def check(ok, what, got=""):
    """Print the result of a check and count it when it fails."""
    global failures
    failures += not ok
    print(f"  {'ok  ' if ok else 'FAIL'} {what:<74} {got}")


def run(folder, mode, **settings):
    """Run run_cases.sh in a mode with its settings; returns its exit code and output."""
    env = {**os.environ, "BIN": os.path.join(folder, "bin"),
           "MESHES": os.path.join(folder, "meshes"), "SACS": "S", "LAWS": "N",
           **{name: str(value) for name, value in settings.items()}}
    env.setdefault("RESULTS", os.path.join(folder, "results"))
    done = subprocess.run(["bash", os.path.join(HERE, "run_cases.sh"), mode], env=env,
                          capture_output=True, text=True, check=False)
    return done.returncode, done.stdout + done.stderr


def read_rows(path):
    """Rows of a table of the summary by their first cell."""
    with open(path, encoding="utf-8") as source:
        return {row[0]: row[1:] for row in csv.reader(source)}


def list_files(folder, start):
    """Sorted names of the files of a folder that start with some text."""
    return sorted(name for name in os.listdir(folder) if name.startswith(start))


def main():
    """Run the checks; the exit code is the number of those that failed."""
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    folder = os.path.abspath(sys.argv[1])
    shutil.rmtree(folder, ignore_errors=True)
    os.makedirs(os.path.join(folder, "bin"))
    os.makedirs(os.path.join(folder, "meshes"))
    for name in ("AneurysmFSI", "KokkosAneurysmFSI"):
        path = os.path.join(folder, "bin", name)
        with open(path, "w", encoding="utf-8") as out:
            out.write(PROGRAM)
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
    for name, cells in (("coarse", 1000), ("medium", 3000), ("fine", 9000)):
        with open(os.path.join(folder, "meshes", name + ".mesh"), "w",
                  encoding="utf-8") as out:
            out.write(f"MeshVersionFormatted 2\nTetrahedra\n{cells}\n")
    host = {"PROGRAM": "AneurysmFSI"}
    results = os.path.join(folder, "results")
    medium = os.path.join(results, "medium")

    print("A case run again leaves no file of its earlier run")
    short = {"EXTRA": "-aneurysm_indices_steps 10", "SAVE_EVERY": 20}
    run(folder, "cases", STEPS=40, **short, **host)
    first = list_files(medium, "indices_S_N")
    check(len(first) == 4 and os.path.exists(os.path.join(medium, "fields_S_N_wall_40.vtk")),
          "F1 forty steps leave four windows and the fields of step 40", len(first))
    run(folder, "cases", STEPS=20, **short, **host)
    check(list_files(medium, "indices_S_N") == first[:2],
          "F2 twenty steps in the same folder: two files of indices",
          len(list_files(medium, "indices_S_N")))
    check(list_files(medium, "fields_S_N_wall") ==
          ["fields_S_N_wall_0.vtk", "fields_S_N_wall_20.vtk"],
          "F3 and no fields of a step that the run does not have")
    # Control: a file of another case is not of this one, and stays.
    other = os.path.join(medium, "indices_S_CY_beat4.vtk")
    with open(other, "w", encoding="utf-8") as out:
        out.write("of another case\n")
    run(folder, "cases", STEPS=30, **short, **host)
    check(os.path.exists(other) and len(list_files(medium, "indices_S_N")) == 3,
          "F4 control: the files of another case are left alone")
    os.remove(other)

    print("The device program, which the script takes first, writes no wall shear stress")
    code, text = run(folder, "cases", STEPS=20, SAVE_EVERY=20)
    check(code == 0 and "KokkosAneurysmFSI does not write the wall shear stress" in text,
          "F5 the script says so at its start")
    check(not list_files(medium, "beats_") and not list_files(medium, "rheology_") and
          not list_files(medium, "indices_") and
          os.path.exists(os.path.join(medium, "history_S_N.csv")),
          "F6 and the files of the host program of the run before are gone",
          " ".join(list_files(medium, "beats_") + list_files(medium, "indices_")))
    code, text = run(folder, "cases", STEPS=20, **short)
    check(code != 0 and "only AneurysmFSI uses" in text,
          "F7 an option of the indices stops it with the device program", code)
    code, text = run(folder, "cases", STEPS=20, **short, **host)
    check(code == 0 and "does not write" not in text and list_files(medium, "beats_"),
          "F8 control: the host program takes it and writes them", code)

    print("Steps of the beats that the script asks for")
    for step, steps in (("1e-3", 2550), ("4e-3", 639), ("8e-4", 3189)):
        where = os.path.join(folder, "steps" + step)
        code, text = run(folder, "cases", RESULTS=where, DT=step, SAVE_EVERY=0, **host)
        with open(os.path.join(where, "medium", "beats_S_N.csv"), encoding="utf-8") as beats:
            windows = [row for row in csv.DictReader(beats) if row["complete"] == "1"]
        check(f"{steps} steps" in text and len(windows) == 3,
              f"F9 three beats with a time step of {step} s are {steps} steps", len(windows))

    print("The window of the wall shear stress that the summary takes")
    whole = os.path.join(folder, "steps1e-3")
    code, text = run(folder, "summary", RESULTS=whole)
    rows = read_rows(os.path.join(whole, "cases.csv"))
    check(code == 0 and float(rows["TAWSS of the sac (Pa)"][0]) == 0.1 * 3 and
          "ends at" not in text and "Without the rows" not in text,
          "S1 three whole beats: the rows are of the third", rows["TAWSS of the sac (Pa)"][0])
    check("differs from that of the beat before by 33 %" in text,
          "S2 and its TAWSS is compared with that of the second")
    check(float(rows["median RRT of the sac (1/Pa)"][0]) == FILE_MEDIAN and
          float(rows["median ECAP of the sac (1/Pa)"][0]) == 2.5,
          "S3 the medians are those of the file", rows["median RRT of the sac (1/Pa)"][0])

    where = os.path.join(folder, "late")
    run(folder, "cases", RESULTS=where, STEPS=2000, SAVE_EVERY=0, **host)
    code, text = run(folder, "summary", RESULTS=where)
    rows = read_rows(os.path.join(where, "cases.csv"))
    check(float(rows["TAWSS of the sac (Pa)"][0]) == 0.1 * 2 and
          "beat that ends at 1.7 s" in text and "which ends at 2 s" in text,
          "S4 a run that ends inside a beat: the last whole one, and a line says it",
          rows["TAWSS of the sac (Pa)"][0])

    where = os.path.join(folder, "pieces")
    run(folder, "cases", RESULTS=where, STEPS=1700, SAVE_EVERY=0,
        EXTRA="-aneurysm_indices_steps 100", **host)
    code, text = run(folder, "summary", RESULTS=where)
    rows = read_rows(os.path.join(where, "cases.csv"))
    check(code == 0 and "TAWSS of the sac (Pa)" not in rows and
          "its windows of the wall shear stress are of 0.1 s and not of a beat" in text and
          "mean inflow (ml/s)" in rows,
          "S5 windows of a tenth of a second are not beats: those rows are left out")
    # Control: the seventeenth of those windows would have passed for the last beat.
    with open(os.path.join(where, "medium", "beats_S_N.csv"), encoding="utf-8") as beats:
        pieces = list(csv.DictReader(beats))
    check(len(pieces) == 17 and pieces[-1]["complete"] == "1" and
          float(pieces[-1]["seconds"]) != PERIOD,
          "S6 control: the file has complete windows, of another length", len(pieces))

    print("Medians of a file of the wall shear stress that does not have them")
    where = os.path.join(folder, "indices")
    run(folder, "cases", RESULTS=where, SAVE_EVERY=0, STUB_MEDIANS=0, **host)
    code, text = run(folder, "summary", RESULTS=where)
    rows = read_rows(os.path.join(where, "cases.csv"))
    median = float(rows["median RRT of the sac (1/Pa)"][0])
    check(code == 0 and median == WALL_MEDIAN and
          float(rows["median ECAP of the sac (1/Pa)"][0]) == 3,
          "S7 they are those of the indices of the vertices, over the area of the sac",
          median)
    check(median not in (PLAIN_MEDIAN, ALL_MEDIAN, FILE_MEDIAN) and
          median != float(rows["RRT of the sac (1/Pa)"][0]),
          "S8 control: not of the vertices alone, nor of all the wall, nor the mean")
    for name in list_files(os.path.join(where, "medium"), "indices_"):
        os.remove(os.path.join(where, "medium", name))
    code, text = run(folder, "summary", RESULTS=where)
    rows = read_rows(os.path.join(where, "cases.csv"))
    check(code == 0 and "median RRT of the sac (1/Pa)" not in rows and
          "no medians of RRT and ECAP" in text and "RRT of the sac (1/Pa)" in rows,
          "S9 without the indices either, the medians are left out and a line says it")

    print("Results without the files of the wall shear stress")
    where = os.path.join(folder, "device")
    run(folder, "cases", RESULTS=where, SAVE_EVERY=0)
    code, text = run(folder, "summary", RESULTS=where)
    rows = read_rows(os.path.join(where, "cases.csv"))
    check(code == 0 and "mean inflow (ml/s)" in rows and "TAWSS of the sac (Pa)" not in rows
          and "Without the rows of the wall shear stress and the rheology: medium S_N "
              "(no file of the wall shear stress)" in text,
          "S10 they are summarised without its rows, and a line says which")

    print("Sensitivity to the mesh")
    where = os.path.join(folder, "meshes3")
    run(folder, "all", RESULTS=where, SAVE_EVERY=0, MESH_LAWS="N", **host)
    with open(os.path.join(where, "meshes.csv"), encoding="utf-8") as source:
        text = source.read()
    rows = read_rows(os.path.join(where, "meshes.csv"))
    energy = rows["S_N mean elastic energy of the blood (nJ)"]
    check(energy == ["0.0", "0.0", "0.0", "0.0", "0.0", "equal", "-"] and "nan" not in text,
          "S11 a row of three zeros has no difference, and it is a number", energy[3])
    # Control: a value that is zero on the fine mesh alone has no relative difference.
    with open(os.path.join(where, "coarse", "beats_S_N.csv"), encoding="utf-8") as beats:
        table = beats.read()
    with open(os.path.join(where, "coarse", "beats_S_N.csv"), "w", encoding="utf-8") as beats:
        beats.write(table.replace(",0.0,0.0,0.0,777", ",1e-9,0.0,0.0,777"))
    run(folder, "summary", RESULTS=where)
    energy = read_rows(os.path.join(where, "meshes.csv"))[
        "S_N mean elastic energy of the blood (nJ)"]
    check(energy[0] == "1.0" and energy[3:] == ["-", "0.0", "-", "-"],
          "S12 control: against a zero of the fine mesh a difference is not a number",
          " ".join(energy))
    print("all checks passed" if not failures else f"SOME CHECKS FAILED ({failures})")
    sys.exit(failures)


if __name__ == "__main__":
    main()
