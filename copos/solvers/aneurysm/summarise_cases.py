#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Tables of the cases of run_cases.sh: the six cases and their change with the mesh.

  summarise_cases.py <results>

<results> has a folder for each mesh, coarse, medium and fine, with the histories and
the energies that the solvers write. Every quantity is that of the last beat, in the unit
of its name. It prints the tables and writes them in <results>/cases.csv and
<results>/meshes.csv.

The rows of the wall shear stress and of the rheology of the blood are those of the last
window of beats_<case>.csv that is complete and a beat long; the host program writes a
line at the end of each window. TAWSS, OSI, RRT and ECAP are means over the area of the
sac or of the artery, and the viscosity and the shear rate means over the volume of the
blood and the beat. The means of RRT and ECAP are carried by the few vertices where the
TAWSS is almost zero, so their medians over the area of the sac are next to them: from
the file, or from indices_<case>_beat<k>.vtk for results whose file has no medians. A
line says so when that window does not end with the history, whose last beat the other
rows are of. Results without that file, or with windows that are not beats, are
summarised without those rows, and a line says which.

For the sensitivity to the mesh, h is the cube root of the volume of a cell, from the
number of tetrahedra of each run. Where the three values converge in one direction, the
table has the observed order p > 0 and the grid convergence index of the fine mesh,
1.25 |f_medium - f_fine| / (r^p - 1) over |f_fine| (Celik et al. 2008), with p taken no
larger than 2, the order of linear elements. Elsewhere it says equal, oscillates or
diverges, and there is no index.
"""
import csv
import math
import os
import sys

MESHES = ("coarse", "medium", "fine")
PERIOD = 0.85  # length of a beat (s)
SAFETY = 1.25  # factor of the grid convergence index with three meshes
FORMAL_ORDER = 2.0
LARGEST_ORDER = 20.0  # an observed order above it is written as this one
ROUND_OFF = 1e-9  # two values nearer than this, relative, are equal
SAC = 1  # region of the faces of the sac in the files of the wall; the artery is 0

# Rows of the wall shear stress and the rheology: name, column of beats_<case>.csv and
# the factor that takes it to the unit of the name.
BEAT_ROWS = (
    ("TAWSS of the sac (Pa)", "tawss_sac", 1.0),
    ("TAWSS of the artery (Pa)", "tawss_artery", 1.0),
    ("smallest TAWSS of the sac (Pa)", "tawss_sac_min", 1.0),
    ("OSI of the sac", "osi_sac", 1.0),
    ("RRT of the sac (1/Pa)", "rrt_sac", 1.0),
    ("median RRT of the sac (1/Pa)", "rrt_sac_median", 1.0),
    ("ECAP of the sac (1/Pa)", "ecap_sac", 1.0),
    ("median ECAP of the sac (1/Pa)", "ecap_sac_median", 1.0),
    ("area of the sac of low TAWSS (%)", "low_shear_area", 100.0),
    ("mean viscosity of the blood (mPa s)", "viscosity_mean", 1e3),
    ("mean shear rate of the blood (1/s)", "shear_rate_mean", 1.0),
    ("mean elastic energy of the blood (nJ)", "elastic_energy_mean", 1e9),
    ("peak elastic energy of the blood (nJ)", "elastic_energy_max", 1e9),
    ("elastic share of the shear of the sac (%)", "elastic_share", 100.0),
)


def read_table(path):
    """Columns of a CSV file as lists of numbers."""
    with open(path, encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    return {name: [float(row[name]) for row in rows] for name in rows[0]}


def get_quantities(folder, case):
    """Quantities of the last beat of a case, and how periodic its inflow is."""
    history = read_table(os.path.join(folder, f"history_{case}.csv"))
    energy = read_table(os.path.join(folder, f"energy_{case}.csv"))
    dt = history["t"][0]
    beat = get_beat_steps(dt)
    if len(history["t"]) < beat:
        return None
    h = {name: values[-beat:] for name, values in history.items()}
    e = {name: values[-beat:] for name, values in energy.items()}

    def swing(values):
        return max(values) - min(values)

    out = {
        "mean inflow (ml/s)": sum(h["q_in"]) / beat * 1e6,
        "peak inflow (ml/s)": max(h["q_in"]) * 1e6,
        "mean flow of outlet 1 (ml/s)": sum(h["q_out1"]) / beat * 1e6,
        "mean flow of outlet 2 (ml/s)": sum(h["q_out2"]) / beat * 1e6,
        "peak pressure of outlet 1 (Pa)": max(h["p_out1"]),
        "peak displacement of the sac (um)": max(h["sac_displacement"]) * 1e6,
        # After the first step the sac still has the volume of the observed lumen.
        "swing of the sac volume (%)":
            swing(h["sac_volume"]) / history["sac_volume"][0] * 100,
        "swing of the elastic energy of the wall (uJ)": swing(h["wall_elastic"]) * 1e6,
        "peak kinetic energy of the blood (uJ)": max(h["blood_energy"]) * 1e6,
        # The history has the whole stress in it, also the elastic one of VE.
        "viscous loss in a beat (uJ)": sum(h["viscous_power"]) * dt * 1e6,
        "stabilisation loss in a beat (uJ)": sum(e["stabilization_power"]) * dt * 1e6,
    }
    drift = None
    before = history["q_in"][-2 * beat:-beat]
    # Two beats can be a step short when a beat is not a whole number of steps.
    if len(before) >= beat - 1:
        drift = (max(abs(a - b) for a, b in zip(reversed(h["q_in"]), reversed(before)))
                 / swing(h["q_in"]) * 100)
    return out, drift, dt, history["t"][-1]


def get_beat_steps(dt):
    """Steps of a beat, rounded as the programs do for the windows of their indices."""
    return math.floor(PERIOD / dt + 0.5)


def read_wall_file(path):
    """Points, triangles, region of each triangle and scalars of the vertices of a
    legacy VTK file of the wall, as the programs write them."""
    with open(path, encoding="utf-8") as source:
        words = source.read().split("\n", 3)[3].split()
    at = words.index("POINTS")
    count = int(words[at + 1])
    numbers = [float(word) for word in words[at + 3:at + 3 + 3 * count]]
    points = [numbers[3 * v:3 * v + 3] for v in range(count)]
    at = words.index("POLYGONS")
    faces = int(words[at + 1])
    triangles = [[int(word) for word in words[at + 4 + 4 * t:at + 7 + 4 * t]]
                 for t in range(faces)]
    at = words.index("region")
    region = [int(word) for word in words[at + 5:at + 5 + faces]]
    scalars = {}
    for at, word in enumerate(words):
        if word == "SCALARS" and words[at + 2] == "double":
            scalars[words[at + 1]] = [float(value)
                                      for value in words[at + 6:at + 6 + count]]
    return points, triangles, region, scalars


def get_sac_median(path, names):
    """Medians over the area of the sac of fields of the vertices of a file of the
    wall: a vertex weighs a third of the area of its faces of the sac, and the median is
    the smallest value with half of the area at or below it, as in the programs."""
    points, triangles, region, scalars = read_wall_file(path)
    weight = [0.0] * len(points)
    for triangle, where in zip(triangles, region):
        if where != SAC:
            continue
        a, b, c = (points[v] for v in triangle)
        u = [b[k] - a[k] for k in range(3)]
        w = [c[k] - a[k] for k in range(3)]
        cross = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2],
                 u[0] * w[1] - u[1] * w[0])
        for v in triangle:
            weight[v] += math.sqrt(sum(x * x for x in cross)) / 6
    medians = []
    for name in names:
        below = 0.0
        for value, area in sorted((value, area)
                                  for value, area in zip(scalars[name], weight) if area > 0):
            below += area
            if below >= sum(weight) / 2:
                medians.append(value)
                break
    return medians


def get_beat_quantities(folder, case, dt, end):
    """Rows of the last beat of the wall shear stress of a case.

    dt is the time step and end the last time of the history. Returns the rows, the
    change of the TAWSS of the sac from the beat before in per cent of the last one, or
    None without a beat before, and the lines to print about them. The rows are of the
    last window of beats_<case>.csv that is complete and a beat long, and they are empty
    when there is no such file or no such window.
    """
    path = os.path.join(folder, f"beats_{case}.csv")
    if not os.path.exists(path):
        return {}, None, ["no file of the wall shear stress"]
    with open(path, encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    # The windows follow each other from the start of the run: lengths and ends in
    # steps, which are whole numbers.
    steps = 0
    for row in rows:
        row["steps"] = round(float(row["seconds"]) / dt)
        steps += row["steps"]
        row["end"] = steps
    rows = [row for row in rows if float(row["complete"]) == 1]
    if not rows:
        return {}, None, ["no complete window of the wall shear stress"]
    beats = [row for row in rows if row["steps"] == get_beat_steps(dt)]
    if not beats:
        return {}, None, [f"its windows of the wall shear stress are of "
                          f"{float(rows[-1]['seconds']):.4g} s and not of a beat"]
    last = beats[-1]
    notes = []
    if last["end"] != round(end / dt):
        notes.append(f"the rows of the wall shear stress are of the beat that ends at "
                     f"{last['end'] * dt:.4g} s, and the others of the last {PERIOD:.4g} "
                     f"s of the run, which ends at {end:.4g} s")
    out = {}
    for name, column, factor in BEAT_ROWS:
        if column in last:
            out[name] = float(last[column]) * factor
    # A file without the medians: they are in the indices of the vertices of the beat.
    medians = [(name, column, factor) for name, column, factor in BEAT_ROWS
               if column.endswith("_median") and column not in last]
    indices = os.path.join(folder, f"indices_{case}_beat{last['beat']}.vtk")
    if medians and os.path.exists(indices):
        values = get_sac_median(indices,
                                [column.split("_")[0] for _, column, _ in medians])
        out.update({name: value * factor
                    for (name, _, factor), value in zip(medians, values)})
        out = {name: out[name] for name, _, _ in BEAT_ROWS if name in out}
    elif medians:
        notes.append("no medians of RRT and ECAP: neither its file of the wall shear "
                     "stress nor the indices of its last beat have them")
    change = None
    if len(beats) > 1 and float(last["tawss_sac"]) != 0:
        change = ((float(last["tawss_sac"]) - float(beats[-2]["tawss_sac"]))
                  / float(last["tawss_sac"]) * 100)
    return out, change, notes


def read_record(folder, case):
    """Tetrahedra of the mesh of a finished case, and its program and options."""
    with open(os.path.join(folder, f"{case}.done"), encoding="utf-8") as source:
        mesh, *settings = source.read().splitlines()
    return int(mesh.split()[-1]), settings


def observed_order(coarse, medium, fine, r21, r32):
    """Order p of three values, or the word that says why they have none.

    r21 = h_medium / h_fine and r32 = h_coarse / h_medium. The order solves
    (coarse - medium) / (medium - fine) = r21^p (r32^p - 1) / (r21^p - 1).
    """
    first, second = coarse - medium, medium - fine
    small = ROUND_OFF * abs(fine)
    if abs(second) <= small:
        return "equal" if abs(first) <= small else LARGEST_ORDER
    target = first / second
    if target < 0:
        return "oscillates"

    def ratio(p):
        return r21 ** p * (r32 ** p - 1) / (r21 ** p - 1)

    low, high = 1e-6, LARGEST_ORDER
    if target <= ratio(low):
        return "diverges"
    for _ in range(100):
        middle = (low + high) / 2
        low, high = (middle, high) if ratio(middle) < target else (low, middle)
    return low


def print_table(title, head, rows, path):
    """Print a table and write it as CSV."""
    text = [[f"{v:.4g}" if isinstance(v, float) else str(v) for v in row] for row in rows]
    width = [max(len(row[k]) for row in [head, *text]) for k in range(len(head))]
    print(f"\n{title}")
    for row in [head, *text]:
        print("  " + "  ".join(cell.ljust(width[k]) if k == 0 else cell.rjust(width[k])
                               for k, cell in enumerate(row)))
    with open(path, "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(head)
        writer.writerows(rows)
    print(f"  written in {path}")


def compare_meshes(data, cells, settings):
    """Rows of the sensitivity of the cases that have the three meshes."""
    rows = []
    for case in dict.fromkeys(case for _, case in data):
        if not all((mesh, case) in data for mesh in MESHES):
            continue
        if any(settings[mesh, case] != settings["fine", case] for mesh in MESHES):
            print(f"{case}: its three meshes ran with different programs or options, so it "
                  "is not in the sensitivity")
            continue
        r21 = (cells["fine"] / cells["medium"]) ** (1 / 3)
        r32 = (cells["medium"] / cells["coarse"]) ** (1 / 3)
        for name in data["fine", case]:
            if any(name not in data[mesh, case] for mesh in MESHES):
                continue
            coarse, medium, fine = (data[mesh, case][name] for mesh in MESHES)
            order = observed_order(coarse, medium, fine, r21, r32)
            index = "-"
            if fine:
                percent = abs(fine) / 100
                differences = [(coarse - fine) / percent, (medium - fine) / percent]
                if not isinstance(order, str):
                    growth = r21 ** min(order, FORMAL_ORDER) - 1
                    index = SAFETY * abs(medium - fine) / growth / percent
            else:
                # Nothing to be relative to: three zeros differ by nothing, such as the
                # elastic rows of a blood without elastic stress.
                differences = [0.0 if value == fine else "-" for value in (coarse, medium)]
                if not isinstance(order, str):
                    order = "-"
            rows.append([f"{case} {name}", coarse, medium, fine, *differences, order,
                         index])
    return rows


def main():
    """Print the tables of the cases that have finished."""
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    results = sys.argv[1]
    data, cells, settings, without = {}, {}, {}, []
    for mesh in MESHES:
        folder = os.path.join(results, mesh)
        for case in (f"{sac}_{law}" for sac in "HS" for law in ("N", "CY", "VE")):
            if not os.path.exists(os.path.join(folder, f"{case}.done")):
                continue
            found = get_quantities(folder, case)
            if found is None:
                print(f"{mesh} {case}: shorter than a beat, left out")
                continue
            data[mesh, case], drift, dt, end = found
            cells[mesh], settings[mesh, case] = read_record(folder, case)
            if drift is None:
                print(f"{mesh} {case}: a single beat, which still has its start in it")
            else:
                print(f"{mesh} {case}: the inflow of the last beat differs from that of "
                      f"the beat before by {drift:.2g} % of its swing at most")
            rows, change, notes = get_beat_quantities(folder, case, dt, end)
            if not rows:
                without.append(f"{mesh} {case} ({notes[0]})")
                continue
            for note in notes:
                print(f"{mesh} {case}: {note}")
            data[mesh, case].update(rows)
            if change is not None:
                print(f"{mesh} {case}: the TAWSS of the sac of the last beat differs "
                      f"from that of the beat before by {change:.2g} %")
    if not data:
        sys.exit(f"No finished case of a beat or more in {results}")
    if without:
        print("Without the rows of the wall shear stress and the rheology: "
              f"{', '.join(without)}")

    cases = [case for mesh, case in data if mesh == "medium"]
    if cases:
        # A case made before the rows of the shear existed has "-" in them.
        names = dict.fromkeys(name for case in cases for name in data["medium", case])
        rows = [[name, *(data["medium", case].get(name, "-") for case in cases)]
                for name in names]
        print_table(f"Cases on the medium mesh, {cells['medium']} tetrahedra",
                    ["last beat", *cases], rows, os.path.join(results, "cases.csv"))
    rows = compare_meshes(data, cells, settings)
    if rows:
        print_table("Sensitivity to the mesh",
                    ["last beat", "coarse", "medium", "fine", "coarse-fine (%)",
                     "medium-fine (%)", "order", "GCI fine (%)"],
                    rows, os.path.join(results, "meshes.csv"))
    else:
        print("\nThe sensitivity needs a case finished on the three meshes with the same "
              "options")


if __name__ == "__main__":
    main()
