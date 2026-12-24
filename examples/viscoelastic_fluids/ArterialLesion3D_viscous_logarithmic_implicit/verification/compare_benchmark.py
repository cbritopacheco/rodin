#!/usr/bin/env python3
"""Stage 3 of run_protocol.sh: time per phase and results of one or two runs.

    python3 compare_benchmark.py [options] [base_dir] new_dir

Each directory holds the run.log and the case.csv of a run. The times of the
new run go to the history file. With a base run, the results (every column of
the CSV that describes the flow) have to agree within --tol, and the speed-up
is printed. The Newton iterations are reported, not compared: a better Jacobian
is allowed to need fewer.
"""
import argparse
import csv
import datetime
import os
import platform
import re
import sys

PHASES = ("vms", "asm", "ksp", "wss", "total")
# Iteration counts and increments describe the solver, not the flow. The
# transverse means are roundoff in an axisymmetric pipe.
SKIPPED = ("newtonIts", "dpsi", "retries", "uyMean", "uzMean")


def read(directory, steps):
    log = open(os.path.join(directory, "run.log"), errors="replace").read()
    timing = re.findall(r"\[timing\] vms=(\S+)\s+asm=(\S+)\s+ksp=(\S+) \((\d+) its.*?wss=(\S+).*?total=(\S+)", log)
    rows = list(csv.DictReader(open(os.path.join(directory, "case.csv"))))
    if len(rows) < steps or len(timing) < steps:
        sys.exit("FAIL  %s: %d of %d steps, see run.log" % (directory, len(rows), steps))
    times = {p: sum(float(t[i]) for t in timing) for p, i in zip(PHASES, (0, 1, 2, 4, 5))}
    times["newton"] = sum(int(r["newtonIts"]) for r in rows)
    return times, rows


def difference(a, b):
    """Largest relative difference, each column scaled by its maximum."""
    worst = (0.0, "")
    for column in a[0]:
        if column in SKIPPED or column not in b[0]:
            continue
        x = [float(r[column]) for r in a]
        y = [float(r[column]) for r in b]
        scale = max(abs(v) for v in x + y)
        if scale > 0.0:
            worst = max(worst, (max(abs(p - q) for p, q in zip(x, y)) / scale, column))
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--np", type=int, default=1)
    parser.add_argument("--tol", type=float, default=1e-5)
    parser.add_argument("--commit", default="")
    parser.add_argument("--note", default="")
    parser.add_argument("--history", default="")
    args = parser.parse_args()

    data = [read(d, args.steps) for d in args.runs]
    print("%-6s %8s %10s %10s %10s %10s %14s" % ("", "newton", "vms [s]", "asm [s]", "ksp [s]", "total [s]", "asm/newton [s]"))
    for name, (t, _) in zip(("base", "new") if len(data) == 2 else ("new",), data):
        print("%-6s %8d %10.2f %10.2f %10.2f %10.2f %14.3f"
              % (name, t["newton"], t["vms"], t["asm"], t["ksp"], t["total"], t["asm"] / t["newton"]))

    times, rows = data[-1]
    speedup, status = "", 0
    if len(data) == 2:
        base, base_rows = data[0]
        speedup = "%.2f" % (base["total"] / times["total"])
        worst, column = difference(base_rows, rows)
        status = int(not worst <= args.tol)
        print("%s  largest relative difference of the results %.1e (%s), tolerance %.0e; speed-up %s"
              % ("FAIL" if status else "PASS", worst, column, args.tol, speedup))

    if args.history:
        new = not os.path.exists(args.history)
        with open(args.history, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new:
                w.writerow(["date", "commit", "cpu", "np", "steps", "newton", "vms", "asm", "ksp", "total",
                            "asmPerNewton", "speedupVsBase", "dp", "maxSigma", "note"])
            cpu = platform.machine()
            if os.path.exists("/proc/cpuinfo"):
                m = re.search(r"model name\s*:\s*(.*)", open("/proc/cpuinfo").read())
                cpu = m.group(1) if m else cpu
            w.writerow([datetime.date.today().isoformat(), args.commit, cpu, args.np, args.steps, times["newton"]]
                       + ["%.2f" % times[p] for p in ("vms", "asm", "ksp", "total")]
                       + ["%.3f" % (times["asm"] / times["newton"]), speedup, rows[-1]["dp"], rows[-1]["maxSigma"],
                          args.note])
    return status


if __name__ == "__main__":
    sys.exit(main())
