#!/usr/bin/env python3
"""How much blood crosses the mitral orifice of a plane atrium while the valve is shut.

  valve_check.py TABLE.csv

The plane solvers have no valve: the two measured pressures are equal while it is
shut, and the inertia of the blood keeps the flow going. The script reads the last
cycle of the table of a solver, fits L dq/dt + R q = p_pv - p_mv, and gives the time
L/R of the inertia and the part of the volume that crosses with equal pressures.
"""

import csv
import sys

import numpy as np

SHUT = 1e-3  # Pa, of the difference of pressures


def main():
    with open(sys.argv[1], encoding="utf-8") as table:
        rows = list(csv.DictReader(table))
    cycle = rows[-1]["cycle"]
    t, drop, flow = np.array([[float(row[name]) for name in ("t", "dp", "qOut")]
                              for row in rows if row["cycle"] == cycle]).T
    period = len(t) * (t[1] - t[0])

    terms = np.column_stack([np.gradient(flow, t), flow])
    (inertance, resistance), *_ = np.linalg.lstsq(terms, drop, rcond=None)
    rest = drop - terms @ (inertance, resistance)
    print(f"L = {inertance:.0f} Pa s^2/m^2, R = {resistance:.0f} Pa s/m^2, "
          f"R^2 of the fit {1 - rest.var() / drop.var():.3f}")
    print(f"L/R = {inertance / resistance:.2f} s, the cycle has {period:.2f} s")

    shut = np.abs(drop) <= SHUT
    print(f"valve shut {100 * shut.mean():.0f} % of the cycle, and "
          f"{100 * flow[shut].sum() / flow.sum():.0f} % of the volume crosses then")
    lag = (t[flow.argmax()] - t[drop.argmax()]) % period
    print(f"the flow follows the pressure {lag:.3f} s later")


if __name__ == "__main__":
    main()
