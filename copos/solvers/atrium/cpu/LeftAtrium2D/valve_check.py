#!/usr/bin/env python3
"""Inertia of the plane atrium: how much blood crosses the mitral valve while it is shut.

The valve is shut when the pressures of the veins and of the valve are equal. The
flow does not stop there, because only the inertia L and the resistance R of the blood
hold it back. The script fits L dq/dt + R q = dp(t) to the last cycle of a run.

Usage: valve_check.py LeftAtrium2D.csv
"""
import sys

import numpy as np


def main():
    data = np.genfromtxt(sys.argv[1], delimiter=",", names=True)
    data = data[data["cycle"] == data["cycle"].max()]
    t, dp, q = data["t"], data["dp"], data["qOut"]
    period = len(t) * (t[1] - t[0])

    terms = np.column_stack([np.gradient(q, t), q])
    (L, R), *_ = np.linalg.lstsq(terms, dp, rcond=None)
    r2 = 1 - np.sum((dp - terms @ (L, R)) ** 2) / np.sum((dp - dp.mean()) ** 2)
    print(f"last cycle: {t[0]:g} to {t[-1]:g} s, {len(t)} steps")
    print(f"L = {L:.0f} Pa s^2/m^2, R = {R:.0f} Pa s/m^2, R^2 of the fit = {r2:.3f}, "
          f"L/R = {L / R:.2f} s = {L / R / period:.1f} cycles")

    for state, rows in (("shut", dp <= 1e-9), ("open", dp > 1e-9)):
        if rows.any():
            print(f"valve {state}: {100 * rows.mean():.0f} % of the cycle, "
                  f"q from {q[rows].min():.5f} to {q[rows].max():.5f} m^2/s, "
                  f"{100 * q[rows].sum() / q.sum():.0f} % of the volume")
    lag = (t[np.argmax(q)] - t[np.argmax(dp)]) % period
    print(f"the flow peaks {lag:.3f} s after the pressure ({360 * lag / period:.0f} degrees)")


if __name__ == "__main__":
    main()
