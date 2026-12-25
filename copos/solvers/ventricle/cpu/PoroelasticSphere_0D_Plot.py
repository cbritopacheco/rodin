#!/usr/bin/env python3
"""Figures and tables of a run of PoroelasticSphere_0D, the poroelastic ventricle.

Pressures are shown in mmHg, volumes in mL, the flow Q of the cavity in mL/s and the flows
of the wall in mL/min. The columns have the names of the CSV:

  pat, pv, par, pd    pressure of the atrium, the cavity, the aorta and the distal bed
  y                   radial displacement of the middle of the wall
  phi, J              porosity and volume ratio of the wall, J = 1 - phi0 + phi
  pP, lambdaBar, pf   storage pressure, mean multiplier and pressure of the pores
  Qar, Qven           supply and drainage of the pores
  Qcor                inflow from the coronary artery

The contraction makes lambdaBar negative, which raises pf: it impedes the inflow and pushes
the blood out. The metrics of each beat contain two checks of the numbers: the blood balance
Vw0 dphi/dt = Qar - Qven over the mean supply, and pf = pP - lambdaBar in mmHg.

    python3 PoroelasticSphere_0D_Plot.py run.csv               save the figures and the tables
    python3 PoroelasticSphere_0D_Plot.py run.csv --show        open the windows
    python3 PoroelasticSphere_0D_Plot.py run.csv --watch 5     follow a run, every 5 s
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from dashboard import (  # noqa: E402
    beats, correlation, histogram, limits, loops, main, phases, series)

PA_PER_MMHG = 133.322368


def reference_shell(row):
    """Mid-surface radius [m], thickness [m] and porosity [-] of the reference shell.

    The kinematics of the model give them from any row of the CSV: V = 4/3 pi (R0 + y)^3,
    y_epi = y + (h - h0)/2 and h/h0 (1 + y/R0)^2 = 1 - phi0 + phi.
    """
    radius = np.cbrt(3 * row["V"] / (4 * np.pi))
    R0 = radius - row["y"]
    h0 = row["h"] - 2 * (row["y_epi"] - row["y"])
    return R0, h0, 1 + row["phi"] - row["h"] / h0 * (radius / R0) ** 2


def bdf2_rate(t, y):
    """Rate of change with the scheme of the solver, BDF2 with a constant step."""
    return (1.5 * y - 2 * y.shift(1) + 0.5 * y.shift(2)) / t.diff()


def derive(data):
    R0, h0, phi0 = reference_shell(data.iloc[0])
    Vw0 = 1e6 * 4 / 3 * np.pi * ((R0 + h0 / 2) ** 3 - (R0 - h0 / 2) ** 3)
    data[["pat", "pv", "par", "pd", "pP", "lambdaBar", "pf"]] /= PA_PER_MMHG
    data[["V", "Q"]] *= 1e6
    data[["Qar", "Qven", "Qcor"]] *= 6e7

    data["J"] = 1 - phi0 + data["phi"]
    data["WallVolume"] = Vw0 * data["J"]
    data["BloodVolume"] = Vw0 * data["phi"]
    data["BloodVolumeRate"] = 60 * bdf2_rate(data["t"], data["BloodVolume"])
    data["BloodBalance"] = data["Qar"] - data["Qven"] - data["BloodVolumeRate"]
    data["StorageBalance"] = data["pf"] - (data["pP"] - data["lambdaBar"])
    data["par - pf"] = data["par"] - data["pf"]
    data["pf - pv"] = data["pf"] - data["pv"]


def metrics(beat):
    volume, pressure = beat["V"], beat["pv"]
    largest, stroke = volume.max(), volume.max() - volume.min()
    return {
        "end-diastolic volume": largest,
        "stroke volume": stroke,
        "ejection fraction": stroke / largest,
        "stroke work [J]": -1e-6 * PA_PER_MMHG
                           * (pressure.rolling(2).mean() * volume.diff()).sum(),
        **phases(beat, "Qcor"),
        **phases(beat, "Qven"),
        **limits(beat, "pv", "par", "pf", "lambdaBar", "phi", "J"),
        "blood balance": beat["BloodBalance"].abs().max() / beat["Qar"].mean(),
        "storage balance": beat["StorageBalance"].abs().max(),
    }


WINDOWS = {
    "Cavity": [
        series("Pressures", "mmHg", "pat", "pv", "par", "pd"),
        series("Volume", "mL", "V"),
        series("Flow", "mL/s", "Q"),
        series("Displacement", "m", "y"),
        loops("Pressure and volume", "V", "pv", "volume [mL]", "pressure [mmHg]"),
    ],
    "Wall": [
        series("Porosity", "", "phi"),
        series("Volume ratio", "", "J"),
        series("Volumes of the wall and of its blood", "mL", "WallVolume", "BloodVolume"),
        series("Multiplier and pressure of the pores", "mmHg", "lambdaBar", "pf"),
        series("Cavity, aorta and pores", "mmHg", "pv", "par", "pf"),
        series("Pressure drops", "mmHg", "par - pf", "pf - pv"),
    ],
    "Perfusion": [
        series("Arterial inflow and venous outflow", "mL/min", "Qcor", "Qven"),
        loops("Pressure drop and inflow", "par - pf", "Qcor", "par - pf [mmHg]",
              "inflow [mL/min]"),
        loops("Multiplier and inflow", "lambdaBar", "Qcor", "lambdaBar [mmHg]",
              "inflow [mL/min]"),
    ],
    "Conservation": [
        series("Supply, drainage and storage", "mL/min", "Qar", "Qven", "BloodVolumeRate"),
        series("Error of the blood balance", "mL/min", "BloodBalance"),
        series("Error of pf = pP - lambdaBar", "mmHg", "StorageBalance"),
    ],
    "Active variables": [series(name, "", name) for name in ("ec", "kc", "tauc", "w")],
    "Beats": [
        beats("Cavity pressure", "mmHg", "pv"),
        beats("Aortic pressure", "mmHg", "par"),
        beats("Cavity volume", "mL", "V"),
        beats("Porosity", "", "phi"),
        beats("Multiplier", "mmHg", "lambdaBar"),
        beats("Arterial inflow", "mL/min", "Qcor"),
        beats("Venous outflow", "mL/min", "Qven"),
    ],
    "Histograms": [histogram(name) for name in ("pv", "par", "V", "phi", "lambdaBar", "Qcor")],
    "Correlation": [correlation(
        "pat", "pv", "par", "pd", "pf", "par - pf", "y", "V", "Q", "phi", "lambdaBar",
        "Qcor", "Qven", "ec", "kc", "tauc", "w")],
}

if __name__ == "__main__":
    main(__doc__, derive, WINDOWS, metrics)
