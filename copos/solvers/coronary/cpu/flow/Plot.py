#!/usr/bin/env python3
"""Figures and tables of a run of CoronaryArtery, the 0D ventricle with the 3D coronary flow.

Flows are shown in mL/s, volumes in mL and pressures in Pa. The columns have the names of
the CSV. The flow of an outlet leaves the artery and enters the microcirculation; its
distal flow drains to the veins. The arterial inflow is larger in diastole and the venous
outflow in systole, because the contraction squeezes the vessels of the wall.

The metrics of each beat contain three checks of the numbers:

  relative flow balance    error of (inflow = outflow) of the 3D domain,
  storage error            error of V^(n+1) - V^n = dt (Q_outlets - Q_distal)^(n+1) for the
                           volume of the microcirculation, added over a beat and over
                           the volume of blood that the beat brings,
  MicrovascularVolume min  it must stay positive.

    python3 Plot.py CoronaryArtery.csv                save the figures and the tables
    python3 Plot.py CoronaryArtery.csv --show         open the windows
    python3 Plot.py CoronaryArtery.csv --watch 5      follow a run, every 5 s
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from dashboard import (  # noqa: E402
    beats, correlation, histogram, limits, loops, main, phases, series)

# Attributes of the outlets in the mesh (Config::outlets).
OUTLETS = (36, 37, 38, 39)


def outlets(suffix):
    return [f"CoronaryOutlet{i}{suffix}" for i in OUTLETS]


def derive(data):
    data[data.filter(regex="Flux|Flow|Volume").columns] *= 1e6
    data["ArterialInflow"] = -data["CoronaryInletFlux"]
    data["RelativeFlowBalance"] = (data["FlowBalance"] / data["CoronaryInletFlux"]).abs()
    data["MeanOutletPressure"] = data[outlets("Pressure")].mean(axis=1)
    data["MeanVesselPressure"] = data[outlets("CapPressure")].mean(axis=1)

    # The fractions have no meaning when the total flow changes sign.
    total = data["CoronaryOutletFluxTotal"]
    total = total.where(total.abs() >= 0.05 * total.abs().median())
    for column in outlets("Flux"):
        data[f"{column}Fraction"] = data[column] / total

    stored = data["CoronaryOutletFluxTotal"] - data["CoronaryDistalFluxTotal"]
    step = data["MicrovascularVolume"].diff() - data["t"].diff() * stored
    data["StorageError"] = step.cumsum()


def metrics(beat):
    storage = beat["StorageError"] - beat["StorageError"].iloc[0]
    return {
        **phases(beat, "ArterialInflow"),
        **phases(beat, "CoronaryDistalFluxTotal"),
        **limits(beat, "LeftVentriclePressure", "AortaPressure", "LeftVentricleVolume",
                 "CoronaryOutletFluxTotal", "MicrovascularVolume"),
        "relative flow balance": beat["RelativeFlowBalance"].max(),
        "storage error": storage.abs().max()
                         / (beat["CoronaryOutletFluxTotal"].mean() * beat["tau"].max()),
    }


WINDOWS = {
    "Ventricle": [
        series("Pressures", "Pa", "LeftAtriumPressure", "LeftVentriclePressure",
               "AortaPressure", "DistalPressure"),
        series("Volume", "mL", "LeftVentricleVolume"),
        series("Flow", "mL/s", "LeftVentricleFlow"),
        series("Displacement and velocity", "m, m/s", "LeftVentricleDisplacement",
               "LeftVentricleVelocity"),
        loops("Pressure and volume", "LeftVentricleVolume", "LeftVentriclePressure",
              "volume [mL]", "pressure [Pa]"),
        loops("Displacement and velocity", "LeftVentricleDisplacement",
              "LeftVentricleVelocity", "displacement [m]", "velocity [m/s]"),
    ],
    "Coronary flow": [
        series("Arterial inflow and venous outflow", "mL/s", "ArterialInflow",
               "CoronaryDistalFluxTotal"),
        series("Outlets: from the artery, to the veins, stored", "mL/s",
               "CoronaryOutletFluxTotal", "CoronaryDistalFluxTotal",
               "CoronaryCapChargingFluxTotal"),
        series("Flow of each outlet", "mL/s", *outlets("Flux")),
        series("Fraction of each outlet", "", *outlets("FluxFraction")),
        series("Venous flow of each outlet", "mL/s", *outlets("DistalFlux")),
        loops("Aortic pressure and inflow", "AortaPressure", "ArterialInflow",
              "pressure [Pa]", "inflow [mL/s]"),
    ],
    "Microcirculation": [
        series("Pressure of each outlet", "Pa", *outlets("Pressure")),
        series("Pressures of the tissue and of the vessels", "Pa", "IntramyoPressure",
               "MeanVesselPressure"),
        series("Transmural pressure", "Pa", "TransmuralPressure"),
        series("Stored volume", "mL", "MicrovascularVolume"),
        loops("Outlet pressure and flow", "MeanOutletPressure", "CoronaryOutletFluxTotal",
              "pressure [Pa]", "flow [mL/s]"),
    ],
    "Conservation": [
        series("Flow balance of the 3D domain", "mL/s", "FlowBalance"),
        series("Flow balance over the inflow", "", "RelativeFlowBalance"),
        series("Error of the stored volume", "mL", "StorageError"),
    ],
    "Active variables": [series(name, "", name)
                         for name in ("ec", "gamma", "beta", "w", "kc", "tauc")],
    "Beats": [
        beats("Ventricular pressure", "Pa", "LeftVentriclePressure"),
        beats("Aortic pressure", "Pa", "AortaPressure"),
        beats("Ventricular volume", "mL", "LeftVentricleVolume"),
        beats("Arterial inflow", "mL/s", "ArterialInflow"),
        beats("Venous outflow", "mL/s", "CoronaryDistalFluxTotal"),
        beats("Flow balance", "mL/s", "FlowBalance"),
    ],
    "Histograms": [histogram(name) for name in (
        "LeftVentriclePressure", "AortaPressure", "LeftVentricleVolume",
        "ArterialInflow", "CoronaryOutletFluxTotal", "RelativeFlowBalance")],
    "Correlation": [correlation(
        "LeftAtriumPressure", "LeftVentriclePressure", "AortaPressure", "DistalPressure",
        "LeftVentricleDisplacement", "LeftVentricleVelocity", "LeftVentricleVolume",
        "LeftVentricleFlow", "ArterialInflow", "CoronaryOutletFluxTotal", "FlowBalance",
        "MeanOutletPressure", "ec", "gamma", "beta", "kc", "tauc")],
}

if __name__ == "__main__":
    main(__doc__, derive, WINDOWS, metrics)
