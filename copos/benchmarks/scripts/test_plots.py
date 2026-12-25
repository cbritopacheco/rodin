#!/usr/bin/env python3
"""Numbers of the plot scripts against exact values. Each test has a control that fails."""
import importlib
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

SOLVERS = Path(__file__).resolve().parents[2] / "solvers"
for folder in ("", "ventricle/cpu", "coronary/cpu/flow", "coronary/cpu/poroelastic/postprocess"):
    sys.path.insert(0, str(SOLVERS / folder))
dashboard, sphere, flow, rheology, poroelastic = map(importlib.import_module, (
    "dashboard", "PoroelasticSphere_0D_Plot", "Plot", "nonnewtonian_comparison",
    "plot_poroelastic"))


class PlotScripts(unittest.TestCase):
    def test_mean_over_two_pieces(self):
        """Diastole lies before and after systole."""
        t = np.linspace(0, 1, 1001)
        y = 1 + np.sin(2 * np.pi * t)
        diastole = (t < 0.2005) | (t > 0.5995)
        a = np.array([0, 0.2, 0.6, 1])  # ends of the two pieces
        exact = np.diff(a - np.cos(2 * np.pi * a) / (2 * np.pi))[[0, 2]].sum() / 0.6
        self.assertAlmostEqual(poroelastic.mean_over(t, y, diastole), exact, places=5)
        joined = np.interp(t, t[diastole], y[diastole])
        self.assertGreater(abs(poroelastic.mean_over(t, joined) - exact), 0.1)

    def test_apparent_viscosity_of_a_power_law(self):
        """Rabinowitsch: mu_ap / mu = ((3n + 1) / 4n)^n at the nominal shear rate."""
        n = 0.5
        rate, mu, apparent = rheology.tube(1e3, 0, 1e6, n, 2)
        middle = (rate > 1) & (rate < 1e4)
        ratio = (apparent / mu)[middle]
        np.testing.assert_allclose(ratio, ((3 * n + 1) / (4 * n)) ** n, rtol=1e-6)
        self.assertGreater(ratio.min(), 1.1)

    def test_rows_of_a_growing_file(self):
        """The row t = 0.85 closes the first beat and a line without its end is not read."""
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "run.csv")
            rows = "".join(f"{i * 0.05:.2f},{i}\n" for i in range(1, 36))
            path.write_text("t,x\n" + rows + "1.80,3")
            data = dashboard.read(path, lambda table: None)
        self.assertEqual(data["beat"].value_counts().to_dict(), {0: 17, 1: 17, 2: 1})
        self.assertEqual(data["x"].iloc[-1], 35)
        self.assertEqual(np.floor(data["t"] / dashboard.PERIOD).eq(0).sum(), 16)

    def test_blood_balance_of_a_shell(self):
        """A shell filled by known flows gives its reference state and closes the balance."""
        R0, h0, phi0, dt = 0.024, 0.0145, 0.1, 1e-3
        volume = 4 / 3 * np.pi * ((R0 + h0 / 2) ** 3 - (R0 - h0 / 2) ** 3)
        t = dt * np.arange(1, 400)
        phi = phi0 + 0.01 * np.sin(6 * t)
        y = 0.004 * np.sin(5 * t)
        h = h0 * (1 - phi0 + phi) / (1 + y / R0) ** 2
        history = pd.Series(phi)
        rate = (1.5 * history - 2 * history.shift(1) + 0.5 * history.shift(2)) / dt
        zero = np.zeros_like(t)
        data = pd.DataFrame({
            "t": t, "y": y, "h": h, "y_epi": y + (h - h0) / 2, "phi": phi,
            "V": 4 / 3 * np.pi * (R0 + y) ** 3, "Q": zero, "Qar": volume * rate + 1e-6,
            "Qven": 1e-6, "Qcor": zero, "pat": zero, "pv": zero, "par": zero, "pd": zero,
            "pP": 3e3 * phi, "lambdaBar": 50 * y, "pf": 3e3 * phi - 50 * y})
        np.testing.assert_allclose(sphere.reference_shell(data.iloc[0]), (R0, h0, phi0))
        supply = 6e7 * volume * rate.abs().max()
        thick = data.assign(h=1.05 * h)  # the control: another thickness, another volume
        for table, closes in ((data, True), (thick, False)):
            sphere.derive(table)
            error = table["BloodBalance"].abs().max() / supply
            self.assertEqual(error < 1e-9, closes, error)
        self.assertLess(data["StorageBalance"].abs().max(), 1e-12)

    def test_stored_volume_of_the_outlets(self):
        """Implicit Euler closes the volume of the outlets, and a lost drainage shows."""
        dt, steps = 1e-3, 850  # of a beat
        t = dt * np.arange(1, 2 * steps + 1)
        inflow, drainage = 1e-6 * (1 + np.sin(7 * t)), np.full_like(t, 8e-7)
        beat = np.arange(2 * steps) // steps
        table = pd.DataFrame({
            "t": t, "beat": beat, "tau": t - dt * steps * beat,
            "CoronaryInletFlux": -inflow, "FlowBalance": 0 * t,
            "CoronaryOutletFluxTotal": inflow, "CoronaryDistalFluxTotal": drainage,
            "MicrovascularVolume": 1e-6 + dt * np.cumsum(inflow - drainage),
            **{name: inflow / 4 for name in flow.outlets("Flux")},
            **{name: 1e3 + 0 * t for name in (
                "LeftVentriclePressure", "AortaPressure", "LeftVentricleVolume",
                *flow.outlets("Pressure"), *flow.outlets("CapPressure"))}})
        lost = table.assign(CoronaryDistalFluxTotal=0.99 * drainage)
        for data, closes in ((table, True), (lost, False)):
            flow.derive(data)
            for _, rows in data.groupby("beat"):
                error = flow.metrics(rows)["storage error"]
                self.assertEqual(error < 1e-9, closes, error)
        # The second beat also counts its first step.
        self.assertAlmostEqual(
            error, 0.01 * drainage[steps:].sum() / inflow[steps:].sum(), places=12)


if __name__ == "__main__":
    unittest.main()
