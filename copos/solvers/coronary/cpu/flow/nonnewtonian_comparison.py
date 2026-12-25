#!/usr/bin/env python3
"""
Carreau-Yasuda against Newtonian blood in the 0D outlets of CoupledLV0DCoronary3D.

An outlet has the resistance of a Newtonian fluid of viscosity mu_N times
Phi = mu_ap / mu_N, where mu_ap is the apparent viscosity of the tube:

    Q = pi R^4 dp / (8 mu_ap L) = pi R^3 I / tau_w^3,   I = int_0^tau_w tau^2 g(tau) dtau.

It depends only on the nominal shear rate 4 Q / (pi R^3) = tau_w / mu_ap. The left
panel shows it with the viscosity mu(g) of the fluid. The right panel shows the flow
of the Carreau-Yasuda fluid at a given pressure drop over that of a Newtonian fluid
of viscosity mu_N, muInf or mu0. The constants are read from CoupledLV0DCoronary3D.h.

    python3 nonnewtonian_comparison.py [CoronaryArtery.csv]

With the CSV of a run, the bands are the shear rates of its arterioles and venules.
"""

import re
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "examples"))
from plot_style import apply_style  # noqa: E402

HEADER = Path(__file__).with_name("CoupledLV0DCoronary3D.h").read_text()


def constants(text):
    """Values of the 'Real name = value;' lines of a piece of C++."""
    return {name: float(value)
            for name, value in re.findall(r"Real\s+(\w+)\s*=\s*([-+.\deE]+);", text)}


def tube(mu0, muInf, lam, n, a):
    """Nominal shear rate [1/s], viscosity at that rate and apparent viscosity [Pa s]."""
    def mu(g):
        return muInf + (mu0 - muInf) * (1 + (lam * g) ** a) ** ((n - 1) / a)

    g = np.logspace(-6, 7, 20001)
    tau = g * mu(g)
    # The first interval, [0, tau[0]], is Newtonian: I = tau^3 g / 4.
    f = tau ** 2 * g
    integral = tau[0] ** 3 * g[0] / 4 + np.r_[0, np.cumsum(np.diff(tau) * (f[1:] + f[:-1]) / 2)]
    nominal = 4 * integral / tau ** 3
    return nominal, mu(nominal), tau / nominal


def main():
    cy = constants(HEADER.split("struct CarreauYasuda")[1].split("};")[0])
    muN = constants(HEADER)["newtonianCalibrationViscosity"]
    rate, mu, apparent = tube(cy["mu0"], cy["muInf"], cy["lambda"], cy["n"], cy["yasuda"])

    apply_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    left.loglog(rate, mu, "--", label=r"fluid $\mu(\dot\gamma)$")
    left.loglog(rate, apparent, label=r"tube $\mu_{ap}(\dot\gamma)$")
    left.set(ylabel="viscosity [Pa s]")
    for name, value in ((r"\mu_N", muN), (r"\mu_\infty", cy["muInf"]), (r"\mu_0", cy["mu0"])):
        right.loglog(rate, value / apparent, label=rf"Newtonian ${name}$ = {value:g} Pa s")
    right.set(ylabel="flow over the Newtonian flow")

    if len(sys.argv) > 1:
        data = np.genfromtxt(sys.argv[1], delimiter=",", names=True)
        for limb, color in (("Arteriolar", "C3"), ("Venular", "C0")):
            phi = data[f"{limb}ViscosityRatio"]
            band = np.interp(muN * np.percentile(phi, [95, 5]), apparent[::-1], rate[::-1])
            print(f"{limb.lower()} shear rate, 5 to 95 % of the steps: "
                  f"{band[0]:.4g} to {band[1]:.4g} 1/s, mean Phi {phi.mean():.4g}")
            for ax in (left, right):
                ax.axvspan(*band, color=color, alpha=0.2, label=f"{limb.lower()} shear rates")

    for ax in (left, right):
        ax.set(xlabel="nominal shear rate [1/s]", xlim=(1e-3, 1e5))
        ax.legend(fontsize=8)
    fig.savefig("nonnewtonian_comparison.png", dpi=150)
    print("wrote nonnewtonian_comparison.png")
    for g in (10, 100, 400, 800, 1e4):
        print(f"  {g:7g} 1/s: mu_ap = {np.interp(np.log(g), np.log(rate), apparent):.6g} Pa s")


if __name__ == "__main__":
    main()
