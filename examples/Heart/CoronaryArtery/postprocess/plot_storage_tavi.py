#!/usr/bin/env python3
"""Tables and figure of the storage-pressure and TAVI study (run_storage_tavi.sh).

Writes in RESULTS/figures:
  table_storage_pressure.tex     forward volume, frozen vs evolving storage
  recovered-forward-flow.{pdf,png}  inflow at the severe setting, full and frozen
  table_tavi.tex                 change of diastolic (and systolic) transport
  storage_tavi_metrics.txt       numbers quoted in the text

Usage: plot_storage_tavi.py RESULTS [--targets tavi_targets.csv] [--figures DIR]
"""
import argparse
import csv
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import cmame_style as st
    st.apply()
    save, WIDTH = st.save, st.ONEHALF
except ImportError:
    matplotlib.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix",
                                "font.size": 8, "legend.frameon": False,
                                "savefig.bbox": "tight", "pdf.fonttype": 42})
    WIDTH = 140 / 25.4

    def save(fig, p):
        fig.savefig(p + ".pdf")
        fig.savefig(p + ".png", dpi=600)

T = 0.85


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def last_cycle(path):
    r = rows(path)
    t = np.array([float(x["t"]) for x in r])
    keep = t > t[-1] - T + 1e-9
    out = {k: np.array([float(x[k]) for x in r])[keep] for k in ("t", "Qcor", "pv", "par")}
    out["tau"] = out["t"] - (t[-1] - T)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--targets", default=None)
    ap.add_argument("--figures", default=None)
    a = ap.parse_args()
    res = a.results
    figs = a.figures or os.path.join(res, "figures")
    os.makedirs(figs, exist_ok=True)
    lines = []

    def say(s):
        lines.append(s)
        print(s)

    # ---- Frozen storage ----------------------------------------------------
    setup = rows(os.path.join(res, "storage_setup.csv"))[0]
    S = {r["label"]: r for r in rows(os.path.join(res, "summary_storage.csv"))}
    pph = float(setup["pP_healthy_mmHg"])
    t = ["\\begin{tabular}{@{}ccccc@{}}", "\\toprule",
         "& & \\multicolumn{3}{c}{Forward volume ($\\mu\\mathrm{L}$ per beat)} \\\\",
         "\\cmidrule(l){3-5}",
         "\\shortstack{Mean valve gradient\\\\($\\mathrm{mmHg}$)}",
         "& \\shortstack{Mean storage pressure\\\\in stenosis ($\\mathrm{mmHg}$)}",
         "& \\shortstack{Fixed at\\\\healthy mean}", "& \\shortstack{Fixed at\\\\stenosis mean}",
         "& \\shortstack{Full poroelastic\\\\model} \\\\", "\\midrule"]
    for k in (setup["KMOD"], setup["KSEV"]):
        full, fh, fs = S[f"full_K{k}"], S[f"fixH_K{k}"], S[f"fixS_K{k}"]
        g, ps = float(full["valve_grad_mmHg"]), float(full["pP_mean_mmHg"])
        ff, vh, vs = (float(x["fwd_uL"]) for x in (full, fh, fs))
        t.append(f"${g:.1f}$ & ${ps:.2f}$ & ${vh:.1f}$ & ${vs:.1f}$ & ${ff:.1f}$ \\\\")
        dpost = float(fs["fwd_post_uL"]) - float(fh["fwd_post_uL"])
        say(f"[gradient {g:.1f} mmHg] frozen at healthy mean: {100 * (vh / ff - 1):+.1f} % forward "
            f"volume; at stenosis mean: {vs - ff:+.1f} uL vs full; healthy->stenosis mean adds "
            f"{vs - vh:.1f} uL, {dpost:.1f} uL of it after aortic closure")
    t += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(figs, "table_storage_pressure.tex"), "w").write("\n".join(t) + "\n")
    say(f"Healthy storage mean {pph:.2f} mmHg")

    # ---- Recovered forward flow (severe setting) -----------------------------
    k = setup["KSEV"]
    full = last_cycle(os.path.join(res, f"S_full_K{k}.csv"))
    fh = last_cycle(os.path.join(res, f"S_fixH_K{k}.csv"))
    fs = last_cycle(os.path.join(res, f"S_fixS_K{k}.csv"))
    c = 6e7
    fig, ax = plt.subplots(figsize=(WIDTH, 0.5 * WIDTH))
    ax.fill_between(fh["tau"], np.maximum(fh["Qcor"], 0) * c, np.maximum(fs["Qcor"], 0) * c,
                    where=fs["Qcor"] > fh["Qcor"], color="#56B4E9", alpha=0.35, lw=0,
                    label="Recovered forward flow")
    ax.plot(full["tau"], full["Qcor"] * c, color="k", label="Evolving storage")
    ax.plot(fh["tau"], fh["Qcor"] * c, color="#D55E00", ls=(0, (1.2, 1.2)),
            label="Fixed at healthy mean")
    ax.plot(fs["tau"], fs["Qcor"] * c, color="#0072B2", ls=(0, (5, 1.5)),
            label="Fixed at stenosis mean")
    ej = np.where(full["pv"] > full["par"])[0]
    if len(ej):
        for i in (ej[0], ej[-1]):
            ax.axvline(full["tau"][i], color="0.5", lw=0.5, ls="--")
    ax.axhline(0, color="0.6", lw=0.5)
    ax.set_xlabel("Time in cycle (s)")
    ax.set_ylabel(r"Coronary inflow (mL min$^{-1}$)")
    ax.legend(loc="lower right", fontsize=7)
    save(fig, os.path.join(figs, "recovered-forward-flow"))
    plt.close(fig)

    # ---- TAVI ---------------------------------------------------------------
    p = os.path.join(res, "summary_tavi.csv")
    if os.path.exists(p) and a.targets and os.path.exists(a.targets):
        TV = {r["label"]: r for r in rows(p)}
        tg = rows(a.targets)
        cohorts = []
        for r in tg:
            if r["cohort"] not in cohorts:
                cohorts.append(r["cohort"])
        meas = {r["cohort"]: r["meas_ddia_pct"] for r in tg if r["state"] == "pre"}
        laws = [("poro", "Poroelastic"), ("prop", "Proportional"),
                ("fixH", "Storage at healthy mean"), ("fixS", "Storage at run mean")]
        t = ["\\begin{tabular}{@{}l" + "c" * len(cohorts) + "@{}}", "\\toprule",
             " & " + " & ".join(c.capitalize() for c in cohorts) + "\\\\", "\\midrule",
             "Measured (cohort mean) & " + " & ".join(f"${float(meas[c]):.1f}$" for c in cohorts)
             + "\\\\"]
        for law, name in laws:
            vals, sysv = [], []
            for c in cohorts:
                pre, post = TV[f"{c}_pre_{law}"], TV[f"{c}_post_{law}"]
                vnet = float(pre["Vnet_uL"])
                dd = 100 * (float(post["Vdia_uL"]) - float(pre["Vdia_uL"])) / vnet
                sp = float(pre["Vnet_uL"]) - float(pre["Vdia_uL"])
                so = float(post["Vnet_uL"]) - float(post["Vdia_uL"])
                vals.append(dd)
                sysv.append(100 * (so - sp) / vnet)
            t.append(f"{name} & " + " & ".join(f"${v:.1f}$" for v in vals) + "\\\\")
            say(f"[TAVI] {name:26s} diastolic change "
                + ", ".join(f"{c} {v:+.1f} %" for c, v in zip(cohorts, vals))
                + "; systolic change " + ", ".join(f"{c} {v:+.1f} %" for c, v in zip(cohorts, sysv)))
        t += ["\\bottomrule", "\\end{tabular}"]
        open(os.path.join(figs, "table_tavi.tex"), "w").write("\n".join(t) + "\n")
        for c in cohorts:
            for s in ("pre", "post"):
                r = TV[f"{c}_{s}_poro"]
                say(f"[TAVI] {c} {s}: gradient {float(r['valve_grad_mmHg']):.1f} mmHg, mean aortic "
                    f"{float(r['par_mean_mmHg']):.1f} mmHg, EF {float(r['EF_pct']):.1f} %, "
                    f"Kar x{float(r['Kar_factor']):.4g}, Rd x{float(r['Rd_factor']):.4g}")
    open(os.path.join(figs, "storage_tavi_metrics.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
