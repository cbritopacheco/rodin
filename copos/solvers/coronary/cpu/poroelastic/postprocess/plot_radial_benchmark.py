#!/usr/bin/env python3
"""Figure, tables and metrics of the radial benchmark (run_radial_benchmark.sh).

Writes in RESULTS/figures:
  radial-benchmark.{pdf,png}   myocardial load and coronary inflow, healthy and
                               severe stenosis, radial wall / shell / proportional
  table_passive_radial.tex     passive inflation errors (tab:passive-radial)
  table_thickness_sweep.tex    severe stenosis, thickness sweep (tab:thickness-sweep)
  radial_metrics.txt           every number quoted in the text of the section

Usage: plot_radial_benchmark.py RESULTS [FIGURES]
"""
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
    save, panel_label, MMHG, WIDTH = st.save, st.panel_label, st.PA_PER_MMHG, st.DOUBLE
except ImportError:  # standalone copy
    matplotlib.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix",
                                "font.size": 8, "legend.frameon": False,
                                "xtick.direction": "in", "ytick.direction": "in",
                                "savefig.bbox": "tight", "pdf.fonttype": 42})
    MMHG, WIDTH = 133.322368, 190 / 25.4

    def save(fig, p):
        fig.savefig(p + ".pdf")
        fig.savefig(p + ".png", dpi=600)

    def panel_label(ax, letter, x=-0.02, y=1.02):
        ax.text(x, y, f"({letter})", transform=ax.transAxes, ha="right", va="bottom")

MODELS = [("radial", "Radial wall", "#000000", "-"),
          ("shell", "Shell (poroelastic)", "#0072B2", (0, (5, 1.5))),
          ("prop", r"Proportional, $\alpha p_v$", "#D55E00", (0, (1.2, 1.2)))]
CASES = [("healthy", "Healthy"), ("stenosis", "Severe aortic valve stenosis")]


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def series(path):
    r = rows(path)
    out = {k: np.array([float(x[k]) for x in r]) for k in r[0]}
    out["tau"] = out["t"] - out["t"][0] + (out["t"][1] - out["t"][0])
    return out


def fmt(x, d=1):
    return f"${x:.{d}f}$"


def main():
    res = sys.argv[1]
    figs = sys.argv[2] if len(sys.argv) > 2 else os.path.join(res, "figures")
    os.makedirs(figs, exist_ok=True)
    summ = {r["label"]: r for r in rows(os.path.join(res, "summary_radial.csv"))}
    hist = {r["case"]: r for r in rows(os.path.join(res, "histories.csv"))}
    lines = []

    def say(s):
        lines.append(s)
        print(s)

    for label, r in summ.items():
        if r["converged"] != "1":
            say(f"WARNING: {label} did not reach a periodic state (phi_min {r['phi_min']}).")

    # ---- Figure -----------------------------------------------------------
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 0.55 * WIDTH), sharex=True)
    data = {}
    for j, (case, title) in enumerate(CASES):
        for m, name, col, ls in MODELS:
            p = os.path.join(res, f"{m}_{case}.csv")
            if not os.path.exists(p) or os.path.getsize(p) == 0:
                continue
            s = series(p)
            data[(m, case)] = s
            axs[0, j].plot(s["tau"], s["pext"] / MMHG, color=col, ls=ls, label=name)
            axs[1, j].plot(s["tau"], s["Qcor"] * 6e7, color=col, ls=ls, label=name)
        axs[0, j].set_title(title)
        axs[1, j].axhline(0.0, color="0.6", lw=0.5)
        axs[1, j].set_xlabel("Time in cycle (s)")
    axs[0, 0].set_ylabel("Myocardial load (mmHg)")
    axs[1, 0].set_ylabel(r"Coronary inflow (mL min$^{-1}$)")
    axs[0, 0].legend(loc="upper right")
    for k, ax in enumerate(axs.flat):
        panel_label(ax, "abcd"[k])
    save(fig, os.path.join(figs, "radial-benchmark"))
    plt.close(fig)

    # ---- Metrics quoted in the text ----------------------------------------
    say(f"Severe stenosis: mean valve gradient {float(hist['stenosis']['valve_grad_mmHg']):.1f} mmHg")
    say(f"Healthy ejection share of net inflow (shell): "
        f"{float(hist['healthy']['ej_share_pct']):.1f} %")
    pf = rows(os.path.join(res, "prop_fit.csv"))[0]
    say(f"Proportional law: alpha {float(pf['alpha']):.3f}, rscale_rel {float(pf['rscale_rel']):.4f}")
    for case, _ in CASES:
        ref = summ.get(f"radial_{case}")
        if ref is None:
            continue
        fr = float(ref["fwd_uL"])
        for m, name, _, _ in MODELS:
            r = summ.get(f"{m}_{case}")
            if r is None:
                continue
            fw, rv, pe = float(r["fwd_uL"]), float(r["rev_uL"]), float(r["pext_mean_mmHg"])
            vs = f"({100 * (fw / fr - 1):+5.1f} % vs radial)" if fr > 0 else "(no radial reference)"
            msg = (f"[{case}] {m:6s} forward {fw:7.1f} uL {vs}, "
                   f"reverse {rv:5.1f} uL, mean load {pe:5.1f} mmHg")
            if m != "prop" and "pP_mean_mmHg" in r:
                msg += f", mean storage pressure {float(r['pP_mean_mmHg']):.2f} mmHg"
            if m != "radial" and fr > 0 and (m, case) in data and ("radial", case) in data:
                a, b = data[(m, case)], data[("radial", case)]
                n = min(len(a["t"]), len(b["t"]))
                ep = np.sqrt(np.mean((a["pext"][:n] - b["pext"][:n]) ** 2)) / MMHG
                eq = (np.sqrt(np.mean((a["Qcor"][:n] - b["Qcor"][:n]) ** 2))
                      / np.mean(np.abs(b["Qcor"][:n])))
                msg += f"; RMS load error {ep:.1f} mmHg, RMS inflow error {100 * eq:.1f} %"
            say(msg)
    for case, _ in CASES:
        base = summ.get(f"radial_{case}")
        for tag, what in (("_cells", "half the cells"), ("_dthalf", "half the time step")):
            cand = [k for k in summ if k.startswith(f"radial_{case}{tag}")]
            if base and cand:
                d = abs(float(summ[cand[0]]["fwd_uL"]) - float(base["fwd_uL"]))
                say(f"[{case}] radial forward volume change with {what}: {d:.3f} uL")

    # ---- Passive inflation table --------------------------------------------
    pas = rows(os.path.join(res, "passive_inflation.csv"))
    cells = sorted({int(r["cells"]) for r in pas})
    stretches = sorted({float(r["stretch"]) for r in pas})
    t = ["\\begin{tabular}{@{}c" + "c" * (1 + len(cells)) + "@{}}", "\\toprule",
         f"& & \\multicolumn{{{len(cells)}}}{{c}}{{Relative pressure error (\\%)}}\\\\",
         f"\\cmidrule(l){{3-{2 + len(cells)}}}",
         "Inner stretch & Exact pressure (kPa) & " + " & ".join(f"{c} cells" for c in cells)
         + "\\\\", "\\midrule"]
    for s in stretches:
        sel = {int(r["cells"]): r for r in pas if float(r["stretch"]) == s}
        t.append(f"${s:.2f}$ & ${float(sel[cells[0]]['p_exact_kPa']):.3f}$ & "
                 + " & ".join(f"${float(sel[c]['rel_err_pct']):.5f}$" for c in cells) + " \\\\")
    t += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(figs, "table_passive_radial.tex"), "w").write("\n".join(t) + "\n")
    e64 = max(float(r["rel_err_pct"]) for r in pas if int(r["cells"]) == 64)
    say(f"Passive inflation: largest relative error on 64 cells {e64:.4f} %")

    # ---- Thickness sweep table (severe stenosis) ----------------------------
    R0 = 24.0
    facs = sorted({k.split("_h0x")[1] for k in summ if "_h0x" in k}, key=float)
    t = ["\\begin{tabular}{@{}ccccccc@{}}", "\\toprule",
         "& \\multicolumn{3}{c}{Forward volume ($\\mu\\mathrm{L}$)}",
         "& \\multicolumn{3}{c}{Reverse volume ($\\mu\\mathrm{L}$)}\\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
         "$h_0/R_0$ & Radial & Shell & Proportional & Radial & Shell & Proportional\\\\",
         "\\midrule"]
    prop = summ.get("prop_stenosis")
    for f in facs:
        rad, sh = summ.get(f"radial_stenosis_h0x{f}"), summ.get(f"shell_stenosis_h0x{f}")
        if rad is None or sh is None:
            continue
        ratio = 14.5 * float(f) / R0
        ok = rad["converged"] == "1"
        rf = fmt(float(rad["fwd_uL"])) if ok else "--"
        rr = fmt(float(rad["rev_uL"])) if ok else "--"
        t.append(f"${ratio:.3f}$ & {rf} & {fmt(float(sh['fwd_uL']))} & "
                 f"{fmt(float(prop['fwd_uL']))} & {rr} & {fmt(float(sh['rev_uL']))} & "
                 f"{fmt(float(prop['rev_uL']))}\\\\")
        for case in ("healthy", "stenosis"):
            rr_ = summ.get(f"radial_{case}_h0x{f}")
            ss_ = summ.get(f"shell_{case}_h0x{f}")
            if rr_ and ss_:
                st_ = "periodic" if rr_["converged"] == "1" else "NOT periodic"
                dev = (100 * (float(ss_["fwd_uL"]) / float(rr_["fwd_uL"]) - 1)
                       if rr_["converged"] == "1" else float("nan"))
                say(f"[sweep h0/R0={ratio:.3f} {case}] radial {st_}, min porosity "
                    f"{float(rr_['phi_min']):.4f}"
                    + (f"; shell forward error {dev:+.1f} %" if rr_["converged"] == "1" else ""))
    t += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(figs, "table_thickness_sweep.tex"), "w").write("\n".join(t) + "\n")
    open(os.path.join(figs, "radial_metrics.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
