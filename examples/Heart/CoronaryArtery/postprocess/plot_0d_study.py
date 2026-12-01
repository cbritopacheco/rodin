#!/usr/bin/env python3
"""Figures and table of the 0D study of the reduced poroelastic ventricle.

Reads the output of run_0d_study.sh (PoroelasticSphere_0D time series and
summary.csv) and writes, as vector PDF and 600 dpi PNG:

  fig0d_beat          anatomy of the healthy beat
  fig0d_wave          response to the prescribed coronary inflow wave
  fig0d_laws          predicted inflow, poroelastic vs proportional load
  fig0d_pathologies   one change at a time on the same coronary bed
  table0d_summary.tex last-cycle metrics (booktabs)

Usage: plot_0d_study.py RESULTS [FIGURES]     (FIGURES default: RESULTS/figures)
Only the last cardiac cycle of each run is used.
"""
import argparse
import csv
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import cmame_style as st
except ImportError:  # standalone copy of the script: same style, defined here
    import types

    def _apply():
        matplotlib.rcParams.update({
            "font.family": "serif",
            "font.serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"],
            "mathtext.fontset": "stix", "font.size": 8, "axes.labelsize": 8,
            "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
            "legend.fontsize": 7, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
            "lines.markersize": 3, "xtick.direction": "in", "ytick.direction": "in",
            "xtick.top": True, "ytick.right": True, "xtick.major.width": 0.6,
            "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
            "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.6,
            "ytick.minor.size": 1.6, "xtick.minor.visible": True,
            "ytick.minor.visible": True, "legend.frameon": False,
            "legend.handlelength": 2.4, "figure.dpi": 150, "savefig.dpi": 600,
            "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "pdf.fonttype": 42,
            "ps.fonttype": 42,
        })

    def _panel_label(ax, letter, x=-0.02, y=1.02):
        ax.text(x, y, f"({letter})", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=8)

    def _save(fig, path_without_ext):
        os.makedirs(os.path.dirname(path_without_ext) or ".", exist_ok=True)
        fig.savefig(path_without_ext + ".pdf")
        fig.savefig(path_without_ext + ".png", dpi=600)

    st = types.SimpleNamespace(
        MM=1.0 / 25.4, SINGLE=90 / 25.4, ONEHALF=140 / 25.4, DOUBLE=190 / 25.4,
        PA_PER_MMHG=133.322368, M3S_TO_MLMIN=6.0e7, apply=_apply,
        panel_label=_panel_label, save=_save)

T = 0.85                      # cardiac period [s]
MMHG = st.PA_PER_MMHG
MLMIN = st.M3S_TO_MLMIN
GREY = "0.92"

# label -> (legend text, table text, colour, dash)
CASES = {
    "A_healthy": ("Healthy", "Healthy", "#000000", "-"),
    "D_stenosis_mild": ("Valve stenosis, mild", "Valve stenosis, mild", "#E69F00", "-"),
    "D_stenosis_moderate": ("Valve stenosis, moderate", "Valve stenosis, moderate", "#D55E00",
                            "-"),
    "D_stenosis_severe": ("Valve stenosis, severe", "Valve stenosis, severe", "#8C2D04", "-"),
    "D_afterload_high": ("Afterload high", r"Systemic resistance $\times1.5$", "#CC79A7", "-"),
    "D_afterload_low": ("Afterload low", r"Systemic resistance $\times0.6$", "#CC79A7",
                        (0, (4.0, 1.6))),
    "D_viscosity_high": ("Viscosity high", r"Viscosity $\times1.6$", "#0072B2", "-"),
    "D_viscosity_low": ("Viscosity low", r"Viscosity $\times0.7$", "#56B4E9", "-"),
    "D_hypertrophy": ("Hypertrophy", "Hypertrophy", "#009E73", "-"),
    "D_contractility_low": ("Contractility low", r"Contractility $\times0.7$", "0.5", "-"),
    "D_venous_pressure": ("Venous pressure high", r"$p_{\mathrm{ven}}=3\,$kPa", "#5E3C99",
                          "-"),
}
PATHOLOGIES = [k for k in CASES if k != "A_healthy"]
REPRESENTATIVE = ["D_stenosis_severe", "D_viscosity_high", "D_contractility_low",
                  "D_venous_pressure"]
WAVES = [("B_wave_x0.5", "#9ECAE1"), ("B_wave_x1", "#56B4E9"), ("B_wave_x2", "#0072B2"),
         ("B_wave_x4", "#08306B")]
LAW_STYLE = {"poro": ("Poroelastic load", "#000000", "-"),
             "prop": ("Proportional load", "#D55E00", (0, (4.0, 1.6)))}


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
class Run:
    """Last cycle of one run, time reset to zero."""

    def __init__(self, path):
        d = np.genfromtxt(path, delimiter=",", names=True)
        t = d["t"]
        m = t > t[-1] - T + 1e-9
        self.d = d[m]
        self.t = self.d["t"] - (t[-1] - T)

    def __getitem__(self, key):
        return self.d[key]

    def p(self, key):
        return self.d[key] / MMHG

    def q(self, key):
        return self.d[key] * MLMIN

    def systole(self):
        """Onset of contraction (p_v 5 % of its excursion above the
        end-diastolic value) to aortic closure, as in PoroelasticSphere_0D."""
        pv, par = self["pv"], self["par"]
        ej = np.flatnonzero(pv > par)
        if ej.size == 0:
            return None
        k0, k1 = ej[0], ej[-1]
        onset = pv[0] + 0.05 * (pv.max() - pv[0])
        while k0 > 0 and pv[k0 - 1] > onset:
            k0 -= 1
        return self.t[k0], self.t[k1]


def load(results, label):
    path = os.path.join(results, label + ".csv")
    if not os.path.isfile(path):
        print(f"  missing {path}")
        return None
    return Run(path)


def read_summary(results):
    path = os.path.join(results, "summary.csv")
    if not os.path.isfile(path):
        return {}
    with open(path) as f:
        return {r["label"]: {k: float(v) for k, v in r.items() if k != "label"}
                for r in csv.DictReader(f)}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def shade(ax, run):
    s = run.systole()
    if s is not None:
        ax.axvspan(s[0], s[1], color=GREY, lw=0, zorder=0)


def time_axis(ax, label=True):
    ax.set_xlim(0.0, T)
    if label:
        ax.set_xlabel(r"$t$ [s]")


def closed(x):
    return np.append(x, x[0])


def top_legend(fig, handles, ncol=None, y=1.0):
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, y),
               ncol=ncol or len(handles), columnspacing=1.4, handletextpad=0.6)


def systole_patch():
    return plt.Rectangle((0, 0), 1, 1, color=GREY, lw=0, label="Systole")


def line(label, color, ls="-", lw=1.1):
    return Line2D([], [], color=color, ls=ls, lw=lw, label=label)


# ---------------------------------------------------------------------------
# Figure 1: anatomy of the healthy beat
# ---------------------------------------------------------------------------
def fig_beat(results, out):
    r = load(results, "A_healthy")
    if r is None:
        return
    fig, axes = plt.subplots(2, 3, figsize=(st.DOUBLE, 104 * st.MM))
    a, b, c, d, e, f = axes.flat
    blue, red, green = "#0072B2", "#D55E00", "#009E73"

    a.plot(closed(r["V"] * 1e6), closed(r.p("pv")), color="k")
    a.set_xlabel("Cavity volume [mL]")
    a.set_ylabel(r"$p_v$ [mmHg]")
    v = r["V"] * 1e6
    a.annotate(f"SV = {v.max() - v.min():.0f} mL\nEF = {100 * (v.max() - v.min()) / v.max():.0f}%",
               xy=(0.5, 0.5), xycoords="axes fraction", ha="center", va="center", fontsize=7)

    b.plot(r.t, r.p("pv"), color="k", label=r"$p_v$")
    b.plot(r.t, r.p("par"), color=red, label=r"$p_{\mathrm{ar}}$")
    b.plot(r.t, r.p("pf"), color=blue, label=r"$\bar{\tilde p}$")
    b.set_ylabel("Pressure [mmHg]")
    b.legend(loc="center right", bbox_to_anchor=(1.0, 0.45))

    c.plot(r.t, r.p("pf"), color=blue, label=r"$\bar{\tilde p}$")
    c.plot(r.t, -r.p("lambdaBar"), color="k", ls=(0, (4.0, 1.6)),
           label=r"$-\bar\lambda$, mechanical")
    c.plot(r.t, r.p("pP"), color=green, label=r"$p_P$, storage")
    c.axhline(0.0, color="0.6", lw=0.4)
    c.set_ylabel("Pore pressure [mmHg]")
    c.set_ylim(top=1.48 * c.get_ylim()[1])    # headroom for the legend
    c.legend(loc="upper right", handlelength=1.8, labelspacing=0.3)

    d.plot(r.t, 100 * r["phi"], color=green)
    d.set_ylabel(r"Porosity $\bar\Phi$ [%]", color=green)
    d.tick_params(axis="y", colors=green, which="both")
    d2 = d.twinx()
    d2.plot(r.t, 1e3 * r["h"], color="k", ls=(0, (4.0, 1.6)))
    d2.set_ylabel(r"Wall thickness $h$ [mm]")

    e.plot(r.t, r.q("Qcor"), color=red, label=r"$q_{\mathrm{in}}$, inflow")
    e.plot(r.t, r.q("Qven"), color=blue, label=r"$Q_{\mathrm{ven}}$, drainage")
    e.axhline(0.0, color="0.6", lw=0.4)
    e.set_ylabel(r"Flow [mL min$^{-1}$]")
    e.set_ylim(top=1.32 * e.get_ylim()[1])    # headroom for the legend
    e.legend(loc="upper right", handlelength=1.8, labelspacing=0.3)

    f.plot(r.t, r.p("pc"), color="k", label=r"$p_{\mathrm{c}}$")
    f.plot(r.t, r.p("pext"), color=blue, label=r"$\bar{\tilde p}$")
    f.plot(r.t, r.p("ptm"), color=red, label=r"$p_{\mathrm{tm}}$")
    f.axhline(0.0, color="0.6", lw=0.4)
    f.set_ylabel("Terminal pressure [mmHg]")
    f.legend(loc="center right", bbox_to_anchor=(1.0, 0.56))

    for ax in (b, c, d, e, f):
        shade(ax, r)
        time_axis(ax)
    for ax, letter in zip(axes.flat, "abcdef"):
        st.panel_label(ax, letter, x=-0.16)
    fig.tight_layout(w_pad=1.2, h_pad=1.0)
    st.save(fig, os.path.join(out, "fig0d_beat"))
    plt.close(fig)
    print("  wrote fig0d_beat")


# ---------------------------------------------------------------------------
# Figure 2: prescribed coronary inflow wave
# ---------------------------------------------------------------------------
def fig_wave(results, out):
    runs = [(lab, col, load(results, lab)) for lab, col in WAVES]
    runs = [(lab, col, r) for lab, col, r in runs if r is not None]
    if not runs:
        return
    fig, axes = plt.subplots(2, 3, figsize=(st.DOUBLE, 104 * st.MM))
    a, b, c, d, e, f = axes.flat
    means, pp, swing, handles = [], [], [], []
    for lab, col, r in runs:
        qm = float(np.mean(r.q("Qcor")))
        means.append(qm)
        pp.append(float(np.mean(r.p("pP"))))
        swing.append(100 * float(np.ptp(r["phi"])))
        handles.append(line(f"{qm:.0f} mL min$^{{-1}}$", col))
        a.plot(r.t, r.q("Qcor"), color=col)
        b.plot(r.t, r.p("pP"), color=col)
        c.plot(r.t, 100 * r["phi"], color=col)
        d.plot(r.t, r.q("Qven"), color=col)
        e.plot(r.t, r.p("pf"), color=col)
    a.set_ylabel(r"Prescribed inflow [mL min$^{-1}$]")
    b.set_ylabel(r"Storage pressure $p_P$ [mmHg]")
    c.set_ylabel(r"Porosity $\bar\Phi$ [%]")
    d.set_ylabel(r"Venous drainage [mL min$^{-1}$]")
    e.set_ylabel(r"Pore pressure $\bar{\tilde p}$ [mmHg]")
    for ax in (b, d):
        ax.axhline(0.0, color="0.6", lw=0.4)
    for ax in (a, b, c, d, e):
        shade(ax, runs[0][2])
        time_axis(ax)

    green = "#009E73"
    f.plot(means, pp, "o-", color="k", ms=3.5)
    f.set_xlabel(r"Mean inflow [mL min$^{-1}$]")
    f.set_ylabel(r"Mean $p_P$ [mmHg]")
    f2 = f.twinx()
    f2.plot(means, swing, "s--", color=green, ms=3.5)
    f2.set_ylabel(r"$\bar\Phi$ excursion [pp]", color=green)
    f2.tick_params(axis="y", colors=green, which="both")

    for ax, letter in zip(axes.flat, "abcdef"):
        st.panel_label(ax, letter, x=-0.16)
    fig.tight_layout(w_pad=1.2, h_pad=1.0, rect=(0, 0, 1, 0.95))
    top_legend(fig, handles + [systole_patch()], y=0.95)
    st.save(fig, os.path.join(out, "fig0d_wave"))
    plt.close(fig)
    print("  wrote fig0d_wave")


# ---------------------------------------------------------------------------
# Figure 3: poroelastic vs proportional load
# ---------------------------------------------------------------------------
def fig_laws(results, summary, out):
    cols = [("healthy", "Healthy"), ("stenosis", "Severe valve stenosis")]
    data = {(law, c): load(results, f"C_{law}_{c}") for law in LAW_STYLE for c, _ in cols}
    if any(v is None for v in data.values()):
        return
    template = load(results, "B_wave_x1")
    fig, axes = plt.subplots(2, 2, figsize=(st.ONEHALF, 96 * st.MM), sharex=True)
    for j, (c, title) in enumerate(cols):
        top, bot = axes[0, j], axes[1, j]
        ref = data[("poro", c)]
        if template is not None and c == "healthy":
            scale = np.mean(ref.q("Qcor")) / np.mean(template.q("Qcor"))
            top.plot(template.t, scale * template.q("Qcor"), color="0.65", lw=0.9)
        for law, (_, col, ls) in LAW_STYLE.items():
            r = data[(law, c)]
            top.plot(r.t, r.q("Qcor"), color=col, ls=ls)
            bot.plot(r.t, r.p("pext"), color=col, ls=ls)
        top.axhline(0.0, color="0.6", lw=0.4)
        # The condition goes in the panel, not in a title.
        top.text(0.03, 0.95, title, transform=top.transAxes, ha="left", va="top", fontsize=7)
        note = []
        for law, (name, _, _) in LAW_STYLE.items():
            s = summary.get(f"C_{law}_{c}")
            if s:
                note.append(f"{name.split()[0]}: {s['fwd_uL']:.0f} / {s['rev_uL']:.0f}")
        if note:
            top.text(0.97, 0.05, "Forward / reverse [$\\mu$L]\n" + "\n".join(note),
                     transform=top.transAxes, ha="right", va="bottom", fontsize=6.5,
                     bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
        for ax in (top, bot):
            shade(ax, ref)
            time_axis(ax, label=ax is bot)
    axes[0, 0].set_ylabel(r"Coronary inflow [mL min$^{-1}$]")
    axes[1, 0].set_ylabel("Terminal load [mmHg]")
    for ax, letter in zip(axes.flat, "abcd"):
        st.panel_label(ax, letter, x=-0.12)
    handles = [line(name, col, ls) for name, col, ls in LAW_STYLE.values()]
    if template is not None:
        handles.append(line("Prescribed wave (same mean)", "0.65", lw=0.9))
    handles.append(systole_patch())
    fig.tight_layout(w_pad=1.2, h_pad=0.8, rect=(0, 0, 1, 0.90))
    top_legend(fig, handles, ncol=2, y=0.90)
    st.save(fig, os.path.join(out, "fig0d_laws"))
    plt.close(fig)
    print("  wrote fig0d_laws")


# ---------------------------------------------------------------------------
# Figure 4: one change at a time
# ---------------------------------------------------------------------------
def fig_pathologies(results, summary, out):
    ref = summary.get("A_healthy")
    labels = [k for k in PATHOLOGIES if k in summary]
    if ref is None or not labels:
        print("  summary.csv incomplete, fig0d_pathologies skipped")
        return
    fig = plt.figure(figsize=(st.DOUBLE, 134 * st.MM))
    gs = fig.add_gridspec(2, 12, height_ratios=[1.0, 0.90], hspace=0.52, wspace=4.0,
                          left=0.185, right=0.99, top=0.98, bottom=0.075)
    bars = [fig.add_subplot(gs[0, 0:4]), fig.add_subplot(gs[0, 4:8]),
            fig.add_subplot(gs[0, 8:12])]
    ypos = np.arange(len(labels))[::-1]
    colors = [CASES[k][2] for k in labels]

    dq = [100 * (summary[k]["Qcor_mean_mLmin"] / ref["Qcor_mean_mLmin"] - 1) for k in labels]
    bars[0].barh(ypos, dq, color=colors, height=0.62)
    bars[0].set_xlabel("Change of mean inflow [%]")

    hh = 0.31
    dpf = [summary[k]["pf_mean_mmHg"] - ref["pf_mean_mmHg"] for k in labels]
    dpp = [summary[k]["pP_mean_mmHg"] - ref["pP_mean_mmHg"] for k in labels]
    bars[1].barh(ypos + hh / 2, dpf, color=colors, height=hh)
    bars[1].barh(ypos - hh / 2, dpp, color="white", edgecolor=colors, height=hh, lw=0.8,
                 hatch="////")
    bars[1].set_xlabel("Change of mean pressure [mmHg]")
    bars[1].legend(handles=[plt.Rectangle((0, 0), 1, 1, color="0.35", label=r"$\bar{\tilde p}$"),
                            plt.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor="0.35",
                                          hatch="////", lw=0.8, label=r"$p_P$")],
                   loc="upper right", handlelength=1.4, ncol=2, columnspacing=1.0,
                   borderaxespad=0.25)

    key = "Qcor_sys_share_pct"
    ds = [summary[k][key] for k in labels]
    bars[2].barh(ypos, ds, color=colors, height=0.62)
    bars[2].axvline(ref[key], color="k", lw=0.8, ls=(0, (4.0, 1.6)))
    if min(ds) < 0.0:
        bars[2].axvline(0.0, color="k", lw=0.6)
    bars[2].legend(handles=[line("Healthy", "k", (0, (4.0, 1.6)), lw=0.8)], loc="upper left",
                   handlelength=1.8, borderaxespad=0.25)
    bars[2].set_xlabel("Systolic share of net inflow [%]")

    for i, ax in enumerate(bars):
        ax.set_ylim(-0.6, len(labels) + 0.55)    # headroom for the legends
        ax.set_yticks(ypos)
        ax.set_yticklabels([CASES[k][0] for k in labels] if i == 0 else [])
        ax.tick_params(axis="y", which="both", length=0)
        ax.yaxis.set_tick_params(which="minor", left=False, right=False)
        if i < 2:
            ax.axvline(0.0, color="k", lw=0.6)
        st.panel_label(ax, "abc"[i], x=-0.03 if i else -0.62)

    # Time courses and loop of representative cases.
    series = [("A_healthy", load(results, "A_healthy"))]
    series += [(k, load(results, k)) for k in REPRESENTATIVE]
    series = [(k, r) for k, r in series if r is not None]
    if series:
        d = fig.add_subplot(gs[1, 0:4])
        e = fig.add_subplot(gs[1, 4:8])
        f = fig.add_subplot(gs[1, 8:12])
        for k, r in series:
            _, _, col, ls = CASES[k]
            lw = 1.3 if k == "A_healthy" else 1.0
            d.plot(r.t, r.q("Qcor"), color=col, ls=ls, lw=lw)
            e.plot(r.t, r.p("pf"), color=col, ls=ls, lw=lw)
            f.plot(closed(r["V"] * 1e6), closed(r.p("pv")), color=col, ls=ls, lw=lw)
        d.axhline(0.0, color="0.6", lw=0.4)
        d.set_ylabel(r"Coronary inflow [mL min$^{-1}$]")
        e.set_ylabel(r"Pore pressure $\bar{\tilde p}$ [mmHg]")
        f.set_xlabel("Cavity volume [mL]")
        f.set_ylabel(r"$p_v$ [mmHg]")
        for ax in (d, e):
            shade(ax, series[0][1])
            time_axis(ax)
        box_d, box_f = d.get_position(), f.get_position()
        fig.legend(handles=[line(CASES[k][0], CASES[k][2], CASES[k][3],
                                 lw=1.3 if k == "A_healthy" else 1.0) for k, _ in series],
                   loc="lower center", ncol=len(series), columnspacing=1.2,
                   bbox_to_anchor=(0.5 * (box_d.x0 + box_f.x1), box_d.y1 + 0.038))
        for ax, letter in zip((d, e, f), "def"):
            st.panel_label(ax, letter, x=-0.16)
    st.save(fig, os.path.join(out, "fig0d_pathologies"))
    plt.close(fig)
    print("  wrote fig0d_pathologies")


# ---------------------------------------------------------------------------
# Table
# ---------------------------------------------------------------------------
def table(summary, out):
    rows = [k for k in CASES if k in summary]
    if not rows:
        return
    cols = [("SV_mL", "SV", "mL", "{:.0f}"),
            ("EF_pct", "EF", r"\%", "{:.0f}"),
            ("pv_max_mmHg", r"$p_v^{\max}$", "mmHg", "{:.0f}"),
            ("par_sys_mmHg", r"$p_{\mathrm{ar}}$ sys", "mmHg", "{:.0f}"),
            ("par_dia_mmHg", r"$p_{\mathrm{ar}}$ dia", "mmHg", "{:.0f}"),
            ("valve_grad_mmHg", "Gradient", "mmHg", "{:.1f}"),
            ("pf_mean_mmHg", r"$\langle\bar{\tilde p}\rangle$", "mmHg", "{:.1f}"),
            ("pP_mean_mmHg", r"$\langle p_P\rangle$", "mmHg", "{:.1f}"),
            ("phi_swing_pp", r"$\Delta\bar\Phi$", "pp", "{:.2f}"),
            ("nu_eff_mPas", r"$\nu_{\mathrm{eff}}$", "mPa\\,s", "{:.2f}"),
            ("Qcor_mean_mLmin", r"$\langle q_{\mathrm{in}}\rangle$", "mL/min", "{:.1f}"),
            ("Qcor_sys_share_pct", "Systolic share", r"\%", "{:.0f}"),
            ("fwd_uL", "Forward", r"$\mu$L", "{:.0f}"),
            ("rev_uL", "Reverse", r"$\mu$L", "{:.1f}")]
    lines = [r"\begin{tabular}{@{}l" + "r" * len(cols) + r"@{}}", r"\toprule",
             "Case & " + " & ".join(c[1] for c in cols) + r"\\",
             " & " + " & ".join(c[2] for c in cols) + r"\\", r"\midrule"]
    for k in rows:
        lines.append(CASES[k][1] + " & " +
                     " & ".join(c[3].format(summary[k][c[0]]) for c in cols) + r"\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    path = os.path.join(out, "table0d_summary.tex")
    with open(path, "w") as f:
        f.write("% Last-cycle metrics of the 0D study (plot_0d_study.py).\n")
        f.write("\n".join(lines) + "\n")
    print("  wrote table0d_summary.tex")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("results")
    ap.add_argument("figures", nargs="?")
    args = ap.parse_args()
    out = args.figures or os.path.join(args.results, "figures")
    os.makedirs(out, exist_ok=True)
    st.apply()
    summary = read_summary(args.results)
    fig_beat(args.results, out)
    fig_wave(args.results, out)
    fig_laws(args.results, summary, out)
    fig_pathologies(args.results, summary, out)
    table(summary, out)
    print(f"figures in {out}")


if __name__ == "__main__":
    main()
