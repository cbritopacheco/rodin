#!/usr/bin/env python3
"""
atrium_results.py -- figuras de resultados del artículo (estilo JFM), complemento de atrium_post.py.

    python3 atrium_results.py [--dir ~/runs/fa] [--what all] [--out figs_results]
        [--runs N:prod_N,CY:prod_CY,VE:prod_VE,TVE:prod_TVE]      # ciclos pareados, misma malla
        [--trc  N:trc_N,CY:trc_CY,VE:trc_VE,TVE:trc_TVE]          # corridas con trazadores

  effects      figura central: efecto relativo de cada ingrediente reológico con su
               intervalo del 95 % (adelgazamiento CY/N, elasticidad VE/CY, tixotropía
               TVE/VE) sobre la estasis (volumen con gamma < 1 1/s en el atrio y en la
               orejuela), la pared de la orejuela (TAWSS, OSI, ECAP = OSI/TAWSS como
               cociente de medias), la energía cinética, la disipación y, si hay
               trazadores, el tiempo de recambio de la orejuela. Pareado ciclo a ciclo
               (corridas que parten del mismo estado); effects.csv.
  turnover     edad media de la sangre en la orejuela y fracción de su volumen con
               edad > 3T contra el tiempo, con el ajuste de un volumen bien mezclado
               a(t) = tau (1 - exp(-t/tau)); la edad del atrio como referencia.
  age          mapa de la edad en el corte por la orejuela, al mismo tiempo desde el
               inicio de los trazadores, con las líneas de corriente del instante.
  exposure     esfuerzo que carga la sangre (régimen periódico del atrio): esfuerzo
               escalar medio en el atrio y esfuerzo acumulado de la sangre que sale
               por la mitral, con la desviación entre ciclos.
  aggregation  TVE en la orejuela: n/n_st(0) contra la tasa de corte local, sobre la
               curva de equilibrio n_st(gamma) (cuasi-equilibrio), y <n> de la orejuela
               contra el tiempo junto a la media de VE.

Las figuras de flujo, estasis, criterio Q, pared y energía de las corridas pareadas
las hace atrium_post.py (make_results.sh corre ambos).
"""
import argparse
import csv
import os
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atrium_post as P  # noqa: E402
from atrium_post import plt, mcolors, pv  # noqa: E402

PAIRS = [("CY", "N", "adelgazamiento", "shear thinning"),
         ("VE", "CY", "elasticidad", "elasticity"),
         ("TVE", "VE", "tixotropía", "thixotropy")]
PAIR_COLORS = {"CY": P.COLORS["CY"], "VE": P.COLORS["VE"], "TVE": P.COLORS["TVE"]}
T_975 = {2: 12.71, 3: 4.30, 4: 3.18, 5: 2.78, 6: 2.57, 7: 2.45, 8: 2.36, 9: 2.31, 10: 2.26, 11: 2.23,
         12: 2.20, 13: 2.18, 14: 2.16, 15: 2.14, 16: 2.13, 20: 2.09, 25: 2.06, 30: 2.05}


def t975(n):
    k = max(2, n)
    keys = sorted(T_975)
    return T_975[min(keys, key=lambda x: abs(x - k))] if k not in T_975 else T_975[k]


def paired(a, b):
    """Efecto relativo medio a/b - 1 y medio ancho del intervalo del 95 %, ciclo a ciclo."""
    r = np.asarray(a) / np.asarray(b) - 1
    n = len(r)
    if n < 2:
        return float(r.mean()), np.nan
    return float(r.mean()), float(t975(n) * r.std(ddof=1) / np.sqrt(n))


# ------------------------------------------------------------------ trazadores (CSV)
class Tracer:
    """Serie temporal de una corrida con trazadores, con el tiempo desde su inicio."""

    def __init__(self, label, prefix, period):
        byt = {}
        for q in P.parts(prefix):
            for r in csv.DictReader(open(q + ".csv")):
                byt[round(float(r["t"]), 9)] = r
        rows = [byt[t] for t in sorted(byt)]
        self.label, self.prefix, self.T = label, prefix, period
        self.S = {k: np.array([float(r.get(k) or "nan") for r in rows]) for k in rows[0]}
        t = self.S["t"]
        self.dt = float(np.median(np.diff(t)))
        self.t0 = t[0] - self.dt
        self.tr = t - self.t0                                  # tiempo desde el inicio de los trazadores
        self.k = np.floor(self.tr / period - 1e-9).astype(int)  # ciclo desde el inicio, 0, 1, ...
        steps = int(round(period / self.dt))
        self.ncyc = int(np.sum(np.bincount(self.k) == steps))
        self.run = P.Run(label, prefix, period)

    def per_cycle(self, key, kind="mean", K=None):
        K = self.ncyc if K is None else K
        out = []
        for c in range(K):
            s = self.k == c
            v = self.S[key][s]
            if kind == "out":
                q = np.where(self.S["qOut"][s] > 0, self.S["qOut"][s], 0) * np.isfinite(v)
                out.append(np.sum(q * np.nan_to_num(v)) / q.sum() if q.sum() > 0 else np.nan)
            else:
                out.append(np.nanmean(v))
        return np.array(out)

    def frame_at(self, trel):
        """Cuadro guardado más cercano al tiempo trel desde el inicio: ((c, ph), t)."""
        best = None
        for (c, ph) in self.run.frames:
            t = (c - 1) * self.T + ph - self.t0
            if best is None or abs(t - trel) < abs(best[1] - trel):
                best = ((c, ph), t)
        return best


def turnover_fit(t, a):
    from scipy.optimize import curve_fit
    (tau,), cov = curve_fit(lambda t, tau: tau * (1 - np.exp(-t / tau)), t, a, p0=[2 * a[-1]], maxfev=20000)
    return float(tau), float(np.sqrt(cov[0, 0]))


# ------------------------------------------------------------------ effects
def stasis_per_cycle(run, cycles, phases, lump, laa, thr=1.0):
    out = {"atrio": [], "orejuela": []}
    for c in cycles:
        va, vl = 0.0, 0.0
        for ph in phases:
            low = run.field("shear_rate", c, ph) < thr
            va += np.sum(lump[low]) / lump.sum()
            vl += np.sum((lump * laa)[low]) / np.sum(lump * laa)
        out["atrio"].append(va / len(phases))
        out["orejuela"].append(vl / len(phases))
    return {k: np.array(v) for k, v in out.items()}


def wall_per_cycle(run, lab, W, cycles, period):
    elastic = run.has("psi_diagonal")
    if lab == "N":
        eta = lambda g: np.full_like(g, P.ETAINF)  # noqa: E731
    elif elastic:
        eta = lambda g: np.full_like(g, P.ETAPL)  # noqa: E731
    else:
        eta = P.eta_cy
    A = W["area"][W["laa"]]
    res = {"TAWSS": [], "OSI": [], "ECAP": []}
    for c in cycles:
        frs = [f for f in P.frames_in(run, [c], period) if f[1] == c]
        sv, sm = 0, 0
        for (_, cc, ph) in frs:
            tw = P.wall_shear(W, run.field("velocity", cc, ph), eta, P.conformation(run, cc, ph) if elastic else None)
            sv, sm = sv + tw, sm + np.linalg.norm(tw, axis=1)
        tawss = sm / len(frs)
        osi = 0.5 * (1 - np.linalg.norm(sv / len(frs), axis=1) / np.maximum(tawss, 1e-12))
        tm = np.sum(A * tawss[W["laa"]]) / A.sum()
        om = np.sum(A * osi[W["laa"]]) / A.sum()
        res["TAWSS"].append(tm)
        res["OSI"].append(om)
        res["ECAP"].append(om / tm)
    return {k: np.array(v) for k, v in res.items()}


def fig_effects(out, a, runs, mesh, st, cycles, phases, trc):
    lump = P.lumped_volume(mesh)
    laa = (np.linalg.norm(np.asarray(mesh.points) - st.laa_c, axis=1) < st.laa_r).astype(float)
    W = P.wall_setup(mesh, st)
    M = {}
    for lab, r in runs.items():
        sel = lambda c: r.S["cycle"].astype(int) == c  # noqa: E731
        s = stasis_per_cycle(r, cycles, phases, lump, laa)
        w = wall_per_cycle(r, lab, W, cycles, a.period)
        M[lab] = {
            "Va": s["atrio"], "Vl": s["orejuela"],
            "TAWSS": w["TAWSS"], "OSI": w["OSI"], "ECAP": w["ECAP"],
            "Ek": np.array([r.S["kineticEnergy"][sel(c)].mean() for c in cycles]),
            "D": np.array([(r.S["viscousDissipation"][sel(c)] + r.S.get("polymerPower", 0 * r.S["t"])[sel(c)]).mean()
                           for c in cycles]),
        }
        print(f"    {lab}: listo")
    rows = [("Va", r"$V_{\dot\gamma<1}$, atrio" if a.es else r"$V_{\dot\gamma<1}$, atrium"),
            ("Vl", r"$V_{\dot\gamma<1}$, orejuela" if a.es else r"$V_{\dot\gamma<1}$, appendage"),
            ("TAWSS", "TAWSS, orejuela" if a.es else "TAWSS, appendage"),
            ("OSI", "OSI, orejuela" if a.es else "OSI, appendage"),
            ("ECAP", "ECAP, orejuela" if a.es else "ECAP, appendage"),
            ("Ek", r"$E_k$"),
            ("D", r"$\mathcal{D}$")]
    eff = {}
    for key, _ in rows:
        for x, y, _, _ in PAIRS:
            if x in M and y in M:
                eff[(key, x)] = paired(M[x][key], M[y][key])
    # Tiempo de recambio de la orejuela, con los mismos ciclos desde el inicio de los trazadores.
    if trc:
        K = min(t.ncyc for t in trc.values())
        tau = {}
        for lab, t in trc.items():
            ac = t.per_cycle("regionMeanAge", K=K)
            tc = (np.arange(K) + 0.5) * a.period
            tau[lab] = turnover_fit(tc, ac)
        rows.append(("tau", r"$\tau$, orejuela" if a.es else r"$\tau$, appendage"))
        for x, y, _, _ in PAIRS:
            if x in tau and y in tau:
                (tx, ex), (ty, ey) = tau[x], tau[y]
                r_ = tx / ty
                eff[("tau", x)] = (r_ - 1, 1.96 * r_ * np.hypot(ex / tx, ey / ty))
        print("    tau orejuela (s, %d ciclos): " % K + ", ".join(f"{k} {v[0]:.1f}±{v[1]:.1f}" for k, v in tau.items()))
    with open(os.path.join(out, "effects.csv"), "w") as f:
        f.write("metric,effect,mean_percent,ci95_percent\n")
        for (key, x), (m, h) in eff.items():
            f.write(f"{key},{x},{100 * m:.3f},{100 * h:.3f}\n")
    print("  effects.csv")
    for (key, x), (m, h) in eff.items():
        print(f"    {key:>6s} {x:>3s}: {100 * m:+6.1f} ± {100 * h:4.1f} %")

    fig, ax = plt.subplots(figsize=(P.JFM_WIDTH, 0.33 * len(rows) + 0.75), constrained_layout=True)
    yl = []
    for i, (key, name) in enumerate(rows):
        y0 = len(rows) - 1 - i
        yl.append((y0, name))
        if i % 2 == 0:
            ax.axhspan(y0 - 0.5, y0 + 0.5, color="0.965", lw=0, zorder=0)
        for j, (x, _, es, en) in enumerate(PAIRS):
            if (key, x) not in eff:
                continue
            m, h = eff[(key, x)]
            yy = y0 + (1 - j) * 0.22
            ax.errorbar(100 * m, yy, xerr=None if np.isnan(h) else 100 * h, fmt="o", ms=3.6, color=PAIR_COLORS[x],
                        mfc=PAIR_COLORS[x], mec="white", mew=0.4, elinewidth=1.0, capsize=0,
                        label=(es if a.es else en) if i == 0 else None, zorder=3)
    ax.axvline(0, color="k", lw=0.6, zorder=1)
    ax.axvspan(-5, 5, color="0.88", lw=0, zorder=0.5)
    ax.set_yticks([y for y, _ in yl])
    ax.set_yticklabels([n for _, n in yl])
    ax.tick_params(axis="y", which="both", left=False, right=False)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel("efecto relativo (%)" if a.es else "relative effect (%)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, handletextpad=0.2, columnspacing=1.2)
    P.save(fig, out, "effects")


# ------------------------------------------------------------------ turnover
def fig_turnover(out, a, trc):
    K = min(t.ncyc for t in trc.values())
    fig, ax = plt.subplots(1, 2, figsize=(P.JFM_WIDTH, 2.15), constrained_layout=True)
    for lab, t in trc.items():
        col = P.COLORS.get(lab)
        x = t.tr / a.period
        ax[0].plot(x, t.S["regionMeanAge"], color=col, lw=0.9, label=lab)
        ax[0].plot(x, t.S["meanAge"], color=col, lw=0.6, alpha=0.55)
        ac = t.per_cycle("regionMeanAge", K=K)
        tc = (np.arange(K) + 0.5) * a.period
        tau, _ = turnover_fit(tc, ac)
        xx = np.linspace(0, x.max(), 200)
        ax[0].plot(xx, tau * (1 - np.exp(-xx * a.period / tau)), color=col, lw=0.6, ls="--")
        ax[1].plot(x, 100 * t.S["regionAgeAbove"], color=col, lw=0.9, label=lab)
    ax[0].plot(xx, xx * a.period, color="0.6", lw=0.5, ls=":")
    ax[0].text(0.97, 0.06, "atrio" if a.es else "atrium", transform=ax[0].transAxes, ha="right", fontsize=7,
               color="0.4")
    ax[0].set_xlabel(r"$t/T$")
    ax[0].set_ylabel(r"$\langle a\rangle$ (s)")
    ax[1].set_xlabel(r"$t/T$")
    ax[1].set_ylabel(r"$V(a>3T)/V_{\rm LAA}$ (%)")
    ax[1].set_ylim(0, 100)
    for k, x_ in enumerate(ax):
        x_.set_xlim(0, None)
        P.panel(x_, k)
    ax[0].legend(loc="upper left", handlelength=1.4)
    P.save(fig, out, "turnover")


# ------------------------------------------------------------------ age map
def fig_age(out, a, trc, mesh, st):
    K = min(t.ncyc for t in trc.values())
    w = 18e-3
    S, R, probe0, mask = st.plane_grid(mesh, h=1.2e-4, window=(-w, w, -w, w))
    data, vmax = {}, 0
    for lab, t in trc.items():
        (key, tt) = t.frame_at(K * a.period)
        c, ph = key
        f = {"age": t.run.field("age", c, ph), "velocity": t.run.field("velocity", c, ph)}
        if f["age"] is None:
            print(f"  age: {lab} no tiene el campo age")
            return
        pr = pv.PolyData(probe0.points).sample(P.attach(mesh, f))
        ag = st.project(pr, "age", S.shape, mask)
        uv = st.project(pr, "velocity", S.shape, mask)
        data[lab] = (ag, uv, tt)
        vmax = max(vmax, float(np.percentile(ag.compressed(), 99)))
    ncol = len(data)
    colw = (P.JFM_WIDTH - 0.8) / ncol
    fig, ax = plt.subplots(1, ncol, figsize=(P.JFM_WIDTH, colw + 0.45), constrained_layout=True, squeeze=False)
    for j, (lab, (ag, uv, tt)) in enumerate(data.items()):
        x = ax[0, j]
        im = P.imshow(x, S, R, ag, cmap="magma", vmin=0, vmax=vmax)
        x.streamplot(S, R, uv[0].filled(np.nan), uv[1].filled(np.nan), density=0.8, color=(1, 1, 1, 0.55),
                     linewidth=0.3, arrowsize=0.4)
        P.outline(x, mask, S, R)
        x.set_title(lab)
        x.set_aspect("equal")
        x.set_xlim(S.min(), S.max())
        x.set_ylim(R.min(), R.max())
        x.axis("off")
        P.panel(x, j)
    fig.colorbar(im, ax=ax[0, :], shrink=0.85, pad=0.01).set_label(r"$a$ (s)")
    P.scalebar(ax[0, 0], S, R, length=5)
    fig.text(0.01, 0.0, rf"$t={tt / a.period:.1f}\,T$" + (" desde el inicio de los trazadores" if a.es else
                                                         " after the release of the tracers"),
             fontsize=7, color="0.35")
    P.save(fig, out, "age_laa")


# ------------------------------------------------------------------ exposure
def fig_exposure(out, a, trc):
    K = min(t.ncyc for t in trc.values())
    c0 = min(a.periodic_from, K - 1)
    labs = list(trc)
    vals = {}
    for lab, t in trc.items():
        vals[lab] = (t.per_cycle("meanScalarStress", K=K)[c0:], t.per_cycle("outflowAccumulation", "out", K=K)[c0:])
    fig, ax = plt.subplots(1, 2, figsize=(P.JFM_WIDTH * 0.8, 1.9), constrained_layout=True)
    x = np.arange(len(labs))
    names = [r"$\langle\tau_s\rangle$ (Pa)", r"$\int\tau_s\,\mathrm{d}t$ " + ("salida (Pa s)" if a.es else "outflow (Pa s)")]
    for i in range(2):
        m = np.array([vals[l][i].mean() for l in labs])
        e = np.array([vals[l][i].std(ddof=1) if len(vals[l][i]) > 1 else 0 for l in labs])
        ax[i].bar(x, m, 0.62, yerr=e, color=[P.COLORS.get(l) for l in labs], error_kw=dict(lw=0.6, capsize=1.5))
        ref = m[labs.index("N")] if "N" in labs else None
        for xi, mi, ei in zip(x, m, e):
            if ref and labs[xi] != "N":
                ax[i].text(xi, mi + ei + 0.015 * m.max(), f"{100 * (mi / ref - 1):+.0f}%", ha="center",
                           va="bottom", fontsize=7)
        ax[i].set_xticks(x)
        ax[i].set_xticklabels(labs)
        ax[i].tick_params(axis="x", which="minor", bottom=False, top=False)
        ax[i].set_ylabel(names[i])
        ax[i].set_ylim(0, (m + e).max() * 1.2)
        P.panel(ax[i], i, x=-0.25, y=1.0)
    P.save(fig, out, "exposure")


# ------------------------------------------------------------------ aggregation
def fig_aggregation(out, a, trc, mesh, st):
    if "TVE" not in trc:
        print("  aggregation: falta TVE con trazadores")
        return
    t = trc["TVE"]
    ns0 = float(P.n_st(0.0))
    inside = np.linalg.norm(np.asarray(mesh.points) - st.laa_c, axis=1) < st.laa_r
    lump = P.lumped_volume(mesh) * inside
    # (b) <n> de la orejuela en el tiempo, TVE y VE.
    series = {}
    for lab in ("TVE", "VE"):
        if lab not in trc or not trc[lab].run.has("aggregate_size"):
            continue
        r = trc[lab]
        pts = sorted(((c - 1) * a.period + ph - r.t0, c, ph) for (c, ph) in r.run.frames)
        series[lab] = (np.array([p[0] for p in pts]) / a.period,
                       np.array([np.sum(lump * r.run.field("aggregate_size", c, ph)) / lump.sum()
                                 for (_, c, ph) in pts]) / ns0)
    # (a) Instantánea del final: n contra la tasa de corte local en la orejuela.
    (c, ph), tt = t.frame_at(t.tr.max())
    n = t.run.field("aggregate_size", c, ph)[inside] / ns0
    g = t.run.field("shear_rate", c, ph)[inside]
    age = t.run.field("age", c, ph)
    age = age[inside] if age is not None else None
    rng = np.random.default_rng(1)
    k = rng.choice(len(n), min(len(n), 6000), replace=False)
    fig, ax = plt.subplots(1, 2, figsize=(P.JFM_WIDTH, 2.2), constrained_layout=True)
    sc = ax[0].scatter(np.maximum(g[k], 1e-3), n[k], s=1.2, c=age[k] if age is not None else "0.3",
                       cmap="magma", lw=0, rasterized=True, alpha=0.8)
    gg = np.logspace(-3, 3, 300)
    ax[0].plot(gg, P.n_st(gg) / ns0, color="k", lw=0.9, label=r"$n_{\rm st}(\dot\gamma)$")
    ax[0].set_xscale("log")
    ax[0].set_xlim(1e-2, 3e2)
    ax[0].set_ylim(0, 1.05)
    ax[0].set_xlabel(r"$\dot\gamma$ (s$^{-1}$)")
    ax[0].set_ylabel(r"$n/n_{\rm st}(0)$")
    ax[0].legend(loc="lower left")
    if age is not None:
        fig.colorbar(sc, ax=ax[0], pad=0.01, shrink=0.9).set_label(r"$a$ (s)")
    for lab, (x, y) in series.items():
        ax[1].plot(x, y, color=P.COLORS[lab], lw=0.9, label=lab)
    ax[1].set_xlabel(r"$t/T$")
    ax[1].set_ylabel(r"$\langle n\rangle_{\rm LAA}/n_{\rm st}(0)$")
    ax[1].legend(loc="best")
    for i in range(2):
        P.panel(ax[i], i)
    P.save(fig, out, "aggregation")
    if "TVE" in series:
        x, y = series["TVE"]
        last = x > x.max() - 10
        print(f"    <n>/n_st(0) orejuela TVE, últimos 10 ciclos: {y[last].mean():.3f}"
              + (f"; VE: {series['VE'][1].mean():.3f}" if "VE" in series else ""))


# ------------------------------------------------------------------ principal
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.expanduser("~/runs/fa"))
    ap.add_argument("--runs", default="N:prod_N,CY:prod_CY,VE:prod_VE,TVE:prod_TVE")
    ap.add_argument("--trc", default="N:trc_N,CY:trc_CY,VE:trc_VE,TVE:trc_TVE")
    ap.add_argument("--mesh", default="Atrium.mesh")
    ap.add_argument("--laa", default="44,188.4,-197.3,13")
    ap.add_argument("--what", default="all", help="effects,turnover,age,exposure,aggregation")
    ap.add_argument("--skip", type=int, default=2)
    ap.add_argument("--period", type=float, default=0.85)
    ap.add_argument("--periodic-from", type=int, default=4, help="ciclo (desde los trazadores) del régimen del atrio")
    ap.add_argument("--lang", default="en", choices=("es", "en"))
    ap.add_argument("--usetex", action="store_true")
    ap.add_argument("--out", default="figs_results")
    a = ap.parse_args()
    a.es = a.lang == "es"
    P.style(a.usetex)
    what = set(("effects,turnover,age,exposure,aggregation" if a.what == "all" else a.what).split(","))
    os.chdir(os.path.expanduser(a.dir))
    os.makedirs(a.out, exist_ok=True)
    st = P.Setting(a.mesh, [float(x) for x in a.laa.split(",")])
    trc = {}
    for item in a.trc.split(","):
        lab, pre = item.split(":", 1)
        if os.path.exists(P.parts(pre)[0] + ".csv") and os.path.getsize(P.parts(pre)[0] + ".csv") > 0:
            trc[lab] = Tracer(lab, pre, a.period)
    if trc:
        print("Trazadores: " + ", ".join(f"{k}={v.prefix} ({v.ncyc} ciclos)" for k, v in trc.items()))
    mesh = None
    if "effects" in what:
        labels = dict(x.split(":", 1) for x in a.runs.split(","))
        runs = {k: P.Run(k, v, a.period) for k, v in labels.items() if os.path.exists(P.parts(v)[0] + ".csv")}
        cycles, phases = P.common_cycles(runs, a.period, a.skip)
        print(f"Corridas pareadas: ciclos {cycles[0]}-{cycles[-1]} (n = {len(cycles)}), {len(phases)} fases")
        mesh = P.read_mesh(runs[list(runs)[0]])
        fig_effects(a.out, a, runs, mesh, st, cycles, phases, trc)
    if not trc:
        if what - {"effects"}:
            print("  sin corridas con trazadores: se omiten turnover, age, exposure y aggregation")
        return
    if mesh is None:
        mesh = P.read_mesh(next(iter(trc.values())).run)
    if "turnover" in what:
        fig_turnover(a.out, a, trc)
    if "age" in what:
        fig_age(a.out, a, trc, mesh, st)
    if "exposure" in what:
        fig_exposure(a.out, a, trc)
    if "aggregation" in what:
        fig_aggregation(a.out, a, trc, mesh, st)


if __name__ == "__main__":
    main()
