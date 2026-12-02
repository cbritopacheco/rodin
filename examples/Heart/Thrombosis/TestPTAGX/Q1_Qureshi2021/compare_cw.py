#!/usr/bin/env python3
"""PTAGX-c final contra Qureshi et al. (CinC 2021) en una sola orejuela.

Por qué CW (chicken wing): es la morfología más común en la clínica y es la que,
en la Tabla 1 del artículo, separa mejor los dos ritmos: en RS el trombo se lava
(Fn_res 0.1 uM, lavado a los 28 s) y en FA se forma (t_TF 17 s, Fn_res 3.7 uM).
Las otras tres orejuelas o retienen en los dos ritmos (WS, BR) o lavan más tarde
(CA). Si un modelo no reproduce el contraste en CW, no lo va a reproducir en
ninguna.

Corre, en la misma geometría, ritmo sinusal (SR) y fibrilación (AF):

  qureshi     la cinética del artículo (trazador pasivo, fibrina que se mueve);
  c1          PTAGX-c tal como estaba (OSI en E, umbral 0.4 Pa, trombomodulina
              pagada por antitrombina, dosis por convención);
  final       PTAGX-c final (nota del 1 de diciembre de 2026): antitrombina por
              cierre algebraico, trombomodulina solo sobre T, E sin OSI con un
              umbral fijado por el propio flujo, entrada débil en venas y
              mitral, X inicial en su estado periódico, dosis j_X explícita.

con dos protocolos:

  P2          la semilla de trombina de Qureshi (90 nM, en P2), 60 s: el mismo
              protocolo del artículo, para comparar con su Tabla 1;
  noseed      sin semilla: iniciación desde la pared, que es para lo que existe
              el modelo nuevo (no aplica a qureshi, que no tiene fuente).

El umbral de activación del modelo final se fija una sola vez, con el flujo en
RS: tau_a = r * (TAWSS media de la pared del cuerpo auricular), w_a = r_w * esa
media. La FA usa ese mismo umbral absoluto. Así el endotelio está "adaptado" al
flujo sano y la FA, con menos cizalle, activa más pared. Renormalizar por ritmo
borraría justamente el contraste que se quiere medir.

Escribe <out>/summary.md (tabla contra la Tabla 1 y criterios), y figuras
series_P2.png, series_noseed.png, campos_P2_<ritmo>.png y activacion.png.
"""
import argparse
import json
import os
import re
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
import ptagx_common as px  # noqa: E402
import run_Q1 as q1  # noqa: E402

pc = px.pc
J_KASTRUP = 4.0e-13          # mol m^-2 s^-1, la única densidad de FT medida
BURST = 1.0e-4               # 100 nM de trombina = encendido
RHYTHMS = ("SR", "AF")
LAB = {"SR": "RS", "AF": "FA"}
MODELS = ("qureshi", "c1", "final")
COLOR = {"qureshi": "#6b6b6b", "c1": "#2a6fdb", "final": "#d1495b"}
NAME = {"qureshi": "Qureshi (réplica)", "c1": "PTAGX-c anterior", "final": "PTAGX-c final"}


def parse():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(HERE, "results_cw"))
    ap.add_argument("--shape", default="CW")
    ap.add_argument("--exe-x", default=px.EXE_X)
    ap.add_argument("--mpirun", default=os.environ.get("PTAGP_MPIRUN", "mpirun -n 1"))
    ap.add_argument("--jobs", type=int, default=10)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--plot-only", action="store_true")
    ap.add_argument("--warmup", type=int, default=3, help="ciclos de solo flujo")
    ap.add_argument("--cycles", type=int, default=60, help="segundos con semilla (Qureshi: 60)")
    ap.add_argument("--cycles-noseed", type=int, default=120, help="segundos sin semilla")
    ap.add_argument("--substeps", type=int, default=4)
    ap.add_argument("--calib-cycles", type=int, default=4)
    ap.add_argument("--jx", type=float, default=1.0, help="j_X del modelo final, en unidades de Kastrup")
    ap.add_argument("--tau-rel", type=float, default=0.5)
    ap.add_argument("--tau-w-rel", type=float, default=0.25)
    ap.add_argument("--no-noseed", action="store_true", help="solo el protocolo con semilla")
    return ap.parse_args()


def calibration(args):
    """Velocidad de la pared de la orejuela (la de run_Q1): se reusa si existe."""
    p = os.path.join(args.out, "calibration.json")
    if os.path.exists(p):
        return json.load(open(p))
    for cand in ("results_pc9", "results"):
        c = os.path.join(HERE, cand, "calibration.json")
        if os.path.exists(c):
            shutil.copy(c, p)
            print(f"== calibración reusada de {cand}/", flush=True)
            return json.load(open(p))
    print("== calibrando la pared de la orejuela (CW, solo flujo)", flush=True)
    return q1.calib(args, args.out)


def tau_probe(args, cal):
    """Umbral absoluto del modelo final, con el flujo de RS."""
    name = f"tau_probe_{args.shape}_SR"
    o = dict(q1.flow_options(args.shape, "SR", cal["SR"]["wall"]),
             ptag_flow_cycles=args.warmup, ptag_species_cycles=0, ptag_kinetics=False,
             ptag_replay=False, ptag_e_osi=False, ptag_tau_a_rel=args.tau_rel,
             ptag_tau_w_rel=args.tau_w_rel)
    q1.run(args, args.out, name, o)
    log = open(os.path.join(args.out, name, "log.txt")).read()
    m = re.findall(r"\[activation\] body-wall mean TAWSS = ([0-9.eE+-]+) Pa -> tau_a = "
                   r"([0-9.eE+-]+) Pa, w_a = ([0-9.eE+-]+) Pa", log)
    if not m:
        sys.exit(f"no encontré el umbral en {name}/log.txt")
    ref, tau, w = (float(x) for x in m[-1])
    print(f"== umbral (RS): TAWSS media del cuerpo {ref:.4f} Pa -> tau_a {tau:.4f} Pa, "
          f"w_a {w:.4f} Pa", flush=True)
    return ref, tau, w


def kinetics_of(model, tau, w, jx):
    if model == "qureshi":
        return dict(q1.QURESHI)
    if model == "c1":
        return q1.ptagx_options(px.MODEL_C1)
    f = px.FINAL
    return q1.ptagx_options(f, ptag_a_closure=True, ptag_tm_at=False, ptag_e_osi=False,
                            ptag_tau_a=tau, ptag_tau_w=w, ptag_weak_inflow=True,
                            ptag_x_init_steady=True, ptag_j_x=jx * J_KASTRUP,
                            ptag_k_xi=f.get("k_xi", 0.0))


def cases_of(args, cal, tau, w):
    seed = json.load(open(os.path.join(q1.MESH, f"Q_{args.shape}.json")))["seeds"]["P2"]
    cases = {}
    for m in MODELS:
        for rh in RHYTHMS:
            base = dict(q1.flow_options(args.shape, rh, cal[rh]["wall"]), **kinetics_of(m, tau, w, args.jx),
                        ptag_flow_cycles=args.warmup, ptag_replay=True,
                        ptag_species_substeps=args.substeps)
            cases[f"{m}_{rh}_P2"] = dict(base, ptag_seed=(seed[0], seed[1], q1.SEED_R, q1.SEED_T),
                                         ptag_species_cycles=args.cycles)
            if m != "qureshi" and not args.no_noseed:
                cases[f"{m}_{rh}_noseed"] = dict(base, ptag_species_cycles=args.cycles_noseed)
    return cases


def series(csv, warmup):
    d = pc.read_csv(csv)
    t = d["t"] - warmup
    m = t >= -1e-9
    r = {k: np.asarray(v)[m] for k, v in d.items()}
    r["tau"] = t[m]
    r["outF"] = r["intF"] - r["laaF"]
    return r


def metrics(r, g0):
    """Métricas de Qureshi (máximo de fibrina en la orejuela) y las propias."""
    tf_thr, wash_thr = 0.8 * g0, 0.5e-3
    t, F = r["tau"], r["laaMaxF"]
    tTF = pc.first_time(t, F >= tf_thr)
    ipk = int(np.argmax(F))
    after = np.flatnonzero(F[ipk:] < wash_thr)
    tw = float(t[ipk + after[0]]) if (after.size and F[ipk] >= wash_thr) else np.nan
    ign = pc.first_time(t, r["maxT"] >= BURST)
    ign_laa = pc.first_time(t, r["laaMaxT"] >= BURST)
    tot = r["intF"][-1]
    return dict(Vmean=100 * float(np.mean(r["laaMeanU"])), Fn_res=1e3 * float(F[-1]),
                Fn_peak=1e3 * float(F.max()), t_TF=tTF, t_wash=tw, laaF=float(r["laaF"][-1]),
                outF=float(r["outF"][-1]), frac_out=float(r["outF"][-1] / tot) if tot > 0 else 0.0,
                ign=ign, ign_laa=ign_laa, Tmax_end=1e6 * float(r["laaMaxT"][-1]), tf_thr=tf_thr)


def fmt(x, f="{:.1f}", none="no"):
    return none if x is None or not np.isfinite(x) else f.format(x)


def plot_series(R, proto, args, plt, qref):
    fig, axs = plt.subplots(3, 2, figsize=(10, 8), sharex="col")
    for j, rh in enumerate(RHYTHMS):
        for m in MODELS:
            r = R.get((m, rh, proto))
            if r is None:
                continue
            ls = "--" if m == "qureshi" else "-"
            axs[0, j].plot(r["tau"], 1e3 * r["laaMaxF"], ls, color=COLOR[m], lw=1.6, label=NAME[m])
            axs[1, j].semilogy(r["tau"], np.maximum(1e6 * r["laaMaxT"], 1e-3), ls, color=COLOR[m], lw=1.6)
            axs[2, j].plot(r["tau"], r["outF"], ls, color=COLOR[m], lw=1.6)
        axs[0, j].axhline(3.6, color="#999", lw=0.8, ls=":")
        axs[0, j].axhline(0.5, color="#999", lw=0.8, ls=":")
        axs[1, j].axhline(100, color="#999", lw=0.8, ls=":")
        if proto == "P2":
            v = qref[rh]
            if v is not None:
                axs[0, j].axvline(v, color="k", lw=0.9, ls="-.")
                axs[0, j].annotate("Qureshi: " + ("lavado" if rh == "SR" else "t_TF"),
                                   (v, axs[0, j].get_ylim()[1] * 0.9), fontsize=7)
        axs[0, j].set_title(f"{LAB[rh]}: fibrina máx. en la orejuela (µM)", fontsize=9)
        axs[1, j].set_title(f"{LAB[rh]}: trombina máx. en la orejuela (nM)", fontsize=9)
        axs[2, j].set_title(f"{LAB[rh]}: fibrina fuera de la orejuela (mol/m)", fontsize=9)
        axs[2, j].set_xlabel("t desde el inicio de las especies (s)")
    axs[0, 0].legend(fontsize=8)
    fig.suptitle(f"{args.shape}, protocolo {'semilla P2 (Qureshi)' if proto == 'P2' else 'sin semilla'}",
                 fontsize=10)
    fig.tight_layout()
    p = os.path.join(args.out, f"series_{proto}.png")
    fig.savefig(p)
    plt.close(fig)
    return p


def plot_fields(args, plt, field, proto, times, fname, title, zoom=False):
    import matplotlib.tri as mtri
    import quicklook as ql
    rows = []
    for m in MODELS:
        for rh in RHYTHMS:
            d = os.path.join(args.out, f"{m}_{rh}_{proto}")
            r = ql.load_field(d, field, times, args.warmup)
            if r is not None:
                rows.append((f"{NAME[m]}, {LAB[rh]}", r))
    if not rows:
        return None
    vmax = max((np.max(v) for _, (_, _, o) in rows for _, v in o if v is not None), default=1.0) or 1.0
    laa = np.loadtxt(os.path.join(q1.MESH, f"Q_{args.shape}_laa.txt"))
    fig, axs = plt.subplots(len(rows), len(times), figsize=(2.6 * len(times), 2.1 * len(rows) + 0.5),
                            squeeze=False)
    im = None
    for i, (lab, (xy, tri, snaps)) in enumerate(rows):
        T = mtri.Triangulation(xy[:, 0], xy[:, 1], tri)
        for j, (t, v) in enumerate(snaps):
            ax = axs[i, j]
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            if v is None:
                ax.text(0.5, 0.5, "aún no llega", ha="center", va="center", transform=ax.transAxes)
            else:
                im = ax.tripcolor(T, v, shading="gouraud", cmap="viridis", vmin=0, vmax=vmax)
                ax.plot(laa[:, 0], laa[:, 1], color="white", lw=0.6)
                if zoom:  # the layer is 0.5 mm thick: show the appendage only
                    pad = 0.3 * np.ptp(laa, axis=0).max()
                    ax.set_xlim(laa[:, 0].min() - pad, laa[:, 0].max() + pad)
                    ax.set_ylim(laa[:, 1].min() - pad, laa[:, 1].max() + pad)
            if i == 0:
                ax.set_title(f"t = {t:.0f} s", fontsize=9)
            if j == 0:
                ax.set_ylabel(lab, fontsize=8)
    if im is not None:
        fig.colorbar(im, ax=axs, shrink=0.8, pad=0.01).set_label(field)
    fig.suptitle(title, fontsize=10)
    p = os.path.join(args.out, fname)
    fig.savefig(p, bbox_inches="tight")
    plt.close(fig)
    return p


def main():
    args = parse()
    args.out = os.path.abspath(args.out)
    os.makedirs(args.out, exist_ok=True)
    cal = calibration(args)
    ref, tau, w = tau_probe(args, cal)
    cases = cases_of(args, cal, tau, w)
    print(f"== {len(cases)} corridas en {args.shape} ({args.jobs} a la vez)", flush=True)
    csvs = q1.run_many(args, args.out, cases)

    g0 = {"qureshi": q1.QURESHI["ptag_fibrinogen"], "c1": px.K["G0"], "final": px.K["G0"]}
    R, M = {}, {}
    for n, c in csvs.items():
        m, rh, proto = n.split("_")
        try:
            R[(m, rh, proto)] = series(c, args.warmup)
            M[(m, rh, proto)] = metrics(R[(m, rh, proto)], g0[m])
        except Exception as e:
            print(f"  (se omite {n}: {e})", flush=True)

    tab = q1.TABLE1[args.shape]
    Q = {"SR": dict(Vmean=tab[0], Fn_res=tab[1], t_wash=tab[2]),
         "AF": dict(Vmean=tab[3], Fn_res=tab[4], t_TF=tab[5])}
    L = [f"Geometría {args.shape} de Qureshi et al. (CinC 2021). Umbral de activación del modelo "
         f"final, fijado con el flujo de RS: TAWSS media del cuerpo {ref:.4f} Pa, "
         f"tau_a = {tau:.4f} Pa, w_a = {w:.4f} Pa (el mismo en FA). Dosis del modelo final: "
         f"j_X = {args.jx:g} x {J_KASTRUP:.0e} mol/m2/s.", "",
         "## Protocolo de Qureshi (semilla de 90 nM en P2, 60 s)", "",
         "Umbral de trombo: 80 % del fibrinógeno de cada modelo (Qureshi: 3.6 uM; PTAGX: 5.9 uM). "
         "Lavado: máximo en la orejuela bajo 0.5 uM.", "",
         "| modelo | ritmo | Vmean (cm/s) [Q] | Fn peak (uM) | Fn_res 60 s (uM) [Q] | t_TF (s) [Q] | "
         "lavado (s) [Q] | fibrina fuera de la orejuela |",
         "|---|---|---|---|---|---|---|---|"]
    for m in MODELS:
        for rh in RHYTHMS:
            x = M.get((m, rh, "P2"))
            if x is None:
                continue
            q = Q[rh]
            L.append(f"| {NAME[m]} | {LAB[rh]} | {x['Vmean']:.3f} [{q['Vmean']}] | {x['Fn_peak']:.2f} | "
                     f"{x['Fn_res']:.2f} [{q['Fn_res']}] | {fmt(x['t_TF'])} [{q.get('t_TF', '-') or '-'}] | "
                     f"{fmt(x['t_wash'])} [{q.get('t_wash', '-') or 'no'}] | {100 * x['frac_out']:.0f} % |")

    # Criterios del artículo para CW, por modelo
    L += ["", "### Criterios (lo que el artículo dice de CW)", "",
          "| criterio | " + " | ".join(NAME[m] for m in MODELS) + " |", "|---" * (len(MODELS) + 1) + "|"]
    crit = [
        ("FA forma trombo antes de 60 s", lambda s, a: np.isfinite(a["t_TF"])),
        ("RS no retiene trombo (no llega al umbral, o lava)",
         lambda s, a: (not np.isfinite(s["t_TF"])) or np.isfinite(s["t_wash"])),
        ("contraste: fibrina en la orejuela FA/RS > 1.5 a los 60 s",
         lambda s, a: a["laaF"] > 1.5 * max(s["laaF"], 1e-30)),
        ("la fibrina queda en la orejuela (< 10 % fuera, ambos ritmos)",
         lambda s, a: s["frac_out"] < 0.10 and a["frac_out"] < 0.10),
    ]
    score = {}
    for lab, fn in crit:
        row = [lab]
        for m in MODELS:
            s, a = M.get((m, "SR", "P2")), M.get((m, "AF", "P2"))
            ok = (s is not None and a is not None) and bool(fn(s, a))
            score[m] = score.get(m, 0) + int(ok)
            row.append("PASA" if ok else ("-" if s is None or a is None else "falla"))
        L.append("| " + " | ".join(row) + " |")
    L.append("| **total** | " + " | ".join(f"**{score.get(m, 0)}/{len(crit)}**" for m in MODELS) + " |")
    ratio = {m: (M[(m, "AF", "P2")]["laaF"] / M[(m, "SR", "P2")]["laaF"]
                 if (m, "AF", "P2") in M and (m, "SR", "P2") in M and M[(m, "SR", "P2")]["laaF"] > 0 else np.nan)
             for m in MODELS}
    L += ["", "Fibrina en la orejuela FA/RS a los 60 s: " +
          ", ".join(f"{NAME[m]} {fmt(ratio[m], '{:.2f}', '-')}" for m in MODELS) + "."]

    if not args.no_noseed:
        L += ["", f"## Sin semilla ({args.cycles_noseed} s): iniciación desde la pared", "",
              "| modelo | ritmo | enciende (s) | enciende primero en la orejuela | trombina máx. orejuela al final (nM) | "
              "fibrina en la orejuela (mol/m) | fibrina fuera (%) |", "|---|---|---|---|---|---|---|"]
        for m in ("c1", "final"):
            for rh in RHYTHMS:
                x = M.get((m, rh, "noseed"))
                if x is None:
                    continue
                first = np.isfinite(x["ign_laa"]) and (not np.isfinite(x["ign"]) or x["ign_laa"] <= x["ign"] + 1e-9)
                L.append(f"| {NAME[m]} | {LAB[rh]} | {fmt(x['ign'])} | {'sí' if first else 'no'} | "
                         f"{x['Tmax_end']:.2f} | {x['laaF']:.2e} | {100 * x['frac_out']:.0f} |")
            s, a = M.get((m, "SR", "noseed")), M.get((m, "AF", "noseed"))
            if s and a and s["laaF"] > 0:
                L.append(f"| | | | | | FA/RS = **{a['laaF'] / s['laaF']:.2f}** | |")
        L += ["", "Lo que se busca sin semilla: que la FA acumule claramente más fibrina en la orejuela que "
              "el RS (FA/RS > 1), y que si algo enciende, encienda en la orejuela y en FA. Con el modelo "
              "anterior el cociente era 1.05 en todas las dosis (barrido de BR)."]

    L += ["", "## Cómo leerlo", "",
          "- Qureshi usa una cinética de trazador: su fibrina se forma en segundos y viaja con el flujo, "
          "así que puede lavarse. En PTAGX la fibrina es un gel inmóvil: una vez formada no se lava. Por "
          "eso en el protocolo con semilla la pregunta justa para PTAGX es si la semilla alcanza a "
          "convertirse en trombo antes de que el flujo la diluya, no si la fibrina se lava.",
          "- La semilla de 90 nM está siete veces por encima del umbral de encendido de PTAGX (13 nM), "
          "así que con semilla PTAGX mide propagación y lavado de trombina, no iniciación.",
          "- La comparación que distingue el modelo final del anterior es la de sin semilla."]
    pc.write_summary(args.out, f"PTAGX-c final contra Qureshi 2021 ({args.shape})", L)
    print("\n".join(L), flush=True)

    plt = pc.setup_matplotlib()
    qref = {"SR": Q["SR"]["t_wash"], "AF": Q["AF"]["t_TF"]}
    figs = [plot_series(R, "P2", args, plt, qref)]
    if not args.no_noseed:
        figs.append(plot_series(R, "noseed", args, plt, qref))
    tt = [t for t in (2, 10, 30, args.cycles - 3) if t <= args.cycles]
    figs.append(plot_fields(args, plt, "fibrin", "P2", tt, "campos_P2_fibrina.png",
                            f"Fibrina, {args.shape}, semilla P2 (misma escala)"))
    figs.append(plot_fields(args, plt, "activationLayer", "noseed" if not args.no_noseed else "P2", [1],
                            "activacion.png", "Activación endocárdica E~ en la orejuela, RS y FA", zoom=True))
    print("\n".join(f"  {f}" for f in figs if f), flush=True)


if __name__ == "__main__":
    main()
