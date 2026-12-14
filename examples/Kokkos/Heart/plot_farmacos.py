#!/usr/bin/env python3
"""Figura de run_farmacos.sh: tres fármacos a una misma dosis de factor tisular.

Lee <dir>/<prefijo>_<ritmo>_d<dosis>_<fármaco>_species.csv (prefijo ptagx_v24;
ptagx para las corridas de la v2.2) y dibuja, en tres paneles:
  a) la trombina máxima en el tiempo, con el umbral de ignición (100 nM); para
     el anti-IIa también la activa d (columna maxActive), porque T incluye la
     unida al fármaco;
  b) la fibrina en la orejuela (escala log);
  c) el tiempo de ignición de cada caso.

Uso: python3 plot_farmacos.py --dir ~/runs/v22_fine --dose 0.3
Escribe <prefijo>_farmacos_d<dosis>.png (300 dpi) y .pdf en --dir.
"""
import argparse
import csv
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import patheffects  # noqa: E402

BURST = 100.0  # nM
CASES = [  # (sufijo, etiqueta, color): control en gris, fármacos en orden fijo
    ("none", "Sin fármaco", "#666666"),
    ("xa", "Anti-Xa", "#257de0"),
    ("iia", "Anti-IIa", "#f47230"),
    ("w", "Warfarina", "#00b894"),
]
INK, GRID = "#191919", "#e6e6e6"


def read(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    col = lambda k: [float(r[k]) for r in rows]  # noqa: E731
    active = "maxActive" if rows and "maxActive" in rows[0] else "maxThrombin"
    return {"t": col("tBlood"), "T": [v * 1e6 for v in col("maxThrombin")],
            "d": [v * 1e6 for v in col(active)], "F": col("fibrinRegion")}


def ignition(log, t, T):
    """El instante del log (cada paso); si no está, la primera fila del CSV."""
    if os.path.exists(log):
        m = re.search(r"ignited at t = ([0-9.eE+-]+)", open(log).read())
        if m:
            return float(m.group(1))
        if "did not ignite" in open(log).read():
            return None
    return next((a for a, b in zip(t, T) if b >= BURST), None)  # T activa


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", default=os.path.expanduser("~/runs/v22_fine"))
    ap.add_argument("--dose", required=True)
    ap.add_argument("--rhythm", default="FA")
    ap.add_argument("--prefix", default="ptagx_v24")
    args = ap.parse_args()

    data = {}
    for key, _, _ in CASES:
        p = os.path.join(args.dir, f"{args.prefix}_{args.rhythm}_d{args.dose}_{key}_species.csv")
        if os.path.exists(p):
            data[key] = read(p)
        else:
            print(f"falta {p}")
    if not data:
        raise SystemExit("no hay ninguna corrida")
    tEnd = max(max(d["t"]) for d in data.values())

    plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "text.color": INK})
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6),
                           gridspec_kw={"width_ratios": [1.25, 1.25, 1]})

    # a) trombina
    a = ax[0]
    a.axhline(BURST, color="#9c9c9c", lw=1, ls=(0, (4, 3)), zorder=1)
    a.text(tEnd * 1.02, BURST, "umbral\nde ignición", ha="left", va="center", fontsize=9,
           color="#666666", clip_on=False)
    for key, label, color in CASES:
        if key in data:
            d = data[key]
            a.plot(d["t"], d["T"], color=color, lw=2, label=label, zorder=3)
            if key == "iia":
                a.plot(d["t"], d["d"], color=color, lw=1.5,
                       ls=(0, (2, 2)), label="Anti-IIa, trombina activa", zorder=3)
    a.set_xlabel("tiempo de sangre (s)")
    a.set_ylabel("trombina máxima (nM)")
    a.set_title("a) Trombina", loc="left", fontweight="bold")
    a.legend(frameon=False, fontsize=9, loc="upper left")

    # b) fibrina en la orejuela
    b = ax[1]
    for key, label, color in CASES:
        if key in data:
            d = data[key]
            pts = [(t, f) for t, f in zip(d["t"], d["F"]) if f > 0]
            if pts:
                # Anti-Xa y warfarina terminan casi en el mismo valor: borde
                # blanco y warfarina a trazos, para que se vean las dos.
                b.plot(*zip(*pts), color=color, lw=2, label=label,
                       ls=(0, (5, 2)) if key == "w" else "-",
                       path_effects=[patheffects.withStroke(linewidth=4, foreground="white")])
    b.set_yscale("log")
    b.set_xlabel("tiempo de sangre (s)")
    b.set_ylabel("fibrina en la orejuela (mol)")
    b.set_title("b) Fibrina en la orejuela", loc="left", fontweight="bold")
    b.legend(frameon=False, fontsize=9, loc="lower right")

    # c) ignición
    c = ax[2]
    names, values, colors, notes = [], [], [], []
    for key, label, color in CASES:
        if key not in data:
            continue
        base = os.path.join(args.dir, f"{args.prefix}_{args.rhythm}_d{args.dose}_{key}")
        ti = ignition(base + ".log", data[key]["t"], data[key]["d"])
        names.append(label)
        values.append(ti if ti is not None else tEnd)
        colors.append(color)
        notes.append(f"{ti:.0f} s" if ti is not None else f"no enciende (> {tEnd:.0f} s)")
    y = list(range(len(names)))[::-1]
    bars = c.barh(y, values, color=colors, height=0.6, edgecolor="white", linewidth=2)
    for bar, note, v in zip(bars, notes, values):
        if note.startswith("no"):
            bar.set_hatch("///")
            bar.set_alpha(0.45)
        c.text(v + tEnd * 0.02 if not note.startswith("no") else tEnd * 0.03,
               bar.get_y() + bar.get_height() / 2, note, va="center", fontsize=10,
               color=INK)
    c.set_yticks(y)
    c.set_yticklabels(names)
    c.set_xlim(0, tEnd * 1.35)
    c.set_xlabel("ignición (s de sangre)")
    c.set_title("c) Tiempo de ignición", loc="left", fontweight="bold")

    for x in ax:
        x.grid(axis="y" if x is not c else "x", color=GRID, lw=0.8)
        x.set_axisbelow(True)
        for s in ("top", "right"):
            x.spines[s].set_visible(False)
    fig.suptitle(f"Fármacos a igual efecto en plasma (0D), j_X = {args.dose} Kastrup, "
                 f"{args.rhythm}, flujo Carreau-Yasuda", fontsize=12, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    out = os.path.join(args.dir, f"{args.prefix}_farmacos_d{args.dose}")
    fig.savefig(out + ".png", dpi=300)
    fig.savefig(out + ".pdf")
    print(f"{out}.png\n{out}.pdf")


if __name__ == "__main__":
    main()
