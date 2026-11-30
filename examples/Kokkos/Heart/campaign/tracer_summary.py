#!/usr/bin/env python3
"""
tracer_summary.py -- resumen de las corridas con trazadores (tracers=1 del driver).

    python3 tracer_summary.py runs=N:trc_N,CY:trc_CY,VE:trc_VE,TVE:trc_TVE
                              [pairs=CY/N,VE/CY,TVE/VE,TVE/N] [last=3] [out=tracers]

runs   etiqueta:prefijo; un prefijo con <prefijo>.parts se lee como sus partes
       en orden (la posterior manda donde se superponen).
last   ciclos completos finales que se promedian (régimen periódico).

Por ciclo: medias en el tiempo de las columnas de trazadores del CSV; las
de salida (outflow*) pesadas con el caudal mitral mientras sale. Entre
fluidos: cociente de las medias de los últimos ciclos y prueba t de Welch
sobre los valores por ciclo (las corridas no comparten fluctuaciones).
Escribe <out>_summary.txt y <out>_cycles.csv.
"""
import csv
import os
import sys

import numpy as np

try:
    from scipy.stats import ttest_ind
except ImportError:
    ttest_ind = None

args = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
RUNS = dict(x.split(":", 1) for x in args.get("runs", "N:trc_N,CY:trc_CY,VE:trc_VE,TVE:trc_TVE").split(","))
MODELS = list(RUNS)
PAIRS = [tuple(p.split("/")) for p in args.get("pairs", "CY/N,VE/CY,TVE/VE,TVE/N").split(",")]
PAIRS = [p for p in PAIRS if p[0] in RUNS and p[1] in RUNS]
LAST = int(args.get("last", 3))
OUT = args.get("out", "tracers")

COLS = [  # columna, nombre, factor, tipo
    ("regionMeanAge", "Orejuela: edad media (s)", 1, "mean"),
    ("regionAgeAbove", "Orejuela: volumen con edad > umbral (%)", 100, "mean"),
    ("meanAge", "Atrio: edad media (s)", 1, "mean"),
    ("outflowAge", "Salida mitral: edad (s)", 1, "out"),
    ("regionMeanAccumulation", "Orejuela: esfuerzo acumulado (Pa s)", 1, "mean"),
    ("meanAccumulation", "Atrio: esfuerzo acumulado (Pa s)", 1, "mean"),
    ("outflowAccumulation", "Salida mitral: esfuerzo acumulado (Pa s)", 1, "out"),
    ("regionMeanMaxStress", "Orejuela: esfuerzo máximo en la trayectoria (Pa)", 1, "mean"),
    ("meanMaxStress", "Atrio: esfuerzo máximo en la trayectoria (Pa)", 1, "mean"),
    ("outflowMaxStress", "Salida mitral: esfuerzo máximo en la trayectoria (Pa)", 1, "out"),
    ("meanScalarStress", "Atrio: esfuerzo escalar medio (Pa)", 1, "mean"),
    ("maxScalarStress", "Esfuerzo escalar máximo del dominio (Pa)", 1, "max"),
    ("meanAggregateSize", "Tamaño medio de agregado n", 1, "mean"),
]


def parts(p):
    if os.path.exists(p + ".parts"):
        return [x.strip() for x in open(p + ".parts") if x.strip()]
    return [p]


lines = []


def say(s=""):
    print(s)
    lines.append(s)


data = {}
for m in MODELS:
    byt = {}
    for q in parts(RUNS[m]):
        for r in csv.DictReader(open(q + ".csv")):
            byt[round(float(r["t"]), 9)] = r
    rows = [byt[t] for t in sorted(byt)]
    if not rows:
        sys.exit(f"{RUNS[m]} no tiene filas")
    S = {k: np.array([float(r.get(k) or "nan") for r in rows]) for k in rows[0]}
    cyc = S["cycle"].astype(int)
    steps = max(np.sum(cyc == c) for c in np.unique(cyc))
    full = [c for c in np.unique(cyc) if np.sum(cyc == c) == steps]
    per = {}
    for col, _, f, kind in COLS:
        if col not in S:
            continue
        vals = []
        for c in full:
            s = cyc == c
            v = S[col][s]
            if kind == "out":
                q = np.where(S["qOut"][s] > 0, S["qOut"][s], 0) * np.isfinite(v)
                vals.append(f * np.sum(q * np.nan_to_num(v)) / q.sum() if q.sum() > 0 else np.nan)
            elif kind == "max":
                vals.append(f * np.nanmax(v))
            else:
                vals.append(f * np.nanmean(v))
        per[col] = np.array(vals)
    data[m] = (full, per)

say("Corridas: " + ", ".join(f"{m}={RUNS[m]} ({len(data[m][0])} ciclos)" for m in MODELS))
say(f"Se promedian los últimos {LAST} ciclos de cada corrida.\n")
say("=== Convergencia: edad media en la orejuela por ciclo (s), últimos 6")
for m in MODELS:
    v = data[m][1].get("regionMeanAge", np.array([]))
    say(f"    {m:>4s}: " + "  ".join(f"{x:5.2f}" for x in v[-6:]))

say("\n=== Media ± desviación entre los últimos ciclos")
say(f"    {'':52s}" + "".join(f"{m:>18s}" for m in MODELS))
for col, name, _, _ in COLS:
    if not all(col in data[m][1] for m in MODELS):
        continue
    if col == "meanAggregateSize" and not any(np.nanmax(data[m][1][col]) > 0 for m in MODELS):
        continue
    cells = []
    for m in MODELS:
        v = data[m][1][col][-LAST:]
        if col == "meanAggregateSize" and m not in ("VE", "TVE"):
            cells.append(f"{'-':>18s}")
            continue
        cells.append(f"{np.nanmean(v):10.4g} ±{np.nanstd(v, ddof=1) if len(v) > 1 else 0:7.2g}")
    say(f"    {name:52s}" + "".join(cells))

say("\n=== Cocientes entre fluidos (últimos ciclos; prueba t de Welch por ciclo)")
for col, name, _, _ in COLS:
    if col == "meanAggregateSize" or not all(col in data[m][1] for m in MODELS):
        continue
    cells = []
    for a, b in PAIRS:
        va, vb = data[a][1][col][-LAST:], data[b][1][col][-LAST:]
        r = 100 * (np.nanmean(va) / np.nanmean(vb) - 1)
        p = ttest_ind(va, vb, equal_var=False).pvalue if ttest_ind is not None and len(va) > 1 else float("nan")
        cells.append(f"{a}/{b} {r:+6.1f}% (p={p:.2g})")
    say(f"    {name:52s} " + "   ".join(cells))

with open(OUT + "_cycles.csv", "w", newline="") as f:
    w = csv.writer(f)
    cols = [c for c, _, _, _ in COLS]
    w.writerow(["fluido", "ciclo"] + cols)
    for m in MODELS:
        full, per = data[m]
        for i, c in enumerate(full):
            w.writerow([m, c] + [per[k][i] if k in per else "" for k in cols])
open(OUT + "_summary.txt", "w").write("\n".join(lines) + "\n")
print(f"\nEscrito: {OUT}_summary.txt, {OUT}_cycles.csv")
