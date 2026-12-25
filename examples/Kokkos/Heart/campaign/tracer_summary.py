#!/usr/bin/env python3
"""
tracer_summary.py -- resumen de las corridas con trazadores (tracers=1 del driver).

    python3 tracer_summary.py runs=N:trc_N,CY:trc_CY,VE:trc_VE,TVE:trc_TVE
                              [pairs=CY/N,VE/CY,TVE/VE,TVE/N] [last=3] [out=tracers]

runs   etiqueta:prefijo; un prefijo con <prefijo>.parts se lee como sus partes
       en orden (la posterior manda donde se superponen).
last   ciclos que se promedian: los últimos ciclos comunes a todas las corridas,
       contados desde el inicio de los trazadores (mismo tiempo transcurrido).

Tiempo de recambio: ajuste de la edad media por ciclo de la región (y del atrio)
a la de un volumen bien mezclado que parte en cero, a(t) = tau (1 - exp(-t/tau)),
con la constante de recambio tau; sirve antes de llegar al régimen periódico.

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
    from scipy.optimize import curve_fit
except ImportError:
    ttest_ind = curve_fit = None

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
    per = {"_t": np.array([S["t"][cyc == c].mean() - (S["t"][0] - (S["t"][1] - S["t"][0])) for c in full])}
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

K = min(len(data[m][0]) for m in MODELS)
W = slice(max(K - LAST, 0), K)
say("Corridas: " + ", ".join(f"{m}={RUNS[m]} ({len(data[m][0])} ciclos)" for m in MODELS))
say(f"Se comparan los ciclos {W.start + 1}-{K} desde el inicio de los trazadores, comunes a todas.")
say("Mientras la edad crece de ciclo en ciclo, la desviación y p miden esa deriva, no ruido.\n")
say("=== Convergencia: edad media en la orejuela por ciclo (s), últimos 6")
for m in MODELS:
    v = data[m][1].get("regionMeanAge", np.array([]))
    say(f"    {m:>4s}: " + "  ".join(f"{x:5.2f}" for x in v[-6:]))

def turnover(t, a):
    if curve_fit is None or len(a) < 3 or not np.all(np.isfinite(a)):
        return np.nan, np.nan
    try:
        (tau,), cov = curve_fit(lambda t, tau: tau * (1 - np.exp(-t / tau)), t, a, p0=[5 * a[-1]], maxfev=10000)
        return tau, np.sqrt(cov[0, 0])
    except Exception:
        return np.nan, np.nan


say("\n=== Tiempo de recambio tau (s; ajuste a(t) = tau (1 - exp(-t/tau)) con todos los ciclos)")
for m in MODELS:
    per = data[m][1]
    cells = []
    for col, zone in (("regionMeanAge", "orejuela"), ("meanAge", "atrio")):
        if col in per:
            tau, e = turnover(per["_t"], per[col])
            cells.append(f"{zone} {tau:7.1f} ± {e:5.1f}")
    say(f"    {m:>4s}: " + "   ".join(cells))

say("\n=== Media ± desviación en los ciclos comparados")
say(f"    {'':52s}" + "".join(f"{m:>18s}" for m in MODELS))
for col, name, _, _ in COLS:
    if not all(col in data[m][1] for m in MODELS):
        continue
    if col == "meanAggregateSize" and not any(np.nanmax(data[m][1][col]) > 0 for m in MODELS):
        continue
    cells = []
    for m in MODELS:
        v = data[m][1][col][W]
        if col == "meanAggregateSize" and m not in ("VE", "TVE"):
            cells.append(f"{'-':>18s}")
            continue
        cells.append(f"{np.nanmean(v):10.4g} ±{np.nanstd(v, ddof=1) if len(v) > 1 else 0:7.2g}")
    say(f"    {name:52s}" + "".join(cells))

say("\n=== Cocientes entre fluidos (ciclos comparados; prueba t de Welch por ciclo)")
for col, name, _, _ in COLS:
    if col == "meanAggregateSize" or not all(col in data[m][1] for m in MODELS):
        continue
    cells = []
    for a, b in PAIRS:
        va, vb = data[a][1][col][W], data[b][1][col][W]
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
