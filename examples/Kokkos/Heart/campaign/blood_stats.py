#!/usr/bin/env python3
"""Estadística pareada de la campaña run_blood.sh, a partir de los CSV del driver.

  blood_stats.py runs=N:bl_N,CY:bl_CY,... pairs=CY/N,VE/CY,TVE/VE [skip=4]
                 [target=0.05] [min=12] [out=blood]

Cada corrida es una cadena de partes (<nombre>.parts); se leen <parte>.csv (una
fila por paso) y <parte>.cycles.csv (una fila por ciclo: TAWSS, OSI, ECAP en la
pared). Para cada medida se toma su media por ciclo, se descartan los primeros
`skip` ciclos de cada corrida y, para cada par A/B, se calcula el efecto
relativo exp(media(ln A_c - ln B_c)) - 1 sobre los ciclos comunes, con su
intervalo de confianza del 95 % (t de Student, con el número efectivo de ciclos
corregido por la autocorrelación de orden 1 de las diferencias).

La edad media de la sangre en la región no es estacionaria hasta varias veces
el tiempo de recambio, así que de ella se ajusta a(t) = tau (1 - exp(-t/tau)),
con el error de tau por jackknife de ciclos.

Salidas: <out>_summary.txt, <out>_effects.csv, <out>_cycles.csv. El código de
salida es 0 si, con al menos `min` ciclos útiles, en todos los pares las medidas
de decisión (estasis y ECAP de la región) tienen un intervalo de semiancho menor
que `target` o un efecto mayor que su intervalo; 10 si faltan ciclos.
"""
import csv
import math
import os
import sys

import numpy as np

STEP = ["stasis", "regionStasis", "regionShearRate", "regionKineticEnergy",
        "kineticEnergy", "dissipation", "regionViscosity", "regionAggregateSize",
        "meanScalarStress", "regionMeanAge", "regionAgeAbove", "meanAge",
        "regionMeanAccumulation"]
CYCLE = ["tawss", "osi", "ecap", "regionTawss", "regionOsi", "regionEcap",
         "lowTawssArea", "regionLowTawssArea"]
DECISION = ["regionStasis", "regionEcap"]
NONSTATIONARY = {"regionMeanAge", "regionAgeAbove", "meanAge", "regionMeanAccumulation"}
LABEL = {
    "stasis": "volumen estancado, aurícula", "regionStasis": "volumen estancado, orejuela",
    "regionShearRate": "tasa de corte media, orejuela",
    "regionKineticEnergy": "energía cinética, orejuela",
    "kineticEnergy": "energía cinética, aurícula", "dissipation": "disipación total",
    "regionViscosity": "viscosidad media, orejuela",
    "regionAggregateSize": "tamaño de agregado, orejuela",
    "meanScalarStress": "esfuerzo escalar medio", "tawss": "TAWSS, pared",
    "osi": "OSI, pared", "ecap": "ECAP, pared", "regionTawss": "TAWSS, orejuela",
    "regionOsi": "OSI, orejuela", "regionEcap": "ECAP, orejuela",
    "lowTawssArea": "área con TAWSS < 0,04 Pa, pared",
    "regionLowTawssArea": "área con TAWSS < 0,04 Pa, orejuela",
}


def tq(nu):
    """Cuantil 0,975 de la t de Student (Cornish-Fisher)."""
    z = 1.959964
    nu = max(nu, 1.0)
    return (z + (z ** 3 + z) / (4 * nu) + (5 * z ** 5 + 16 * z ** 3 + 3 * z) / (96 * nu ** 2)
            + (3 * z ** 7 + 19 * z ** 5 + 17 * z ** 3 - 15 * z) / (384 * nu ** 3))


def parts(name):
    p = name + ".parts"
    return open(p).read().split() if os.path.exists(p) else [name]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return math.nan


def load(name):
    """Medias por ciclo de una cadena: {medida: {ciclo: valor}}, primer ciclo."""
    rows = {}
    cyc = {}
    for q in parts(name):
        if os.path.exists(q + ".csv"):
            for r in csv.DictReader(open(q + ".csv")):
                rows[round(num(r["t"]), 9)] = r
        if os.path.exists(q + ".cycles.csv"):
            for r in csv.DictReader(open(q + ".cycles.csv")):
                cyc[int(num(r["cycle"]))] = r
    if not rows:
        raise SystemExit(f"{name}: sin filas")
    t = sorted(rows)
    c = np.array([int(num(rows[x]["cycle"])) for x in t])
    count = {k: int(np.sum(c == k)) for k in set(c)}
    full = max(count.values())
    out = {m: {} for m in STEP + CYCLE}
    for m in STEP:
        if m == "dissipation":
            v = np.array([num(rows[x].get("viscousDissipation")) +
                          num(rows[x].get("polymerPower")) for x in t])
        else:
            v = np.array([num(rows[x].get(m)) for x in t])
        for k in sorted(count):
            if count[k] == full:
                out[m][k] = float(np.nanmean(v[c == k])) if np.any(np.isfinite(v[c == k])) \
                    else math.nan
    for m in CYCLE:
        for k, r in cyc.items():
            out[m][k] = num(r.get(m))
    first = min(k for k in count if count[k] == full)
    period = (t[-1] - t[0]) / max(len(t) - 1, 1) * full
    return out, first, period


def paired(a, b, cycles):
    d = np.array([math.log(a[k] / b[k]) for k in cycles
                  if k in a and k in b and a[k] > 0 and b[k] > 0
                  and math.isfinite(a[k]) and math.isfinite(b[k])])
    n = len(d)
    if n < 3:
        return n, n, math.nan, math.nan
    e = d - d.mean()
    r1 = float(np.sum(e[1:] * e[:-1]) / max(np.sum(e * e), 1e-300))
    neff = n * (1 - r1) / (1 + r1) if r1 > 0 else float(n)
    neff = min(max(neff, 2.0), float(n))
    half = tq(neff - 1) * d.std(ddof=1) / math.sqrt(neff)
    return n, neff, math.exp(d.mean()) - 1, half  # semiancho en logaritmo ~ relativo


def turnover(age, first, period):
    """Ajuste a(t) = tau (1 - exp(-t/tau)) a la edad media por ciclo."""
    ks = sorted(k for k in age if math.isfinite(age[k]))
    if len(ks) < 5:
        return math.nan, math.nan
    t = np.array([(k - first + 0.5) * period for k in ks])
    a = np.array([age[k] for k in ks])

    def fit(tt, aa):
        taus = np.geomspace(0.2, 400, 600)
        err = [np.sum((x * (1 - np.exp(-tt / x)) - aa) ** 2) for x in taus]
        return float(taus[int(np.argmin(err))])
    tau = fit(t, a)
    jk = np.array([fit(np.delete(t, i), np.delete(a, i)) for i in range(len(t))])
    se = math.sqrt((len(t) - 1) / len(t) * np.sum((jk - jk.mean()) ** 2))
    return tau, se


def main():
    kv = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
    runs = dict(x.split(":") for x in kv["runs"].split(","))
    pairs = [tuple(x.split("/")) for x in kv.get("pairs", "").split(",") if x]
    skip, target = int(kv.get("skip", 4)), float(kv.get("target", 0.05))
    nmin, out = int(kv.get("min", 12)), kv.get("out", "blood")
    data = {f: load(n) for f, n in runs.items()}
    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    used = {}
    for f, (d, first, _) in data.items():
        used[f] = [k for k in sorted(d["stasis"]) if k >= first + skip]
    say(f"Ciclos útiles (tras descartar {skip}): "
        + ", ".join(f"{f} {len(used[f])}" for f in runs))
    say()
    say("Medias por fluido (ciclos útiles)")
    measures = [m for m in STEP + CYCLE if m not in NONSTATIONARY]
    for m in measures:
        vals = []
        for f in runs:
            v = [data[f][0][m].get(k, math.nan) for k in used[f]]
            v = [x for x in v if math.isfinite(x)]
            vals.append(f"{f} {np.mean(v):.4g}" if v else f"{f} -")
        say(f"  {LABEL.get(m, m):38s} " + "  ".join(vals))
    say()
    say("Recambio de la orejuela: tau del ajuste de la edad media (s)")
    for f, (d, first, period) in data.items():
        tau, se = turnover(d["regionMeanAge"], first, period)
        ks = sorted(k for k in d["regionMeanAge"] if math.isfinite(d["regionMeanAge"][k]))
        if ks:
            say(f"  {f:6s} tau = {tau:6.2f} ± {se:.2f}   edad del último ciclo "
                f"{d['regionMeanAge'][ks[-1]]:.2f} s en {len(ks)} ciclos")
    say()
    done = bool(pairs)
    rows = []
    for a, b in pairs:
        if a not in data or b not in data:
            continue
        common = sorted(set(used[a]) & set(used[b]))
        say(f"{a} respecto de {b} ({len(common)} ciclos comunes): efecto ± IC 95 %")
        decided = 0
        for m in measures:
            n, neff, eff, half = paired(data[a][0][m], data[b][0][m], common)
            if not math.isfinite(eff):
                # Una medida de decisión que el caso sí tiene, sin ciclos aún.
                if m in DECISION and any(math.isfinite(v) and v > 0
                                         for v in data[a][0][m].values()):
                    done = False
                continue
            mark = "*" if abs(math.log1p(eff)) > half else " "
            say(f"  {LABEL.get(m, m):38s} {100 * eff:+7.1f} ± {100 * half:5.1f} % {mark}"
                f"  (n = {n}, n_ef = {neff:.1f})")
            rows.append([f"{a}/{b}", m, n, f"{neff:.2f}", f"{eff:.6g}", f"{half:.6g}"])
            if m in DECISION:
                decided += 1
                ok = n >= nmin and (half < target or abs(math.log1p(eff)) > half)
                done = done and ok
        done = done and decided > 0
        say()
    say("* efecto mayor que su intervalo. Decisión con: "
        + ", ".join(LABEL[m] for m in DECISION)
        + f"; objetivo ±{100 * target:.0f} %, mínimo {nmin} ciclos.")
    say("Estado: " + ("suficiente" if done else "faltan ciclos"))
    with open(out + "_summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    with open(out + "_effects.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["par", "medida", "n", "n_ef", "efecto", "semiancho"])
        w.writerows(rows)
    with open(out + "_cycles.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["fluido", "ciclo"] + STEP + CYCLE)
        for fl, (d, _, _) in data.items():
            for k in sorted(d["stasis"]):
                w.writerow([fl, k] + [f"{d[m].get(k, math.nan):.8g}" for m in STEP + CYCLE])
    sys.exit(0 if done else 10)


if __name__ == "__main__":
    main()
