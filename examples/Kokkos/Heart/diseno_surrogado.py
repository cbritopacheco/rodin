#!/usr/bin/env python3
"""Diseño de la campaña de fluido para el modelo surrogado: casos_surrogado.csv.

Tres factores, 20 corridas (16 de un hipercubo latino maximin + 4 anclas):

  pla   presión media de las venas pulmonares = presión auricular media,
        6 a 24 mmHg (clave p_in, en Pa);
  klv   rigidez diastólica del ventrículo izquierdo, 0.7 a 4 veces la de
        Atrium/Fluid, en escala logarítmica (clave lv_stiffness): fija la
        presión del ventrículo durante el llenado, que es la presión de salida
        de la aurícula;
  hct   hematocrito, 25 a 55 % (claves eta_zero y eta_inf).

Hematocrito -> Carreau-Yasuda. Las constantes del laboratorio se toman como
la curva de H_REF = 45 %. Para otro hematocrito la curva es esa por el cociente
de la ley de Quemada con los coeficientes de Cokelet (Cokelet, en Handbook of
Bioengineering, 1987),

  eta = eta_p (1 - k H/2)^-2,  k = (k0 + kinf sqrt(g/gc))/(1 + sqrt(g/gc)),

entre H y H_REF, de 0.1 a 1000 1/s (bajo 0.1 1/s la ley no vale), y se ajustan
las dos mesetas, eta_zero y eta_inf, con la forma de la transición (cy_lambda,
cy_n, cy_a) fija: con más constantes libres el ajuste mejora dentro del rango
pero eta_zero, que queda fuera de él, deja de bajar con el hematocrito. La
viscosidad del plasma se cancela en el cociente. La columna ajuste es el peor
error relativo del ajuste en el rango (hasta 0.2 a 25 %, bajo 0.05 sobre 40 %).

Uso: python3 diseno_surrogado.py [--out casos_surrogado.csv] [--check]
"""
import argparse
import csv
import math

import numpy as np

MMHG = 133.322
H_REF = 0.45
# Carreau-Yasuda del laboratorio (rheology/owens.inc).
ETA_ZERO, ETA_INF, CY_LAMBDA, CY_N, CY_A = 0.0720, 0.0049, 6.1529, 0.2081, 1.4173
RANGES = {"pla": (6.0, 24.0), "klv": (0.7, 4.0), "hct": (25.0, 55.0)}
# Anclas: (nombre, pla mmHg, klv, hct %).
ANCHORS = [
    ("referencia", 6.75, 1.0, 45.0),  # la FA de la campaña: p_in = 900 Pa
    ("disfuncion_diastolica", 20.0, 3.0, 45.0),
    ("anemia", 6.75, 1.0, 30.0),
    ("policitemia", 6.75, 1.0, 54.0),
]
SAMPLES = 16
SEED = 2026


def carreau(g, eta_zero=ETA_ZERO, eta_inf=ETA_INF, lam=CY_LAMBDA, n=CY_N, a=CY_A):
    return eta_inf + (eta_zero - eta_inf) * (1 + (lam * g) ** a) ** ((n - 1) / a)


def quemada(g, h):
    """Viscosidad relativa al plasma, Quemada con los coeficientes de Cokelet."""
    k0 = math.exp(3.874 - 10.41 * h + 13.8 * h**2 - 6.738 * h**3)
    kinf = math.exp(1.3435 - 2.803 * h + 2.711 * h**2 - 0.6479 * h**3)
    gc = math.exp(-6.1508 + 27.293 * h - 25.60 * h**2 + 3.697 * h**3)
    r = np.sqrt(g / gc)
    k = (k0 + kinf * r) / (1 + r)
    return (1 - 0.5 * k * h) ** -2


def fit(h):
    """(eta_zero, eta_inf) del hematocrito h y el peor error relativo del ajuste."""
    if abs(h - H_REF) < 1e-12:
        return (ETA_ZERO, ETA_INF), 0.0
    g = np.logspace(-1, 3, 161)
    target = np.log(carreau(g) * quemada(g, h) / quemada(g, H_REF))
    x = np.log([ETA_ZERO, ETA_INF])

    def residual(x):
        return np.log(carreau(g, math.exp(x[0]), math.exp(x[1]))) - target

    damping = 1e-3
    r = residual(x)
    for _ in range(200):
        jac = np.empty((g.size, 2))
        for j in range(2):
            dx = np.zeros(2)
            dx[j] = 1e-6
            jac[:, j] = (residual(x + dx) - r) / 1e-6
        step = np.linalg.solve(jac.T @ jac + damping * np.eye(2), -jac.T @ r)
        trial = residual(x + step)
        if trial @ trial < r @ r:
            x, r, damping = x + step, trial, damping / 3
            if np.max(np.abs(step)) < 1e-10:
                break
        else:
            damping *= 5
    return tuple(math.exp(v) for v in x), float(np.max(np.abs(np.expm1(r))))


def hypercube(n, dims, seed):
    """Hipercubo latino en [0, 1]^dims con la mayor distancia mínima de 20000."""
    rng = np.random.default_rng(seed)
    best, score = None, -1.0
    for _ in range(20000):
        x = np.column_stack([(rng.permutation(n) + 0.5) / n for _ in range(dims)])
        d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
        m = d[np.triu_indices(n, 1)].min()
        if m > score:
            best, score = x, m
    return best


def cases():
    rows = list(ANCHORS)
    unit = hypercube(SAMPLES, 3, SEED)
    (p0, p1), (k0, k1), (h0, h1) = RANGES["pla"], RANGES["klv"], RANGES["hct"]
    for i, (a, b, c) in enumerate(unit):
        rows.append((f"lhs{i + 1:02d}", p0 + a * (p1 - p0), k0 * (k1 / k0) ** b, h0 + c * (h1 - h0)))
    out = []
    for i, (name, pla, klv, hct) in enumerate(rows):
        (eta_zero, eta_inf), error = fit(hct / 100)
        out.append({
            "caso": f"c{i + 1:02d}", "tipo": name, "pla_mmHg": f"{pla:.2f}",
            "p_in": f"{pla * MMHG:.1f}", "lv_stiffness": f"{klv:.3f}", "hct": f"{hct:.1f}",
            "eta_zero": f"{eta_zero:.5f}", "eta_inf": f"{eta_inf:.6f}",
            "cy_lambda": f"{CY_LAMBDA}", "cy_n": f"{CY_N}", "cy_a": f"{CY_A}",
            "period": "0.85", "ajuste": f"{error:.4f}",
        })
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="casos_surrogado.csv")
    ap.add_argument("--check", action="store_true",
                    help="muestra la viscosidad a 1, 10, 100 y 1000 1/s por caso")
    args = ap.parse_args()
    rows = cases()
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{args.out}: {len(rows)} casos")
    if args.check:
        for r in rows:
            eta = [1e3 * carreau(g, float(r["eta_zero"]), float(r["eta_inf"]))
                   for g in (1, 10, 100, 1000)]
            print(f"{r['caso']} {r['tipo']:22s} pla {r['pla_mmHg']:>5s} mmHg  klv {r['lv_stiffness']}"
                  f"  hct {r['hct']} %  eta(1,10,100,1000) = "
                  + ", ".join(f"{e:.2f}" for e in eta) + f" mPa s  ajuste {r['ajuste']}")


if __name__ == "__main__":
    main()
