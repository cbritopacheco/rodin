#!/usr/bin/env python3
"""¿El OSI cambia por el flujo o por el esfuerzo elástico? Solo CPU, con los
campos ya guardados por run_sweep.sh o run_blood.sh.

En una pared sin deslizamiento el esfuerzo viscoso es eta(|a|) a, con a = du/dn.
En cada instante guardado y cada vértice de pared de la orejuela se calculan
  propio  el esfuerzo del modelo: eta_s a + parte tangencial de tau_p n en PTT;
          viscosidad local por a en los newtonianos generalizados;
  ley     el que daría la viscosidad estacionaria de GNPt con ESE flujo.
Con ellos, para cada caso X contra GNPt,
  total    = propio(X) / propio(GNPt)
  flujo    = ley(X) / ley(GNPt)      cambió el movimiento junto a la pared
  esfuerzo = propio(X) / ley(X)      misma cinemática, otro esfuerzo
y (1 + total) = (1 + flujo)(1 + esfuerzo) en la media geométrica.
La columna "driver" es el OSI que integró el solver en todos los pasos: sirve
para comprobar este cálculo, que usa solo 17 instantes por ciclo.

Uso:  cd ~/runs/sweep && python3 wall_osi.py [casos=GNPt,PTTt,GNPo,L2] [skip=4]
Salidas: wall_osi.txt, wall_osi.csv. Necesita numpy, scipy y h5py.
"""
import csv
import math
import os
import re
import sys

import numpy as np
try:
    import h5py
    import scipy.sparse as sp
    from run_vertices import run_vertices
except ImportError as e:
    sys.exit(f"falta {e.name}: python3 -m pip install --user --break-system-packages h5py scipy")

kv = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
T = float(kv.get("period", 0.85))
SKIP = int(kv.get("skip", 4))
C = [1e-3 * float(x) for x in kv.get("region", "44,188.4,-197.3,13").split(",")]
ETA_S = 1.2e-3
MODES = ((0.060, 7.0, 0.65), (0.0063, 0.047, 1.0), (0.0029, 0.005, 1.0))  # GNPt
WALL = 4


def law(gd):
    eta = np.full_like(gd, ETA_S)
    for e, l, eps in MODES:
        a = 2 * eps * (l * gd) ** 2
        f = 1 + np.cbrt(a)
        for _ in range(40):
            f = f - (f * f * (f - 1) - a) / (f * (3 * f - 2))
        eta += e / np.maximum(f, 1)
    return eta


def parts(p):
    return open(p + ".parts").read().split() if os.path.exists(p + ".parts") else [p]


def read_wall(path):
    """Vértices del archivo y sus triángulos de pared."""
    V = None
    with open(path) as f:
        for line in f:
            key = line.strip()
            if key in ("Vertices", "Tetrahedra", "Edges", "Triangles"):
                n = int(next(f).split()[0])
                rows = [next(f) for _ in range(n)]
                if key == "Vertices":
                    V = np.array(" ".join(rows).split(), dtype=float).reshape(n, -1)[:, :3]
                elif key == "Triangles":
                    F = np.array(" ".join(rows).split(), dtype=np.int64).reshape(n, -1)
                    return V, F[F[:, 3] == WALL, :3] - 1
    sys.exit(f"{path}: sin triángulos")


def frames(prefix):
    out = {}
    for q in parts(prefix):
        times = [float(t) for t in re.findall(r'Time Value="([^"]+)"', open(q + ".xdmf").read())]
        for k, t in enumerate(times):
            # El cuadro 0 de una parte es el estado leído, sin esfuerzo elástico.
            if k > 0 and os.path.exists(f"{q}.velocity.{k:06d}.h5"):
                out[round(t, 6)] = (q, k)
    cycles = {}
    for t in sorted(out):
        cycles.setdefault(int(math.ceil(t / T - 1e-6)), []).append((t, *out[t]))
    return cycles


def data(q, name, k, comps):
    f = f"{q}.{name}.{k:06d}.h5"
    if not os.path.exists(f):
        return None
    with h5py.File(f, "r") as h:
        x = h["GridFunction/Values/Data"][:]
    return x.reshape(-1, comps) if comps > 1 else x.reshape(-1)


def setup(prefix):
    """Operador u -> du/dn, normal y área de los vértices de pared de la región."""
    with h5py.File(parts(prefix)[0] + ".mesh.h5", "r") as h:
        X = h["Mesh/Geometry/Vertices"][:].reshape(-1, 3)
        tet = h["Mesh/XDMF/Topology"][:].reshape(-1, 5)[:, 1:].astype(np.int64)
    if np.ptp(X, axis=0).max() > 1:
        X = X * 1e-3
    V, F = read_wall("Atrium.mesh")
    F = run_vertices(V, X)[F]
    fn = 0.5 * np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])
    area = np.zeros(len(X))
    np.add.at(area, F.ravel(), np.repeat(np.linalg.norm(fn, axis=1) / 3, 3))
    sel = np.flatnonzero((area > 0) & (np.linalg.norm(X - C[:3], axis=1) < C[3]))
    index = np.full(len(X), -1)
    index[sel] = np.arange(len(sel))
    near = tet[(index[tet] >= 0).any(axis=1)]
    P = X[near]
    J = np.stack([P[:, a] - P[:, 0] for a in (1, 2, 3)], axis=2)
    vol = np.abs(np.linalg.det(J)) / 6
    g = np.zeros((len(near), 4, 3))
    g[:, 1:] = np.linalg.inv(J)
    g[:, 0] = -g[:, 1:].sum(axis=1)
    # Normal exterior: la de cada cara, orientada lejos del centro de su celda.
    centre, count = np.zeros_like(X), np.zeros(len(X))
    np.add.at(centre, near.ravel(), np.repeat(P.mean(axis=1), 4, axis=0))
    np.add.at(count, near.ravel(), 1)
    inside = centre / np.maximum(count, 1)[:, None]
    v = F[(index[F] >= 0).any(axis=1)]
    f = fn[(index[F] >= 0).any(axis=1)]
    s = np.sign(np.einsum("ij,ij->i", f, X[v].mean(axis=1) - inside[v].mean(axis=1)))
    n = np.zeros_like(X)
    for c in range(3):
        np.add.at(n, v[:, c], f * s[:, None])
    n = n[sel] / np.linalg.norm(n[sel], axis=1)[:, None]
    rows, cols, vals = [], [], []
    w = np.zeros(len(sel))
    for a in range(4):
        i = index[near[:, a]]
        ok = i >= 0
        np.add.at(w, i[ok], vol[ok])
        for b in range(4):
            rows.append(i[ok])
            cols.append(near[ok, b])
            vals.append(vol[ok] * np.einsum("ij,ij->i", g[ok, b], n[i[ok]]))
    D = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(len(sel), len(X)))
    return sp.diags(1 / w) @ D, n, area[sel], sel


def tangent(x, n):
    return x - np.einsum("ij,ij->i", x, n)[:, None] * n


def wall_cycle(frs, S):
    """TAWSS y OSI medios en el área, con el esfuerzo propio y con la ley."""
    D, n, area, sel = S
    t = np.array([f[0] for f in frs])
    ext = np.concatenate([[t[-1] - T], t, [t[0] + T]])
    weight = 0.5 * (ext[2:] - ext[:-2]) / T
    acc = {k: [0, 0] for k in ("own", "law")}
    for wt, (_, q, k) in zip(weight, frs):
        a = tangent(D @ data(q, "velocity", k, 3), n)
        gd = np.linalg.norm(a, axis=1)
        diag = data(q, "polymer_stress_diagonal", k, 3)
        if diag is not None:
            off = data(q, "polymer_stress_off_diagonal", k, 3)[sel]
            diag = diag[sel]
            tn = np.stack([diag[:, 0] * n[:, 0] + off[:, 0] * n[:, 1] + off[:, 1] * n[:, 2],
                           off[:, 0] * n[:, 0] + diag[:, 1] * n[:, 1] + off[:, 2] * n[:, 2],
                           off[:, 1] * n[:, 0] + off[:, 2] * n[:, 1] + diag[:, 2] * n[:, 2]], axis=1)
            own = ETA_S * a + tangent(tn, n)
        else:
            own = data(q, "viscosity", k, 1)[sel][:, None] * a
        for key, tau in (("own", own), ("law", law(gd)[:, None] * a)):
            acc[key][0] = acc[key][0] + wt * tau
            acc[key][1] = acc[key][1] + wt * np.linalg.norm(tau, axis=1)
    out = {}
    for key, (v, m) in acc.items():
        osi = 0.5 * (1 - np.linalg.norm(v, axis=1) / np.maximum(m, 1e-30))
        out["osi_" + key] = float(np.sum(area * osi) / area.sum())
        out["tawss_" + key] = float(np.sum(area * m) / area.sum())
    return out


def ci(d):
    """Media de logaritmos e IC 95 % con autocorrelación, en %."""
    d = np.asarray(d)
    n = len(d)
    if n < 3:
        return None
    from scipy.stats import t as student
    e = d - d.mean()
    r = float(np.sum(e[1:] * e[:-1]) / max(np.sum(e * e), 1e-300))
    ne = min(max(n * (1 - r) / (1 + r), 2.0), n) if r > 0 else n
    h = student.ppf(0.975, ne - 1) * d.std(ddof=1) / math.sqrt(ne)
    return [100 * math.expm1(x) for x in (d.mean(), d.mean() - h, d.mean() + h)]


def main():
    want = kv.get("casos", "GNPt,PTTt,GNPo,L01,L05,L2,L20").split(",")
    cases = [c for c in want if os.path.exists(f"bl_{c}.parts") or os.path.exists(f"bl_{c}_b1.parts")]
    if "GNPt" not in cases:
        sys.exit("no encuentro bl_GNPt.parts: corre esto en ~/runs/sweep o ~/runs/blood")
    S = setup("bl_GNPt")
    print(f"pared de la orejuela: {len(S[3])} vértices, {1e4 * S[2].sum():.2f} cm2", flush=True)
    R, rows = {}, []
    for c in cases:
        driver = {}
        for q in parts("bl_" + c):
            if os.path.exists(q + ".cycles.csv"):
                for r in csv.DictReader(open(q + ".cycles.csv")):
                    driver[int(r["cycle"])] = float(r["regionOsi"])
        fr = frames("bl_" + c)
        full = max(len(v) for v in fr.values())
        cyc = [k for k in sorted(fr) if len(fr[k]) >= full - 1][SKIP:]
        R[c] = {}
        for k in cyc:
            R[c][k] = wall_cycle(fr[k], S)
            R[c][k]["osi_driver"] = driver.get(k, math.nan)
            rows.append([c, k] + [f"{R[c][k][m]:.6g}" for m in KEYS])
        print(f"  {c}: {len(cyc)} ciclos", flush=True)
    with open("wall_osi.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["caso", "ciclo"] + KEYS)
        w.writerows(rows)
    out = ["", "Medias, pared de la orejuela",
           f"{'caso':6s}{'OSI driver':>12s}{'OSI propio':>12s}{'OSI ley':>10s}{'TAWSS propio':>14s}{'TAWSS ley':>11s}"]
    for c in cases:
        m = {k: np.nanmean([v[k] for v in R[c].values()]) for k in KEYS} if R[c] else None
        if m:
            out.append(f"{c:6s}{m['osi_driver']:12.4f}{m['osi_own']:12.4f}{m['osi_law']:10.4f}"
                       f"{m['tawss_own']:14.5f}{m['tawss_law']:11.5f}")
    for q, name in (("osi", "OSI"), ("tawss", "TAWSS")):
        out += ["", f"{name} respecto de GNPt (%), IC 95 % entre ciclos",
                f"{'caso':6s}{'n':>3s}" + "".join(h.rjust(26) for h in ("total", "por el flujo", "por el esfuerzo"))]
        for c in cases:
            both = sorted(set(R[c]) & set(R["GNPt"]))
            if c == "GNPt" or len(both) < 3:
                continue
            g = R["GNPt"]
            L = lambda a, b: ci([math.log(x / y) for x, y in zip(a, b)])  # noqa: E731
            own = [R[c][k][q + "_own"] for k in both]
            lw = [R[c][k][q + "_law"] for k in both]
            v = (L(own, [g[k][q + "_own"] for k in both]), L(lw, [g[k][q + "_law"] for k in both]), L(own, lw))
            out.append(f"{c:6s}{len(both):3d}" + "".join(f"{x[0]:+7.1f} [{x[1]:+6.1f},{x[2]:+7.1f}]".rjust(26) for x in v))
    print("\n".join(out))
    open("wall_osi.txt", "w").write("\n".join(out) + "\n")


KEYS = ["osi_driver", "osi_own", "osi_law", "tawss_own", "tawss_law"]
if __name__ == "__main__":
    main()
