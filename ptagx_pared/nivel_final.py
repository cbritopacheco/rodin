"""Pruebas de cierre del modelo final (pendientes del documento PTAGX_nivel.md):
 A  variantes de la regla exterior en los 40 escenarios estacionarios
    (corte en delta o 2*delta, reparto 4+4 / 5+3 / 3+5, pelicula G4 o G6, sinh)
 B  flujo pulsatil e inversion (gamma(t) = media + amp cos(2 pi t/T), T = 1 s)
 C  espesor de la banda exterior b en {80, 160, 320} um
 D  refinado por separado: dt, nx, puntos de banda (8 -> 16), pelicula (G6 -> G8)
Referencia siempre: R64 movil + 48 celdas graduadas (misma nx y dt que el candidato).
"""
import itertools, pickle, time, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
import chem
from chem import Treatment
from duct2d import Duct
from nivel_malla import mesh_exterior, rule_split, rule_sinh, gauss01

COMMON = dict(Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8, E_lo=0.0, src="wall",
              advfilm=True, model="film")
SNAPS = (10, 40, 120)


def delta_of(gamma, pulse):
    if pulse is None:
        return chem.film_thickness(gamma, 5e-3), None
    tt = np.linspace(0, pulse[2], 4001)[:-1]
    gc = np.abs(pulse[0] + pulse[1] * np.cos(2 * np.pi * tt / pulse[2])).mean()
    return chem.film_thickness(gc, 5e-3), gc


def build(gamma, m, anti, spec, nx=80, dt=0.1, pulse=None, b=160e-6):
    delta, _ = delta_of(gamma, pulse)
    d_um = delta * 1e6
    kind, r, fg = spec["kind"], spec["r"], spec.get("fgauss", True)
    if kind == "ref":
        rule, nb = "graded", spec.get("nb", 48)
    elif kind == "G":
        rule, nb = gauss01(spec["np"]), spec["np"]
    elif kind == "split":
        a = {"delta": d_um, "2delta": 2 * d_um}[spec["a"]]
        a = min(a, 0.95 * b * 1e6)                      # el corte no puede salir de la banda
        rule = rule_split(a, n=spec.get("n1", 4), b_um=b * 1e6)
        if spec.get("n2", 4) != spec.get("n1", 4):      # reparto asimetrico
            z1, w1 = gauss01(spec["n1"]); z2, w2 = gauss01(spec["n2"])
            af = a / (b * 1e6)
            rule = (np.r_[z1 * af, af + z2 * (1 - af)], np.r_[w1 * af, w2 * (1 - af)])
        nb = spec.get("n1", 4) + spec.get("n2", 4)
    elif kind == "sinh":
        rule, nb = rule_sinh(d_um, n=spec.get("np", 8), b_um=b * 1e6), spec.get("np", 8)
    bm = mesh_exterior(delta, H=1e-3, b=b, rule=rule, nb=nb)
    return Duct(gamma=0.0 if pulse else gamma, jx=m, nx=nx, dt=dt, r=r, fgauss=fg,
                delta=delta, pulse=pulse, treat=Treatment("a", iia=float(anti)),
                bmesh=bm, **COMMON)


REF = dict(kind="ref", r=64, fgauss=False)
VAR_A = {
    "G6+doble_delta":  dict(kind="split", r=6, a="delta"),
    "G4+doble_delta":  dict(kind="split", r=4, a="delta"),
    "G6+doble_2delta": dict(kind="split", r=6, a="2delta"),
    "G6+split53":      dict(kind="split", r=6, a="delta", n1=5, n2=3),
    "G6+split35":      dict(kind="split", r=6, a="delta", n1=3, n2=5),
    "G6+sinh_delta":   dict(kind="sinh", r=6),
    "G4+sinh_delta":   dict(kind="sinh", r=4),
    "G6+G8":           dict(kind="G", r=6, np=8),
}
VAR_B = {k: VAR_A[k] for k in ("G6+doble_delta", "G4+doble_delta", "G6+sinh_delta", "G6+G8")}
PULSES = {"osc10": (0.0, 10.0, 1.0), "osc30": (0.0, 30.0, 1.0),
          "m3a30": (3.0, 30.0, 1.0), "m10a10": (10.0, 10.0, 1.0)}


def metric(out, ref):
    rows = []
    for t in SNAPS:
        p, pr = out[t]["Fband"], ref[t]["Fband"]
        rows.append((t, 100 * np.abs(p - pr).sum() / pr.sum(),
                     100 * (out[t]["D"].mean() / ref[t]["D"].mean() - 1)))
    return rows


def job_run(a):
    tag, gamma, m, anti, extra = a
    kw = dict(extra)
    variants = kw.pop("variants")
    ref = build(gamma, m, anti, REF, **kw).run(tend=120, snaps=SNAPS)
    rows = []
    for name, spec in variants.items():
        out = build(gamma, m, anti, spec, **kw).run(tend=120, snaps=SNAPS)
        for t, mp, eF in metric(out, ref):
            rows.append(dict(bloque=tag, gamma=gamma, m=m, anti=anti, metodo=name, t=t,
                             mapa=mp, error_F=eF, **{k: (str(v) if k == "pulse" else v)
                                                     for k, v in extra.items() if k != "variants"}))
    return rows


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "ABC"
    jobs = []
    if "A" in which:
        scen = list(itertools.product([0, .1, 1, 10, 100], [1, 30], [0, 34]))
        scen += list(itertools.product([.03, .4, 3, 30, 70], [3, 12], [17, 68]))
        jobs += [("A", g, m, a, dict(variants=VAR_A)) for g, m, a in scen]
    if "B" in which:
        jobs += [("B", 0.0, m, 34, dict(variants=VAR_B, pulse=p)) for p in PULSES.values()
                 for m in (1, 30)]
    if "C" in which:
        jobs += [("C", g, m, 34, dict(variants=VAR_B, b=b)) for b in (80e-6, 320e-6)
                 for g in (1, 10, 100) for m in (1, 30)]
    if "D" in which:
        g, m, a = 100, 30, 34
        fino = {"G6+doble_delta": VAR_A["G6+doble_delta"],
                "G6+doble16": dict(kind="split", r=6, a="delta", n1=8, n2=8),
                "G8film+doble_delta": dict(kind="split", r=8, a="delta"),
                "G6+sinh_delta": VAR_A["G6+sinh_delta"]}
        jobs += [("D", g, m, a, dict(variants=fino, dt=dt)) for dt in (0.1, 0.05, 0.025)]
        jobs += [("D", g, m, a, dict(variants=fino, nx=nx)) for nx in (160, 320)]
    out, t0 = [], time.time()
    with Pool(4) as pool:
        for k, rows in enumerate(pool.imap_unordered(job_run, jobs)):
            out.extend(rows)
            print(k + 1, len(jobs), round(time.time() - t0), flush=True)
    pd.DataFrame(out).to_csv(f"nivel_final_{which}.csv", index=False)
    print("fin")
