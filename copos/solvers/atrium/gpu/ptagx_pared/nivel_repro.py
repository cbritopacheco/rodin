"""Reproduccion del banco de PTAGX_nivel.md con el ducto propio.

Pelicula G6 movil en [0, delta] + 8 puntos exteriores en [delta, delta+160 um] segun la regla,
frente a la referencia R64 + 48 celdas graduadas (96 en la serie fina). El piloto G8 del caso
da las longitudes de nivel (h_X, l_X, l_M) a 120 s con las que se colocan los cortes informados.
Metrica 'mapa': 100 sum|f_i - f_ref,i| / sum f_ref,i del perfil de F medio de pelicula.
"""
import itertools, pickle, time
import numpy as np, pandas as pd
from multiprocessing import Pool
import chem
from chem import Treatment
from duct2d import Duct
from nivel_malla import mesh_exterior, rule_split, rule_sinh, lengths_from_duct

COMMON = dict(Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8, E_lo=0.0, src="wall",
              advfilm=True, model="film")
SNAPS = (10, 40, 120)


def make(gamma, m, anti, nx, dt, r, fgauss, rule, nb):
    delta = chem.film_thickness(gamma, 5e-3)
    bm = mesh_exterior(delta, H=1e-3, rule=rule, nb=nb)
    return Duct(gamma=gamma, jx=m, nx=nx, dt=dt, r=r, fgauss=fgauss,
                treat=Treatment("a", iia=float(anti)), bmesh=bm, **COMMON)


def case(job):
    (gamma, m, anti), mode = job
    nx, dt, nbref = (80, 0.1, 48) if mode != "fino" else (160, 0.05, 96)
    t0 = time.time()
    ref = make(gamma, m, anti, nx, dt, 64, False, "graded", nbref).run(tend=120, snaps=SNAPS)
    from nivel_malla import gauss01
    dp = make(gamma, m, anti, nx, dt, 6, True, gauss01(8), 8)   # piloto: 8 puntos de Gauss
    pil = dp.run(tend=120, snaps=SNAPS)
    hX, lX, lM = lengths_from_duct(dp)
    d_um = dp.delta * 1e6
    med = lambda v: float(np.median(v)) if len(v) else np.nan
    valid = lambda v: v if (np.isfinite(v) and 0 < v < 160) else d_um   # si no, corte fijo
    ext_raw, par_raw, extM_raw = med(lX), med(hX), med(lM)
    a_ext, a_par = valid(ext_raw), valid(par_raw)
    a_xm = valid(max(ext_raw, extM_raw) if np.isfinite(extM_raw) else ext_raw)
    rules = {"G8": gauss01(8), "doble_delta": rule_split(d_um), "doble_nivel": rule_split(a_ext),
             "doble_pared": rule_split(a_par), "doble_XM": rule_split(a_xm),
             "sinh_delta": rule_sinh(d_um), "sinh_nivel": rule_sinh(a_ext)}
    acut = {"doble_delta": d_um, "doble_nivel": a_ext, "doble_pared": a_par, "doble_XM": a_xm,
            "sinh_delta": d_um, "sinh_nivel": a_ext, "G8": np.nan}
    runs = {"G8": pil}
    for name, rl in rules.items():
        if name == "G8":
            continue
        runs[name] = make(gamma, m, anti, nx, dt, 6, True, rl, 8).run(tend=120, snaps=SNAPS)
    rows = []
    for name, out in runs.items():
        for t in SNAPS:
            p, pr = out[t]["Fband"], ref[t]["Fband"]
            rows.append(dict(serie=mode, gamma=gamma, m=m, anti=anti, metodo=name, t=t,
                             delta_um=d_um, a_um=acut[name],
                             pared=par_raw, ext=ext_raw, extM=extM_raw,
                             mapa=100 * np.abs(p - pr).sum() / pr.sum(),
                             error_F=100 * (out[t]["D"].mean() / ref[t]["D"].mean() - 1),
                             Fb_ref=ref[t]["Fband"].mean()))
    return rows, time.time() - t0


if __name__ == "__main__":
    jobs = [(c, "base") for c in itertools.product([0, .1, 1, 10, 100], [1, 30], [0, 34])]
    jobs += [(c, "otros") for c in itertools.product([.03, .4, 3, 30, 70], [3, 12], [17, 68])]
    jobs += [(c, "fino") for c in itertools.product([1, 10, 100], [1, 30], [34])]
    out, t0 = [], time.time()
    with Pool(4) as pool:
        for k, (rows, tc) in enumerate(pool.imap_unordered(case, jobs)):
            out.extend(rows)
            print(k + 1, len(jobs), round(time.time() - t0), f"caso {round(tc)} s", flush=True)
    pd.DataFrame(out).to_csv("nivel_repro.csv", index=False)
    print("fin")
