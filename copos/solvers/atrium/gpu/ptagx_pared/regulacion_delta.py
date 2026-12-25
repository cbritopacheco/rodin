"""Sensibilidad de F a delta (flujo de Xa fijo) con y sin regulacion (chi=0, phi=1), ducto de 10x1 mm, gamma=10."""
import sys, numpy as np, pandas as pd
from multiprocessing import Pool
from duct2d import Duct
from chem import Treatment
COMMON = dict(nx=80, Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8, E_lo=0.0)
def run(a):
    mod, dl, reg = a
    kw = dict(model="p1", N=96, dt=0.05) if mod == "P1" else dict(model="film", r=4, src="wall", advfilm=True, fgauss=True, N=48, dt=0.1)
    d = Duct(gamma=10.0, jx=1.0, delta=dl * 1e-6, treat=Treatment("a", iia=34.0), regulate=reg, **COMMON, **kw)
    o = d.run(tend=120, snaps=(120,)); return a, o[120]["D"].mean() / 1e-3
if __name__ == "__main__":
    jobs = [(m, dl, r) for m in ("P1", "G4") for dl in (15.0, 26.57, 65.0) for r in (True, False)]
    with Pool(4) as p: res = dict(p.map(run, jobs))
    rows = []
    for m in ("P1", "G4"):
        for reg in (True, False):
            b = res[(m, 26.57, reg)]
            rows.append(dict(modelo=m, regulacion=reg, F_26=b, cambio_15um=100 * (res[(m, 15.0, reg)] / b - 1), cambio_65um=100 * (res[(m, 65.0, reg)] / b - 1)))
    df = pd.DataFrame(rows); df.to_csv("regulacion_delta.csv", index=False); print(df.round(2).to_string())
