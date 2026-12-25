"""Banco del documento PTAGX_pelicula_Gauss.md reproducido con el banco propio:
canal 10x1 mm, parche activo [2.5,7.5] mm con E=0.8 (0 fuera), xi=5 mm, delta=filmThickness(gamma, xi).
Modelos: R4 fija, R4 movil, G4, G6, R8 movil; referencias: R64 movil (como el documento) y P1 resuelta."""
import itertools, pickle, sys, time
import numpy as np
from multiprocessing import Pool
from duct2d import Duct
from chem import Treatment

NX = 80
def treat(a):
    return Treatment(f"a{a}", iia=float(a))
COMMON = dict(nx=NX, Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8, E_lo=0.0)
MODELS = {
 "R4fija": dict(model="film", r=4, src="wall"),
 "R4mov":  dict(model="film", r=4, src="wall", advfilm=True),
 "G4":     dict(model="film", r=4, src="wall", advfilm=True, fgauss=True),
 "G6":     dict(model="film", r=6, src="wall", advfilm=True, fgauss=True),
 "R8mov":  dict(model="film", r=8, src="wall", advfilm=True),
 "R64mov": dict(model="film", r=64, src="wall", advfilm=True),     # referencia del documento
 "P1ref":  dict(model="p1", N=96, dt=0.05),                          # referencia resuelta
}
def run(job):
    name, gam, mult, anti, extra = job
    kw = dict(MODELS[name]); kw.update(extra)
    kw.setdefault("N", 48); kw.setdefault("dt", 0.1)
    d = Duct(gamma=gam, jx=mult, treat=treat(anti), **COMMON, **kw)
    return job, d.run(tend=120, snaps=(10, 40, 120)), d.delta

if __name__ == "__main__":
    scen = list(itertools.product([0.0, 0.1, 1.0, 10.0, 100.0], [1.0, 30.0], [0, 34]))
    jobs = [(m, g, f, a, ()) for g, f, a in scen for m in MODELS]
    jobs = [(m, g, f, a, dict(e)) for m, g, f, a, e in jobs]
    jobs = [tuple(j[:4]) + (j[4],) for j in jobs]
    res = {}; t0 = time.time()
    with Pool(4) as p:
        for k, (job, out, dl) in enumerate(p.imap_unordered(run, [(m, g, f, a, e) for m, g, f, a, e in jobs])):
            res[(job[0], job[1], job[2], job[3])] = (out, dl)
            if k % 20 == 0: print(k, len(jobs), round(time.time() - t0), flush=True)
    pickle.dump(res, open("ducto_gauss.pkl", "wb")); print("fin")
