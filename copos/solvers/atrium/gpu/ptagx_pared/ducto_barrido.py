"""Ducto 2D con cizalla: cierres de pared frente a la referencia resuelta (P1 fino, banda advectada)."""
import itertools, sys, time, pickle
import numpy as np
from multiprocessing import Pool
from duct2d import Duct

NX = 200
REF = dict(model="p1", N=96, dt=0.05)
CANDS = {
 "A":      dict(model="film", r=1, src="react"),
 "R4":     dict(model="film", r=4, src="wall"),
 "A_adv":  dict(model="film", r=1, src="react", advfilm=True),
 "R4_adv": dict(model="film", r=4, src="wall", advfilm=True),
 "P48":    dict(model="p1", N=48),
}
GAMMA = [1.0, 10.0, 100.0]; JX = [1.0, 10.0, 30.0]; TREAT = ["antiIIa34", "control"]

def run(job):
    name, gam, jx, tr = job
    kw = dict(REF) if name == "REF" else dict(CANDS[name])
    kw.setdefault("N", 48); kw.setdefault("dt", 0.1)
    d = Duct(gamma=gam, jx=jx, treat=tr, nx=NX, **kw)
    out = d.run(tend=600, snaps=(120, 300, 600))
    return job, out

if __name__ == "__main__":
    jobs = [(n, g, j, t) for g, j, t in itertools.product(GAMMA, JX, TREAT) for n in ["REF"] + list(CANDS)]
    t0 = time.time(); res = {}
    with Pool(4) as p:
        for k, (job, out) in enumerate(p.imap_unordered(run, jobs)):
            res[job] = out
            print(k + 1, len(jobs), round(time.time() - t0), flush=True)
    pickle.dump(res, open("ducto_resultados.pkl", "wb"))
    print("fin")
