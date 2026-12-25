"""Flujo pulsatil: gamma(t) = media + amp*cos(2 pi t/T), T=1 s. delta de la media del ciclo de |gamma|."""
import itertools, pickle, time
import numpy as np
from multiprocessing import Pool
from duct2d import Duct
from chem import Treatment
COMMON = dict(nx=80, Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8, E_lo=0.0)
MODELS = {
 "R4fija": dict(model="film", r=4, src="wall", N=48, dt=0.05),
 "R4mov":  dict(model="film", r=4, src="wall", advfilm=True, N=48, dt=0.05),
 "G4":     dict(model="film", r=4, src="wall", advfilm=True, fgauss=True, N=48, dt=0.05),
 "R64mov": dict(model="film", r=64, src="wall", advfilm=True, N=48, dt=0.05),
 "P1ref":  dict(model="p1", N=96, dt=0.025),
 "P1fine": dict(model="p1", N=192, dt=0.0125),
}
PULSES = {"estac10": (10.0, 0.0), "osc10": (0.0, 10.0), "osc30": (0.0, 30.0), "osc100": (0.0, 100.0),
          "m10a10": (10.0, 10.0), "m10a30": (10.0, 30.0), "m3a30": (3.0, 30.0)}
def run(job):
    m, p, mult = job
    mean, amp = PULSES[p]
    d = Duct(gamma=0.0, pulse=(mean, amp, 1.0), jx=mult, treat=Treatment("a", iia=34.0), **COMMON, **MODELS[m])
    return job, d.run(tend=120, snaps=(10, 40, 120)), d.delta, d.gamma
if __name__ == "__main__":
    jobs = [(m, p, f) for p in PULSES for f in (1.0, 30.0) for m in MODELS]
    res = {}; t0 = time.time()
    with Pool(4) as pool:
        for k, (job, out, dl, gc) in enumerate(pool.imap_unordered(run, jobs)):
            res[job] = (out, dl, gc)
            if k % 10 == 0: print(k, len(jobs), round(time.time() - t0), flush=True)
    pickle.dump(res, open("ducto_pulsatil.pkl", "wb")); print("fin")
