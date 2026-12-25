"""Barrido de escenarios: candidatos de pared frente a la referencia del continuo
(R con r=64, N=192, dt=0.025). Escribe barrido_escenarios.csv."""
import csv, itertools, sys, time
import numpy as np
from multiprocessing import Pool
from bench1d import Slab

CANDS = {
 "A":    dict(model="film", r=1, src="react"),
 "R2":   dict(model="film", r=2, src="wall"),
 "R3":   dict(model="film", r=3, src="wall"),
 "R4":   dict(model="film", r=4, src="wall"),
 "R6":   dict(model="film", r=6, src="wall"),
 "P16":  dict(model="p1", N=16),
 "P24":  dict(model="p1", N=24),
 "P48":  dict(model="p1", N=48),
}
REF = dict(model="film", r=64, src="wall", N=192, dt=0.025)
DELTAS = [10, 26.57, 40, 65]; JX = [0.3, 1, 3, 10, 30]
TREAT = ["antiIIa34", "control", "antiXa", "warfarina"]; EE = [0.3, 0.8, 1.0]
KEYS = ["F120", "F600", "Fb40", "Fb120", "tgel", "tact"]

def run(job):
    name, dl, jx, tr, E = job
    kw = dict(REF) if name == "REF" else dict(CANDS[name])
    kw.setdefault("N", 48); kw.setdefault("dt", 0.1)
    s = Slab(delta=dl * 1e-6, jx=jx, treat=tr, E=E, **kw)
    r = s.run(tend=600, snaps=(40, 120, 600), series=False)
    S = r["snaps"]
    nan = float("nan")
    return job, [S[120]["Fglob"], S[600]["Fglob"], S[40]["Fband"], S[120]["Fband"],
                 r["t_gel"] if r["t_gel"] is not None else nan,
                 r["t_act"] if r["t_act"] is not None else nan]

if __name__ == "__main__":
    scen = list(itertools.product(DELTAS, JX, TREAT, EE))
    jobs = [(n,) + s for s in scen for n in ["REF"] + list(CANDS)]
    t0 = time.time()
    with Pool(4) as p, open("barrido_escenarios.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["modelo", "delta_um", "jx", "tratamiento", "E"] + KEYS)
        for k, (job, v) in enumerate(p.imap_unordered(run, jobs, chunksize=4)):
            w.writerow(list(job) + v)
            if k % 200 == 0:
                print(k, len(jobs), round(time.time() - t0), flush=True)
    print("fin", round(time.time() - t0))
