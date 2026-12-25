"""Lamina 1D cerrada: G4 y G6 (nodos de Gauss) frente a la misma referencia del barrido de 240 escenarios."""
import csv, itertools, time
from multiprocessing import Pool
import sweep
from sweep import DELTAS, JX, TREAT, EE, KEYS
from bench1d import Slab
import numpy as np
CANDS = {"G4": dict(model="film", r=4, src="wall", fgauss=True), "G6": dict(model="film", r=6, src="wall", fgauss=True)}
def run(job):
    name, dl, jx, tr, E = job
    kw = dict(CANDS[name]); kw.setdefault("N", 48); kw.setdefault("dt", 0.1)
    s = Slab(delta=dl * 1e-6, jx=jx, treat=tr, E=E, **kw); r = s.run(tend=600, snaps=(40, 120, 600), series=False); S = r["snaps"]
    nan = float("nan")
    return job, [S[120]["Fglob"], S[600]["Fglob"], S[40]["Fband"], S[120]["Fband"], r["t_gel"] if r["t_gel"] is not None else nan, r["t_act"] if r["t_act"] is not None else nan]
if __name__ == "__main__":
    jobs = [(n,) + s for s in itertools.product(DELTAS, JX, TREAT, EE) for n in CANDS]
    with Pool(4) as p, open("barrido_gauss1d.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["modelo", "delta_um", "jx", "tratamiento", "E"] + KEYS)
        for job, v in p.imap_unordered(run, jobs, chunksize=4): w.writerow(list(job) + v)
    print("fin")
