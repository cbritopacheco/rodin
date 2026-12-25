"""Robustez en dt y conservacion/positividad; rutina historica; lavado tangencial."""
import sys, numpy as np, pandas as pd
from multiprocessing import Pool
from bench1d import Slab, mesh_sinh, L0
import chem
import chem as chem
G0 = 7350.0
def job(a):
    tag, dl, jx, kw, extra = a
    kw = dict(kw); kw.setdefault("N", 48); kw.setdefault("dt", 0.1)
    s = Slab(delta=dl * 1e-6, jx=jx, **kw)
    r = s.run(tend=600, snaps=(40, 120, 600), series=True)
    S = r["snaps"]; ser = r["series"]
    cons = max(abs(m["inv_GMF"] / G0 - 1) for m in ser)
    cons2 = max(abs(m["inv_MFC"]) for m in ser) / G0
    return dict(tag=tag, delta=dl, jx=jx, F120=S[120]["Fglob"], F600=S[600]["Fglob"], Fb40=S[40]["Fband"],
                Fb120=S[120]["Fband"], tgel=r["t_gel"], tact=r["t_act"], minc=min(m["minc"] for m in ser),
                PT=max(m["PT_excess"] for m in ser), cons_GMF=cons, cons_MFC=cons2, **extra)
if __name__ == "__main__":
    which = sys.argv[1]
    jobs = []
    if which == "dt":
        for dl, jx in [(65, 1), (40, 3), (26.57, 30)]:
            jobs.append(("REF", dl, jx, dict(model="film", r=64, src="wall", N=192, dt=0.025), dict(dtv=0.025)))
            for dt in (0.025, 0.05, 0.1, 0.2, 0.5, 1.0):
                for n, kw in {"A": dict(model="film", r=1, src="react"), "R4": dict(model="film", r=4, src="wall"),
                              "P24": dict(model="p1", N=24)}.items():
                    jobs.append((n, dl, jx, dict(kw, dt=dt), dict(dtv=dt)))
    elif which == "hist":
        for dl, jx in [(26.57, 1), (65, 1)]:
            jobs.append(("REF", dl, jx, dict(model="film", r=64, src="wall", N=192, dt=0.025), dict(dtv=0.025)))
            for N in (16, 24, 48):
                for dt in (0.05, 0.1, 0.5):
                    jobs.append(("hist", dl, jx, dict(model="hist", N=N, dt=dt), dict(dtv=dt, N=N)))
                    jobs.append(("A", dl, jx, dict(model="film", r=1, src="react", N=N, dt=dt), dict(dtv=dt, N=N)))
    elif which == "wash":
        XI = 5e-3
        for gam in (1.0, 10.0, 100.0, 1000.0):
            dl = chem.film_thickness(gam, XI) * 1e6          # delta de Chemistry::filmThickness
            for jx in (3, 30):
                w = (gam, XI)                                  # lambda(y) = gamma y / xi
                jobs.append(("REF", dl, jx, dict(model="film", r=64, src="wall", N=192, dt=0.025, wash=w), dict(gam=gam)))
                for n, kw in {"A": dict(model="film", r=1, src="react"), "R4": dict(model="film", r=4, src="wall"),
                              "P48": dict(model="p1", N=48)}.items():
                    jobs.append((n, dl, jx, dict(kw, wash=w), dict(gam=gam)))
    with Pool(4) as p:
        res = p.map(job, jobs)
    df = pd.DataFrame(res); df.to_csv(f"estudio_{which}.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(df.round(3).to_string())
