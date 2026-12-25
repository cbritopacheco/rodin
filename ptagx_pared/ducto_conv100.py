"""Banco del documento a gamma=10 y 100 (x1 y x30, 34 nM): cierres de pelicula movil vs P1 convergida (N=384, dt=0.00625), con N=48/96/192 de sangre."""
import pickle, numpy as np
from multiprocessing import Pool
from duct2d import Duct
from chem import Treatment
COMMON = dict(nx=80, Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8, E_lo=0.0)
def cfg(m, N):
    dt = 4.8 / N
    if m == "P1": return dict(model="p1", N=N, dt=dt)
    kw = dict(model="film", src="wall", advfilm=True, N=N, dt=dt)
    return {**kw, **dict(R4=dict(r=4), G4=dict(r=4, fgauss=True), G6=dict(r=6, fgauss=True), R64=dict(r=64))[m]}
def run(j):
    m, N, g, f = j
    d = Duct(gamma=g, jx=f, treat=Treatment("a", iia=34.0), **COMMON, **cfg(m, N)); return j, d.run(tend=120, snaps=(40, 120))
if __name__ == "__main__":
    jobs = [("P1", 384, g, f) for g in (10., 100.) for f in (1., 30.)]
    jobs += [(m, N, g, f) for g in (10., 100.) for f in (1., 30.) for N in (48, 96, 192) for m in ("R4", "G4", "G6", "R64")]
    jobs += [("P1", N, g, f) for g in (10., 100.) for f in (1., 30.) for N in (48, 96, 192)]
    with Pool(4) as p: res = dict(p.map(run, jobs, chunksize=1))
    pickle.dump(res, open("ducto_conv100.pkl", "wb"))
    for g in (10., 100.):
        for f in (1., 30.):
            ref = res[("P1", 384, g, f)][120]
            print(f"gamma={g:g} x{f:g}  ref P1 N384: Fdep={ref['D'].mean()/1e-3:.3f} nM")
            for m in ("P1", "R4", "G4", "G6", "R64"):
                print(f"   {m:4s}", "  ".join(f"N{N}: perfil {100*np.abs(res[(m,N,g,f)][120]['Fband']-ref['Fband']).sum()/np.abs(ref['Fband']).sum():5.2f}% F {100*(res[(m,N,g,f)][120]['D'].mean()/ref['D'].mean()-1):+6.2f}%" for N in (48, 96, 192)))
