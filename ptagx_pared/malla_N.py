"""Sensibilidad a la malla de sangre graduada (N intervalos sinh, profundidad b)."""
import numpy as np, pandas as pd
from multiprocessing import Pool
from bench1d import Slab
KEYS=["F120","F600","Fb40","Fb120","tgel","tact"]
def run(a):
    dl,jx,kw=a; kw=dict(kw); kw.setdefault("dt",0.1)
    s=Slab(delta=dl*1e-6,jx=jx,**kw); r=s.run(tend=600,snaps=(40,120,600),series=False); S=r["snaps"]
    return np.array([S[120]["Fglob"],S[600]["Fglob"],S[40]["Fband"],S[120]["Fband"],r["t_gel"] or np.nan,r["t_act"] or np.nan])
REF=dict(model="film",r=64,src="wall",N=192,dt=0.025)
M={"A":dict(model="film",r=1,src="react"),"R4":dict(model="film",r=4,src="wall"),"P":dict(model="p1")}
if __name__=="__main__":
    sc=[(65,1),(40,3),(26.57,30),(10,3)]
    cfg=[(N,1e-3) for N in (8,12,16,24,32,48,96)]+[(24,0.5e-3),(24,2e-3),(48,0.5e-3),(48,2e-3)]
    with Pool(4) as p:
        refs=p.map(run,[(d,j,REF) for d,j in sc])
        jobs=[(d,j,dict(kw,N=N,b=b)) for (N,b) in cfg for m,kw in M.items() for d,j in sc]
        out=p.map(run,jobs)
    it=iter(out); rows=[]
    for (N,b) in cfg:
        for m in M:
            errs=[]
            for k,(d,j) in enumerate(sc):
                errs.append(100*np.abs(next(it)/refs[k]-1))
            E=np.array(errs); h1=None
            from bench1d import mesh_sinh, ELL
            x=mesh_sinh(1e-2,N,b); h1=(x[1]-x[0])*1e6
            rows.append(dict(modelo=m,N=N,b_mm=b*1e3,h1_um=round(h1,2),**{f"max_{k}":E[:,i].max() for i,k in enumerate(KEYS)}))
    df=pd.DataFrame(rows); df.to_csv("estudio_malla_N.csv",index=False)
    pd.set_option("display.width",200); print(df.round(2).to_string())
