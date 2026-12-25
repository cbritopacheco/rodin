"""Primer elemento de sangre h1 (malla geometrica, crecimiento 1.25, hmax 0.5 mm)."""
import numpy as np, pandas as pd
from multiprocessing import Pool
from bench1d import Slab, mesh_geom, L0
KEYS=["F120","F600","Fb40","Fb120","tgel","tact"]
def run(a):
    dl,jx,kw,h1,ref=a; kw=dict(kw)
    if ref: kw.update(model="film",r=64,src="wall",N=192,dt=0.025)
    else:
        Lb=L0 if kw["model"]=="p1" else L0-dl*1e-6
        kw["xmesh"]=mesh_geom(h1*1e-6,Lb); kw["dt"]=0.1
    s=Slab(delta=dl*1e-6,jx=jx,**kw); r=s.run(tend=600,snaps=(40,120,600),series=False); S=r["snaps"]
    return np.array([S[120]["Fglob"],S[600]["Fglob"],S[40]["Fband"],S[120]["Fband"],r["t_gel"] or np.nan,r["t_act"] or np.nan])
M={'A':dict(model="film",r=1,src="react"),'R4':dict(model="film",r=4,src="wall"),'P':dict(model="p1")}
H1=[5,10,20,40,80,160,320]
if __name__=="__main__":
    cases=[(65,1),(40,3),(26.57,30)]
    with Pool(4) as p:
        refs=dict(zip(cases,p.map(run,[(d,j,{},0,True) for d,j in cases])))
        jobs=[(d,j,kw,h,False) for d,j in cases for m,kw in M.items() for h in H1]; res=p.map(run,jobs)
    it=iter(res); rows=[]
    for c in cases:
        for m in M:
            for h in H1:
                e=100*(next(it)/refs[c]-1); rows.append(dict(delta=c[0],jx=c[1],modelo=m,h1_um=h,h1_sobre_delta=round(h/c[0],2),**dict(zip(KEYS,e))))
    df=pd.DataFrame(rows); df.to_csv("estudio_h1.csv",index=False)
    # peor caso por h1/delta
    df["peor"]=df[["F120","Fb40","Fb120","tgel","tact"]].abs().max(axis=1)
    pd.set_option("display.width",200)
    print(df.pivot_table(index="h1_um",columns="modelo",values="peor",aggfunc="max").round(1))
    print(df[df.h1_um<=40].groupby(["modelo","h1_um"])[["F120","Fb40","tgel"]].agg(lambda s:s.abs().max()).round(1))
