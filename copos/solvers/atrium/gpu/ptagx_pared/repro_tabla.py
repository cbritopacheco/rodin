"""Reproduce la tabla 5.3 del procedimiento (F media global, nM) con el banco propio."""
import csv, sys
import numpy as np
from bench1d import Slab

doc = {  # (delta_um, jx, t): A D U R P
 (26.57,1,120):(79.909,79.955,79.939,80.471,80.482),
 (26.57,30,120):(209.903,211.318,211.418,208.881,208.936),
 (26.57,1,600):(418.195,418.745,418.769,418.201,418.268),
 (26.57,30,600):(561.660,562.850,562.927,560.966,561.132),
 (65,1,120):(68.276,66.798,66.764,74.091,74.107),
 ("65f",1,120):(68.327,66.844,66.827,74.169,74.176)}
hist = {(1,120):79.698,(30,120):209.347,(1,600):417.087,(30,600):560.172}
cases = {"A":dict(model="film",r=1,src="react"),"D":dict(model="film",r=32,src="react"),
         "U":dict(model="film",r=32,src="uniform"),"R":dict(model="film",r=32,src="wall"),
         "P":dict(model="p1")}
rows=[]; worst=0
for (dl,jx,t),ref in doc.items():
    fine = dl=="65f"; d=(65 if fine else dl)*1e-6
    N,dt = (96,0.05) if fine else (48,0.1)
    vals=[]
    for name,kw in cases.items():
        s=Slab(delta=d,jx=jx,N=N,dt=dt,**kw); r=s.run(tend=t,snaps=(t,))
        vals.append(r["snaps"][t]["Fglob"])
    err=[100*(v/x-1) for v,x in zip(vals,ref)]
    worst=max(worst,max(abs(e) for e in err))
    print(f"delta={dl} jx={jx} t={t}: "+"  ".join(f"{n}={v:.3f}({x:.3f})" for n,v,x in zip(cases,vals,ref)),
          f" maxerr%={max(abs(e) for e in err):.4f}")
    rows.append([dl,jx,t]+vals+list(ref))
print("max |error| vs tabla 5.3 (%):", round(worst,4))
# historico extra=1
for (jx,t),ref in hist.items():
    s=Slab(model="film",r=1,src="react",delta=26.57e-6,jx=jx,extra=1); v=s.run(tend=t,snaps=(t,))["snaps"][t]["Fglob"]
    print(f"extra=1 jx={jx} t={t}: {v:.3f} (doc {ref}) err%={100*(v/ref-1):.4f}")
    rows.append(["extra1",jx,t,v,"","","","",ref,"","","",""])
with open("repro_tabla53.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["delta_um","jx","t","A","D","U","R","P","A_doc","D_doc","U_doc","R_doc","P_doc"]); w.writerows(rows)
