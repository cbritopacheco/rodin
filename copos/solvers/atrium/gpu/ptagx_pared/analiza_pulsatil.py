import pickle, numpy as np, pandas as pd
res = pickle.load(open("ducto_pulsatil.pkl", "rb"))
H = 1e-3
pulses = ["estac10", "osc10", "osc30", "osc100", "m10a10", "m10a30", "m3a30"]
models = ["R4fija", "R4mov", "G4", "R64mov", "P1ref"]
def disc(a, r): return 100 * np.abs(a - r).sum() / np.abs(r).sum() if np.abs(r).sum() > 0 else np.nan
rows = []
for p in pulses:
    for f in (1.0, 30.0):
        ref = res[("P1fine", p, f)][0]; dl, gc = res[("P1fine", p, f)][1], res[("P1fine", p, f)][2]
        for m in models:
            o = res[(m, p, f)][0]
            for t in (10, 40, 120):
                rows.append(dict(pulso=p, mult=f, modelo=m, t=t, delta_um=dl * 1e6, gam_ciclo=gc, perfil=disc(o[t]["Fband"], ref[t]["Fband"]),
                    Fglob=100 * (o[t]["D"].mean() / ref[t]["D"].mean() - 1) if ref[t]["D"].mean() > 0 else np.nan,
                    Fdep=ref[t]["D"].mean() / H, M=disc(o[t]["M"], ref[t]["M"]), d=disc(o[t]["d"], ref[t]["d"])))
df = pd.DataFrame(rows); df.to_csv("ducto_pulsatil_metricas.csv", index=False)
pd.set_option("display.width", 200)
print("referencia: P1 fino (N=192, dt=0.0125). Discrepancia del perfil F_banda (%) a 120 s; en cada celda flujo x1 / x30")
s = df[df.t == 120]
tab = {}
for m in models:
    tab[m] = {p: "/".join(f"{s[(s.modelo==m)&(s.pulso==p)&(s.mult==f)].perfil.iloc[0]:.1f}" for f in (1.0, 30.0)) for p in pulses}
print(pd.DataFrame(tab).T[pulses])
print("\ngamma medio del ciclo de |gamma| y delta (um):", {p: (round(df[df.pulso==p].gam_ciclo.iloc[0],2), round(df[df.pulso==p].delta_um.iloc[0],1)) for p in pulses})
print("\ndeposito F medio del dominio a 120 s (nM) de la referencia fina, flujo x1 / x30:")
print({p: "/".join(f"{s[(s.modelo=='P1ref')&(s.pulso==p)&(s.mult==f)].Fdep.iloc[0]:.2f}" for f in (1.0, 30.0)) for p in pulses})
print("\nerror % de F global a 120 s (x1 / x30):")
tab = {m: {p: "/".join(f"{s[(s.modelo==m)&(s.pulso==p)&(s.mult==f)].Fglob.iloc[0]:+.1f}" for f in (1.0, 30.0)) for p in pulses} for m in models}
print(pd.DataFrame(tab).T[pulses])
