import pickle, itertools, numpy as np, pandas as pd
res = pickle.load(open("ducto_gauss.pkl", "rb"))
scen = sorted({(k[1], k[2], k[3]) for k in res})
models = ["R4fija", "R4mov", "G4", "G6", "R8mov", "R64mov"]
H = 1e-3
def disc(a, r):
    return 100 * np.abs(a - r).sum() / np.abs(r).sum() if np.abs(r).sum() > 0 else np.nan
rows = []
for (g, f, a) in scen:
    for refname in ("R64mov", "P1ref"):
        ref = res[(refname, g, f, a)][0]
        for m in models + (["P1ref"] if refname == "R64mov" else []):
            if m == refname: continue
            o = res[(m, g, f, a)][0]
            for t in (10, 40, 120):
                rows.append(dict(ref=refname, modelo=m, gamma=g, mult=f, anti=a, t=t,
                    perfil=disc(o[t]["Fband"], ref[t]["Fband"]),
                    Fglob=100 * (o[t]["D"].mean() / ref[t]["D"].mean() - 1) if ref[t]["D"].mean() > 0 else np.nan,
                    X=disc(o[t]["X"], ref[t]["X"]), M=disc(o[t]["M"], ref[t]["M"]), d=disc(o[t]["d"], ref[t]["d"]),
                    Fdep=ref[t]["D"].mean() / H))
df = pd.DataFrame(rows); df.to_csv("ducto_gauss_metricas.csv", index=False)
pd.set_option("display.width", 200)
for refname in ("R64mov", "P1ref"):
    print(f"\n=== referencia {refname}: maxima discrepancia del perfil F_banda (%), 20 escenarios ===")
    s = df[(df.ref == refname)]
    print(s.pivot_table(index="modelo", columns="t", values="perfil", aggfunc="max").round(2))
    print("mediana a 120 s:", s[s.t == 120].groupby("modelo").perfil.median().round(2).to_dict())
    print("max |error F global| a 120 s:", s[s.t == 120].assign(v=lambda d: d.Fglob.abs()).groupby("modelo").v.max().round(2).to_dict())
# G4 vs R4mov: casos ganados
for refname in ("R64mov", "P1ref"):
    s = df[df.ref == refname]
    for t in (10, 40, 120):
        a = s[(s.modelo == "G4") & (s.t == t)].set_index(["gamma", "mult", "anti"]).perfil
        b = s[(s.modelo == "R4mov") & (s.t == t)].set_index(["gamma", "mult", "anti"]).perfil
        ok = a.notna() & b.notna()
        print(f"ref {refname} t={t}: G4 mejor que R4mov en {(a[ok] < b[ok]).sum()}/{ok.sum()}")
# consistencia de las referencias, y discrepancia con la referencia segun cizalla
print("\nR64mov frente a P1ref (consistencia de las referencias), perfil % por cizalla, t=120:")
s = df[(df.ref == "P1ref") & (df.modelo == "R64mov") & (df.t == 120)]
print(s.groupby("gamma").perfil.agg(["max", "median"]).round(2).T)
print("\nF fija vs movil frente a P1ref (perfil %, t=120) por cizalla: max")
s = df[(df.ref == "P1ref") & (df.t == 120)]
print(s.pivot_table(index="modelo", columns="gamma", values="perfil", aggfunc="max").round(1))
print("\nX, M, d de la banda (max discrepancia % a 40 s) frente a P1ref")
print(df[(df.ref == "P1ref") & (df.t == 40)].groupby("modelo")[["X", "M", "d"]].max().round(2))
