import pickle, itertools, numpy as np, pandas as pd
res = pickle.load(open("ducto_resultados.pkl", "rb"))
NX = 200; x = (np.arange(NX) + .5) * 10 / NX      # mm
mask2 = x >= 2.0                                   # sin el frente de entrada
rows = []
scen = sorted({(k[1], k[2], k[3]) for k in res})
cands = sorted({k[0] for k in res} - {"REF"})
H = 3e-3
for (g, j, tr) in scen:
    ref = res[("REF", g, j, tr)]
    for c in cands:
        o = res[(c, g, j, tr)]
        for t in (120, 300, 600):
            r, a = ref[t], o[t]
            Dm_r = r["D"].mean() / H * 1 ; Dm_a = a["D"].mean() / H
            def mp(f, m=slice(None)):
                return 100 * np.abs(a[f][m] - r[f][m]).sum() / np.abs(r[f][m]).sum()
            rows.append(dict(gamma=g, jx=j, trat=tr, modelo=c, t=t, Dmean_ref=Dm_r,
                             err_Dmean=100 * (Dm_a / Dm_r - 1), map_Fband=mp("Fband"), map_Fband_x2=mp("Fband", mask2),
                             map_D=mp("D"), map_D_x2=mp("D", mask2)))
        ta, tr_ = o["tact"], ref["tact"]
        both = ~np.isnan(ta) & ~np.isnan(tr_)
        mism = int((np.isnan(ta) ^ np.isnan(tr_)).sum())
        e = 100 * np.abs(ta[both] / tr_[both] - 1) if both.any() else np.array([np.nan])
        rows.append(dict(gamma=g, jx=j, trat=tr, modelo=c, t=-1, Dmean_ref=np.nan, err_Dmean=np.nan,
                         map_Fband=np.nanmedian(e), map_Fband_x2=np.nanmax(e), map_D=mism, map_D_x2=int(both.sum())))
df = pd.DataFrame(rows); df.to_csv("ducto_metricas.csv", index=False)
pd.set_option("display.width", 220)
order = ["A", "A_adv", "R4", "R4_adv", "P48"]
print("Referencia: P1 N=96 dt=0.05, banda y capa advectadas. Errores %, sobre 18 escenarios.\n")
sub = df[df.t > 0]
sub = sub[sub.Dmean_ref > 0]
for t in (120, 600):
    s = sub[sub.t == t]
    print(f"--- t = {t} s ---")
    out = pd.DataFrame({
        "|err D media| max": s.assign(v=s.err_Dmean.abs()).groupby("modelo").v.max(),
        "|err D media| med": s.assign(v=s.err_Dmean.abs()).groupby("modelo").v.median(),
        "mapa D max": s.groupby("modelo").map_D.max(),
        "mapa D med": s.groupby("modelo").map_D.median(),
        "mapa Fbanda max": s.groupby("modelo").map_Fband.max(),
        "mapa Fbanda max (x>2mm)": s.groupby("modelo").map_Fband_x2.max(),
    }).loc[order].round(2)
    print(out, "\n")
print("--- por cizalla (t=600), mapa D max / err Dmedia max ---")
s = sub[sub.t == 600]
for m in order:
    g = s[s.modelo == m]
    print(f"  {m:7s}", "  ".join(f"g={gg:>5}: {g[g.gamma==gg].map_D.max():5.1f}/{g[g.gamma==gg].err_Dmean.abs().max():5.1f}" for gg in sorted(g.gamma.unique())))
print("\n--- mapa de tiempo de activacion (columnas con activacion en ambos): mediana de |err|, maximo, desajustes ---")
ta = df[df.t < 0]
for m in order:
    g = ta[ta.modelo == m]
    print(f"  {m:7s} mediana(med)={g.map_Fband.median():.2f}%  max={g.map_Fband_x2.max():.2f}%  columnas con desajuste de umbral (suma)={int(g.map_D.sum())} de {int(g.map_D_x2.sum())+int(g.map_D.sum())}")
