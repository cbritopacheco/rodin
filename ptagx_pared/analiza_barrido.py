"""Resume barrido_escenarios.csv: error de cada candidato frente a la referencia."""
import numpy as np, pandas as pd, itertools
df = pd.read_csv("barrido_escenarios.csv")
KEYS = ["F120", "F600", "Fb40", "Fb120", "tgel", "tact"]
ref = df[df.modelo == "REF"].set_index(["delta_um", "jx", "tratamiento", "E"])
FLOOR = {"F120": 1.0, "F600": 1.0, "Fb40": 10.0, "Fb120": 10.0}   # nM: por debajo no se mide error relativo
rows = []
for m, g in df[df.modelo != "REF"].groupby("modelo"):
    g = g.set_index(["delta_um", "jx", "tratamiento", "E"])
    for key in KEYS:
        a, r = g[key], ref.loc[g.index, key]
        if key in FLOOR:
            ok = r >= FLOOR[key]
            e = 100 * (a[ok] / r[ok] - 1)
            miss = 0
        else:   # tiempos: ambos alcanzados
            both = a.notna() & r.notna()
            e = 100 * (a[both] / r[both] - 1)
            miss = int((a.notna() ^ r.notna()).sum())
            ok = both
        rows.append(dict(modelo=m, obs=key, n=len(e), max=e.abs().max(), p95=e.abs().quantile(.95),
                         mediana=e.abs().median(), sesgo=e.mean(), desajuste_umbral=miss))
res = pd.DataFrame(rows)
res.to_csv("resumen_errores.csv", index=False)
order = ["A", "R2", "R3", "R4", "R6", "P16", "P24", "P48"]
pd.set_option("display.width", 200)
for stat in ("max", "p95", "mediana"):
    print(f"\n|error| {stat} (%) sobre todos los escenarios")
    print(res.pivot(index="modelo", columns="obs", values=stat).loc[order, KEYS].round(2))
print("\ndesajuste de umbral (activacion alcanzada en uno y no en la referencia):")
print(res.pivot(index="modelo", columns="obs", values="desajuste_umbral").loc[order, ["tgel", "tact"]])
# por espesor
print("\nmax |error| por espesor (F120 / Fb40 / tgel), %")
for m in order:
    g = df[df.modelo == m].set_index(["delta_um", "jx", "tratamiento", "E"])
    out = []
    for d in sorted(df.delta_um.unique()):
        idx = [i for i in g.index if i[0] == d]
        vals = []
        for key in ("F120", "Fb40", "tgel"):
            r = ref.loc[idx, key]; a = g.loc[idx, key]
            ok = (r >= FLOOR.get(key, -1)) & a.notna() & r.notna()
            vals.append((100 * (a[ok] / r[ok] - 1)).abs().max())
        out.append(f"d={d}: " + "/".join(f"{v:5.1f}" for v in vals))
    print(f"  {m:4s} " + "  ".join(out))
# conservacion del orden de tratamientos (pares concordantes)
print("\nconcordancia del orden de los 4 tratamientos (fraccion de pares igual que la referencia)")
for m in order:
    g = df[df.modelo == m].set_index(["delta_um", "jx", "tratamiento", "E"])
    out = {}
    for key in ("F120", "F600", "tgel"):
        tot = ok = 0
        for (d, j, E) in itertools.product(sorted(df.delta_um.unique()), sorted(df.jx.unique()), sorted(df.E.unique())):
            for t1, t2 in itertools.combinations(["antiIIa34", "control", "antiXa", "warfarina"], 2):
                r1, r2 = ref.loc[(d, j, t1, E), key], ref.loc[(d, j, t2, E), key]
                a1, a2 = g.loc[(d, j, t1, E), key], g.loc[(d, j, t2, E), key]
                if np.isnan([r1, r2, a1, a2]).any() or abs(r1 - r2) < 0.02 * max(abs(r1), abs(r2), 1e-9):
                    continue    # empates dentro del 2 % de la referencia no cuentan
                tot += 1; ok += (np.sign(r1 - r2) == np.sign(a1 - a2))
        out[key] = f"{ok}/{tot}"
    print(f"  {m:4s}", out)
