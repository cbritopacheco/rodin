import numpy as np, pandas as pd
pd.set_option("display.width", 220)
df = pd.read_csv("nivel_repro.csv")
doc = {"G8": (0.888, 7.488, 7.565), "doble_delta": (0.439, 2.913, 3.174),
       "doble_nivel": (0.453, 14.592, 15.635), "doble_pared": (0.508, 4.852, 5.121),
       "doble_XM": (0.693, 14.592, 15.635), "sinh_delta": (0.504, 3.591, 4.018),
       "sinh_nivel": (0.483, 3.042, 3.456)}
s = df[(df.t == 120) & (df.serie != "fino")]
f = df[(df.t == 120) & (df.serie == "fino")]
print("=== mapa (%) a 120 s, 40 casos: mediana y maximo (mio / documento) ===")
for m in doc:
    a = s[s.metodo == m].mapa
    b = f[f.metodo == m].mapa
    print(f"  {m:12s} mediana {a.median():6.3f} / {doc[m][0]:6.3f}   max {a.max():7.3f} / {doc[m][1]:7.3f}   max fino {b.max():7.3f} / {doc[m][2]:7.3f}")
# en cuantos casos doble_delta mejora a G8
g8 = s[s.metodo == "G8"].set_index(["gamma", "m", "anti"]).mapa
dd = s[s.metodo == "doble_delta"].set_index(["gamma", "m", "anti"]).mapa
print(f"\ndoble_delta mejor que G8 en {(dd < g8[dd.index]).sum()}/{len(dd)} casos a 120 s  [doc: 38/40]")
print("maximos de G8 a 10 y 40 s: %.3f %.3f  [doc: 1.453 2.733]" %
      (df[(df.t == 10) & (df.serie != 'fino') & (df.metodo == 'G8')].mapa.max(),
       df[(df.t == 40) & (df.serie != 'fino') & (df.metodo == 'G8')].mapa.max()))
w = s[s.metodo == "doble_nivel"].sort_values("mapa").tail(3)
print("\npeores casos de doble_nivel:")
print(w[["gamma", "m", "anti", "delta_um", "ext", "extM", "a_um", "mapa"]].round(2).to_string(index=False))
nM_alto = s[(s.metodo == "doble_XM") & (s.extM >= 160)]
print(f"\ncasos con l_M mediana >= 160 um: {s[s.metodo=='doble_XM'].extM.ge(160).sum()} de 40  [doc: 15]")
print("\nerror de F global max |%| a 120 s:", s.groupby("metodo").error_F.apply(lambda v: v.abs().max()).round(2).to_dict())
