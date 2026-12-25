"""Verificaciones del apartado 3.4 y control lineal analitico (equivalentes a control_lineal.py)."""
import numpy as np
from bench1d import Slab
from chem import NM, Treatment
rng = np.random.default_rng(1)
print("1) Equivalencia eliminacion local vs sistema completo y identidad de energia (difusion+intercambio, sin fuentes)")
worst_eq = worst_en = 0
for dl in (10e-6, 26.57e-6, 65e-6):
    for dt in (0.05, 0.1, 1.0):
        for r, g in ((1, 1.0), (2, 1.0), (4, 1.0), (3, 1.7)):
            a = Slab(model="film", r=r, src="react", delta=dl, dt=dt, fgrade=g, N=24)
            b = Slab(model="film", r=r, src="react", delta=dl, dt=dt, fgrade=g, N=24, solver="full")
            u0 = rng.random((a.nb, 5)) * 1e-3; w0 = rng.random((a.nf, 5)) * 1e-3
            for q in (a, b):
                q.cb = u0.copy(); q.cf = w0.copy()
            a._diffuse(); b._diffuse()
            eq = max(np.abs(a.cb - b.cb).max(), np.abs(a.cf - b.cf).max()) / 1e-3
            worst_eq = max(worst_eq, eq)
            m, gE = b.m_full, b.g_full
            for sp in range(5):
                U0 = np.r_[w0[:, sp], u0[:, sp]]; U1 = np.r_[a.cf[:, sp], a.cb[:, sp]]
                E0 = 0.5 * (m * U0**2).sum()
                res = 0.5 * ((m * U1**2).sum() - (m * U0**2).sum() + (m * (U1 - U0)**2).sum()) \
                      + dt * (gE * np.diff(U1)**2).sum()
                worst_en = max(worst_en, abs(res) / E0)
print(f"   max |reducida - completa| relativo = {worst_eq:.2e}   max residuo de energia / E0 = {worst_en:.2e}")

print("2) Control lineal: Xa solo (sin realimentacion), decaimiento k_dX, paredes cerradas")
tr = Treatment("lin", gain=0.035, f=0.0, iia=0.0); k = 1e-2
worst = 0
for model, kw in {"A": dict(model="film", r=1, src="react"), "R4": dict(model="film", r=4, src="wall"),
                  "R4u": dict(model="film", r=4, src="uniform"), "P": dict(model="p1", N=24)}.items():
    for dl in (10e-6, 65e-6):
        for dt in (0.1, 1.0):
            s = Slab(delta=dl, jx=30, E=0.8, dt=dt, treat=tr, **kw)
            n = int(round(120 / dt))
            for _ in range(n): s.step()
            m, c, F, C, wb = s._view()
            Xbar = (m * c[:, 3]).sum() / s.capacity()
            ref = s.J / (k * s.capacity()) * (1 - (1 + k * dt) ** (-n))
            worst = max(worst, abs(Xbar / ref - 1))
print(f"   max defecto relativo de la media de Xa frente a la expresion discreta = {worst:.2e}")

print("3) Invariantes en corridas no lineales (barrido de escenarios representativos)")
mx = dict(gmf=0, mfc=0, pt=-1e9, minc=1e9)
for tr in ("antiIIa34", "control", "antiXa", "warfarina"):
    for kw in (dict(model="film", r=1, src="react"), dict(model="film", r=4, src="wall"), dict(model="p1", N=24)):
        for dl, jx in ((65e-6, 1), (26.57e-6, 30)):
            s = Slab(delta=dl, jx=jx, treat=tr, dt=0.1, **kw); r = s.run(tend=300, series=True)
            P0 = s.P0pat / NM
            for ms in r["series"]:
                mx["gmf"] = max(mx["gmf"], abs(ms["inv_GMF"] / 7350 - 1)); mx["mfc"] = max(mx["mfc"], abs(ms["inv_MFC"]) / 7350)
                mx["pt"] = max(mx["pt"], ms["PT_excess"] / P0); mx["minc"] = min(mx["minc"], ms["minc"])
print(f"   max |G+M+F - G0|/G0 = {mx['gmf']:.1e}; max |M+F-C|/G0 = {mx['mfc']:.1e}; max (P+T-P0)/P0 = {mx['pt']:.1e}; min c = {mx['minc']:.1e} nM")
