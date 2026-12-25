# -*- coding: utf-8 -*-
"""Fundamento bioquimico del espesor regulado (respuesta a la revision).

La quimica aplica en [0, delta] una particion de equilibrio chi = b K_TM/(K_TM+T) y el freno
phi = (1 + r_C chi d/K_TM)^-1. Aplicadas por volumen, la capacidad total de TM por area crece
con el espesor regulado: Sigma_TM ~ chi * delta_reg. Fisiologicamente la TM es de membrana:
Sigma_TM esta fijada por el endotelio y no depende del flujo.

Hipotesis comprobadas aqui (sin tocar chemistry.inc; chi y phi se recalculan con las MISMAS
formulas del codigo, solo cambia la geometria de aplicacion):
  H0 (actual)      : chi en [0, delta_reg] sin reescalar -> Sigma_TM proporcional a delta_reg.
  H1 (TM superficie): Sigma_TM conservada: chi' = chi * (delta_ancla/delta_reg), recortada a
                      chi' < 0.98 (saturacion fisica: no se puede secuestrar mas T del que hay),
                      y phi' = (1 + chi' d/K_TM)^-1 con el d local.
Pruebas: T1 sensibilidad a delta_reg con H0 [R: reproduce la prueba del revisor];
T2 idem con H1 (prediccion: la sensibilidad colapsa); T3 ancla de Sigma_TM frente a gamma
(delta(gamma) frente a ell_X de estasis); T4 alcance del freno phi mas alla de delta.
Modelo p1 (banda por pesos), canal de PTAGX_nivel: 10 x 1 mm, parche [2.5, 7.5] mm, E=0.8.
"""
import itertools, time
import numpy as np, pandas as pd
from multiprocessing import Pool
import chem
from chem import Treatment
from duct2d import Duct
from bench1d import band_weights

KTM = 1e-5            # thrombomodulinHalf (mol/m^3) de chemistry.inc
CHI_MAX = 0.98        # recorte de saturacion de la particion
ELLX = np.sqrt(chem.DX / chem.KDX)   # 67.8 um: espesor de pelicula en estasis

COMMON = dict(model="p1", nx=80, Lx=10e-3, H=1e-3, patch=(2.5e-3, 7.5e-3), E_hi=0.8,
              E_lo=0.0, N=96, dt=0.05)


class DuctReg(Duct):
    """Duct p1 con extension y capacidad de la regulacion separadas del delta de transporte.

    dreg  : espesor donde actuan chi y phi (defecto: delta de transporte).
    dphi  : espesor adicional donde actua SOLO phi (>= dreg; defecto: dreg).
    s_chi : factor de capacidad: chi' = min(CHI_MAX, s_chi * chi). s_chi = delta_ancla/dreg
            conserva Sigma_TM = chi * delta_ancla.
    """
    def __init__(self, *a, dreg=None, dphi=None, s_chi=1.0, **kw):
        super().__init__(*a, **kw)
        assert self.sl.treat.warfarin == 0.0 if hasattr(self.sl.treat, "warfarin") else True
        self.s_chi = float(s_chi)
        x = self.sl.x
        dreg = self.delta if dreg is None else dreg
        dphi = dreg if dphi is None else dphi
        assert dphi >= dreg - 1e-15
        w1, m = band_weights(x, dreg)
        w2, _ = band_weights(x, dphi)
        self.a1 = w1 / m                         # zona chi+phi
        self.a2 = np.clip(w2 / m - self.a1, 0.0, 1.0)   # zona solo phi
        self.dreg, self.dphi = dreg, dphi



def _react_full(self):
    """Version con tres mapas (sangre, chi+phi, solo phi) partiendo del mismo y^d."""
    sl, dt, nx, nb = self.sl, self.dt, self.nx, self.nb
    n = nb * nx
    z = np.zeros(n)
    y = np.ascontiguousarray(self.cb.reshape(n, 5))
    Fy = self.Fb.reshape(n); Cy = self.Cb.reshape(n)
    Ex = np.tile(self.E, nb)
    T = y[:, 1].copy()
    chi, _ = chem.chiphi(Ex, T.copy())
    chi = np.minimum(CHI_MAX, self.s_chi * chi)
    d = chem.active(np.ascontiguousarray(T))
    phi = 1.0 / (1.0 + chi * d / KTM)
    maps = []
    for ch, ph in ((z, np.ones(n)), (chi, phi), (z, phi)):
        c = y.copy(); F = Fy.copy(); C = Cy.copy()
        chem.react(c, F, C, dt, z, ch, ph)
        maps.append((c, F, C))
    a1 = np.repeat(self.a1, nx); a2 = np.repeat(self.a2, nx); a0 = 1 - a1 - a2
    w = (a0, a1, a2)
    self.cb = sum(wk[:, None] * mk[0] for wk, mk in zip(w, maps)).reshape(nb, nx, 5)
    self.Fb = sum(wk * mk[1] for wk, mk in zip(w, maps)).reshape(nb, nx)
    self.Cb = sum(wk * mk[2] for wk, mk in zip(w, maps)).reshape(nb, nx)


DuctReg._react = _react_full


def run(job):
    tag, gamma, m, anti, kw = job
    d = DuctReg(gamma=gamma, jx=m, treat=Treatment("a", iia=float(anti)), **COMMON, **kw)
    out = d.run(tend=120, snaps=(120,))
    return job, out[120]["D"].mean() / 1e-3, d.delta       # F medio del canal (nM), delta


if __name__ == "__main__":
    jobs = []
    # regresion: DuctReg sin cambios == Duct p1
    jobs.append(("reg", 10.0, 1.0, 34, dict()))
    # T1: sensibilidad a delta_reg, cierre actual (H0)
    for m in (1.0, 30.0):
        for f in (0.9, 1.0, 1.1):
            jobs.append((f"T1_{f}", 10.0, m, 34, dict(dreg_mult=f)))
    # T2: idem conservando Sigma_TM (H1, ancla = delta(gamma))
    for m in (1.0, 30.0):
        for f in (0.9, 1.0, 1.1):
            jobs.append((f"T2_{f}", 10.0, m, 34, dict(dreg_mult=f, conserve=True)))
    # T3: ancla frente a la cizalla: H0, H1 anclada en delta(gamma) (= H0 en su delta) y
    #     H1 anclada en ell_X de estasis
    for g in (1.0, 10.0, 100.0):
        for anti in (0, 34):
            jobs.append((f"T3_H0", g, 1.0, anti, dict()))
            jobs.append((f"T3_HX", g, 1.0, anti, dict(anchor_ellx=True)))
    # T4: alcance del freno phi
    for k in (1.0, 2.0, 4.0):
        jobs.append((f"T4_{k}", 10.0, 1.0, 34, dict(dphi_mult=k)))

    def expand(job):
        tag, g, m, anti, kw = job
        delta = chem.film_thickness(g, 5e-3)
        q = {}
        if "dreg_mult" in kw:
            q["dreg"] = kw["dreg_mult"] * delta
            if kw.get("conserve"):
                q["s_chi"] = delta / q["dreg"]
        if kw.get("anchor_ellx"):
            q["s_chi"] = ELLX / delta
        if "dphi_mult" in kw:
            q["dphi"] = kw["dphi_mult"] * delta
        return (tag, g, m, anti, q)

    jobs = [expand(j) for j in jobs]
    seen, uniq = set(), []
    for j in jobs:
        key = (j[0], j[1], j[2], j[3], tuple(sorted(j[4].items())))
        if key not in seen:
            seen.add(key); uniq.append(j)
    t0 = time.time()
    with Pool(4) as p:
        res = p.map(run, uniq)
    rows = [dict(tag=j[0], gamma=j[1], m=j[2], anti=j[3], F=F, delta_um=dl * 1e6,
                 **{k: (v * 1e6 if k in ("dreg", "dphi") else v) for k, v in j[4].items()})
            for j, F, dl in res]
    df = pd.DataFrame(rows)
    df.to_csv("regulacion_fundamento.csv", index=False)
    print(df.round(4).to_string(index=False))
    print(round(time.time() - t0), "s")
