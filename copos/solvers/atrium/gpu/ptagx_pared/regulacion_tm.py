# -*- coding: utf-8 -*-
"""Capacidad superficial de TM (documento PTAGX_pared_TM.md): reproduccion y separacion.

Cierres por columna (p1, mapa regulado mezclado con pesos de banda w_i/m_i):
  v24    : chi = b K/(K+T), phi local = (1 + chi d/K)^-1           (partida)
  g<G>   : propuesta: S = Gamma0 b/H, K B = (T-B)(S-B) con raiz estable
           chi_i = 2S/(T+S+K+sqrt((T-S)^2+K(K+2(T+S)))), d_i = activeThrombin,
           a = Gamma0^-1 sum_i w_i chi_i d_i (por columna), phi = (1+a)^-1 global
  mixchi : chi nueva (capacidad), phi local v2.4 con esa chi       (solo particion)
  mixphi : chi v2.4, phi global con a = Gamma0^-1 sum w chi_v24 d  (solo senal PC)
Gamma0 en fmol/cm^2 (1 fmol/cm^2 = 1e-11 mol/m^2). H = dreg (espesor regulado).
Sin tocar chemistry.inc; w = 0 (sin warfarina) en todos los casos.
"""
import itertools, time
import numpy as np, pandas as pd
from multiprocessing import Pool
import chem
from chem import Treatment
from regulacion_fundamento import DuctReg, COMMON, KTM, CHI_MAX


def chi_capacity(T, S, K=KTM):
    """Raiz fisica estable de K B = (T - B)(S - B); chi = B/T, con limite S/(S+K) en T=0."""
    r = np.sqrt((T - S) ** 2 + K * (K + 2 * (T + S)))
    return 2 * S / (T + S + K + r)


class DuctTM(DuctReg):
    def __init__(self, *a, closure="v24", Gamma0_fmol=40.0, **kw):
        super().__init__(*a, **kw)
        self.closure = closure
        self.Gamma0 = Gamma0_fmol * 1e-11          # mol/m^2
        w1, _ = np.array(self.a1), None            # a1 = w/m; recupero w = a1*m
        x = self.sl.x
        m = np.zeros(len(x)); h = np.diff(x); m[:-1] += h / 2; m[1:] += h / 2
        self.wband_reg = self.a1 * m               # w_i de la zona regulada (suma = dreg)

    def _react(self):
        sl, dt, nx, nb = self.sl, self.dt, self.nx, self.nb
        n = nb * nx
        z = np.zeros(n)
        y = np.ascontiguousarray(self.cb.reshape(n, 5))
        Fy = self.Fb.reshape(n); Cy = self.Cb.reshape(n)
        Ex = np.tile(self.E, nb)
        T = np.maximum(y[:, 1], 0.0).copy()
        d = chem.active(np.ascontiguousarray(T))
        if self.closure == "v24":
            chi, phi = chem.chiphi(Ex, T.copy())
        else:
            b = np.maximum(0.0, 1 - 0.7 * Ex)
            H = self.dreg
            S = self.Gamma0 * b / H
            Tm = T.reshape(nb, nx); dm = d.reshape(nb, nx)
            if self.closure in ("g", "mixchi"):
                chi = chi_capacity(T, S)
            else:                                   # mixphi: particion v2.4
                chi, _ = chem.chiphi(Ex, T.copy())
            chim = chi.reshape(nb, nx)
            if self.closure in ("g", "mixphi"):     # senal integral por columna
                a = np.einsum("i,ix->x", self.wband_reg, chim * dm) / self.Gamma0
                phi = np.tile(1.0 / (1.0 + a), nb)
            else:                                   # mixchi: freno local v2.4
                phi = 1.0 / (1.0 + chi * d / KTM)
        maps = []
        for ch, ph in ((z, np.ones(n)), (chi, phi)):
            c = y.copy(); F = Fy.copy(); C = Cy.copy()
            chem.react(c, F, C, dt, z, ch, ph)
            maps.append((c, F, C))
        a1 = np.repeat(self.a1, nx); a0 = 1 - a1
        w = (a0, a1)
        self.cb = sum(wk[:, None] * mk[0] for wk, mk in zip(w, maps)).reshape(nb, nx, 5)
        self.Fb = sum(wk * mk[1] for wk, mk in zip(w, maps)).reshape(nb, nx)
        self.Cb = sum(wk * mk[2] for wk, mk in zip(w, maps)).reshape(nb, nx)


def run(job):
    tag, g, m, f, closure, G0 = job
    delta = chem.film_thickness(g, 5e-3)
    d = DuctTM(gamma=g, jx=m, treat=Treatment("a", iia=34.0), dreg=f * delta,
               closure=closure, Gamma0_fmol=G0, **COMMON)
    out = d.run(tend=120, snaps=(120,))
    return job, out[120]["D"].mean() / 1e-3, delta * 1e6


if __name__ == "__main__":
    scen = [(1., 1.), (1., 30.), (10., 1.), (10., 30.), (100., 1.), (100., 30.)]
    jobs = []
    for g, m in scen:                                   # reproduccion de ancho.csv
        for f in (0.9, 1.0, 1.1):
            jobs.append(("ancho", g, m, f, "v24", 40.0))
            jobs.append(("ancho", g, m, f, "g", 40.0))
    for g, m in ((10., 1.), (100., 30.)):               # separacion de modificaciones
        for f in (0.9, 1.0, 1.1):
            jobs.append(("sep", g, m, f, "mixchi", 40.0))
            jobs.append(("sep", g, m, f, "mixphi", 40.0))
    for G0 in (10.0, 70.0):                             # dependencia de la capacidad
        for f in (0.9, 1.0, 1.1):
            jobs.append(("cap", 100., 30., f, "g", G0))
    t0 = time.time()
    with Pool(4) as p:
        res = p.map(run, jobs)
    rows = [dict(tag=t, gamma=g, m=m, f=f, closure=c, Gamma0=G0, F=F, delta_um=dl)
            for (t, g, m, f, c, G0), F, dl in res]
    df = pd.DataFrame(rows); df.to_csv("regulacion_tm.csv", index=False)
    pd.set_option("display.width", 200)
    print(df.round(4).to_string(index=False)); print(round(time.time() - t0), "s")
