"""Banco plano 1D de la pared de PTAGX-c (v2.4).

Modelos de la franja de pared (todos con la quimica de chemistry.inc):
  film : r celdas de pared (r=1: la pelicula A) unidas a la traza del primer nodo de
         sangre; eliminacion local ('reduced') o sistema completo ('full').
         src = 'react'   J_X/delta en la reaccion          (A, D)
               'uniform' J_X/r por celda durante difusion   (U)
               'wall'    J_X en la cara de pared en difusion (R)
         'afl' = una celda con J_X en difusion (R con r=1)
  p1   : malla P1 graduada hasta la pared, flujo J_X en la cara y regulacion con
         pesos a_i = w_i/m_i en la franja [0, delta]                       (P)
  hist : rutina historica Chemistry::film (sangre retrasada, vecino del nodo de pared)
Unidades SI; las concentraciones se devuelven en nM.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
import chem
from chem import NM, TREATMENTS

J0 = 4e-13           # mol m^-2 s^-1
L0 = 10e-3           # m
ELL = np.sqrt(chem.DX / 0.01)   # l_X con k_dX basal = 0.01 1/s (67.82 um)


# ---------------------------------------------------------------- mallas
def mesh_sinh(Lb, N, b=1e-3, ell=ELL, hmax=0.5e-3, growth=1.25):
    """Seccion 2 del procedimiento: sinh hasta la profundidad b, luego crecimiento
    maximo 1.25 hasta hmax y el tramo exterior reescalado a la longitud Lb."""
    b = min(b, Lb)            # el mapa sinh no puede pasar de la longitud del dominio
    k = np.arange(N + 1)
    x = ell * np.sinh(np.arcsinh(b / ell) * k / N)
    h = x[-1] - x[-2]
    outer, s = [], b
    while s < Lb - 1e-15:
        h = min(h * growth, hmax)
        outer.append(h); s += h
    if not outer:
        return x
    outer = np.array(outer)
    outer *= (Lb - b) / outer.sum()
    return np.concatenate([x, b + np.cumsum(outer)])


def mesh_geom(h1, Lb, growth=1.25, hmax=0.5e-3):
    """Malla con primer elemento h1 (para estudiar el primer elemento grueso)."""
    x, h = [0.0], h1
    while x[-1] < Lb - 1e-15:
        x.append(x[-1] + h); h = min(h * growth, hmax)
    x = np.array(x); x *= Lb / x[-1]
    return x


def band_weights(x, delta):
    """w_i = int_{[0,delta]} phi_i dx para P1 (corte exacto por elemento), m_i = int phi_i."""
    h = np.diff(x)
    l = np.clip(delta - x[:-1], 0.0, h)
    wl = l - l**2 / (2 * h)       # nodo izquierdo
    wr = l**2 / (2 * h)           # nodo derecho
    w = np.zeros(len(x)); m = np.zeros(len(x))
    w[:-1] += wl; w[1:] += wr
    m[:-1] += h / 2; m[1:] += h / 2
    return w, m


def fgrade_sizes(n, rho):
    """Fracciones de espesor de las n celdas de la pared (de la pared a la traza),
    cada una rho veces mayor que la anterior; rho=1: uniformes."""
    w = rho ** np.arange(n, dtype=float)
    return w / w.sum()


# ---------------------------------------------------------------- modelo
class Slab:
    def __init__(self, model="film", delta=26.57e-6, jx=1.0, E=0.8, r=1, src="react",
                 extra=0, N=48, b=1e-3, dt=0.1, L=L0, treat="antiIIa34", xmesh=None,
                 solver="reduced", Hmult=None, wash=None, wash_film=True, fgrade=1.0, fgauss=False,
                 bmesh=None):
        self.model, self.delta, self.E, self.r, self.src = model, delta, E, r, src
        self.dt, self.L, self.extra, self.solver = dt, L, extra, solver
        self.fgrade = fgrade; self.fgauss = fgauss
        self.treat = treat if not isinstance(treat, str) else TREATMENTS[treat]
        self.treat.apply()
        self.J = jx * J0 * E
        self.D = chem.D0
        self.Hmult = np.ones(5) if Hmult is None else np.broadcast_to(np.asarray(Hmult, float), (5,)).copy()
        self.P0pat = chem.const(7)       # P_0 = (1-w) P_ref del paciente
        self.cin = np.array([self.P0pat, 0, chem.G0, 0, 0])
        if model == "p1":
            self.x = xmesh if xmesh is not None else mesh_sinh(L, N, b)
            self.nf = 0
            self.x0 = 0.0
        else:
            Lb = L - delta if extra == 0 else L
            if bmesh is not None:          # sangre por celdas centradas: (centros desde la traza, masas)
                xb = np.asarray(bmesh[0], float)
            else:
                xb = xmesh if xmesh is not None else mesh_sinh(Lb, N, b)
            self.x = xb
            self.nf = r if model == "film" else 1
            self.x0 = delta if extra == 0 else 0.0   # posicion de la traza
            if model == "hist":
                self.nf = 1
        self.hb = np.diff(self.x)
        nb = len(self.x)
        self.nb = nb
        if model not in ("p1", "hist") and bmesh is not None:
            self.mb = np.asarray(bmesh[1], float)
        else:
            mb = np.zeros(nb); mb[:-1] += self.hb / 2; mb[1:] += self.hb / 2
            self.mb = mb
        self.gb = self.D / self.hb                     # conductancias de arista de la sangre
        if model == "p1":
            w, m = band_weights(self.x, delta)
            self.a = w / m
            self.wband = w
        # lavado tangencial opcional: lambda(y) = gamma*y/Lx
        self.lam_b = np.zeros(nb); self.lam_f = np.zeros(self.nf)
        if wash is not None:
            gam, Lx = wash
            if model == "p1":
                self.lam_b = gam * self.x / Lx
            else:
                self.lam_b = gam * (self.x + self.x0) / Lx
                if model == "film" and wash_film and r > 1:
                    qq = fgrade_sizes(r, fgrade) * delta
                    self.lam_f = gam * (np.cumsum(qq) - qq / 2) / Lx
        self._build()
        self.reset()

    # ------------------------------------------------------------ operadores
    def _blood_matrix(self, eta=0.0):
        nb, dt = self.nb, self.dt
        main = np.zeros(nb); main[:-1] += self.gb; main[1:] += self.gb
        main = self.mb + dt * (main + self.lam_b * self.mb)
        main[0] += eta
        off = -dt * self.gb
        return sp.diags([off, main, off], [-1, 0, 1], format="csc")

    def _build(self):
        dt, D, nf, delta = self.dt, self.D, self.nf, self.delta
        if self.model in ("p1", "hist"):
            self.lu = {0.0: spl.splu(self._blood_matrix(0.0))}
            self.eta = np.zeros(5)
            return
        if self.fgauss:      # nodos de Gauss-Legendre: masas w_i*delta en y_i = q_i*delta
            xg, wg = np.polynomial.legendre.leggauss(nf)
            qv = wg / 2 * delta; yf = (1 + xg) / 2 * delta
        else:
            qv = fgrade_sizes(nf, self.fgrade) * delta     # de la pared a la traza
            yf = np.cumsum(qv) - qv / 2
        self.qv, self.yf = qv, yf; q = qv[-1]
        self.q = q
        self.gint = D / np.diff(yf) if nf > 1 else np.zeros(0)   # entre puntos de pelicula
        self.ge0 = D / (delta - yf[-1] + self.x[0])               # ultimo punto -> primer punto de sangre
        # un bloque por especie (la conductancia de intercambio puede llevar un multiplicador)
        self.Binv, self.vvec, self.ge, self.eta = [], [], [], np.zeros(5)
        for s in range(5):
            ge = self.ge0 * self.Hmult[s]
            self.ge.append(ge)
            Bm = np.zeros((nf, nf))
            for j in range(nf):
                Bm[j, j] += qv[j] * (1 + dt * self.lam_f[j])
                if j < nf - 1:
                    g = self.gint[j]
                    Bm[j, j] += dt * g; Bm[j + 1, j + 1] += dt * g
                    Bm[j, j + 1] -= dt * g; Bm[j + 1, j] -= dt * g
            Bm[nf - 1, nf - 1] += dt * ge
            Bi = np.linalg.inv(Bm)
            self.Binv.append(Bi)
            v = Bi[:, nf - 1].copy()
            self.vvec.append(v)
            self.eta[s] = dt * ge * (1 - dt * ge * v[nf - 1])
        keys = {}
        for s in range(5):
            keys.setdefault(round(self.eta[s], 30), []).append(s)
        self.groups = []
        for e, ss in keys.items():
            self.groups.append((ss, spl.splu(self._blood_matrix(self.eta[ss[0]]))))
        if self.solver == "full":
            self._build_full()

    def _build_full(self):
        """Sistema completo (celdas de pared + sangre) para verificar la eliminacion."""
        dt, D, nf, qv = self.dt, self.D, self.nf, self.qv
        n = nf + self.nb
        m = np.concatenate([qv, self.mb])
        lam = np.concatenate([self.lam_f, self.lam_b])
        g = np.concatenate([self.gint, [self.ge0], self.gb])
        main = np.zeros(n); main[:-1] += g; main[1:] += g
        main = m * (1 + dt * lam) + dt * main
        off = -dt * g
        self.m_full = m; self.lam_full = lam; self.g_full = g
        self.fullA = spl.splu(sp.diags([off, main, off], [-1, 0, 1], format="csc"))

    def reset(self):
        nf, nb = self.nf, self.nb
        init = np.array([self.P0pat, 0, chem.G0, 0, 0])
        self.cf = np.tile(init, (nf, 1)); self.Ff = np.zeros(nf); self.Cf = np.zeros(nf)
        self.cb = np.tile(init, (nb, 1)); self.Fb = np.zeros(nb); self.Cb = np.zeros(nb)
        self.t = 0.0
        if self.model == "hist":
            self.fh = np.zeros((1, 7)); self.fh[0, :5] = init
        self.lamdiag_extra = None

    # ------------------------------------------------------------ pasos
    def _diffuse(self):
        dt, nf = self.dt, self.nf
        cb = self.cb
        rhs = self.mb[:, None] * cb + dt * (self.lam_b * self.mb)[:, None] * self.cin
        if self.model == "p1":
            rhs[0, 3] += dt * self.J
            self.cb = self.lu[0.0].solve(rhs)
            return
        if self.model == "hist":
            self.cb = self.lu[0.0].solve(rhs)
            return
        # fuentes de Xa de la pared segun el modo
        srcf = np.zeros((nf, 5))
        if self.src == "uniform":
            srcf[:, 3] += dt * self.J * self.qv / self.delta
        elif self.src == "wall" or self.src == "afl":
            srcf[0, 3] += dt * self.J
        rhs_f = self.qv[:, None] * self.cf + srcf + dt * (self.lam_f * self.qv)[:, None] * self.cin
        if self.solver == "full":
            R = np.vstack([rhs_f, rhs])
            U = self.fullA.solve(R)
            self.cf, self.cb = U[:nf].copy(), U[nf:].copy()
            return
        # eliminacion local: s = B^-1 rhs_f ; r = ultima celda
        newf = np.empty_like(self.cf)
        for s in range(5):
            sv = self.Binv[s] @ rhs_f[:, s]
            rhs[0, s] += dt * self.ge[s] * sv[nf - 1]
            newf[:, s] = sv
        for ss, lu in self.groups:
            self.cb[:, ss] = lu.solve(rhs[:, ss])
        for s in range(5):
            newf[:, s] += dt * self.ge[s] * self.cb[0, s] * self.vvec[s]
        self.cf = newf

    def _react_blood(self, idx=slice(None)):
        # copias: ascontiguousarray no copia, y los dos mapas de P deben partir del mismo y^d
        c = np.array(self.cb[idx], order="C", copy=True); F = np.array(self.Fb[idx], copy=True)
        C = np.array(self.Cb[idx], copy=True); n = len(c)
        z = np.zeros(n)
        chem.react(c, F, C, self.dt, z, z, np.ones(n))
        return c, F, C

    def _react_film(self):
        nf = self.nf
        chi, phi = chem.chiphi(self.E, self.cf[:, 1].copy())
        src = np.full(nf, self.J / self.delta if self.src == "react" else 0.0)
        chem.react(self.cf, self.Ff, self.Cf, self.dt, src, chi, phi)

    def step(self):
        self._diffuse()
        if self.model == "p1":
            cb, Fb, Cb = self._react_blood()
            T = self.cb[:, 1].copy()
            chi, phi = chem.chiphi(self.E, T)
            cw = self.cb.copy(); Fw = self.Fb.copy(); Cw = self.Cb.copy()
            chem.react(cw, Fw, Cw, self.dt, np.zeros(self.nb), chi, phi)
            a = self.a[:, None]
            self.cb = (1 - a) * cb + a * cw
            self.Fb = (1 - self.a) * Fb + self.a * Fw
            self.Cb = (1 - self.a) * Cb + self.a * Cw
        elif self.model == "hist":
            self._step_hist()
        else:
            self._react_film()
            self.cb, self.Fb, self.Cb = self._react_blood()
        self.t += self.dt

    def _step_hist(self):
        # La rutina historica: la pelicula intercambia con la concentracion de la sangre
        # retrasada en el vecino interior (nodo 1) y devuelve los moles a ese vecino.
        cint = self.cb[1:2, :].copy()
        W = self.mb[1]
        fh, out = chem.film_hist(self.fh, cint, self.dt, self.delta, self.E, self.J / self.E)
        self.fh = fh
        self.cb[1, :] += out[0] / W
        self.cb, self.Fb, self.Cb = self._react_blood()

    # ------------------------------------------------------------ medidas
    def _view(self):
        """(masa, c, F, C) de todas las celdas, y pesos de la franja."""
        if self.model == "p1":
            return self.mb, self.cb, self.Fb, self.Cb, self.wband
        if self.model == "hist":
            f = self.fh
            m = np.concatenate([[self.delta], self.mb])
            c = np.vstack([f[:, :5], self.cb]); F = np.concatenate([f[:, 5], self.Fb])
            C = np.concatenate([f[:, 6], self.Cb])
            wb = np.concatenate([[self.delta], np.zeros(self.nb)])
            return m, c, F, C, wb
        m = np.concatenate([self.qv, self.mb])
        c = np.vstack([self.cf, self.cb]); F = np.concatenate([self.Ff, self.Fb])
        C = np.concatenate([self.Cf, self.Cb])
        wb = np.concatenate([self.qv, np.zeros(self.nb)])
        return m, c, F, C, wb

    def _band_TC(self):
        if self.model == "p1":
            ws = self.wband.sum()
            return (self.wband * self.cb[:, 1]).sum() / ws, (self.wband * self.Cb).sum() / ws
        if self.model == "hist":
            return self.fh[0, 1], self.fh[0, 6]
        w = self.qv / self.delta
        return (w * self.cf[:, 1]).sum(), (w * self.Cf).sum()

    def capacity(self):
        if self.model == "p1":
            return self.L
        # hist: la pelicula se suma a la sangre completa (capacidad L + delta, como extra=1)
        return self.L + (self.delta if (self.extra == 1 or self.model == "hist") else 0.0)

    def measures(self):
        m, c, F, C, wb = self._view()
        wsum = wb.sum()
        band = lambda v: (wb * v).sum() / wsum
        cap = self.capacity()
        Tb = band(c[:, 1])
        d = chem.active(np.array([Tb]))[0]
        inv = lambda v: (m * v).sum()
        out = dict(t=self.t, Fglob=inv(F) / cap / NM, Fband=band(F) / NM,
                   Cband=band(C) / NM, Mband=band(c[:, 4]) / NM, Xband=band(c[:, 3]) / NM,
                   Tband=Tb / NM, dband=d / NM, Gband=band(c[:, 2]) / NM,
                   Fdep=band(F) * wsum / NM,   # deposito por unidad de area de la franja
                   )
        out["inv_GMF"] = (inv(c[:, 2] + c[:, 4] + F) / cap) / NM
        out["inv_MFC"] = (inv(c[:, 4] + F - C) / cap) / NM
        out["PT_excess"] = (c[:, 0] + c[:, 1] - self.P0pat).max() / NM
        out["minc"] = c.min() / NM
        out["Fmax"] = F.max() / NM
        return out

    def run(self, tend=600.0, every=1.0, snaps=(10, 40, 55, 90, 120, 600), series=True):
        nstep = int(round(tend / self.dt))
        per = max(1, int(round(every / self.dt)))
        snapsteps = {int(round(s / self.dt)): s for s in snaps if s <= tend}
        ts, snap = [], {}
        t_act = t_gel = None
        gel = 0.5 * chem.G0
        dprev = cprev = 0.0
        for n in range(1, nstep + 1):
            self.step()
            T, C = self._band_TC()
            d = chem.active(np.array([T]))[0]
            if t_act is None and d >= chem.BURST:
                t_act = self.t - self.dt * (d - chem.BURST) / (d - dprev)
            if t_gel is None and C >= gel:
                t_gel = self.t - self.dt * (C - gel) / (C - cprev)
            dprev, cprev = d, C
            if (series and n % per == 0) or n in snapsteps:
                ms = self.measures()
                if series and n % per == 0:
                    ts.append(ms)
                if n in snapsteps:
                    snap[snapsteps[n]] = ms
        return dict(series=ts, snaps=snap, t_act=t_act, t_gel=t_gel)
