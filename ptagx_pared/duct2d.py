"""Ducto 2D con cizalla uniforme u = gamma*y (x: corriente, y: normal a la pared).

Escisión por paso: advección upwind implícita en x -> difusión normal (+ intercambio con la
pared, eliminación local por columna) -> reacción. Entrada de plasma fresco en x=0, techo cerrado.
La película de A/R_r es la de Slab (delta de Chemistry::filmThickness); por defecto NO se
advecta ('película fija' del procedimiento); advfilm=True la advecta con u(y_celda).
Reutiliza los operadores 1D de Slab (misma malla, misma eliminación), por lo que con
gamma=0 cada columna coincide con el banco 1D.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
import chem
from chem import NM
from bench1d import Slab, J0

XI = 5e-3


class Duct:
    def __init__(self, model="p1", gamma=10.0, jx=1.0, nx=200, Lx=10e-3, H=3e-3, delta=None,
                 r=4, src="wall", N=48, b=1e-3, dt=0.1, treat="antiIIa34", E_hi=0.8, E_lo=0.3,
                 x_step=0.5, advfilm=False, fgauss=False, patch=None, pulse=None, regulate=True, bmesh=None):
        self.model, self.gamma, self.nx, self.dt = model, gamma, nx, dt
        self.regulate = regulate
        self.pulse = pulse          # (media, amplitud, periodo): gamma(t) = media + amp cos(2 pi t / T)
        if pulse is not None:
            tt = np.linspace(0, pulse[2], 4001)[:-1]
            gam_cycle = np.abs(pulse[0] + pulse[1] * np.cos(2 * np.pi * tt / pulse[2])).mean()
            self.gamma = gamma = gam_cycle      # media del ciclo de |gamma|, como en filmThickness
        self.delta = chem.film_thickness(gamma, XI) if delta is None else delta
        self.sl = sl = Slab(model=model, delta=self.delta, jx=jx, E=1.0, r=r, src=src, N=N, b=b,
                            dt=dt, L=H, treat=treat, fgauss=fgauss, bmesh=bmesh)
        self.src, self.advfilm = src, advfilm
        self.dx = Lx / nx
        xc = (np.arange(nx) + 0.5) * self.dx
        if patch is None:
            self.E = np.where(xc < x_step * Lx, E_hi, E_lo)
        else:
            self.E = np.where((xc >= patch[0]) & (xc <= patch[1]), E_hi, E_lo)
        self.J = jx * J0 * self.E                      # (nx,) flujo de Xa por unidad de area
        self.nb, self.nf = sl.nb, sl.nf
        self.cin = sl.cin
        self.ybl = sl.x + sl.x0                        # y absoluta de los nodos de sangre
        if pulse is None:
            self.adv_b = self._adv_operator(self.ybl)
            self.adv_f = self._adv_operator(sl.yf) if (sl.nf and advfilm) else None
        else:
            self.adv_b = self.adv_f = None
        self.reset()

    def _adv_operator(self, y):
        """(1 + s) c_i - s c_{i-1} = c*_i, s = dt u/dx, u = gamma*y; entrada via rhs."""
        n, nx = len(y), self.nx
        s = self.dt * self.gamma * y / self.dx
        sk = np.repeat(s, nx)
        idx = np.arange(n * nx)
        diag = 1 + sk
        sub = -sk.copy()
        sub[0::nx] = 0.0                                # sin acople con la columna anterior en x=0
        A = sp.diags([sub[1:], diag], [-1, 0], format="csc")
        return spl.splu(A), s

    def reset(self):
        sl = self.sl
        init = np.array([sl.P0pat, 0, chem.G0, 0, 0])
        self.cb = np.tile(init, (self.nb, self.nx, 1)); self.Fb = np.zeros((self.nb, self.nx)); self.Cb = np.zeros((self.nb, self.nx))
        self.cf = np.tile(init, (self.nf, self.nx, 1)); self.Ff = np.zeros((self.nf, self.nx)); self.Cf = np.zeros((self.nf, self.nx))
        self.t = 0.0
        self.tact = np.full(self.nx, np.nan); self.dprev = np.zeros(self.nx)

    # ------------------------------------------------------------ pasos
    def _advect(self, c, op, nx):
        lu, s = op
        n = c.shape[0]
        rhs = c.reshape(n * nx, 5).copy()
        rhs[0::nx] += (s[:, None] * self.cin)            # entrada en x=0
        return lu.solve(rhs).reshape(n, nx, 5)

    def _shift(self, c, y, gam):
        """Traslacion exacta de funciones constantes por celda con dos donantes (signo de gam libre)."""
        n, nx = c.shape[0], self.nx
        s = gam * y * self.dt / self.dx
        out = np.empty_like(c)
        for j in range(n):
            a = abs(s[j]); q = int(a); t = a - q
            if q >= nx:
                out[j] = self.cin; continue
            row = c[j]
            pad = np.tile(self.cin, (q + 1, 1))
            if s[j] >= 0:
                p = np.vstack([pad, row])
                out[j] = (1 - t) * p[1:nx + 1] + t * p[0:nx]
            else:
                p = np.vstack([row, pad])
                out[j] = (1 - t) * p[q:q + nx] + t * p[q + 1:q + 1 + nx]
        return out

    def _diffuse(self):
        sl, dt, nx = self.sl, self.dt, self.nx
        nb, nf = self.nb, self.nf
        rhs_b = sl.mb[:, None, None] * self.cb
        if sl.model == "p1":
            rhs_b[0, :, 3] += dt * self.J
            self.cb = sl.lu[0.0].solve(rhs_b.reshape(nb, nx * 5)).reshape(nb, nx, 5)
            return
        qv = sl.qv
        rhs_f = qv[:, None, None] * self.cf
        if sl.src == "wall":
            rhs_f[0, :, 3] += dt * self.J
        elif sl.src == "uniform":
            rhs_f[:, :, 3] += dt * self.J[None, :] * (qv / self.delta)[:, None]
        s = np.einsum("jk,kxs->jxs", sl.Binv[0], rhs_f)
        ge = sl.ge[0]
        rhs_b[0] += dt * ge * s[nf - 1]
        assert len(sl.groups) == 1
        self.cb = sl.groups[0][1].solve(rhs_b.reshape(nb, nx * 5)).reshape(nb, nx, 5)
        self.cf = s + dt * ge * self.cb[0][None] * sl.vvec[0][:, None, None]

    def _react(self):
        sl, dt, nx = self.sl, self.dt, self.nx
        nb, nf = self.nb, self.nf
        n = nb * nx
        z = np.zeros(n)
        cb = np.ascontiguousarray(self.cb.reshape(n, 5)); Fb = self.Fb.reshape(n).copy(); Cb = self.Cb.reshape(n).copy()
        if sl.model == "p1":
            c0 = cb.copy(); F0 = Fb.copy(); C0 = Cb.copy()
            chem.react(cb, Fb, Cb, dt, z, z, np.ones(n))                        # mapa de sangre
            Ex = np.tile(self.E, nb)
            chi, phi = chem.chiphi(Ex, c0[:, 1].copy())
            chem.react(c0, F0, C0, dt, z, chi, phi)                             # mapa regulado, mismo y^d
            a = np.repeat(sl.a, nx) if self.regulate else np.zeros(n)   # sin regulacion: solo mapa de sangre
            cb = (1 - a)[:, None] * cb + a[:, None] * c0
            Fb = (1 - a) * Fb + a * F0; Cb = (1 - a) * Cb + a * C0
        else:
            chem.react(cb, Fb, Cb, dt, z, z, np.ones(n))
            m = nf * nx
            cf = np.ascontiguousarray(self.cf.reshape(m, 5)); Ff = self.Ff.reshape(m).copy(); Cf = self.Cf.reshape(m).copy()
            Ex = np.tile(self.E, nf)
            chi, phi = chem.chiphi(Ex, cf[:, 1].copy())
            if not self.regulate:
                chi = np.zeros_like(chi); phi = np.ones_like(phi)
            source = np.tile(self.J / self.delta, nf) if sl.src == "react" else np.zeros(m)
            chem.react(cf, Ff, Cf, dt, source, chi, phi)
            self.cf = cf.reshape(nf, nx, 5); self.Ff = Ff.reshape(nf, nx); self.Cf = Cf.reshape(nf, nx)
        self.cb = cb.reshape(nb, nx, 5); self.Fb = Fb.reshape(nb, nx); self.Cb = Cb.reshape(nb, nx)

    def step(self):
        if self.pulse is not None:
            g = self.pulse[0] + self.pulse[1] * np.cos(2 * np.pi * (self.t + self.dt / 2) / self.pulse[2])
            self.cb = self._shift(self.cb, self.ybl, g)
            if self.advfilm and self.nf:
                self.cf = self._shift(self.cf, self.sl.yf, g)
        elif self.gamma != 0:
            self.cb = self._advect(self.cb, self.adv_b, self.nx)
            if self.adv_f is not None:
                self.cf = self._advect(self.cf, self.adv_f, self.nx)
        self._diffuse()
        self._react()
        self.t += self.dt

    # ------------------------------------------------------------ medidas
    def band_T(self):
        sl = self.sl
        if sl.model == "p1":
            w = sl.wband / sl.wband.sum()
            return np.einsum("i,ix->x", w, self.cb[:, :, 1])
        w = sl.qv / self.delta
        return np.einsum("j,jx->x", w, self.cf[:, :, 1])

    def _bandmean(self, a_film, a_blood):
        sl = self.sl
        if sl.model == "p1":
            return np.einsum("i,ix->x", sl.wband / sl.wband.sum(), a_blood)
        return np.einsum("j,jx->x", sl.qv / self.delta, a_film)

    def fields(self):
        sl = self.sl
        Fband = self._bandmean(self.Ff, self.Fb)
        if sl.model == "p1":
            D = np.einsum("i,ix->x", sl.mb, self.Fb)
            Xb = self._bandmean(None, self.cb[:, :, 3]); Mb = self._bandmean(None, self.cb[:, :, 4])
            Tb = self._bandmean(None, self.cb[:, :, 1])
        else:
            D = np.einsum("j,jx->x", sl.qv, self.Ff) + np.einsum("i,ix->x", sl.mb, self.Fb)
            Xb = self._bandmean(self.cf[:, :, 3], None); Mb = self._bandmean(self.cf[:, :, 4], None)
            Tb = self._bandmean(self.cf[:, :, 1], None)
        d = chem.active(np.ascontiguousarray(Tb))
        return Fband / NM, D / NM, dict(X=Xb / NM, M=Mb / NM, d=d / NM)

    def run(self, tend=600.0, snaps=(120, 300, 600)):
        nstep = int(round(tend / self.dt))
        sn = {int(round(s / self.dt)): s for s in snaps}
        out = {}
        for n in range(1, nstep + 1):
            self.step()
            d = chem.active(np.ascontiguousarray(self.band_T()))
            hit = np.isnan(self.tact) & (d >= chem.BURST)
            if hit.any():
                self.tact[hit] = self.t - self.dt * (d[hit] - chem.BURST) / (d[hit] - self.dprev[hit])
            self.dprev = d
            if n in sn:
                Fb, D, ex = self.fields()
                out[sn[n]] = dict(Fband=Fb, D=D, **ex)
        out["tact"] = self.tact.copy()
        return out
