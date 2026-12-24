#!/usr/bin/env python3
"""Rheometric check of the blood models of AtriumRheology against published data.

For every model of the driver (same formulas, zero-dimensional) the script gives

  * the steady shear viscosity eta(gd);
  * the viscous and elastic parts of the complex viscosity, eta' and eta'', in
    oscillatory shear gd(t) = gd_a cos(w t), from the time integration of the
    constitutive law to its periodic state and the first harmonic of the
    shear stress, tau = gd_a (eta' cos wt + eta'' sin wt),

and sets them against Thurston's values for normal human blood (H = 0.45):
eta' = 11.4 and 8.5 mPa s, eta'' = 4.5 and 1.9 mPa s at 1 and 10 1/s (2 Hz;
Thurston, Biorheology 16, 149, 1979 -- check the frequency and whether the
shear rate is r.m.s. against the paper: --freq and --peak).

Models
  CY     Carreau-Yasuda (generalised Newtonian: eta' = eta(gd), eta'' = 0)
  VE     Owens with the aggregate size at equilibrium
  TVE    Owens with the kinetics of the aggregates
  PTT    multimode linear Phan-Thien-Tanner (Campo-Deano et al. 2013, or the
         modes of --modes; --fit-modes fits three modes to the Carreau-Yasuda
         viscosity and to Thurston's eta', eta'')

Usage
  blood_models.py [--blood ref|legacy] [--lambda-h 0.005] [--a0 1] [--fit]
                  [--out blood_models]
--fit looks for the lambda_H (that is, G = (eta_inf - eta_plasma)/lambda_H) of
VE that best gives Thurston's eta'' at both shear rates.
"""
import argparse
import numpy as np

SETS = {
    # eta0, eta_inf (Pa s), lambda (s), n, a
    "legacy": (0.0720, 0.0049, 6.1529, 0.2081, 1.4173),   # copos/solvers/atrium/cpu/Atrium.h
    "ref": (0.16, 0.0035, 8.2, 0.2128, 0.64),             # Boyd, Buick & Green 2007
}
MODES = (  # eta (Pa s), lambda (s), epsilon: Campo-Deano et al. 2013, table I
    (0.05, 7.0, 0.2), (0.001, 0.4, 0.5), (0.001, 0.04, 0.5), (0.0016, 0.006, 0.5))
THURSTON = {1.0: (11.4e-3, 4.5e-3), 10.0: (8.5e-3, 1.9e-3)}  # gd: (eta', eta'')


class Owens:
    """The Owens model as in AtriumRheology.cpp (struct Rheology)."""

    def __init__(self, blood="ref", lambda_h=0.005, eta_plasma=1.2e-3, a0=1.0,
                 a_crit=2.0, gd_crit=5.78, gd_max=900.0):
        self.eta0, self.eta_inf, self.cl, self.cn, self.ca = SETS[blood]
        self.lh, self.epl = lambda_h, eta_plasma
        self.a0, self.ac, self.gc, self.gm = a0, a_crit, gd_crit, gd_max
        self.ep = self.eta_inf - self.epl
        self.G = self.ep / self.lh
        gd = np.geomspace(1e-2, self.gm, 4000)
        b = self.b_raw(gd)
        k = int(np.argmax(b))
        self.b_peak, self.gd_peak = b[k], gd[k]

    def eta(self, gd):
        gd = np.abs(gd)
        return self.eta_inf + (self.eta0 - self.eta_inf) * (
            1 + (self.cl * gd) ** self.ca) ** ((self.cn - 1) / self.ca)

    def a(self, gd):
        gd = np.abs(np.asarray(gd, float))
        s1 = np.clip(gd / self.gc, 0, 1)
        s2 = np.clip((gd - self.gc) / (self.gm - self.gc), 0, 1)
        low = self.a0 + (self.ac - self.a0) * s1 * s1 * (3 - 2 * s1)
        high = self.ac * (1 - s2 * s2 * (3 - 2 * s2))
        return np.where(gd <= self.gc, low, high)

    def nst(self, gd):
        r = np.maximum((self.eta(gd) - self.epl) / self.ep, 1.0)
        return r * (1 + 1.5 * self.a(gd) * self.lh)

    def b_raw(self, gd):
        a, n = self.a(gd), self.nst(gd)
        return np.where((a > 0) & (n > 1), a / np.maximum(n * (n - 1), 1e-300), 0.0)

    def b(self, gd):
        gd = np.abs(np.asarray(gd, float))
        b = self.b_raw(gd)
        return np.where((gd >= self.gd_peak) & (b < self.b_peak), self.b_peak, b)

    def lam(self, n, gd):
        n = np.maximum(n, 1.0)
        gn = 0.5 * self.b(gd) * n * (n - 1) + self.a(gd)
        return n * self.lh / (1 + gn * self.lh)

    def lam_st(self, gd):
        return np.maximum(self.eta(gd) - self.epl, 1e-12 * self.ep) / self.G


def ptt_factor(wi, eps):
    """Root f >= 1 of f^3 - f^2 = 2 eps Wi^2."""
    a = 2 * eps * np.asarray(wi, float) ** 2
    f = 1 + np.cbrt(a)
    for _ in range(60):
        f = f - (f * f * (f - 1) - a) / (f * (3 * f - 2))
    return np.maximum(f, 1.0)


def eta_modes(gd, modes=MODES, eta_s=1.2e-3):
    gd = np.abs(np.asarray(gd, float))
    return eta_s + sum(e / ptt_factor(l * gd, eps) for e, l, eps in modes)


def harmonic(rhs, y0, amp, w, t_end, dt, stress):
    """Integrates y' = rhs(y, gd(t)) (RK4) and returns eta', eta'' of the last
    periods; amp is an array, y has a leading axis of fields."""
    period = 2 * np.pi / w
    per = max(int(round(period / dt)), 40)
    dt = period / per
    total = int(np.ceil(t_end / period)) * per
    y = y0.copy()
    c = np.zeros_like(amp)
    q = np.zeros_like(amp)
    keep = 2 * per
    for k in range(total):
        t = k * dt
        g0, g1, g2 = (amp * np.cos(w * t), amp * np.cos(w * (t + 0.5 * dt)),
                      amp * np.cos(w * (t + dt)))
        k1 = rhs(y, g0)
        k2 = rhs(y + 0.5 * dt * k1, g1)
        k3 = rhs(y + 0.5 * dt * k2, g1)
        k4 = rhs(y + dt * k3, g2)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if k >= total - keep:
            tau = stress(y, g2)
            c += tau * np.cos(w * (t + dt))
            q += tau * np.sin(w * (t + dt))
    return 2 * c / keep / amp, 2 * q / keep / amp


def oscillatory_ve(m, amp, w):
    def rhs(y, gd):
        return np.array([gd - y[0] / m.lam_st(gd)])
    return harmonic(rhs, np.zeros((1,) + amp.shape), amp, w,
                    min(12 * float(np.max(m.lam_st(0.0))), 6.0) + 4 * 2 * np.pi / w,
                    5e-4, lambda y, gd: m.G * y[0] + m.epl * gd)


def oscillatory_tve(m, amp, w, t_end=None):
    def rhs(y, gd):
        n, nst = y[1], m.nst(gd)
        return np.array([gd - y[0] / m.lam(n, gd),
                         -0.5 * m.b(gd) * (n - nst) * (n + nst - 1)])
    y0 = np.array([np.zeros_like(amp), m.nst(amp / np.sqrt(2))])
    if t_end is None:  # a few times the slowest kinetics at these shear rates
        rate = 0.5 * m.b(amp / np.sqrt(2)) * (2 * m.nst(amp / np.sqrt(2)) - 1)
        t_end = float(np.clip(4 / np.min(rate), 6, 40))
    return harmonic(rhs, y0, amp, w, t_end, 5e-4,
                    lambda y, gd: m.G * y[0] + m.epl * gd)


def oscillatory_ptt(amp, w, modes=MODES, eta_s=1.2e-3):
    k = len(modes)
    e = np.array([x[0] for x in modes])[:, None]
    l = np.array([x[1] for x in modes])[:, None]
    eps = np.array([x[2] for x in modes])[:, None]

    def rhs(y, gd):  # y[0]: c_xx, y[1]: c_xy; c_yy = c_zz = 1
        f = 1 + eps * np.maximum(y[0] - 1, 0)
        return np.array([2 * gd * y[1] - f * (y[0] - 1) / l, gd - f * y[1] / l])
    # From the steady stretch at the r.m.s. rate: the slow modes, which do not
    # follow the oscillation, are then near their periodic state.
    f0 = ptt_factor(l * amp / np.sqrt(2), eps)
    y0 = np.array([1 + (f0 - 1) / eps, np.zeros((k,) + amp.shape)])
    t_end = 6 * 2 * np.pi / w + 3 * float(np.max(l / f0))
    return harmonic(rhs, y0, amp, w, min(t_end, 30.0), 5e-4,
                    lambda y, gd: (e / l * y[1]).sum(axis=0) + eta_s * gd)


def fit_modes(m, w, rates, amp, count=3):
    """Modes (eta, lambda, epsilon) that give the steady viscosity of the
    Carreau-Yasuda set and Thurston's eta', eta'' (least squares on logarithms).
    These data do not fix the relaxation time of the slowest mode (only its
    shear thinning acts) nor that of the fastest (Newtonian at 2 Hz): they are
    set to the 7 s of Campo-Deano et al. and to the 5 ms of Owens."""
    from scipy.optimize import least_squares
    gd = np.array([0.1, 0.3, 1, 3, 10, 30, 100, 300])
    target = np.log(m.eta(gd))
    osc = np.log(np.array([[THURSTON[r][0] for r in rates], [THURSTON[r][1] for r in rates]]))
    x0 = np.log(np.array([[0.09, 0.008, 0.002], [7.0, 0.05, 0.005], [0.3, 0.5, 0.5]]))
    lo = np.log(np.array([[1e-4] * count, [6.99, 5.1e-3, 4.99e-3], [0.01] * count]))
    hi = np.log(np.array([[0.5] * count, [7.01, 5.0, 5.01e-3], [1.0] * count]))

    def unpack(x):
        e, l, eps = np.exp(x.reshape(3, count))
        return tuple(zip(e, l, eps))

    def residual(x):
        modes = unpack(x)
        e1, e2 = oscillatory_ptt(amp, w, modes, m.epl)
        return np.concatenate([np.log(eta_modes(gd, modes, m.epl)) - target,
                               2 * (np.log(np.maximum(e1, 1e-9)) - osc[0]),
                               2 * (np.log(np.maximum(e2, 1e-9)) - osc[1])])
    r = least_squares(residual, x0.ravel(), bounds=(lo.ravel(), hi.ravel()),
                      diff_step=0.05, max_nfev=60)
    return sorted(unpack(r.x), key=lambda t: -t[1]), r.fun


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--blood", default="ref", choices=sorted(SETS))
    ap.add_argument("--lambda-h", type=float, default=0.005)
    ap.add_argument("--a0", type=float, default=1.0)
    ap.add_argument("--a-crit", type=float, default=2.0)
    ap.add_argument("--freq", type=float, default=2.0, help="Hz")
    ap.add_argument("--peak", action="store_true",
                    help="Thurston's shear rates are amplitudes, not r.m.s. values")
    ap.add_argument("--fit", action="store_true")
    ap.add_argument("--fit-modes", action="store_true",
                    help="fit PTT modes to the Carreau-Yasuda set and to Thurston (scipy)")
    ap.add_argument("--modes", default="",
                    help="eta1,..:lambda1,..:eps1,.. in place of Campo-Deano's modes")
    ap.add_argument("--out", default="blood_models")
    ap.add_argument("--no-figure", action="store_true")
    args = ap.parse_args()

    w = 2 * np.pi * args.freq
    rates = np.array(sorted(THURSTON))
    amp = rates if args.peak else np.sqrt(2) * rates
    m = Owens(args.blood, args.lambda_h, a0=args.a0, a_crit=args.a_crit)
    lines = []
    modes = MODES
    if args.modes:
        modes = tuple(zip(*[[float(v) for v in part.split(",")]
                            for part in args.modes.split(":")]))

    def say(text=""):
        print(text)
        lines.append(text)

    say(f"Blood set '{args.blood}': eta0 = {m.eta0}, eta_inf = {m.eta_inf} Pa s, "
        f"lambda = {m.cl} s, n = {m.cn}, a = {m.ca}")
    say(f"Owens: lambda_H = {m.lh} s, eta_plasma = {m.epl} Pa s, G = {m.G:.3f} Pa, "
        f"lambda(0) = {float(m.lam_st(0.0)):.3f} s, n_st(0) = {float(m.nst(0.0)):.1f}")
    rest = 0.5 * float(m.b(0.0)) * (2 * float(m.nst(0.0)) - 1)
    say(f"       a(0) = {m.a0} 1/s: the structure recovers at rest in {1 / rest:.0f} s; "
        f"it breaks at 100 1/s in "
        f"{1 / (0.5 * float(m.b(100.0)) * (2 * float(m.nst(100.0)) - 1)):.2f} s")
    say()
    say("Steady shear viscosity (mPa s)")
    say("  gd (1/s)      CY     PTT modes")
    for gd in (0.1, 1, 10, 100, 1000):
        say(f"  {gd:8.1f}  {1e3 * float(m.eta(gd)):6.2f}  "
            f"{1e3 * float(eta_modes(gd, modes, m.epl)):6.2f}")
    say()
    if args.fit_modes:
        modes, res = fit_modes(m, w, rates, amp)
        say("PTT modes fitted to the Carreau-Yasuda viscosity and to Thurston "
            f"(r.m.s. log residual {np.sqrt(np.mean(res ** 2)):.2f})")
        for key, k in (("modes_eta", 0), ("modes_lambda", 1), ("modes_epsilon", 2)):
            say(f"  {key}=" + ",".join(f"{x[k]:.4g}" for x in modes))
        say("  steady viscosity of the fitted modes (mPa s): " + "  ".join(
            f"{g:g}: {1e3 * float(eta_modes(g, modes, m.epl)):.2f}" for g in (0.1, 1, 10, 100, 1000)))
        say()

    if args.fit:
        say("Fit of lambda_H (VE) to Thurston's eta'' at both shear rates")
        best = (np.inf, None)
        for lh in np.geomspace(5e-4, 0.1, 17):
            t = Owens(args.blood, lh, a0=args.a0, a_crit=args.a_crit)
            _, e2 = oscillatory_ve(t, amp, w)
            err = float(np.sum(np.log(np.maximum(e2, 1e-12) /
                                      np.array([THURSTON[r][1] for r in rates])) ** 2))
            if err < best[0]:
                best = (err, lh)
        say(f"  best lambda_H = {best[1]:.4f} s (G = {(m.eta_inf - m.epl) / best[1]:.3f} Pa), "
            f"r.m.s. log error = {np.sqrt(best[0] / len(rates)):.2f}")
        say()

    say(f"Oscillatory shear at {args.freq} Hz, shear rate "
        f"{'amplitude' if args.peak else 'r.m.s.'} as Thurston (mPa s)")
    say("  model      gd     eta'   eta''   | Thurston  eta'   eta''")
    rows = {}
    rows["CY"] = (m.eta(rates), np.zeros_like(rates))
    rows["VE"] = oscillatory_ve(m, amp, w)
    rows["TVE"] = oscillatory_tve(m, amp, w)
    rows["PTT"] = oscillatory_ptt(amp, w, modes, m.epl)
    for name, (e1, e2) in rows.items():
        for j, gd in enumerate(rates):
            say(f"  {name:5s} {gd:7.1f}  {1e3 * e1[j]:6.2f}  {1e3 * e2[j]:6.2f}   |"
                f"          {1e3 * THURSTON[gd][0]:6.2f}  {1e3 * THURSTON[gd][1]:6.2f}")
    with open(args.out + ".txt", "w") as f:
        f.write("\n".join(lines) + "\n")

    if args.no_figure:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.6,
                         "mathtext.fontset": "cm"})
    gd = np.geomspace(0.05, 1000, 200)
    sweep = np.geomspace(0.3, 100, 13)
    sa = sweep if args.peak else np.sqrt(2) * sweep
    ve, tve = oscillatory_ve(m, sa, w), oscillatory_tve(m, sa, w)
    ptt = oscillatory_ptt(sa, w, modes, m.epl)
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
    ax[0].loglog(gd, 1e3 * m.eta(gd), "k-", lw=1, label="Carreau–Yasuda")
    ax[0].loglog(gd, 1e3 * eta_modes(gd, modes, m.epl), "k--", lw=1, label="PTT modes")
    ax[0].set_xlabel(r"$\dot\gamma$ (s$^{-1}$)")
    ax[0].set_ylabel(r"$\eta$ (mPa s)")
    ax[0].legend(frameon=False, fontsize=7)
    for k, title in ((0, r"$\eta'$ (mPa s)"), (1, r"$\eta''$ (mPa s)")):
        a = ax[k + 1]
        a.loglog(sweep, 1e3 * np.maximum(ve[k], 1e-9), "-", color="0.2", lw=1, label="VE")
        a.loglog(sweep, 1e3 * np.maximum(tve[k], 1e-9), "-.", color="0.2", lw=1, label="TVE")
        a.loglog(sweep, 1e3 * np.maximum(ptt[k], 1e-9), "--", color="0.2", lw=1, label="PTT")
        a.loglog(rates, [1e3 * THURSTON[r][k] for r in rates], "o", ms=4, mfc="w",
                 mec="k", label="Thurston (1979)")
        a.set_xlabel(r"$\dot\gamma$ (s$^{-1}$)")
        a.set_ylabel(title)
    ax[2].legend(frameon=False, fontsize=7)
    for a in ax:
        a.tick_params(direction="in", which="both", width=0.5)
    fig.savefig(args.out + ".pdf")
    fig.savefig(args.out + ".png", dpi=300)
    print("->", args.out + ".txt", args.out + ".pdf", args.out + ".png")


if __name__ == "__main__":
    main()
