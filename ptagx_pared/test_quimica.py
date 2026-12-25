"""Control 0D contra PTAGX_final.md seccion 6 (test_v24): reactor de 600 s, fuente
0.0025 nM/s de Xa, t_C y t_F cuando C, F alcanzan G0/2. Valida el shim."""
import numpy as np, chem
from chem import NM, TREATMENTS, Treatment

ref = {  # t_C, t_F, Tmax, dmax, F(120)
    "control": (59.30, 61.41, 311.77, 311.77, 7325.12),
    "antiIIa": (98.86, 101.47, 333.90, 300.99, 6474.41),
    "antiXa": (109.07, 112.27, 40.17, 40.17, 4443.59),
}
cases = {"control": Treatment("c", gain=0.035, f=0.0, iia=0.0),
         "antiIIa": Treatment("a", gain=0.035, f=0.0, iia=34.0, kd=10.0),
         "antiXa": Treatment("x", gain=0.035, f=0.0, iia=0.0, xa_occ=2.5)}
for name, tr in cases.items():
    tr.apply()
    dt = 0.005
    c = np.array([[1400 * NM, 0, 7350 * NM, 0, 0]]); F = np.zeros(1); C = np.zeros(1)
    tC = tF = None; Tmax = dmax = 0; F120 = None
    n = int(600 / dt)
    for k in range(1, n + 1):
        chem.react(c, F, C, dt, np.array([0.0025 * NM]), np.zeros(1), np.ones(1))
        t = k * dt
        if tC is None and C[0] >= 3675 * NM: tC = t
        if tF is None and F[0] >= 3675 * NM: tF = t
        Tmax = max(Tmax, c[0, 1] / NM); dmax = max(dmax, chem.active(c[:, 1].copy())[0] / NM)
        if abs(t - 120) < dt / 2: F120 = F[0] / NM
    print(name, "obtenido", (round(tC, 2), round(tF, 2), round(Tmax, 2), round(dmax, 2), round(F120, 2)),
          "documento", ref[name])
