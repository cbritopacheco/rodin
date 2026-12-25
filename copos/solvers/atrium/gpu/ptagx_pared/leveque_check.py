"""Verifica c_L = Gamma(2/3)/9^(1/3) de Chemistry::filmThickness: con flujo de pared J
prescrito y u = gamma*y, la concentracion en la pared es c_w = J*delta_L/D con
1/delta_L = c_L (gamma/(D x))^(1/3). Marcha en x (Crank-Nicolson en y, malla sinh)."""
import numpy as np
from scipy.special import gamma as G
from scipy.linalg import solve_banded
D, gam, J = 4.6e-11, 10.0, 1.0
cL = G(2/3) / 9**(1/3)
X = 5e-3
ell = (D * X / gam) ** (1/3)               # escala de capa en x = X
for ny in (200, 400, 800):
    y = ell * 12 * np.sinh(np.linspace(0, 1, ny + 1) * np.arcsinh(1/ 12 * 1)) / np.sinh(np.arcsinh(1/12)) # 0..ell*12
    y = y * 1.0
    h = np.diff(y); m = np.zeros(ny + 1); m[:-1] += h/2; m[1:] += h/2
    g = D / h
    K = np.zeros((3, ny + 1))
    K[1, :-1] += g; K[1, 1:] += g; K[0, 1:] = -g; K[2, :-1] = -g
    u = gam * y
    c = np.zeros(ny + 1); x = 0.0
    xs = [1e-9 * X * 1.0]
    # pasos en x geometricos
    xgrid = np.geomspace(1e-6 * X, X, 4000); x = 0.0; cw = []
    for xn in xgrid:
        dx = xn - x
        # u dc/dx m = -K c + b ; CN
        Mx = m * u / dx
        Mx[0] = max(Mx[0], 1e-30)
        A = np.zeros((3, ny + 1)); A[1] = Mx + 0.5 * K[1]; A[0] = 0.5 * K[0]; A[2] = 0.5 * K[2]
        # fila 0: u=0 en pared: usar masa de conveccion con u(y=h/2) promedio
        # matriz tridiagonal producto
        rhs = Mx * c - 0.5 * (K[1] * c + np.r_[0, K[0, 1:] * c[1:]] * 0)  # se corrige abajo
        Kc = K[1] * c
        Kc[1:] += K[0, 1:] * c[:-1]
        Kc[:-1] += K[2, :-1] * c[1:]
        rhs = Mx * c - 0.5 * Kc
        rhs[0] += J                         # flujo J en la pared (ya por unidad de area)
        c = solve_banded((1, 1), A, rhs)
        x = xn; cw.append(c[0])
    cw = np.array(cw)
    dL = cw[-1] * D / J
    print(f"ny={ny}: delta_L numerico a x=5mm = {dL*1e6:.3f} um ; formula 1/(cL (g/(D x))^(1/3)) = {1e6/(cL*(gam/(D*X))**(1/3)):.3f} um ; cociente {dL*cL*(gam/(D*X))**(1/3):.4f}")
print("c_L =", cL)
