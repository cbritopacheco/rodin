"""Xa lineal estacionario en la pelicula [0,delta]: flujo J en la pared, decaimiento k,
traza X_t=0. Exacto: Xbar = J (1-sech(phi)) / (D kappa^2 delta); pelicula de r celdas FV
(r=1 es A): se resuelve el sistema discreto. phi = delta/ell_X = sqrt(k/D) delta."""
import numpy as np
D, k = 4.6e-11, 0.01
ell = np.sqrt(D / k)
print("phi=delta/ell_X ; cociente Xmedio_modelo/exacto para r=1,2,3,4,8")
for dl in (10, 26.57, 40, 65):
    d = dl * 1e-6; phi = d / ell; J = 1.0
    ex = J * (1 - 1 / np.cosh(phi)) / (D * (k / D) * d)
    out = []
    for r in (1, 2, 3, 4, 8):
        q = d / r; A = np.zeros((r, r)); b = np.zeros(r); b[0] = J
        for j in range(r):
            A[j, j] += k * q
            if j < r - 1:
                g = D / q; A[j, j] += g; A[j + 1, j + 1] += g; A[j, j + 1] -= g; A[j + 1, j] -= g
        A[r - 1, r - 1] += 2 * D / q
        w = np.linalg.solve(A, b); out.append(w.mean() / ex)
    print(f"  delta={dl:6.2f}um phi={phi:.3f} Da=phi^2={phi**2:.3f}: " + " ".join(f"r={r}:{v:.4f}" for r, v in zip((1, 2, 3, 4, 8), out)))
