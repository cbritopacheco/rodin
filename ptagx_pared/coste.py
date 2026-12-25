"""Coste relativo: llamadas a react por paso y flops de la eliminacion local."""
import time, numpy as np, chem
from chem import NM, TREATMENTS
TREATMENTS["antiIIa34"].apply()
n = 1_000_000
c = np.tile([1400*NM, 50*NM, 5000*NM, 0.1*NM, 100*NM], (n, 1)); F = np.zeros(n); C = np.zeros(n)
z = np.zeros(n); one = np.ones(n)
t = time.perf_counter(); chem.react(c, F, C, 0.1, z, z, one); dt = time.perf_counter() - t
print(f"react: {dt/n*1e9:.0f} ns por vertice (CPU, un hilo)")
print("\nSobrecoste por paso respecto a la sangre (react de los vertices de sangre + difusion):")
print("  N capas normales | nodos de pared / nodos totales ~ 1/(N+Nexterior) ; Nexterior ~ 25")
for N in (16, 24, 32, 48):
    frac = 1 / (N + 25)
    for r in (1, 3, 4):
        extra = r * frac          # react de celdas de pared por vertice de sangre
        elim_flops = 5 * (2*r*r + 8) * frac   # B^-1 rhs (r^2 madd) + recuperacion, por especie
        print(f"  N={N:2d} r={r}: celdas de pared = {extra*100:4.1f}% de las llamadas a react; eliminacion ~{elim_flops:5.1f} flops por nodo de sangre")
