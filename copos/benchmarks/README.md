# Pruebas manufacturadas

Cada prueba dice qué demuestra y lleva un **control**: la formulación equivocada que debe fallar. Los números son medidos.

```sh
ctest --test-dir build/copos -L copos      # todas
ctest --test-dir build/copos -L energy     # solo las de energía
```

## Energía: ¿explota el esquema estabilizado?

`StabilizedFlowEnergyTest` corre el paso estabilizado de los solvers (P1/P1 y P2/P1) con viscosidad 10⁻⁶ y Courant de
hasta unos 12 sobre un cuadrado de 12 × 12 × 2 celdas. $E$ reúne energía cinética, subescala y términos retrasados.

| caso | esquema de los solvers | control |
|---|---|---|
| caja cerrada, Δt 0,1 y 1 | $E$ baja en cada paso | sin término antisimétrico: energía cinética × 10⁵ en 30 pasos |
| malla móvil, celdas hasta 0,45 de su tamaño | $E$ baja en cada paso | el mismo: × 7·10³ |
| entrada y salida con presión que se invierte | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale: 8·10⁹ (P1), 10⁶ (P2) |

`CouplingEnergyTest` suelta una pared elástica deformada sobre un canal de fluido de la misma densidad, 200 pasos, con
Δt = 0,2, 0,05 y 0,01 y el parámetro Robin × 0,1, 1 y 10.

| caso | resultado |
|---|---|
| Robin-Robin, pared con punto medio | $E$ baja en cada paso: es el teorema |
| Robin-Robin, pared con Newmark (los solvers) | $E$ nunca supera la inicial; un paso aislado puede ganar hasta un 5 % |
| control: carga de interfaz con un punto de cuadratura | $E$ llega a 1,8 (Newmark) y 2,3 (punto medio) veces la inicial |
| control: Dirichlet-Neumann explícito | 10¹² en unos 20 pasos |

Lo que la energía **no** detecta: usar la subescala de un paso antes, proyectar sin $\sqrt\tau$ y tomar la divergencia de
la malla nueva. Se midió y las tres decaen igual; las cubren otras pruebas de esta página.
