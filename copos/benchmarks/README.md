# Pruebas manufacturadas

Cada prueba dice qué demuestra y lleva un **control**: la formulación equivocada que debe fallar. Las pocas que no lo
tienen llevan «—» en la tabla. Los números son medidos.

```sh
ctest --test-dir build/copos -L copos      # todas las de copos/
ctest --test-dir build/copos -L energy     # solo las de energía
# las de tests/, con -DRODIN_BUILD_UNIT_TESTS=ON -DRODIN_BUILD_MANUFACTURED_TESTS=ON:
ctest --test-dir build -R 'CCMLC2014|PoroelasticSphere|ReferenceALEFluid'
```

Etiquetas: `energy`, `flow`, `fsi`, `arteries`, `transport`, `ventricle`.

## Energía: ¿explota el esquema estabilizado?

`StabilizedFlowEnergyTest` corre el paso estabilizado de los solvers (P1/P1 y P2/P1) con viscosidad 10⁻⁶ y Courant de
hasta unos 12 sobre un cuadrado de 12 × 12 × 2 celdas. $E$ reúne energía cinética, subescala y términos retrasados.

| caso | esquema de los solvers | control |
|---|---|---|
| caja cerrada, Δt 0,1 y 1 | $E$ baja en cada paso | sin término antisimétrico: energía cinética × 10⁵ en 30 pasos |
| malla móvil, celdas hasta 0,45 de su tamaño | $E$ baja en cada paso | el mismo: × 7·10³ |
| entrada y salida con presión que se invierte | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale: energía 175 veces el trabajo en 60 pasos (P1), 10⁶ veces en 39 (P2) |

`CouplingEnergyTest` suelta una pared elástica deformada sobre un canal de fluido de la misma densidad, 200 pasos, con
Δt = 0,2, 0,05 y 0,01 y el parámetro Robin × 0,1, 1 y 10.

| caso | resultado |
|---|---|
| Robin-Robin, pared con punto medio | $E$ baja en cada paso: es el teorema |
| Robin-Robin, pared con Newmark (los solvers) | $E$ nunca supera la inicial; un paso aislado puede ganar hasta un 5 % |
| control: carga de interfaz con un punto de cuadratura | $E$ llega a 1,8 (Newmark) y 2,3 (punto medio) veces la inicial |
| control: Dirichlet-Neumann explícito | 10¹² en unos 20 pasos |

`ViscoelasticEnergyTest` deja decaer un vórtice en una caja cerrada con un fluido de Oldroyd-B: λ de 0,2 a 20, viscosidad
de 10⁻² a 100, casi todo polímero en la mayoría. $E$ suma la energía cinética, la elástica
$\frac{\eta_p}{2\lambda}\mathrm{tr}(c-\log c-I)$ y lo que guardan los términos retrasados.

| proyección retrasada | casos en que $E$ crece | mayor aumento en un paso |
|---|---|---|
| $\sqrt{\alpha^{n+1}}\,\Pi[\sqrt{\alpha^n}\,b^n]$ (los solvers) | 0 de 6 | ninguno |
| control: parámetros del paso nuevo dentro de Π | 4 de 6 | 109 % de la energía inicial |

En un barrido más amplio, hecho a mano, la fórmula anterior $\alpha\,\Pi[b^n]$ ganaba energía en 11 de 36 casos (hasta
137 % en un paso) y la actual en ninguno, tampoco con la malla deformada.

`solver_energy.py` no es una prueba de `ctest`: toma la salida de un **solver completo** que escribe la velocidad en cada
paso y compara la energía cinética, más la que salió por las fronteras, con el trabajo de las presiones. Necesita
`h5py`. Es exacta con P1.

| solver, desde el reposo | energía usada, como máximo |
|---|---|
| `LeftAtrium2D`, `…_viscous` y `…_viscous_logarithmic_implicit`; presión de ±600 Pa que se invierte, Δt 0,02 s | 90 a 92 % del trabajo |
| `LeftAtrium2D_viscous_logarithmic`, lo mismo con Δt 0,01 s | 94 % |
| control: `LeftAtrium2D` sin amortiguar lo que entra | 118 %, y sigue creciendo |
| `Atrium` P1, 40 pasos de 1 ms y 80 pasos de 10 ms | 26 % y 12 % |

`LeftAtrium2D_viscous_logarithmic` es semi-implícito y no tiene ley de energía: con Δt 0,02 s explota en el paso 4. Con sus
proyecciones anteriores resistía ese caso, con esfuerzos de 138 Pa donde lo normal es 0,3, y explotaba con ±1000 Pa.

Lo que la energía **no** detecta: usar la subescala de un paso antes y tomar la divergencia de la malla nueva. Las cubren
`SubscaleRecursionTest` y `MovingMeshTest`.

## Flujo

| prueba | demuestra | control que falla |
|---|---|---|
| `BackflowTest` | la amortiguación cancela justo la energía que entra, para cada modo de P1 y P2 | la fórmula con el signo de la entrada cambiado; cuadratura de orden 2K |
| `StabilizedFlowTest` | integradores tabulados = formas; balance de energía en malla móvil; recursión de la subescala; presión de orden 1 al acelerar | $\tau_p$ sin inercia: orden 0,43 |
| `ExactFlowTest` | vórtices de Taylor y flujo de Ethier-Steinman: velocidad de orden 2; Womersley plano: orden 2 en espacio y 1 en tiempo; Poiseuille | gradiente de presión sin proyectar: orden 1; la mitad de la inercia: no converge |
| `GeneralizedNewtonianTest` | perfil exacto de un fluido que se adelgaza al cortar, orden 2 | exponente 1 % mayor: el error se estanca |
| `WallRecoveryTest` | esfuerzo de pared (P1 y P2) y gradiente recuperado (P2) exactos en su espacio | orden de cuadratura inferido |
| `OrthogonalProjectionTest` | la norma con radio se reparte entre la proyección y el resto; sigue un campo 10⁶ veces menor | sin el radio; con el criterio de divergencia de PETSc |

## Malla móvil y fluido-estructura

| prueba | demuestra | control que falla |
|---|---|---|
| `MovingMeshTest` | un flujo uniforme lo sigue siendo sobre una malla que se mueve; flujo de energía de la pared; par Robin; tracción de una presión | $\nabla\cdot w$ en la malla nueva; velocidad nodal de la malla; órdenes sin fijar; $p\,n$ promediado en los nodos |
| `SubscaleRecursionTest` | la subescala sigue su recursión exacta, igual con 1 y 2 procesos | recursión sin memoria; subescala proyectada |
| `AtriumFSI_ale` | malla móvil de la aurícula en dispositivo: un flujo uniforme lo sigue siendo | volúmenes geométricos en lugar de los del paso |
| `AtriumFSI_{membrane,wall}` | membrana y pared de la aurícula en dispositivo | — |

## Fluidos viscoelásticos

| prueba | demuestra | control que falla |
|---|---|---|
| `LogConformationTest` | derivadas puntuales de $e^\psi$ frente a diferencias en 60 dígitos | diferencias en doble precisión |
| `PlanarLogConformationTest` | matrices de Newton de los solvers planos y axisimétrico = derivada del residuo | derivada de $e^\psi$ congelada |
| `ViscoelasticChannelTest` | órdenes del canal estacionario | entrada con el esfuerzo relajado |
| `test_kolmogorov_viscoelastic` | flujo de Kolmogorov; se corre a mano | — |

## Transporte de un escalar

Solo el operador, con reacciones lineales genéricas. Las cinéticas están congeladas y ninguna prueba las juzga.

| prueba | demuestra | control que falla |
|---|---|---|
| `ScalarTransportTest` | orden 2 en espacio (2D y 3D) y 1 en tiempo; norma que no crece; coeficientes comparados por valor | término antisimétrico fuera del residuo de SUPG con $\nabla\cdot a\ne0$: orden 1; sin él: la norma crece |
| `ResidenceTimeTest` | la edad exacta de una corriente uniforme se conserva a redondeo | historia integrada con un punto: la edad deja de ser exacta |

## Ventrículo 0D

| prueba | demuestra | control que falla |
|---|---|---|
| `CirculationTest` | BDF2 de paso variable, orden 2 también con pasos alternados; flujo exacto en un tubo de ley de potencia y de Cross | coeficientes de paso uniforme: orden 1; exponente 1 % distinto |
| `ThickSphereTest` | inflado de una esfera gruesa, orden 2 | radio medio, como si fuera delgada |
| `CCMLC2014Test`, `PoroelasticSphereTest` (`tests/unit`) | jacobianos fila a fila frente a diferencias, trayectoria de orden 2 | — |

## Qué cubre cada solver

Hay dos clases de prueba. Las que usan una cabecera de `include/Copos` o el propio programa comprueban **el código** del
solver. `WallRecoveryTest`, `CouplingEnergyTest` y `ScalarTransportTest` arman su propio problema: comprueban **la
fórmula**, y que el solver la use se ve leyéndolo.

| solver | pruebas | sin cubrir |
|---|---|---|
| ventrículo 0D | `CirculationTest`, las de `tests/unit` | — |
| `PoroelasticWall_{Radial,Layers}` | `ThickSphereTest` (radial); los dos se comparan entre sí | la pared por capas no tiene prueba automática |
| `CoronaryArtery` | `BackflowTest`, `WallRecoveryTest` | su paso de flujo, que es propio: orden y energía del solver completo |
| fluido-estructura particionado y poroelástico | las de flujo y malla móvil, `CouplingEnergyTest` | la geometría real |
| fluido-estructura monolítico | `ReferenceALEFluidTest` (`tests/manufactured`): tangente, energía, geometría | orden de convergencia |
| `CoronarySolid`, `CoronaryArterySolid_PETSc_MPI` | — | sin prueba manufacturada propia |
| viscoelásticos planos y axisimétrico | las de su tabla, `ViscoelasticEnergyTest`, `solver_energy.py` | — |
| `ArterialLesion3D` | `LogConformationTest`, `ResidenceTimeTest` | su energía: guarda las subescalas en los puntos de cuadratura |
| `Atrium`, CPU y dispositivo | `BackflowTest`, `WallRecoveryTest`, `solver_energy.py`; los dos caminos coinciden hasta 10⁻¹³ en P1 y P2 | orden de su paso de flujo; GPU real |
| solvers `KokkosAtrium*` | `AtriumFSI_*`, `PTAGX_*`, `AtriumRheology_owens` | GPU real |
| `ProteinTest`, `Pathlines3D` | — | sin prueba propia |
