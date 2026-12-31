# Pruebas manufacturadas

Cada prueba dice qué demuestra y lleva un **control**: la formulación equivocada que debe fallar. Las pocas que no lo
tienen llevan «—» en la tabla. Los números son medidos.

```sh
ctest --test-dir build/copos -L copos      # todas las de copos/
ctest --test-dir build/copos -L energy     # solo las de energía
# las de tests/, con -DRODIN_BUILD_UNIT_TESTS=ON -DRODIN_BUILD_MANUFACTURED_TESTS=ON:
ctest --test-dir build -R 'CCMLC2014|PoroelasticSphere|ReferenceALEFluid'
```

Etiquetas: `energy`, `flow`, `fsi`, `aneurysm`, `arteries`, `atrium`, `transport`, `ventricle` y `run`. Las de `run` revisan
`copos/include/Copos/Run`: las opciones, el fin de un programa con error y las señales medidas (periódicas, lineales entre
muestras; un archivo sin orden en el tiempo se rechaza).

## Energía: ¿explota el esquema estabilizado?

`StabilizedFlowEnergyTest` corre el paso estabilizado de los solvers (P1/P1 y P2/P1) con viscosidad 10⁻⁶ y Courant
inicial de 2 (Δt 0,1), 20 (Δt 1) y más con los pasos largos, sobre un cuadrado de 12 × 12 × 2 celdas. $E$ reúne energía
cinética, subescala y términos retrasados. En las pruebas de energía un resultado que no es un número también falla, y hay
una prueba que lo exige.

| caso | esquema de los solvers | control |
|---|---|---|
| caja cerrada, Δt 0,1 y 1 | $E$ baja en cada paso | sin término antisimétrico ni la estabilización que lo tapa (P2): energía cinética × 10⁵ en 30 pasos |
| caja cerrada, Δt 3, 10 y 100 | $E$ baja en cada paso | proyectar con los parámetros del paso nuevo, sin subescala convectiva: crece un 3,4, 7,2 y 2,1 % en un paso |
| malla móvil, celdas hasta 0,45 de su tamaño | $E$ baja en cada paso | el mismo que el primero: × 7·10³ |
| BDF2, caja cerrada con Δt 0,1 y 10, y malla móvil | la norma G de $E$ baja en cada paso | sin término antisimétrico: explota |
| BDF2 con las proyecciones del paso nuevo, en dos soluciones por paso (P1/P1 y P2/P1; Δt 0,1, 1 y 10; malla móvil) | la norma G baja en cada paso | proyecciones extrapoladas, P1/P1: gana un 10 % en un paso y acaba en 1,10 veces la inicial |
| lo mismo en P1/P1 con Δt 0,002, y la primera solución con la última proyección | la norma G baja en cada paso | la primera con las extrapoladas: gana un 0,4 % en un paso al arrancar |
| BDF2 con un paso de Newton, P2/P1, Δt 0,1 (Courant 2) | la norma G baja en cada paso | Δt 0,3 (Courant 7): × 8·10¹¹ en doce pasos |
| BDF3 con P2/P1, malla móvil, sin subescalas | no es estable para todo paso: con Δt 0,02 la energía llega a 1,60 veces la inicial en 60 pasos | BDF2 acaba en 0,50 veces |
| entrada y salida con presión que se invierte (también con BDF2) | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale: energía 2·10³ veces el trabajo en 60 pasos (P1), 3·10⁴ veces en 39 (P2) |

**BDF2 con las subescalas de orden 2.** Con la proyección del paso anterior BDF2 baja a orden 1. `SplitSubscales::beginStep`
extrapola las proyecciones y `FlowIterations.h` las toma de una solución anterior del mismo paso. Ninguna extrapolación de
orden 2 puede tener la cota de la proyección retrasada (la demostración está en `SplitSubscales.h`). Medido a mano con
`--gtest_also_run_disabled_tests --gtest_filter=*NewTime`; cada celda da los pasos que ganan energía y la mayor ganancia
en un paso. P2/P1 no lleva subescala de la presión, y Newton va con la última proyección.

| caso | elemento | última proyección (orden 1) | extrapolada | dos soluciones | un paso de Newton |
|---|---|---|---|---|---|
| Δt 0,02, 200 pasos | P1/P1 | 0 | 132, × 12,6 | 0 | 0 |
| | P2/P1 | 0 | 0 | 0 | 0 |
| Δt 0,1, 150 pasos | P1/P1 | 0 | 78, 16 % | 0 | 0 |
| | P2/P1 | 0 | 1, 2,6 % | 0 | 0 |
| Δt 1, 60 pasos | P1/P1 | 0 | 32, 0,15 % | 0 | 1, 2,5 % |
| | P2/P1 | 0 | 0 | 0 | explota |
| Δt 10, 60 pasos | P1/P1 | 0 | 28, 0,007 % | 0 | explota |
| | P2/P1 | 0 | 0 | 0 | explota |
| malla móvil, Δt 0,1, 60 pasos | P1/P1 | 0 | 28, 6,0 % | 0 | 0 |
| | P2/P1 | 0 | 1, 1,0 % | 0 | 0 |
| 24 × 24 × 2 celdas, Δt 0,1, 100 pasos | P1/P1 | 0 | 54, 62 % | 0 | 0 |
| | P2/P1 | 0 | 1, 1,7 % | 0 | 0 |

En la columna de dos soluciones la primera extrapola las proyecciones. En P1/P1 con pasos más cortos eso no basta: con Δt
0,005, 0,002 y 0,001 gana un 0,3, 0,4 y 0,5 % en un paso del arranque, y con 24 × 24 y Δt 0,002 un 0,5 %. Si la primera usa
la última proyección, ninguno de los casos medidos gana energía, y el orden es 2,0 y 1,9 en P2/P1 y 1,9 en P1/P1: es la
opción más segura. Iterar hasta 10⁻⁶ tampoco gana energía y cuesta de 9 a 100 soluciones. No es un teorema para la
subescala de la convección. Con P1/P1 la extrapolación sola no se debe usar, tampoco con Newton (con Δt 0,1 la energía
acaba en 8,4 veces la inicial). Con P2/P1 la única ganancia está en el arranque.

El límite de Newton con una solución, en P2/P1 y 12 × 12: con Δt 0,2 (Courant 4,6) dos pasos ganan hasta un 0,4 %, y con
0,25 (5,7) explota. Con cinco soluciones de Newton y Δt 0,3 la energía baja en cada paso.

`CouplingEnergyTest` suelta una pared elástica deformada sobre un canal de fluido de la misma densidad, 200 pasos, con
Δt = 0,2, 0,05 y 0,01 y el parámetro Robin × 0,1, 1 y 10.

| caso | resultado |
|---|---|
| Robin-Robin, pared con punto medio | $E$ baja en cada paso: es el teorema |
| Robin-Robin, pared con Newmark (los solvers) | $E$ nunca supera la inicial; de 9 a 81 de los 200 pasos ganan, un 5 % como mucho |
| θ, pared con punto medio | $E$ baja en cada paso |
| θ, pared con Newmark γ = 1 (los solvers) | $E$ nunca supera la inicial |
| control: θ, pared con Newmark γ = ½ y sangre pesada | explota |
| control: carga de interfaz con un punto de cuadratura | $E$ llega a 1,8 (Newmark) y 2,3 (punto medio) veces la inicial |
| control: Dirichlet-Neumann explícito | 10¹² en unos 20 pasos |

`ViscoelasticEnergyTest` deja decaer un vórtice en una caja cerrada con un fluido de Oldroyd-B: λ de 0,2 a 20, viscosidad
de 10⁻² a 100, casi todo polímero en la mayoría. $E$ suma la energía cinética, la de la subescala, la elástica
$\frac{\eta_p}{2\lambda}\mathrm{tr}(c-\log c-I)$ y lo que guardan los términos retrasados. Además se exige que cada término
reciba como mucho lo que guardó el paso anterior (medido: 0,97).

| proyección retrasada | casos en que $E$ crece | mayor aumento en un paso |
|---|---|---|
| $\sqrt{\alpha^{n+1}}\,\Pi[\sqrt{\alpha^n}\,b^n]$ (los solvers) | 0 de 6 | ninguno |
| control: parámetros del paso nuevo dentro de Π | 4 de 6 | 73 % de la energía inicial |
| control: velocidad nueva en la proyección de la advección | 0 de 6, pero en 3 un término da hasta 2,9 veces lo que guardó | ninguno |

`ViscoelasticSecondOrderEnergyTest` repite los seis casos con BDF2 y P2/P1. Con BDF2 la energía cinética y la elástica
son la media de las de $x^n$ y $2x^n-x^{n-1}$: con la cinética es la norma G, que el esquema no aumenta; con la elástica
es solo una analogía, medida y no demostrada. El control las extrapola.

| proyecciones | qué se sabe | P1/P1/P1, casos que crecen | P2/P1/P1 |
|---|---|---|---|
| BDF1, las del paso anterior | demostrado: cada una da como mucho lo que guardó | 0 de 6 | 0 de 6 |
| BDF2, las del paso nuevo, por iteración (≤ 10 de Newton) | demostrado si la iteración converge: $(X-\Pi X,X)=\|X-\Pi X\|^2$ | 1 de 6 (0,9 %, sin converger) | 0 de 6 |
| BDF2, lo mismo hasta converger (≤ 200) | lo mismo | 0 de 6 | 0 de 6 |
| BDF2, extrapolada la de $\varepsilon(u)$, las demás retrasadas | si $4\eta_s\ge\alpha_3$ (basta β ≥ 1/9) la viscosidad del solvente la paga en la suma de los pasos de un flujo desde el reposo, no en cada paso; estos casos tienen β ≤ 0,1 | 1 de 6 (12 %) | 4 de 6 (hasta 567 %); con β = 0,5, 1 de 6 (0,4 %) |
| BDF2, todas extrapoladas | nadie paga: ninguna extrapolación de orden 2 disipa por sí sola | 5 de 6 | 4 de 6 (hasta 2080 %): es el control |
| BDF3, por iteración hasta converger | sin norma: no es A-estable | 1 de 6 (1,6 %) | 1 de 6 (1,8 %) |

Con ψ de grado 2 y las proyecciones por iteración hasta converger, BDF3 crece en 3 de 6 (hasta 7 %). Con solo 10
iteraciones crece en 4, y uno explota.

`-vt_study waves` (a mano) quita casi todo el amortiguamiento: λ = 100, viscosidad 100, β = 10⁻⁶ y 200 pasos de 0,4 a
0,025, con P2/P1 y las proyecciones por iteración. Con hasta 100 iteraciones de Newton (`-vt_conformation_its 100`, varios
minutos por esquema) la energía baja en todos los pasos, con BDF2 y con BDF3 y los cinco Δt. Con las 10 por defecto, 1 min
por esquema, las proyecciones no llegan a converger, y crece. Mayor aumento en un paso, sobre la inicial:

| Δt | BDF1 | BDF2 | BDF3 |
|---|---|---|---|
| 0,4 | ninguno | 5,3 % | 1,4 % |
| 0,2 | ninguno | 0,7 % | 1,0 % |
| 0,1 | ninguno | 0,01 % | 0,25 % |
| 0,05 | ninguno | ninguno | 0,02 % |
| 0,025 | ninguno | ninguno | ninguno |

La energía nunca pasa de la inicial. Así que con pasos largos a Wi muy alto hay que mirar si las iteraciones convergen.
BDF1 con las proyecciones del paso anterior, las de los solvers, no crece con P1/P1, sus elementos; con P2/P1 crece un
1,3 % en un paso con Δt = 0,4, también con 100 iteraciones. Con las proyecciones extrapoladas BDF3 explota con los cinco
pasos.

En un barrido más amplio, hecho a mano, la fórmula $\alpha\,\Pi[b^n]$ gana energía en 11 de 36 casos (hasta 137 %
en un paso) y la de los solvers en ninguno, tampoco con la malla deformada.

### El solver completo

`solver_energy.py` toma la salida de un programa que escribe la velocidad en cada paso y compara la energía cinética, más
la que salió por las fronteras, con el trabajo de las presiones. Necesita `h5py` y un solo proceso; es exacta con P1 y
dice poco con P2, porque solo lee los vértices. Las pruebas `PlaneAtrium*Energy` corren con ella los cuatro solvers planos
de la aurícula en cada `ctest`, si Python tiene `h5py`.

| solver, desde el reposo | energía usada, como máximo |
|---|---|
| los cuatro `LeftAtrium2D*`; presión de ±600 Pa que se invierte, Δt 0,02 s, 48 × 8 celdas | 89 a 90 % del trabajo |
| control: `LeftAtrium2D` sin amortiguar lo que entra (`PlaneAtriumEnergyControl`) | 127 %, y se detiene en el paso 18 al pasar de 1 m/s |
| `LeftAtrium2D` con la viscosidad dividida por 100, ±600 y ±2000 Pa (copia instrumentada) | 98 % |
| `Atrium` P1, un ciclo con Δt 0,01 s | 13 %; el resto lo gastan las impedancias |
| `Atrium` P1, sumando cada disipación | 97 %; el balance cierra a 10⁻⁶ |

**Al refinar la malla, dos de los cuatro solvers planos explotan.** Mismo caso, medido a mano con
`plane_atrium_energy.py PROGRAMA CARPETA --refine 2 --time-step 0.01`:

| solver, ±600 Pa | 48 × 8 | 96 × 16 | 192 × 32 |
|---|---|---|---|
| `LeftAtrium2D` | 89 % | 88 % (Δt 0,02), 91 % (0,01) | 88 % (0,02) |
| `…_viscous_logarithmic_implicit` | 90 % | 89 % (0,02), 92 % (0,01) | 89 % (0,02) |
| `…_viscous_logarithmic` | 90 % | **explota** (0,02), 92 % (0,01) | **explota** (0,01) |
| `…_viscous` | 90 %, conformación perdida | **explota** (0,02, 0,01 y 0,005) | no se corrió |

- `…_viscous_logarithmic` es semi-implícito. Su límite es el número de Courant max|u|·Δt/h: de 15 corridas, las siete que
  explotaron tenían 4,9 o más antes de explotar, y ninguna de las que terminaron pasó de 5,3. Se usa con menos de 4. La
  regla se probó después con 192 × 32, Δt 0,005 y ±500 Pa (Courant 3,85): termina el ciclo con el 93 %.
- `…_viscous` resuelve σ sin logaritmo. El tensor de conformación $I+\frac{\lambda}{\eta_p}\sigma$ deja de ser positivo
  cuando λ·max|u|/H pasa de 0,4 (48 × 8) o de 0,2 (96 × 16), con H el semiancho del canal, y reducir Δt no lo evita. Con
  48 × 8 y ±600 Pa la energía no explota, pero el tensor es imposible hasta en el 44 % de los nodos. El solver escribe el
  menor autovalor (`minConformation`) y avisa la primera vez.

Un programa que se detiene falla la prueba aunque la energía escrita hasta ahí sea buena. Los cuatro se detienen al pasar de
1 m/s (`maxVelocity`): con 48 × 8 celdas y ±1000 Pa lo hacen por la velocidad del propio flujo, no porque exploten.

Los drivers de coronarias no escriben lo necesario. Su balance se midió a mano, con copias instrumentadas, sobre un tubo
sintético y 40 a 200 pasos de 1 ms. Cubre el fluido, no la energía que pueda crear el acoplamiento explícito.

| solver | energía usada | pasos que la ganan |
|---|---|---|
| poroelásticos explícito y monolítico, fluido-estructura P1/P1 | 99,95 a 99,96 % | ninguno |
| control: el poroelástico explícito sin amortiguar lo que entra | 100,3 % | 178 de 200 |
| fluido-estructura monolítico | 99,4 % | ninguno |
| `CoronaryArtery`, Oseen y Newton | 99,8 % | ninguno |

`lesion_energy.py` hace lo mismo con los tres solvers de lesión arterial: caudal impuesto, energía elástica, radio y BDF2.
Ninguno crea energía; el esquema se queda con entre el 1 y el 31 % del trabajo según el caso. Con `-al_fluid cy` no es un
balance, porque supone viscosidad constante. No se ha probado con un solver que gane energía.

Lo que la energía **no** detecta: usar la subescala de un paso antes y tomar la divergencia de la malla nueva. Las cubren
`SubscaleRecursionTest` y `MovingMeshTest`.

## Flujo

| prueba | demuestra | control que falla |
|---|---|---|
| `BackflowTest` | la amortiguación cancela justo la energía que entra, para cada modo de P1 y P2, también en malla móvil; su derivada de Newton | la fórmula con el signo de la entrada cambiado; cuadratura de orden 2K; en Newton, la velocidad del paso anterior |
| `StabilizedFlowTest` | integradores tabulados = formas; balance de energía en malla móvil; recursión de la subescala; parámetros por valor; presión de orden 1 al acelerar | $\tau_p$ sin inercia: orden 0,43 |
| `ConvectiveSubscaleTest` | la subescala de cada celda: su media con radio, su recursión, también con BDF2, y el orden que declara | media sin el radio; sin memoria; la recursión de Euler implícito en lugar de BDF2; función sin orden |
| `ExactFlowTest` | vórtices de Taylor y flujo de Ethier-Steinman: velocidad de orden 2; Womersley plano: orden 2 en espacio y 1 en tiempo; Poiseuille; una presión lineal es exacta en P1/P1. Con P2/P1 y BDF2 (`FlowHistory.h`), sin subescala convectiva: en tiempo, orden 2,1 y 2,0 en la velocidad y de 1,6 a 1,7 en la presión; en espacio, con Δt ∝ h^{3/2}, 2,7 a 2,8 y 2,1 a 2,4. Con la subescala convectiva y las proyecciones extrapoladas, en dos soluciones por paso o en una de Newton: orden 1,9 a 2,0 en la velocidad y 1,7 a 2,0 en la presión. En P2/P1 una perturbación de un flujo uniforme, con Reynolds de celda 200 y celdas irregulares, se apaga; con Reynolds de celda 1000, si lleva la estabilización de la divergencia | gradiente de presión sin proyectar: orden 1; la mitad de la inercia: no converge. En P2/P1: Euler implícito, orden 1; la subescala convectiva, que usa la proyección del paso anterior, baja BDF2 a orden 1. La forma antisimétrica con la velocidad extrapolada y sin subescalas multiplica la perturbación por 2 500; con Reynolds de celda 1000, también con la velocidad del paso nuevo: × 3,7 y sigue creciendo |
| `GeneralizedNewtonianTest` | perfil exacto de un fluido que se adelgaza al cortar, orden 2 | exponente 1 % mayor: el error se estanca |
| `WallRecoveryTest` | esfuerzo de pared (P1 y P2) y gradiente recuperado (P2) exactos en su espacio | orden de cuadratura inferido |
| `PlanarWallShearTest` | esfuerzo de pared, TAWSS y OSI de un flujo de gradiente constante que se invierte en un paso de cuatro, igual con 1 y 2 procesos | sin inversión: OSI cero |
| `PulsatileInflowTest` | el perfil pulsátil de canal y de tubo: caudal impuesto, pared en reposo y el mismo gradiente de presión en toda la sección; la curva de un archivo solo da la forma | una viscosidad 10 % mayor: el gradiente cambia en la sección |
| `AtriumRunTest` | `Atrium` entero en una caja: los ciclos siguen el período con un paso que no lo divide, el caudal que entra sale, y con Kokkos el dispositivo da el flujo de la CPU | sin las subescalas, la CPU y el dispositivo dan otro flujo |
| `CylinderTest` | cilindro en un canal a Reynolds 20 (DFG 2D-1): arrastre a un 0,06 % de la referencia, con orden mayor que 1,8; sustentación y diferencia de presión | gradiente de presión sin proyectar: error del arrastre siete veces mayor |
| `OrthogonalProjectionTest` | la norma con radio se reparte entre la proyección y el resto; sigue un campo 10⁶ veces menor; conserva una función del espacio dada como código; la masa de un vector no guarda ceros | sin el radio; con los ceros guardados; con el criterio de divergencia de PETSc, que detiene el programa; sin declarar el orden |
| `TubeViscosityTest` | la viscosidad aparente tabulada da el caudal exacto del perfil en un tubo, al 0,1 %; fluido newtoniano y ley de potencia | tabla construida sin la derivada de la ley |

## Malla móvil y fluido-estructura

| prueba | demuestra | control que falla |
|---|---|---|
| `MovingMeshTest` | un flujo uniforme lo sigue siendo sobre una malla que se mueve; flujo de energía de la pared; par Robin; tracción de una presión; con BDF2 y pasos distintos de la malla, el balance de energía se cumple hasta el redondeo | $\nabla\cdot w$ en la malla nueva; velocidad nodal de la malla; órdenes sin fijar; $p\,n$ promediado en los nodos; en BDF2, el transporte del último paso: defecto de orden 1 |
| `WindkesselTest` | la salida de dos tubos y una capacidad da el paso exacto con sangre newtoniana (1e-6), la resistencia de Poiseuille, y se detiene sin solución | sin la presión del músculo la presión cambia más de un 10 % |
| `InterfaceTest` | parejas de caras y de vértices entre las mallas de sangre y pared, con otra numeración; un punto conserva su posición al cambiar de malla, y su partícula cuando los vértices de una se deslizan (1e-12) | una malla desplazada una milésima: se rechaza; el punto más cercano en el espacio se aleja 0,1 |
| `ExplicitCouplingTest` | los dos métodos en un modo de un tubo con 50 veces más masa de sangre que de pared: la energía no crece, solo Robin-Robin disipa en la interfaz, error de orden 1, θ es el del artículo y deja la mitad de diferencia entre las velocidades, al iterar se llega a la solución acoplada, y la malla y la sangre siguen a la última pared también cuando la tolerancia acaba el paso | θ con una pared sin amortiguar; θ con dos correcciones y sangre muy ligera; Dirichlet-Neumann; acabar el paso justo después de la pared: la malla se queda en la pared anterior |
| `MultistepCouplingTest` | BDF2 en la sangre, la malla y la pared, en un modo de un tubo y sangre 50 veces más pesada: iterado hasta converger da orden 2 (unas 3 iteraciones con aceleración IQN-ILS) y la norma G no crece para Δt de 1 ms a 10 s (es un teorema). Una membrana P2 bajo una caja de fluido P2/P1: la norma G baja en cada paso (medido), y la energía final no depende del coeficiente de Robin (α y 10 α, 1e-3). La aceleración encuentra el punto fijo de una interfaz lineal aunque sus columnas sean casi paralelas o muy cortas (1e-14/ángulo) | BDF1: orden 1; BDF3: la energía crece; una sola resolución por paso: orden 1 y explota, en el modo y en la membrana; ecuaciones normales en la aceleración: con un ángulo de 1e-5 el error es unas 10⁴ veces mayor |
| `CouplingConvergenceTest` | los dos métodos con la solución manufacturada de He, Wick, Yue y Zheng: el error baja de 4 a 7 veces con h/2 y Δt/4 | sin actualizar la reacción el error no baja |
| `ThickWallTest` | la pared extruida es exacta sobre una cara plana y no se pliega sobre un surco; la ley con tensión previa es la derivada de su energía; la carga de la imagen no mueve la pared (1e-9) | la misma carga sin la tensión previa |
| `TurekHronTest` | el banco de pruebas de Turek y Hron, un canal con una viga elástica detrás de un círculo. CFD1, viga rígida: arrastre y sustentación a un 0,6 y un 0,8 % de la referencia, orden mayor que 1,6. CSM1, viga bajo su peso, P2: extremo a un 0,16 y un 0,09 %, orden 1,85. FSI1, acoplado con la misma densidad en los dos lados: a un 2 % en las fuerzas y a un 4 y un 7 % en el desplazamiento con la malla gruesa | gradiente de presión sin proyectar: error del arrastre 1,8 veces mayor (la sustentación no lo nota); elasticidad lineal: la viga no se acorta; viga P1: se dobla un 41 % menos; sin actualizar la tracción el fluido cruza la viga y la sustentación falla un 23 % |
| `FlexibleCavityTest` | cavidad con tapa oscilante y fondo flexible (Wall, Mok) en 16 × 16: en el séptimo periodo el centro del fondo late entre 0,211 y 0,258 m con media 0,234; las soluciones de Kratos y solids4foam en 96 × 96 dan de 0,206 a 0,284 con media 0,244. Iterado hasta converger, α y 10 α dan el mismo movimiento (1e-4) | sin actualizar la tracción el fluido cruza el fondo y la media falla un 38 %; si la pared P2 recibe solo la velocidad P1 del fluido, 10 α cambia el primer máximo un 6,9 % |
| `CoronaryTubeTheta`, `…ThetaP2P1`, `…ThetaAitken`, `…PoroelasticTheta`, `…PoroelasticSerialTheta` | los mismos programas del tubo con el método θ: límite de 0,05 para el volumen con seis correcciones, y en los poroelásticos el de Robin-Robin, 0,01 con 40 | Robin-Robin en P1/P1 no cumple 0,05 |
| `AtriumChamber`, `…Parallel`, `…Robin` | `AtriumFSI_Theta_PETSc_MPI` en una cámara pequeña, 40 pasos: el volumen que gana la luz es la sangre que entra (0,6 % del caudal con las tres correcciones de fábrica), y lo que falta es lo que cruza la pared | coeficiente de Robin 20 veces menor: 16 % |
| `AtriumChamberBeat` | el mismo programa, un latido entero con pasos de 5 ms: la pared no se pandea cuando la presión baja de la media (se mueve menos de un 10 % del radio) | sin la tensión previa se movía 5 cm (medido a mano) |
| `CoronaryTubeP1P1`, `…P2P1`, `…Aitken` | los programas explícitos de `solvers/coronary/cpu/fsi`, seis pasos en un tubo: las mallas de sangre y pared siguen juntas (2·10⁻¹⁶ del desplazamiento); el volumen que gana la luz es la sangre que entra (10, 9 y 0,3 % del caudal con seis correcciones); la presión de las salidas no oscila; el corazón que crece empuja la pared | una corrección por paso: 51 % en P1/P1; salida sin resistencia implícita: cada paso deshace el 74 % del cambio anterior; corazón con el signo contrario; Newton con una iteración: el programa se detiene con error |
| `CoronaryTubeStartP1P1`, `…StartP2P1` | el primer paso parte del equilibrio del pretensado también con `-coronary_subtract_heart_offset 0`, que mide el contacto con el corazón desde la posición de reposo: el pretensado lleva entonces ese muelle, y el residuo del primer Newton de la pared es 2·10⁻¹¹ y 9·10⁻¹² de la carga del primer incremento (límite 10⁻⁶; sin el muelle en el pretensado, 0,50 y 0,055) | el corazón se mueve en el primer paso (`-coronary_heart_disp_scale 1`): 0,042 |
| `CoronaryTubeToleranceP1P1`, `…P2P1`, `…Theta`, `…Aitken` | los cuatro programas explícitos de `solvers/coronary/cpu/fsi` en el tubo con `-coronary_coupling_tolerance 1e-4`, que acaba los intercambios de todos los pasos (tras 3 a 27): las mallas de sangre y pared siguen juntas (2·10⁻¹⁶ del desplazamiento) | con el bucle anterior al cambio de `ExplicitCoupling`, la malla quedaba en la pared de la resolución anterior: 9·10⁻⁵ a 1,3·10⁻⁴ (medido a mano con los programas de antes) |
| `CoronaryTubeSecondOrder`, `CoronaryTubeIterated`, `CoronaryJacobianSecondOrder` | el mismo tubo con `-coronary_time_order 2` (BDF2 en la sangre, la malla y la pared), y el segundo con `-coronary_convection iterated`: las mismas cuatro comprobaciones, con un 11 % en el volumen; la tangente de la pared es la derivada de su residuo (2·10⁻¹⁰) | la tangente de un estado a un 10 %: 7·10⁻⁴ |
| `CoronaryTubeVolume`, `…Poroelastic`, `…PoroelasticSerial`, `…Monolithic` | el mismo tubo con las dos caras de acuerdo (40 correcciones, u ocho pasadas de geometría): el volumen que gana la luz es la sangre que entra menos la que cruza las salidas, que se mueven con la pared (0,006 a 0,3 % del caudal) | con el flujo ∫u·n y el área de referencia en las salidas el error es del 8 al 22 % (medido a mano) |
| `CoronaryTubePoroelasticSerialTolerance` | `CoronaryArtery_Explicit_PoroElastic` en el tubo con `-coronary_coupling_tolerance 1e-4`, que acaba los intercambios del segundo paso tras 6 y los del tercero tras 39: las mallas de sangre y pared siguen juntas (2·10⁻¹⁶ del desplazamiento) | el programa anterior al cambio dejaba la malla en la pared de la resolución anterior: 1,1·10⁻⁴ (medido a mano) |
| `SubscaleRecursionTest` | la subescala sigue su recursión exacta, igual con 1 y 2 procesos | recursión sin memoria; subescala proyectada |
| `AtriumFlow_box`, `AtriumRheology_boxCY`, `…boxVE` | los programas de flujo en dispositivo, enteros, en una caja (solo si se compila con Kokkos): el ensamblaje fusionado es el genérico hasta el redondeo, los dos solvers lineales dan el mismo flujo y lo que entra sale | tolerancia 1e-2: los dos solvers difieren un 15 % |
| `AtriumFlow_tube`, `AtriumRheology_tubeCY`, `…tubeOldroyd`, `…tubeWallControl` | los programas de flujo en dispositivo frente al flujo estacionario exacto de un tubo redondo, con mallas de 3 y 5 celdas en el radio: velocidad al 0,3 % (Poiseuille), 0,9 % (Carreau-Yasuda) y 0,6 % (Oldroyd-B casi de Maxwell, Weissenberg 1), con órdenes de 1,4 a 2,3; caudal al 1,4 y 0,1 %; en el tercero, esfuerzo del polímero $\tau_{rz}$ al 3,4 % y $\tau_{zz}$ al 5,7 %. Esfuerzo de pared con `wall_shear=balance`, al 0,3 y 0,6 % con orden 2 | viscosidad 10 % mayor: 10 %; Carreau-Yasuda frente al perfil newtoniano, 30 %, o con el exponente 10 % mayor, 2,9 %; $\lambda$ 50 % mayor: 33 % en $\tau_{zz}$; esfuerzo de pared con el gradiente medio (`wall_shear=gradient`), 11 % |
| `AtriumFlow_tubeWomersley`, `AtriumRheology_tubeWomersley`, `…tubeOldroydWomersley` | los mismos en el tubo, desde el reposo con presión sinusoidal: la serie exacta del arranque, que acaba en el flujo de Womersley. `AtriumFlow` (Euler) llega al 5,1 % con orden 1,0; `AtriumRheology` newtoniano (BDF2), al 0,8 % con orden 1,6; Oldroyd-B con λ = 0,2 períodos, al 9,2 % con orden 0,9, porque la parte elástica es de orden 1 en tiempo | viscosidad 50 y 10 % mayor: 32 y 7,4 %; el fluido newtoniano, 61 %; $\lambda$ 50 % mayor, 19 %; BDF2 cambiado por Euler (`order=1`, a mano): 5,1 %, orden 1,0 |
| `AtriumFSI_ale` | malla móvil de la aurícula en dispositivo (solo si se compila con Kokkos): un flujo uniforme lo sigue siendo; un movimiento afín de la pared llega exacto al interior; el Jacobi por vértice invierte una matriz por bloques | volúmenes geométricos en lugar de los del paso; un vértice fuera de lugar; el Jacobi de PETSc |
| `AtriumFSI_{membrane,wall}` | leyes de la membrana y de la pared de la aurícula, en CPU | matriz sin los términos de la tensión; presión 1 % mayor |
| `WallStressTest` | tracción y esfuerzo cortante de la sangre en la pared, exactos para una velocidad de gradiente uniforme, también al crecer la malla | el gradiente en lugar de su parte simétrica |

`atrium/device_tube.py` es el script del tubo. Con más celdas y a mano,
`device_tube.py PROGRAMA CARPETA CASO --rings 5 10` da estos errores (el paso de los casos pulsátiles baja con la malla):

| caso | velocidad | caudal | esfuerzo de pared | $\tau_{rz}$ | $\tau_{zz}$ |
|---|---|---|---|---|---|
| `newtonian`, los dos programas (`AtriumFlow` no escribe el esfuerzo de pared) | 0,28 → 0,08 % | 1,36 → 0,35 % | 10,2 → 4,9 % | | |
| `carreau_yasuda` | 0,91 → 0,18 % | 0,13 → 0,02 % | 11,1 → 5,4 % | | |
| `owens`, sangre VE | 1,2 → 0,35 % | | 11,8 → 5,9 % | 4,7 → 2,2 % | 8,7 → 3,9 % |
| `owens`, sangre TVE | 1,8 → 0,50 % | | 11,6 → 5,6 % | 7,1 → 2,8 % | 10,9 → 4,6 % |
| `oldroyd` | 0,63 → 0,23 % | | 9,7 → 4,6 % | 3,4 → 1,3 % | 5,7 → 2,1 % |
| `womersley`, Euler | 5,1 → 2,6 % | | | | |
| `womersley_bdf2` | 0,78 → 0,22 % | | | | |
| `oldroyd_womersley` | 9,2 → 4,6 % | | | | |

- El esfuerzo de pared de la tabla es el de `wall_shear=gradient`, el valor por defecto de `AtriumRheology`: la media del
  gradiente en las celdas del vértice. En un tubo queda por debajo del exacto en cerca de $h/(2R)$: 17, 10 y 5 % con 3, 5 y
  10 celdas en el radio. Con él el TAWSS sale bajo en la misma proporción.
- `wall_shear=balance` lo saca del balance de momento de esas celdas (`rheology/walltraction.inc`), con el mismo flujo. Su
  media, con 3 y 5 celdas: 2,0 → 0,7 % (newtoniano), 1,3 → 0,3 % (Carreau-Yasuda), 1,5 → 0,6 % (sangre VE y Oldroyd-B).
  En el arranque de Womersley con 5 celdas y 70 pasos, el TAWSS difiere un 0,2 % (12 % con el gradiente). Vértice a
  vértice la desviación es de un 2,6 a un 4,8 %: el error es menor, pero el campo es menos liso.
- `PTAGX_tubeCY` y `PTAGX_tubeMembrane` repiten Carreau-Yasuda con `KokkosAtriumThrombosisPETSc` y `wall_shear=balance`,
  con pared rígida y con la membrana, que aquí apenas se mueve: TAWSS al 0,3 % (11 % con el gradiente). Con la malla en
  movimiento, `AtriumFSI_ale` compara el esfuerzo con el exacto sobre una placa que avanza y acelera: coincide a
  4·10⁻¹⁴, y sin la velocidad de la malla no. Falta una pared que se deforme mucho frente a un flujo exacto.
- Los programas planos y axisimétricos de CPU proyectan el gradiente en $L^2$ y también quedan bajos, con orden 1 pero
  menos: en `ArterialLesionAxi`, con Carreau-Yasuda estacionario, 1,8, 0,9 y 0,35 % con 5, 10 y 20 celdas en el radio
  (medido a mano). `Atrium`, `ArterialLesion3D` y `CoupledLV0DCoronary3D` hacen lo mismo en 3D y no se han medido.
- Los casos estacionarios usan densidad 1, de la que el flujo exacto no depende. Con la de la sangre, el caudal de
  Carreau-Yasuda a Reynolds 8,5 difiere un 2,2 y un 1,8 % con 3 y 5 celdas, sin bajar como
  el error de la malla: los extremos fijan $p+\frac12\rho w^2$, no $p$.
- En los fluidos elásticos el gradiente de la solución exacta es el que da el propio programa en la mitad central, porque
  los extremos anulan $\tau_{rz}$ del polímero y alteran la entrada. En `oldroyd` con 5 celdas es un 1,4 % mayor que el
  impuesto; con el impuesto, la velocidad difiere un 2,0 %, y un 0,8 % en un tubo el doble de largo.

### Turek-Hron y la cavidad en mallas finas

Las corren a mano `TurekHronTest --gtest_also_run_disabled_tests --gtest_filter=*InteractionFine` (unos cinco minutos) y
`FlexibleCavityTest --gtest_also_run_disabled_tests` (unos nueve). FSI1, con Δt = 0,5 s y tres correcciones aceleradas:

| celdas del fluido | arrastre (N/m) | sustentación (N/m) | $u_x$ (mm) | $u_y$ (mm) |
|---|---|---|---|---|
| 2 784 | 14,569 | 0,7790 | 0,02440 | 0,8503 |
| 11 136 | 14,379 | 0,7674 | 0,02337 | 0,8309 |
| 44 544 | 14,324 | 0,7655 | 0,02294 | 0,8254 |
| referencia (featflow, nivel 7+0) | 14,294 | 0,7637 | 0,02270 | 0,8209 |
| otro programa, P2/P1 estacionario, 15 107 celdas | 14,285 | 0,7644 | 0,02269 | 0,8181 |

Los errores bajan con orden de 1,0 a 1,5 entre las dos mallas finas. El estado final no depende del coeficiente de Robin
(400 a 2 000 Pa s/m) ni del paso (0,2 y 0,5 s) hasta un 0,1 %.

Cavidad, séptimo periodo, Δt = 0,05 s:

| malla | máximo (m) | mínimo (m) | media (m) |
|---|---|---|---|
| 16 × 16 | 0,2567 | 0,2090 | 0,2322 |
| 32 × 32 | 0,2706 | 0,2091 | 0,2394 |
| 64 × 64 | 0,2768 | 0,2088 | 0,2424 |
| Kratos, 96 × 96, Δt = 0,025 s | 0,2839 | 0,2059 | 0,2442 |
| solids4foam, 96 × 96, Δt = 0,025 s | 0,2861 | 0,2044 | 0,2445 |
| Kratos extrapolado a malla cero | 0,2818 | 0,2051 | 0,2430 |

En 32 × 32, un paso de 0,025 s cambia el máximo un 0,04 %: lo que falta es de la malla. En una malla gruesa COPOS se
queda corto más que los otros dos: en 64 × 64 el máximo de Kratos es 0,2850 y el de solids4foam 0,2870. El mínimo no
converge en estas mallas: está un 1,5 % por encima en las tres.

La pared es P2 y la sangre P1, así que sus velocidades difieren dentro de cada arista. Antes la pared recibía solo la
velocidad de la sangre y le quedaba una carga proporcional al coeficiente de Robin; ahora recibe también esa diferencia
(`PlaneInteraction.h`). Medido en 16 × 16 con Δt = 0,1 s, cada paso iterado hasta un cambio relativo de 10⁻⁸:

| la pared recibe | α (Pa s/m) | primer máximo (m) | séptimo máximo (m) | séptimo mínimo (m) |
|---|---|---|---|---|
| la velocidad de la sangre | 5 | 0,06855 | 0,25748 | 0,21067 |
| la velocidad de la sangre | 50 | 0,07327 | 0,25727 | 0,21201 |
| además, la diferencia | 5 | 0,06781 | 0,25750 | 0,21055 |
| además, la diferencia | 50 | 0,06781 | 0,25750 | 0,21055 |

El defecto cambiaba el arranque y casi nada el régimen periódico: la tabla de arriba solo se ha movido en la cuarta
cifra, y en FSI1 la diferencia desaparece cuando la pared se para. Dar a la sangre la velocidad de la pared en su propio
espacio no lo arregla en P1: es la de la malla. La aceleración baja las iteraciones de 24 a 5,5 por paso con α = 5 y de
31 a 8 con α = 50 (primer periodo, tolerancia 10⁻⁷), y con tres correcciones ya da el resultado convergido hasta 10⁻⁵ m.

### Turek-Hron que oscila: CFD3, FSI2 y FSI3

Reynolds 200 y 100, con la entrada que crece en 2 s. El paso es el de `PlaneInteraction.h`: P2/P1
con estabilización de la divergencia y sin subescala convectiva, BDF2 en el fluido, la malla y la viga, y las dos caras
iteradas hasta un cambio relativo de 10⁻⁵ (de 4 a 5 iteraciones de media, 21 como mucho). A mano, en un núcleo de CPU:

```
TurekHronTest --gtest_also_run_disabled_tests --gtest_filter=*Shedding -degree 2 -order 2 -convection 0 -n 16 -dt 0.005 -T 10
TurekHronTest --gtest_also_run_disabled_tests --gtest_filter=*Oscillation -case 3 -degree 2 -order 2 -convection 0 \
  -n 16 -dt 0.005 -T 7 -iterations 30 -tolerance 1e-5 -alpha 1e4      (FSI2: -case 2 -dt 0.01 -T 16)
```

CFD3, viga rígida. La referencia es la tabla de Turek y Hron (2006); la frecuencia, la de la sustentación.

| elemento y tiempo | celdas | Δt (ms) | arrastre (N/m) | sustentación (N/m) | Hz | CPU (min) |
|---|---|---|---|---|---|---|
| P1/P1, Euler implícito | 2 784 | 5 | 369,4, no oscila | 10,5 | 0 | 1,8 |
| P1/P1, BDF2 | 2 784 | 5 | 369,4, no oscila | 10,5 | 0 | 2,1 |
| P2/P1, Euler implícito | 2 784 | 5 | 433,0 ± 0,01 | −91 ± 1,3 | 3,9 | 5,4 |
| P2/P1, BDF2 | 2 784 | 5 | 433,1 ± 4,6 | −14 ± 402 | 4,34 | 5,5 |
| P2/P1, BDF2 | 11 136 | 5 | 442,1 ± 3,5 | 11 ± 351 | **8,3** | 21 |
| P2/P1, BDF2 | 11 136 | 2,5 | 439,1 ± 5,7 | −13 ± 436 | 4,43 | 50 |
| P2/P1, BDF2, dos soluciones por paso (`-flow_iterations 2`) | 11 136 | 5 | 438,9 ± 5,5 | −13 ± 426 | 4,41 | 31 |
| P2/P1, BDF2, un paso de Newton (`-flow_newton`) | 11 136 | 5 | 438,9 ± 5,4 | −14 ± 424 | 4,41 | 23 |
| lo mismo | 11 136 | 10 | 438,8 ± 5,4 | −10 ± 425 | 4,34 | 12 |
| lo mismo | 2 784 | 10 | 433,3 ± 3,7 | −49 ± 344 | 4,31 | 2,8 |
| referencia | | | 439,45 ± 5,62 | −11,89 ± 437,8 | 4,396 | |

Hacen falta las dos cosas: P1/P1 estabilizado amortigua la estela con cualquier esquema de tiempo (en 11 136 celdas
tampoco oscila, ni con 0,5 ms) y también sin la subescala convectiva (359,6 y 11,3 N/m, quieto), y Euler implícito la
apaga en P2/P1. Las filas de BDF2 son del último segundo, cuando la amplitud ya no cambia: a 8 s todavía va un 10 % (malla
gruesa) por encima, así que hay que llegar a 10 u 11 s. En la malla fina, con la velocidad que convecta extrapolada, un
paso de 5 ms cae en otro ritmo, el doble. Lo causa la extrapolación, no BDF2: con otra solución en el paso o con un paso de
Newton el ritmo es el bueno, también con 10 ms. Newton en una solución es lo más barato, 12 minutos en lugar de 50, pero
su término nuevo no tiene signo y puede explotar desde un Courant de 6 (`StabilizedFlowEnergyTest`). Dos soluciones de Picard
conservan la cota de la energía. La subescala convectiva con las proyecciones extrapoladas (`-convection 1 -projections
extrapolated`) y Newton no cambia el resultado: 438,9 ± 5,4 y −14 ± 425 con 5 ms, 438,8 ± 5,4 y −10 ± 424 con 10 ms.

**P2/P1 en una malla no estructurada.** La forma antisimétrica con la velocidad extrapolada puede explotar, con la
entrada ya constante. Las mallas son de gmsh, con lado de 12 mm (3 654 celdas) u 8 mm (7 959) en el círculo y el triple a
la entrada; `-mesh archivo` las lee en formato MEDIT, con las etiquetas 1 entrada, 2 salida, 3 paredes, 4 círculo y
5 viga. BDF2 sin subescala convectiva, salvo donde se dice:

| convección | malla, estab. de la divergencia, Δt (ms) | hasta | arrastre (N/m) | sustentación (N/m) | Hz | CPU (min) |
|---|---|---|---|---|---|---|
| antisimétrica, extrapolada | 12 mm, no, 10 | 5 s | **explota** a los 2,4 s, llega a 27 000 | | | 2,1 |
| | 12 mm, no, 2,5 | 5 s | **explota** a los 2,4 s, llega a 1 950 | | | 8,8 |
| | 12 mm, sí, 10 | 5 s | **explota** a los 4,2 s, llega a 1 180 | | | 2,1 |
| | 12 mm, sí, 2,5 | 10 s | 423,6 ± 4,5 | −21 ± 371 | 4,42 | 18 |
| | 8 mm, sí, 10 | 8 s | **explota** a los 6,1 s, llega a 790 | | | 8,3 |
| convectiva, extrapolada (`-form convective`) | 12 mm, no, 10 | 10 s | 429,3 ± 4,6 | 43 ± 414 | **7,6** | 4,1 |
| antisimétrica, extrapolada, con subescala convectiva | 12 mm, sí, 10 | 5 s | 436,7 ± 9,5 | 45 ± 529 | **7,6** | 2,2 |
| antisimétrica, dos soluciones | 12 mm, sí, 10 | 10 s | 423,6 ± 4,4 | −24 ± 372 | 4,33 | 5,8 |
| | 12 mm, no, 10 | 10 s | 434,8 ± 5,2 | −11 ± 431 | 4,33 | 5,8 |
| antisimétrica, un paso de Newton | 12 mm, sí, 10 | 10 s | 423,6 ± 3,7 | −32 ± 345 | 4,36 | 5,0 |
| | 12 mm, no, 10 | 10 s | 434,7 ± 4,8 | −15 ± 418 | 4,33 | 5,0 |
| | 8 mm, sí, 10 | 8 s | 435,9 ± 5,9 | −23 ± 440 | 4,38 | 8,5 |
| lo mismo, con subescala convectiva | 12 mm, no, 10 | 10 s | 433,6 ± 4,9 | −14 ± 414 | 4,34 | 4,4 |

La velocidad de P2/P1 solo tiene divergencia nula en promedio. El término ½ρ(∇·a)u conserva la energía, pero es una fuente
de momento: donde la celda es grande para la viscosidad, una perturbación toma energía del flujo medio. Con $a$ extrapolada
la fuente va por delante de la presión que la corrige y la perturbación crece; con $a$ del paso nuevo no creció en ninguna
de estas corridas. `ExactFlowTest` repite el mecanismo en un flujo uniforme. Acortar el paso de 10 a 2,5 ms no basta (fila
sin estabilización), y la forma convectiva no explota aquí pero no tiene cota de energía y conserva el ritmo falso.

**Eso vale con un Reynolds de celda moderado**, el de estas mallas. La forma antisimétrica es inestable por sí misma, antes
de discretizar el tiempo, si la celda es demasiado grande: en el flujo uniforme los autovalores del operador, calculados
aparte en Python, crecen desde un Reynolds de celda de unos 200. Con 1000 y la velocidad del paso nuevo la perturbación se
multiplica por 3,7 mientras el flujo cruza dos veces la caja y por 280 en siete, y crece más deprisa con un paso más corto,
que disipa menos. Con la estabilización de la divergencia se apaga, también con Reynolds 5000. Con la velocidad
extrapolada y esa estabilización depende del paso: se apaga con Courant 0,25 y crece con 1.

**P2/P1 se puede recomendar** con la forma antisimétrica, la velocidad convectiva del paso nuevo y la estabilización de
la divergencia, que solo sobra si el Reynolds de celda es menor que unos 100. La velocidad del paso nuevo sale de dos
soluciones de Picard, o de una de Newton si el Courant es menor que 4. Cuando se va a extrapolar hay que añadir la
estabilización de la divergencia y la subescala convectiva, y comprobar el ritmo con la mitad del paso.

FSI, 2 784 celdas en el fluido y 96 en la viga:

| caso | $u_x$ (mm) | $u_y$ (mm) | arrastre (N/m) | sustentación (N/m) | Hz de $u_x$ y $u_y$ | CPU (min) |
|---|---|---|---|---|---|---|
| FSI3, P1/P1, BDF2, Δt 5 ms | −0,034 | −0,13, no vibra | 369 | 15 | 0 | 2,4 |
| FSI3, P2/P1, Euler implícito, 5 ms | −1,57 ± 1,49 | 1,3 ± 24,7 | 439,1 ± 16,9 | 9,1 ± 148 | 10,2 y 5,08 | 8,3 |
| FSI3, P2/P1, BDF2, 5 ms | −3,27 ± 3,08 | 1,29 ± 37,2 | 463,1 ± 27,6 | 3,4 ± 157 | 10,7 y 5,35 | 7,6 |
| lo mismo, convección del iterado (`-flow_iterations 2`) | −3,08 ± 2,92 | 1,38 ± 35,8 | 455,0 ± 29,0 | 3,4 ± 170 | 10,8 y 5,39 | 8,0 |
| lo mismo, con subescala convectiva | −2,99 ± 2,83 | 1,34 ± 35,3 | 452,9 ± 27,7 | 3,6 ± 165 | 10,7 y 5,37 | 8,6 |
| BDF2, 2,5 ms | −3,14 ± 2,97 | 1,28 ± 36,4 | 454,4 ± 32,3 | 2,9 ± 172 | 10,8 y 5,42 | 11,1 |
| lo mismo, 2,5 ms, malla de 11 136 y 384 celdas | −2,93 ± 2,76 | 1,39 ± 35,2 | 461,0 ± 26,5 | 2,7 ± 153 | 10,9 y 5,44 | 49 |
| referencia FSI3 | −2,69 ± 2,53 | 1,48 ± 34,38 | 457,3 ± 22,66 | 2,22 ± 149,78 | 10,9 y 5,3 | |
| FSI2, P2/P1, BDF2, 10 ms | −14,9 ± 13,0 | 1,4 ± 79,8 | 210,7 ± 75,5 | 1,1 ± 226 | 3,78 y 1,89 | 9,2 |
| referencia FSI2 | −14,58 ± 12,44 | 1,23 ± 80,6 | 208,83 ± 73,75 | 0,88 ± 234,2 | 3,8 y 2,0 | |

Con P1/P1 la viga queda quieta aunque el tiempo sea de orden 2. Con P2/P1 y Euler implícito vibra, pero tarda el doble en
empezar y se queda en un 72 % de la amplitud. La amplitud de FSI3 baja hacia la referencia al refinar: 37,2, 36,4 y
35,2 mm frente a 34,4. En la malla fina, la media del arrastre está a un 0,8 % de la referencia, y las amplitudes del
arrastre y la sustentación a un 17 % y un 2 %. El acoplamiento ya repite el fluido, así que tomar la convección del iterado
no cuesta nada, y con 5 ms da casi lo que la extrapolada con 2,5 ms. La subescala va con `-convection 1 -projections
extrapolated -flow_projections`. Con α = 10⁵ en lugar de 10⁴ (5 ms) el resultado es el mismo: 37,2 mm,
463,2 ± 27,6 y 3,0 ± 157 N/m. Para eso el fluido recibe la velocidad P2 de la viga; con la de la malla, que es P1, la
sustentación bajaba a ± 133 N/m con α = 10⁵. Las filas de Euler implícito, de 2,5 ms y de la convección del iterado, y la
prueba con α = 10⁵, son de antes de unir las dos versiones de la aceleración, un cambio que en la de 5 ms movió las
amplitudes menos de un 0,2 %.

`CoronaryArtery_FSI_Explicit_PETSc_Seq -coronary_time_order 2`, en el tubo de `CoronaryTubeP2P1`, sin subescala convectiva
e iterado hasta 10⁻⁷, con pasos de 2, 1, 0,5 y 0,25 ms hasta 20 ms: las diferencias del caudal entre pasos sucesivos bajan
con orden 2,3 y 2,3, y con orden 0,1 y 1,3 el esquema de fábrica. En este arranque brusco los errores de BDF2 no son
menores hasta 0,5 ms: con 1 ms, un 2,0 % del caudal frente a un 1,3 %. Con la subescala convectiva el orden es también 2,3
y 2,3, y da igual cómo tome sus proyecciones (`-coronary_convection`): en este tubo pequeño la convección pesa poco, y el
caudal cambia un 0,03 % con 2 ms. Necesita de 6 a 9 iteraciones por
paso en lugar de 16 a 22, por la aceleración.

### Arteria con aneurisma

`ctest -L aneurysm`. Los detalles y los números están en los README de `solvers/aneurysm/cpu` y `solvers/aneurysm/gpu`.
Los controles se comprobaron además con cinco errores introducidos en el programa de CPU: velocidad de la malla omitida,
viscosidad a la mitad, media presión de entrada, una salida con los datos de la otra y gradiente traspuesto en la pared.
Cada uno hace fallar al menos una prueba.

| prueba | demuestra | control que falla |
|---|---|---|
| `Aneurysm_wall_law` | $\mu_0=2(C_{10}+C_{01})$ para H, S y la arteria; la tensión de Mooney-Rivlin con C11 y de la neo-Hooke es la derivada de su energía y la tangente, la de la tensión (1e-7); la barra estirada, contra su fórmula; la tangente de la cuña y la de la carga de presión, contra diferencias finitas; una tira a flexión se acerca a la placa | C11 por 0,9; un bloque de la tangente quitado; la tira estabilizada a través del espesor |
| `Aneurysm_shell_wall` | inflado exacto de una esfera y de un tubo, tangente de la pared entera, soportes, energía de la pared que vibra sola, y el término de Robin | los de cada caso |
| `Aneurysm_preload` | el estado descargado de H y de S recupera la luz observada; al leerlo la pared está en reposo; un estado se acepta por los dos objetivos del protocolo (0,01 D y 1 % del volumen del saco) aunque la búsqueda acabe por encima de su tolerancia; una corrección cuya forma la pared no sostiene se reduce a la mitad; ley, energía y orden del windkessel | cargar la forma observada, que es aplicar la presión dos veces, se aleja más de 0,01 D; el estado de S se rechaza con una pared H; sin correcciones no se cumple la distancia y el informe lo dice; sin reducir la corrección la búsqueda se detiene |
| `Aneurysm_wall_shear` | el esfuerzo cortante de pared $(I-nn^T)\,(2\mu D(u)+G(c-I))\,n$ de una pared plana es exacto para cualquier gradiente y tensión elástica (3e-16), y el de un tubo con el gradiente de una parábola se acerca con las caras (2,8 % con 16, 1,1 % con 32); su fuerza es la caída de presión por la sección; TAWSS, OSI, RRT y ECAP de un vector constante, de un seno (OSI 1/2, TAWSS $2A/\pi$) y de series al azar dentro de sus cotas; sumas de la reología de una celda y medias por región; con caras de áreas distintas (1, 5 y 10), los vértices y las medias de cada región pesan con el área; con pasos de tiempo, celdas y regiones distintos, cada columna de una fila de `beats_` es la suya: medias en el tiempo, máximos, mínimo, área de esfuerzo bajo y parte elástica; mediana y percentil 90 de RRT y ECAP sobre el área del saco, exactos | la normal del otro lado (2); la tracción sin proyectar (0,91); el doble de viscosidad; la parte elástica omitida (0,97); el seno rectificado (OSI 0); la media simple de las caras; la otra región; la media sin los pasos de tiempo; la mediana de los vértices sin su área |
| `AneurysmFSI_rest`, `AneurysmDevice_rest` | con todas las presiones en la de referencia nada se mueve, y en CPU nada cizalla: esfuerzo de pared, TAWSS, velocidad de cizalla y tensión elástica nulos | sangre que parte con presión nula |
| `AneurysmFSI_motion`, `AneurysmDevice_translation` | arteria, malla y sangre se mueven juntas: traslación exacta y, en CPU, giro con la presión $\rho\Omega^2r^2/2$ | sin la velocidad de la malla |
| `AneurysmFSI_energy`, `AneurysmDevice_energy_{N,CY,VE}` | cada término del balance se calcula aparte; la sangre cierra hasta el redondeo; la entrada es la del ventrículo y cada salida, la de su windkessel | cada término quitado o con el signo contrario; la otra salida; media presión |
| `AneurysmFSI_coupling`, `AneurysmDevice_robin` | la diferencia de velocidad en la pared cae con las pasadas; θ y Robin-Robin dan lo mismo; el término de Robin es el del otro lado | una sola pasada; el signo de λ |
| `AneurysmFSI_wave`, `AneurysmDevice_wave` | compliancia e inertancia de la onda en un tubo elástico; velocidad que crece con la raíz de la rigidez | pared diez veces más rígida |
| `AneurysmFSI_tube` | Poiseuille y el windkessel aparte; la fuerza del esfuerzo cortante de la pared es $1-h/D$ de la caída de presión por la sección, que es lo que da la cuerda de la celda de la pared (0,799 contra 0,801; cota 0,06), y su módulo $4\mu Q/(\pi R^3)$; la velocidad de cizalla media, dos tercios de la de la pared | media viscosidad; la normal del otro lado; elementos equivocados; la velocidad de cizalla sin el 2 de $\sqrt{2D:D}$ |
| `AneurysmFSI_{elastic,owens,limit}`, `AneurysmDevice_elastic` | conformación exacta en cizalla y en un tubo, también en la pared; límite newtoniano; transporte relativo a la malla; en CPU, el esfuerzo de pared de N, CY y VE equilibra la caída de presión, la fuerza es $1-h/D$ de la de la presión (cota 0,06), la parte elástica es $\eta_p/\eta$, la energía elástica $\eta_p\lambda\dot\gamma^2$ con la velocidad de cizalla de la propia corrida (0,88 en la sangre y 0,97 en la pared; cotas 0,15 y 0,1), el número de Weissenberg es $\lambda\dot\gamma$ de la corrida (1e-12) y la viscosidad de CY queda entre sus mesetas, mayor en el eje | transporte con $u$; la otra derivada; el doble del tiempo de relajación; el esfuerzo sin la tensión elástica; el de CY con la viscosidad newtoniana; el doble y la mitad de la energía |
| `AneurysmFSI_laws`, `AneurysmDevice_preload` | las tres reologías parten del mismo estado del saco; una búsqueda de dos correcciones cumple los objetivos y la corrida arranca; en CPU, el esfuerzo de la pared, la velocidad de cizalla y la energía elástica que se escriben son los de la velocidad y la tensión del final del paso, dígito a dígito, con N, CY y VE | otra presión de referencia; sin correcciones la corrida se detiene y no escribe el estado; con la velocidad del principio del paso el esfuerzo queda a 0,06-0,11 de su máximo |
| `Aneurysm_case_scripts` | `run_cases.sh` y `summarise_cases.py` con programas que solo escriben los archivos de una corrida: un caso repetido no deja archivos de su corrida anterior; el script avisa de que el programa del dispositivo no escribe el esfuerzo de la pared y se detiene si se le pide; `BEATS` da latidos enteros (2550, 639 y 3189 pasos con 1, 4 y 0,8 ms); el resumen toma la última ventana completa de un latido, dice si no acaba con la corrida, saca las medianas del archivo o de los índices y no escribe `nan` en una fila de ceros | los archivos de otro caso siguen; el programa de CPU acepta la opción; ventanas de 100 pasos quedan fuera; la mediana de los vértices sin su área |
| `AneurysmPrograms_{N,CY,VE}` | los programas de CPU y de dispositivo se acercan en proporción al paso de tiempo | el otro saco |

## Sólido

| prueba | demuestra | control que falla |
|---|---|---|
| `IncompressibleSolidTest` | el paso de `Copos/Solid/IncompressibleSolid.h` con una deformación grande exacta que conserva el volumen: P2/P1 y P3/P2 tienen orden K + 1 en $u$, K en $\nabla u$ y en $p$; P1/P1 con $\tau$, 2, 1 y al menos 1. La tangente, con presión seguidora y en P2 y P3, es la derivada del residuo (1e-10). La ley de Guccione es la derivada de su energía | P2/P1 con el $\tau$ de P1/P1: orden 1,9 en lugar de 3; P1/P1 sin $\tau$: error de la presión 18 000 veces mayor; tangente de otro estado; otra fibra |
| `SolidBenchmarkTest` | membrana de Cook compresible, 14,736 mm (publicado: 14,74), y casi incompresible; problemas 1 y 2 de Land et al. (2015): viga, 4,141 mm (pulse: 4,155), y vértice del elipsoide, −26,34 y −28,09 mm (pulse: −26,54 y −28,19) | P1 sin presión se bloquea: 3,87 en lugar de 6,92 en la membrana y 1,18 mm en la viga |
| `GeneralizedAlphaTest` | alfa generalizado (`Copos/Coronary/GeneralizedAlpha.h`): orden 2 para cualquier radio, también en un bloque incompresible con desplazamientos del 28 %; ningún autovalor mayor que uno para pasos de cualquier tamaño, y el de las vibraciones rápidas es el radio pedido; la energía de una pared lineal que parte de una velocidad no crece; con radio 0,5 la energía de un bloque suelto no crece en 200 pasos | Newmark 0,6: orden 1, y pierde el 30 % de la energía en lugar del 1,2 %; la que parte estirada gana energía; Newmark con β = 0,15: la energía se multiplica por 83 en siete pasos |

Los estudios finos se corren a mano (`--gtest_also_run_disabled_tests --gtest_filter='*DISABLED*'`). Todos los tiempos
son de un núcleo de CPU, con ensamblaje y MUMPS, en una máquina compartida.

Solución exacta en el cuadrado, error en $L^2$ con las mallas más finas:

| elemento | celdas por lado | orden de $u$ | $\nabla u$ | $p$ | error de $u$ | error de $p$ |
|---|---|---|---|---|---|---|
| P1/P1 | 128 | 2,00 | 1,00 | 1,95 | 1,0·10⁻⁵ | 6,1·10⁻⁴ |
| P2/P1 | 64 | 3,00 | 2,00 | 2,00 | 1,0·10⁻⁷ | 2,0·10⁻⁴ |
| P3/P2 | 32 | 3,94 | 2,96 | 2,96 | 1,1·10⁻⁸ | 1,7·10⁻⁵ |

Membrana de Cook, desplazamiento vertical de la esquina superior con carga 100, E = 240,565 y ν = 0,4999. El límite
lineal, con una carga 10 000 veces menor, llega a 8,066 con P2/P1 y 64 celdas por lado, y sigue subiendo.
Para la carga entera no se encontró una tabla que se pudiera leer: el valor, 6,93, es aquel al que se acercan P1/P1,
P2/P1 y P3/P2. Un programa aparte de P2/P1, escrito con numpy desde la energía, da las mismas cifras con 8, 16 y 32 celdas.

| celdas por lado | P1 sin presión | P1/P1 | P2/P1 | P2/P1 con ν = 1/2 | P3/P2 |
|---|---|---|---|---|---|
| 8 | 3,593 | 6,764 | 6,882 | 6,881 | 6,906 |
| 16 | 3,869 | 6,858 (0,2 s) | 6,911 (0,5 s) | 6,910 | 6,920 (1,1 s) |
| 32 | 4,382 | 6,898 | 6,923 | 6,922 | 6,928 (8,8 s) |
| 64 | 5,190 | 6,917 | 6,929 (9,4 s) | 6,928 | — |
| 128 | 6,015 | 6,926 (16 s) | — | — | — |

Viga de Land, altura del extremo con n celdas en el espesor (pulse: 4,155 mm con 30 × 3 × 3):

| elemento | n | celdas | incógnitas | altura (mm) | tiempo (s) |
|---|---|---|---|---|---|
| P2/P1 | 1 | 60 | 611 | 4,068 | 1 |
| P2/P1 | 2 | 480 | 3 264 | 4,141 | 2,7 |
| P2/P1 | 4 | 3 840 | 20 708 | 4,159 | 31 |
| P1/P1 | 4 | 3 840 | 4 100 | 3,782 | 4,1 |
| P1/P1 | 8 | 30 720 | 26 244 | 4,059 | 48 |
| P1/P1 | 12 | 103 680 | 81 796 | 4,119 | 192 |
| P1 sin presión | 6 | 12 960 | 8 967 | 1,785 | 9 |

Elipsoide de Land, un cuarto, altura del vértice por dentro y por fuera (pulse: −26,54 y −28,19 mm):

| elemento | anillos × capas | celdas | incógnitas | alturas (mm) | tiempo (s) |
|---|---|---|---|---|---|
| P2/P1 con penalización de 50 kPa | 8 × 1 | 192 | 1 467 | −26,34 / −28,09 | 2,6 |
| | 12 × 2 | 864 | 5 148 | −26,50 / −28,21 | 12 |
| | 16 × 2 | 1 536 | 8 874 | −26,55 / −28,24 | 26 |
| P1/P1 | 16 × 2 | 1 536 | 1 836 | −26,39 / −28,08 | 3 |
| | 24 × 4 | 6 912 | 6 500 | −26,53 / −28,22 | 15 |
| P2/P1 sin penalización | 12 × 2 | 864 | 5 148 | no converge | — |
| | 16 × 2 | 1 536 | 8 874 | −26,67 / −28,38, con la carga en pasos menores | 79 |
| P1 sin presión, 1 MPa | 8 × 1 | 192 | 270 | −19,56 / −22,15 | 0,4 |

- Aquí **P1/P1 cuesta menos que P2/P1 al mismo error**, porque el elipsoide se estira más que se dobla. En la viga es
  al revés: P2/P1 con una celda en el espesor da en 1 s el error (2 %) que P1/P1 da en 48 s con ocho.
- P2/P1 solo conserva el volumen en promedio y la ley de Guccione no se opone a que un punto lo pierda. Sin la
  penalización de `Copos/Solid/Penalized.h`, que se anula si J = 1, algunas celdas se pliegan y Newton se detiene.

Energía de un bloque de 1 × 1, P2/P1, que se suelta con una velocidad y no recibe trabajo, sobre la inicial. Con
desplazamientos grandes **solo está medida**. Para una pared lineal, Chung y Hulbert acotan los autovalores, no la
energía: con un radio menor que uno, una vibración rápida que parte estirada gana energía en los primeros pasos (con 0,5,
hasta (ωΔt/16)² veces la inicial) y luego decae. Si parte de una velocidad no la gana. `GeneralizedAlphaTest` mide ambas.

| método | velocidad 0,4, Δt = 0,1, 1000 pasos: máxima / final | velocidad 1, Δt = 0,1, 1000 pasos |
|---|---|---|
| radio 0 | 0,989 / 0,717 | 0,989 / 0,497 |
| radio 0,5 | 0,998 / 0,961 | 1,005 / 0,720 |
| radio 0,8 | 1,000 / 0,996 | se detiene en 47 pasos |
| radio 1 | 9,95, se detiene en 211 pasos | se detiene en 47 pasos |
| Newmark 0,5, el de `CoronarySolid` | 2,89, se detiene en 164 pasos (P1/P1: 17,4, en 283) | se detiene en 46 pasos |
| Newmark 0,6, el de `CoronaryArterySolid_PETSc_MPI` | 0,996 / 0,199 | 0,996 / 0,163 |

- Un método que no disipa nada, como el de `CoronarySolid`, no sirve para movimientos grandes de un sólido
  incompresible: Newton deja de converger, casi siempre después de ganar energía. Conservar el volumen es una vibración de
  frecuencia infinita, y ahí el autovalor −1 es doble: los errores se suman. El paso en que se detiene depende de Newton.
  Un radio de 0,5 es el que aguantó todos los casos y quita menos.
- En `CoronarySolid`, con un tubo pequeño y pasos de 1 ms, la aceleración de fábrica cambia de signo en cada paso
  (correlación −0,97 entre un paso y el siguiente): es ruido. Con `-coronary_spectral_radius 0.5` es suave (0,87).
- La aceleración del método solo tiene orden 1 si el radio es menor que uno. El desplazamiento y la velocidad, 2.
- La búsqueda a lo largo del paso que PETSc usa de fábrica corta los pasos de Newton a la vigésima parte en estos problemas:
  la viga pasa de 25 a 144 iteraciones. Las pruebas usan pasos enteros.

## Fluidos viscoelásticos

| prueba | demuestra | control que falla |
|---|---|---|
| `LogConformationTest` | derivadas puntuales de $e^\psi$ frente a diferencias en 60 dígitos | diferencias en doble precisión; una derivada que no es un número |
| `PlanarLogConformationTest` | matrices de Newton de los solvers planos y axisimétrico = derivada del residuo; advección y divergencia por valor | derivada de $e^\psi$ congelada |
| `ArteryJacobian{,Exp,Psi,Owens}` | la matriz de Newton del propio `ArterialLesion3D` = derivada del residuo, en cada formulación | sin la segunda derivada de $e^\psi$ |
| `ArteryWallShearTest` | `TAWSS` de `ArterialLesion3D` con dos procesos = con uno, en cada vértice de cada proceso | la segunda ejecución con otro número de Reynolds |
| `ViscoelasticChannelTest` | órdenes del canal estacionario | entrada con el esfuerzo relajado |
| `ViscoelasticPressureTest` | la presión de un canal pulsátil baja con orden 1 con pasos menores que $\tau_1$ | $\tau_p$ sin inercia: orden −1,2 |
| `Viscoelastic{Low,High}WeissenbergTest` | solución manufacturada transitoria con vórtices y conformación positiva por construcción, Wi = 0,1 (β = 0,5) y 100 (β = 0,9): el error de $u$ baja con orden 1,9 a 2,1 y los de $\nabla u$, $p$, $\sigma$ y $\psi$ con 1,0 a 1,8, con h/2 y Δt/4. Las fuentes coinciden con diferencias finitas de las ecuaciones | fuente sin los términos convectivos superiores: ningún error baja (órdenes de −0,4 a 0,2) |
| `ViscoelasticOrder{2,3}Test` | BDF2 y BDF3 con P2/P1 y Wi = 10: los errores del tiempo de $u$, $\nabla u$, $p$, $\sigma$ y $\psi$ bajan con orden 2 y 3, con las proyecciones extrapoladas | BDF3 y solo se extrapola la de $\varepsilon(u)$: orden 1 |
| `ViscoelasticTaylorHoodTest` | P2/P1 con ψ de grado 2, BDF2 y Wi = 10, de 4 a 8 celdas y Δt/2: orden 3 en $u$ y 2 en los demás | ψ de grado 1: órdenes de 0,7 a 1,2 en $u$, $\nabla u$, $p$ y $\sigma$ |
| `ViscoelasticKolmogorovTest` | el flujo de Kolmogorov, periódico y en 2 procesos, llega desde el reposo a su solución laminar: distancia menor que el 4 % | un paso de tiempo, sin polímero estirado: 88 % |
| `AxisymmetricWomersley*` | `ArterialLesionAxi` da el flujo pulsátil exacto de un tubo newtoniano; con BDF2 la mitad del paso baja el error de 1,6 % a 0,7 %. No llega a dividirlo entre 4, porque las proyecciones del paso anterior dejan un error de orden 1 que baja con la malla | BDF1: de 3,1 % a 1,8 % |
| `AxisymmetricOldroyd*` | lo mismo con un fluido de Oldroyd-B, con la mitad de la viscosidad en el polímero y λ = 0,3 períodos: de 11,5 % a 4,7 % con 8 celdas en el radio | la solución newtoniana: de 12,5 % a 7,9 % |
| `ArteryTube{Steady,Pulsatile}`, `ArteryTubeControl` | `ArterialLesion3D` da los dos flujos exactos de un fluido de Oldroyd-B en un tubo con Wi = 1, y no solo la velocidad: Poiseuille, con el esfuerzo normal $2\eta_p\lambda\dot\gamma^2$, y el pulsátil con De = 0,3. De 2 a 3 anillos de celdas el error baja, en el estacionario, de 13,9 a 6,6 % en $u$, de 16,8 a 5,2 % en el esfuerzo cortante, de 12,7 a 6,7 % en el normal y de 6,2 a 2,2 % en la caída de presión; en el pulsátil, de 18,8 a 9,4, de 20,1 a 7,9, de 10,1 a 4,7 y de 4,1 a 2,0 % | en cada corrida, otro fluido: λ un 50 % mayor (49 y 53 % en el esfuerzo normal) y el newtoniano de la misma viscosidad (101 % en el normal, 37 % en el cortante). Aparte, el polímero relajado en la entrada, el valor por defecto, y al empezar: 46 %, y 43 % después de cuatro ciclos |
| `PlaneWomersley*` | `ArterialLesion2D` con BDF2 da el flujo pulsátil exacto de un canal con el mismo fluido, lejos de los extremos: de 12,8 % a 4,2 % con la mitad del paso. El orden 1 daría lo mismo en esta malla | la solución newtoniana: de 14,3 % a 7,0 % |
| `AxisymmetricWallViscosity*` | con Carreau–Yasuda y BDF2, el esfuerzo de pared que escribe `ArterialLesionAxi` es η(g) g con la velocidad del propio paso (al 5 %, por la malla), y una presión de salida de 10 kPa no mueve la sangre | la viscosidad de 2uⁿ⁺¹ − uⁿ, la velocidad que advecta el paso siguiente: entre 0,50 y 1,36 veces |
| `PlaneAtrium*Channel` | los tres solvers viscoelásticos planos dan el esfuerzo exacto de un canal desarrollado, con error que baja a la mitad al refinar (del 10 a 16 % al 5 a 7 %); la salida, también por las venas, no crea esfuerzo | λ exacto de 0,04 s en lugar de 0,06. El límite de la salida no tiene control en CTest: con ψ = 0 impuesto donde el fluido sale, el esfuerzo es 2,7 veces el de la pared (medido a mano) |
| `ConfinedCylinder*` | `ArterialLesion2D` da el arrastre publicado de un cilindro en un canal, a la mitad de su ancho, con un fluido de Oldroyd-B en flujo lento: al 0,7 % para Wi = 0,5 con 8 celdas en el semiancho | fluido sPTT con ε = 0,1, el valor de fábrica: 8,4 % menos |
| `planar_contraction.py` (a mano) | la misma lesión plana con la contracción 4:1: el vórtice de la esquina mide 1,5 semianchos del canal angosto sin elasticidad y se acorta con ella | 4 celdas en lugar de 8: el vórtice crece, de 1,61 a 1,73 con De = 2 |

### Cilindro confinado y contracción 4:1

Los dos usan el programa de fábrica con otra malla, Reynolds 0,01 y `-al_ptt_epsilon 0`. El arrastre se calcula con la forma
débil sobre los campos de salida. $N$ es el número de celdas en el semiancho del canal, y en la contracción en 0,4 anchos.

| Wi = λU/R | arrastre publicado | $N$ = 8 | $N$ = 16 | $N$ = 32 |
|---|---|---|---|---|
| 0,1 | 130,36 | 131,32 (0,73 %) | 130,60 (0,18 %) | — |
| 0,3 | 123,19 | 124,11 (0,75 %) | 123,41 (0,18 %) | — |
| 0,5 | 118,83 | 119,72 (0,75 %) | 119,03 (0,17 %) | — |
| 0,7 | 117,32 | 118,06 (0,63 %) | 117,47 (0,13 %) | 117,35 (0,03 %) |

El error baja con orden 2. Un cálculo aparte con otro método (P2/P1, esfuerzo discontinuo sin logaritmos y Newton hasta el
estado estacionario) da los cuatro valores publicados al 0,02 %.

Desde Wi = 1 el flujo sigue llegando a un estado casi estacionario, hasta Wi = 3 con $N$ = 16, pero el arrastre depende
de la malla: 118,1 y 118,3 con Wi = 1, 120,2 y 123,6 con 1,5, y 122,0 y 130,3 con 2. Con $N$ = 8 y Wi de 3, 5 y 10 no se detiene ni llega a un estado estacionario.

El vórtice de la contracción se mide en semianchos $H_2$ del canal angosto, con De = λU₂/H₂. El valor sin elasticidad, 1,500, se
calculó aparte con elementos P2/P1. No se pudieron leer las tablas de Alves, Oliveira y Pinho (2003) para De > 0: solo se
comprueba que el vórtice se acorta. Con De = 0,5 el cálculo aparte da 1,452, y el programa 1,436 con $N$ = 8 y 1,480 con
$N$ = 16.

| De | $N$ = 8 | $N$ = 16 | $N$ = 24 |
|---|---|---|---|
| 0 | 1,469 | 1,510 | — |
| 1 | 1,401 | 1,432 | 1,411 |
| 2 | 1,338 | 1,253 | — |
| 3 | 1,303 | 1,084 | 1,034 |

- **El límite está entre De = 2 y 3 si la corrida es larga.** La tabla es de 30 tiempos de relajación. Con $N$ = 8, De = 1 y 2
  siguen estacionarios a los 160, pero De = 3 se queda en 1,31 hasta los 70, pierde la simetría junto al labio y Newton
  falla; con De = 4 pasa a los 60. Con $N$ = 16, De = 3 sigue estacionario a los 60 (1,082), y con De = 4 Newton falla en 3 de
  los primeros 40 pasos. Un paso cuatro veces menor no lo evita (De = 6). El programa solo avisa
  (`iterations end with`) y termina con código 0, así que el script cuenta esos pasos y falla.
- **La salida acelera el fluido.** Impone la tracción total, también la del polímero: con De = 3 la velocidad del eje en la
  salida es 2,7 veces la desarrollada. El efecto se limita a unos dos semianchos. En el cilindro con Wi = 0,7 es del 7 %.

```sh
cd copos/benchmarks/arteries
python3 confined_cylinder.py PROGRAMA CARPETA --weissenberg 0.1 0.3 0.5 0.7 --cells 8 16   # unos 8 min
python3 planar_contraction.py PROGRAMA CARPETA --cells 8                                  # unos 2 min
```

La solución manufacturada en mallas más finas, de 16 a 32 celdas en el canal con T = 1
(`test_viscoelastic_implicit -vt_study manufactured -vt_n0 4 -vt_levels 4 -vt_dt0 0.5`, unos 100 s por fila):

| Wi | β | orden de $u$ | $\nabla u$ | $p$ | $\sigma$ | $\psi$ |
|---|---|---|---|---|---|---|
| 0,1 | 0,5 | 2,01 | 1,01 | 1,75 | 1,84 | 1,83 |
| 1 | 0,5 | 2,00 | 1,02 | 1,76 | 1,84 | 1,87 |
| 10 | 0,5 | 1,98 | 1,03 | 1,87 | 1,91 | 2,03 |
| 30 | 0,5 | 1,03 | 1,00 | 1,62 | 1,55 | 1,55 |
| 100 | 0,9 | 1,52 | 1,01 | 1,73 | 1,59 | 1,55 |

De 24 a 48 celdas (`-vt_n0 12 -vt_levels 3 -vt_dt0 0.0555555555555555555`, de 6 a 10 minutos por fila):

| Wi | β | orden de $u$ | $\nabla u$ | $p$ | $\sigma$ | $\psi$ |
|---|---|---|---|---|---|---|
| 10 | 0,5 | 2,03 | 1,02 | 1,81 | 1,84 | 1,91 |
| 30 | 0,5 | 1,03 | 0,94 | 0,94 | 0,97 | 0,31 |
| 100 | 0,9 | 2,17 | 1,02 | 1,66 | 1,57 | 1,09 |

- Con Wi = 30 y β = 0,5 el orden se pierde con el tiempo: el error de $\psi$ con 32 y 48 celdas es 0,0084 y 0,0037 en
  t = 0,25, pero 0,016 y 0,018 en t = 1. No se sabe la causa, y no se puede decir que converja en t = 1.
- Con Wi = 100 y β = 0,5 no converge en estas mallas: el error de $u$ en t = 1 es 0,09, 0,15 y 0,40 con 8, 16 y 32
  celdas. El flujo exacto es inestable: las ecuaciones linealizadas, con otro método, tienen un modo que crece a razón
  de 12,2 por unidad de tiempo, frente a 3,1 con Wi = 30.
- Lo que la prueba de CTest **no** ve: un error del 10 % en λ o en ∂ψ/∂t del esquema pasa en los dos casos, porque los
  errores en esas mallas son del 5 al 56 % en $p$, $\sigma$ y $\psi$. Con un 10 % menos en el término que acopla $\psi$
  con la velocidad nueva fallan los dos.
- En una malla fija el error de la presión crece cuando Δt baja de $\tau_1$, porque $\tau_p$ tiende a cero con Δt: con
  Wi = 0,1 y 8 celdas, de 0,52 (Δt = 1/10) a 1,33 (Δt = 1/320). El de $u$ casi no cambia (0,056 y 0,057). Con $\tau_p$
  sin inercia el error se queda en 0,59 (Δt = 1/160), pero entonces falla `ViscoelasticPressureTest`.

### Orden dos y tres, y P2/P1

`test_viscoelastic_implicit` toma con `-vt_time_order 1|2|3`, `-vt_velocity_degree 1|2` y `-vt_stress_degree 1|2` órdenes
que los solvers de la aurícula y las arterias no tienen por defecto. Errores del tiempo en t = 1 frente a una referencia de
la misma malla con Δt = 1/320, P2/P1/P1, 4 celdas, sin la subescala convectiva (`-vt_vms_scale 0`), con
`-vt_warm_up 1`; orden entre Δt = 1/40 y 1/80 y error con Δt = 1/80. Con esa referencia un método de orden 1, 2 y 3
da 1,22, 2,07 y 3,02.

| Wi | β | esquema | orden de $u$ | $p$ | $\sigma$ | $\psi$ | error de $u$ | de $p$ | de $\sigma$ |
|---|---|---|---|---|---|---|---|---|---|
| 0,1 | 0,5 | BDF1 | 1,23 | 1,22 | 1,23 | 1,23 | 2,9·10⁻⁴ | 3,5·10⁻³ | 2,5·10⁻³ |
| | | BDF2, extrapoladas | 2,06 | 2,06 | 2,05 | 2,05 | 5,7·10⁻⁶ | 3,4·10⁻⁵ | 4,3·10⁻⁵ |
| | | BDF3, extrapoladas | 3,05 | 3,04 | 3,05 | 3,05 | 5,7·10⁻⁸ | 5,0·10⁻⁷ | 5,0·10⁻⁷ |
| 1 | 0,5 | BDF1 | 1,23 | 1,22 | 1,22 | 1,22 | 4,0·10⁻⁴ | 3,2·10⁻³ | 1,7·10⁻³ |
| | | BDF2, extrapoladas | 2,05 | 2,06 | 2,06 | 2,06 | 7,5·10⁻⁶ | 3,4·10⁻⁵ | 3,0·10⁻⁵ |
| | | BDF3, extrapoladas | 3,05 | 3,03 | 3,05 | 3,04 | 9,3·10⁻⁸ | 4,0·10⁻⁷ | 4,2·10⁻⁷ |
| 10 | 0,5 | BDF1 | 1,28 | 1,18 | 1,23 | 1,22 | 4,3·10⁻⁴ | 1,1·10⁻² | 4,3·10⁻³ |
| | | BDF2, solo la de $\varepsilon(u)$ | 1,19 | 1,20 | 1,25 | 1,26 | 3,6·10⁻⁴ | 6,9·10⁻³ | 2,8·10⁻³ |
| | | BDF2, extrapoladas | 2,10 | 2,10 | 2,10 | 2,10 | 1,8·10⁻⁵ | 5,3·10⁻⁴ | 1,8·10⁻⁴ |
| | | BDF2, por iteración | 2,05 | 2,05 | 2,09 | 2,08 | 8,4·10⁻⁶ | 5,4·10⁻⁵ | 1,9·10⁻⁵ |
| | | BDF3, extrapoladas | 3,04 | 3,01 | 3,02 | 3,06 | 4,3·10⁻⁷ | 1,3·10⁻⁵ | 4,5·10⁻⁶ |
| | | BDF3, por iteración | 3,09 | 3,01 | 3,04 | 3,04 | 2,5·10⁻⁷ | 2,7·10⁻⁶ | 1,2·10⁻⁶ |
| 100 | 0,9 | BDF1 | 1,16 | 1,05 | 1,12 | 1,20 | 6,1·10⁻⁴ | 2,2·10⁻² | 8,8·10⁻³ |
| | | BDF2, extrapoladas | 2,08 | 2,08 | 2,07 | 2,08 | 2,6·10⁻⁵ | 9,3·10⁻⁴ | 3,4·10⁻⁴ |
| | | BDF3, extrapoladas | 3,01 | 2,98 | 3,02 | 3,03 | 6,3·10⁻⁷ | 1,9·10⁻⁵ | 9,8·10⁻⁶ |

- **Lo que limita el orden son las proyecciones** de las subescalas: con las del paso anterior todos los esquemas son de
  orden 1. Extrapolarlas no cuesta nada pero puede crear energía; proyectar de nuevo en cada iteración de Newton da un
  error de 4 a 10 veces menor, solo disipa, y multiplica por 2 a 3 los sistemas lineales.
- **A igual coste**, Wi = 10: para un error de $p$ de un 1 %, BDF1 tarda 1,3 s y BDF2 0,3 s; en esos 0,3 s BDF3 da un
  0,08 %. BDF2 por iteración da un 0,09 % en 1,1 s (tiempo de un núcleo de CPU, sin contar la referencia).
- **P1/P1 no pasa de orden 1** en un flujo con vórtices: su subescala de $\nabla p$ lleva $\tau_p$, que depende de Δt. Con
  Wi = 1, 4 celdas y Δt = 1/80 el error de $p$ es 0,58 con BDF1, BDF2 y BDF3. Con $\tau_p$ sin inercia baja a 0,009, con
  orden 1,3; con la proyección de $\nabla p$ extrapolada el flujo explota. P2/P1 no tiene esa subescala, y con ella
  desaparece también el error de la presión que crece cuando Δt baja.
- La subescala dinámica de la convección deja, con P2/P1, 4 celdas y Δt = 1/80, una parte de orden 1 de 2,2·10⁻⁵ en $u$ y
  1,4·10⁻⁴ en $p$: es una sola por celda y la convección no es constante en ella. El error de esa malla es mil veces
  mayor.

Errores en el espacio, solución manufacturada en t = 1, Δt = 0,1, 0,025 y 0,00625 con 4, 8 y 16 celdas, y tiempo de un
núcleo de CPU (P1 con BDF1; P2 con BDF2 y las proyecciones extrapoladas):

| Wi | β | elementos de $u/p/\psi$ | celdas | tiempo | $u$ | $\nabla u$ | $p$ | $\sigma$ | $\psi$ | órdenes de 8 a 16 celdas |
|---|---|---|---|---|---|---|---|---|---|---|
| 0,1 | 0,5 | P1/P1/P1 | 16 | 20 s | 0,0147 | 0,115 | 0,213 | 0,154 | 0,155 | 1,93, 1,01, 1,69, 1,78, 1,78 |
| | | P2/P1/P1 | 8 | 2 s | 0,0026 | 0,031 | 0,034 | 0,030 | 0,030 | 3,13, 1,98, 2,85, 2,47, 2,47 |
| | | P2/P1/P2 | 8 | 5 s | 0,0025 | 0,031 | 0,032 | 0,074 | 0,075 | 3,07, 1,97, 2,81, 2,07, 2,06 |
| 1 | 0,5 | P1/P1/P1 | 16 | 24 s | 0,0182 | 0,116 | 0,208 | 0,061 | 0,061 | 1,86, 1,03, 1,71, 1,78, 1,82 |
| | | P2/P1/P1 | 8 | 2,5 s | 0,0031 | 0,032 | 0,054 | 0,082 | 0,076 | 2,44, 1,96, 2,01, 1,88, 2,01 |
| | | P2/P1/P2 | 8 | 5 s | 0,0027 | 0,031 | 0,031 | 0,021 | 0,022 | 3,12, 1,96, 2,76, 2,07, 1,97 |
| 10 | 0,5 | P1/P1/P1 | 16 | 22 s | 0,0164 | 0,117 | 0,265 | 0,076 | 0,044 | 2,01, 1,07, 1,66, 1,73, 2,03 |
| | | P2/P1/P1 | 8 | 2,4 s | 0,0333 | 0,070 | 0,546 | 0,190 | 0,104 | 2,35, 1,88, 1,60, 1,72, 1,95 |
| | | P2/P1/P2 | 8 | 4 s | 0,0030 | 0,032 | 0,038 | 0,019 | 0,013 | 3,13, 1,99, 2,72, 1,90, 2,12 |
| 100 | 0,9 | P1/P1/P1 | 16 | 24 s | 0,0174 | 0,117 | 0,464 | 0,096 | 0,048 | 2,09, 1,13, 1,60, 1,96, 1,95 |
| | | P2/P1/P1 | 8 | 2,5 s | 0,0381 | 0,083 | 1,16 | 0,288 | 0,107 | 2,90, 2,13, 2,07, 1,96, 1,60 |
| | | P2/P1/P2 | 8 | 4 s | 0,0037 | 0,033 | 0,111 | 0,037 | 0,016 | 3,30, 2,03, 3,09, 2,19, 2,07 |

Con Wi ≥ 1, P2/P1/P2 en 8 celdas da errores de 2,6 a 7 veces menores que P1/P1/P1 en 16 y tarda unas 5 veces menos. A Wi
alto ψ tiene que ser de grado 2: con grado 1 el esfuerzo no representa $\nabla u$ y el error de todos los campos se
multiplica por 2 a 14. Con Wi = 0,1 es al revés: ψ de grado 2 da el mismo flujo y un error del esfuerzo 2,5 veces mayor
que ψ de grado 1.

### El orden dos en los programas

`ArterialLesion2D` tiene `-al_time_order` de 1 a 3, como `ArterialLesionAxi`; con 1, el valor por defecto, los resultados
no cambian en ningún bit. Error de la velocidad en la sección central del canal de `PlaneWomersleyTest`, en el segundo
ciclo (Oldroyd-B, De = 0,3):

| celdas (largo × alto) | pasos por ciclo | BDF1 | BDF2 | BDF3 |
|---|---|---|---|---|
| 36 × 32 | 16 | 2,8 % | 1,5 % | 1,3 % |
| 36 × 32 | 32 | 1,5 % | 0,6 % | 0,6 % |
| 9 × 16 | 16 | 4,4 % | 4,3 % | 4,2 % |
| 9 × 16 | 32 | 1,6 % | 1,4 % | 1,4 % |

- En la malla fina BDF2 llega al error de BDF1 con la mitad de los pasos, y cada paso cuesta casi lo mismo. No divide el
  error entre 4: quedan las proyecciones del paso anterior, y en la malla gruesa mandan ellas. BDF3 no aporta nada más.
- Con todas las proyecciones extrapoladas (`-al_bdf2_extrapolate 95`) y 9 × 16 celdas el error crece al reducir el paso:
  13, 32 y 122 % con 8, 16 y 32. La culpable es la de $\nabla p$: con ella y la de $\varepsilon(u)$ es casi el mismo.
- En la salida el error es de un 4 a un 7 % en la malla fina, y no baja con el paso ni con el orden: allí se impone la tracción $-p\,n$ del esfuerzo
  entero, que no es la del flujo exacto.
- Balance de `lesion_energy.py`, dos ciclos desde el reposo con Re = 60, Wi = 5, 18 × 16 celdas y 32 pasos por ciclo: el
  esquema se queda con el 31 % del trabajo con BDF1 y con el 20 % con BDF2, y ninguno crea energía en la suma. Con BDF2
  un paso suelto puede dar hasta un 1 % del trabajo.

`LeftAtrium2D_viscous_logarithmic_implicit` tiene `-la2d_time_order`, con el mismo valor por defecto y tampoco cambia
ningún bit. Un ciclo desde el reposo en el canal de `plane_atrium_energy.py`, 48 × 8 celdas y presión de 300 Pa que se
invierte. Diferencia con BDF2 y 320 pasos en todos los tiempos de la salida, que no contiene el error de la malla:

| campo | pasos | BDF1 | BDF2 | BDF3 |
|---|---|---|---|---|
| $u$ | 20 | 10,5 % | 2,2 % | 1,2 % |
| | 40 | 5,4 % | 0,54 % | 0,38 % |
| | 80 | 2,7 % | 0,18 % | 0,16 % |
| $p$ | 20 | 0,75 % | 1,4 % | 1,4 % |
| | 80 | 0,24 % | 0,34 % | 0,42 % |
| $\psi$ | 20 | 13 % | 5,6 % | 4,9 % |
| | 80 | 3,9 % | 0,84 % | 0,61 % |

- BDF2 con 20 pasos da una velocidad mejor que BDF1 con 80. La presión no mejora: su error es el de las proyecciones del
  paso anterior y sigue con orden 1. Con todas extrapoladas el error de $u$ sube de 0,6 % a 0,9 % entre 40 y 80 pasos.
- Energía de `plane_atrium_energy.py` con 600 Pa y 40 pasos: como mucho se usa el 90 % del trabajo con BDF1, el 93 % con
  BDF2 y el 94 % con BDF3; con BDF2 y sin el amortiguamiento de la entrada, el control, el 123 %, y el programa se para.
  El esfuerzo del canal estacionario es el mismo con BDF2 (4,8 % con 32 × 16 celdas, y 4,9 % con BDF1).

### El tubo de Oldroyd-B en tres dimensiones

`arteries/lesion3d_tube.py` compara `ArterialLesion3D` con el flujo exacto entre 1/2 y 3/2 diámetros de la entrada de un
tubo de 2,5. En la entrada se imponen la velocidad y la conformación exactas (`-al_inlet_pulsatile_conformation`, y
`-al_start_developed` para empezar desde ese flujo). La salida no admite el flujo exacto: impone la tracción $-p\,n$ del
esfuerzo entero, y en el último diámetro el esfuerzo cortante se desvía un 30 % con 3 anillos y un 53 % con 6: no es un
error de la malla. La mitad de la viscosidad es del polímero y Wi = λU/D; en la pared λγ̇ = 8 Wi y el esfuerzo normal es
16 Wi veces el cortante. Los errores son relativos y en norma L², y «anillos» son las celdas en el radio.

```bash
S=copos/benchmarks/arteries/lesion3d_tube.py; P=build/copos/bin/ArterialLesion3D_viscous_logarithmic_implicit
python3 $S $P salida steady --rings 3 6 --steps 10 -al_formulation exp
python3 $S $P salida pulsatile --rings 3 6 --steps 32 -al_time_order 1
python3 $S $P salida pulsatile --rings 3 --steps 16 32 64     # orden en el tiempo
python3 $S $P salida steady --weissenberg 3 --cycles 3 --rings 3 6 --steps 10
```

Espacio, Wi = 1: error en % con 3 y 6 anillos (1296 y 9720 tetraedros) y orden. El estacionario dura 40 λ con pasos de
2 λ; el pulsátil, un ciclo de 32 pasos. El script integra los términos de ψ con grado 2, como `run_3d.sh`; el grado 4,
que es el del programa sin opciones, da los mismos errores con 3 anillos, hasta en Wi = 3 (50 % en el cortante, por 51).

| flujo | formulación | $u$ | esfuerzo cortante | esfuerzo normal | caída de presión |
|---|---|---|---|---|---|
| estacionario | `psi_rb` | 6,6 → 1,7 (2,0) | 5,2 → 1,6 (1,7) | 6,7 → 3,1 (1,1) | 2,2 → 0,1 (4,2) |
| | `exp` | 6,5 → 1,7 (1,9) | 5,7 → 2,1 (1,4) | 10,7 → 4,0 (1,4) | 1,9 → 0,7 (1,4) |
| | `psi` | 7,0 → 1,7 (2,0) | 7,0 → 3,9 (0,9) | 5,7 → 4,2 (0,4) | 3,1 → 0,7 (2,2) |
| pulsátil, BDF2 | `psi_rb` | 8,3 → 2,2 (1,9) | 7,6 → 2,6 (1,6) | 4,6 → 2,0 (1,2) | 3,5 → 0,3 (3,5) |
| | `exp` | 8,1 → 2,2 (1,9) | 5,7 → 2,0 (1,5) | 6,9 → 2,3 (1,6) | 1,6 → 0,7 (1,2) |
| | `psi` | 8,2 → 2,3 (1,8) | 7,4 → 4,2 (0,8) | 5,4 → 3,2 (0,8) | 2,3 → 1,8 (0,3) |
| pulsátil, BDF1 | `psi_rb` | 8,4 → 2,5 (1,7) | 7,1 → 3,9 (0,8) | 5,0 → 4,3 (0,2) | 4,0 → 5,3 (−0,4) |

Tiempo, pulsátil con Wi = 1: diferencia en % entre 16 y 32 pasos por ciclo y entre 32 y 64, que no contiene el error de
la malla, y orden.

| anillos | formulación | | $u$ | esfuerzo cortante | esfuerzo normal | caída de presión |
|---|---|---|---|---|---|---|
| 3 | `psi_rb` | BDF1 | 1,4, 0,7 (1,0) | 1,9, 1,4 (0,4) | 3,2, 2,0 (0,7) | 7,0, 3,7 (0,9) |
| | | BDF2 | 1,4, 0,6 (1,1) | 1,4, 1,0 (0,6) | 1,1, 0,6 (1,0) | 3,4, 1,5 (1,2) |
| | `exp` | BDF1 | 1,4, 0,6 (1,1) | 1,2, 1,0 (0,3) | 1,9, 1,1 (0,7) | 7,0, 3,7 (0,9) |
| | | BDF2 | 1,4, 0,6 (1,1) | 1,4, 0,8 (0,7) | 0,7, 0,4 (1,0) | 2,7, 1,2 (1,2) |
| | `psi` | BDF1 | 1,5, 0,7 (1,2) | 5,5, 3,6 (0,6) | 5,8, 3,9 (0,6) | 8,6, 4,3 (1,0) |
| | | BDF2 | 1,6, 0,6 (1,4) | 4,6, 3,0 (0,6) | 4,3, 2,7 (0,6) | 5,1, 2,3 (1,1) |
| 6 | `psi_rb` | BDF2 | 0,6, 0,2 (1,4) | 1,1, 0,5 (1,1) | 1,0, 0,3 (1,9) | 1,8, 0,5 (1,9) |

- **BDF2 no llega al orden 2 en mallas gruesas.** Las proyecciones ortogonales de la estabilización son las del paso
  anterior y dejan un error de orden 1 que baja con la malla. Se ve quitándoles peso, con 3 anillos: con la de $\nabla p$
  al 10 % (`-al_pressure_scale 0.1`) la diferencia de $u$ entre 16 y 32 pasos baja de 1,4 a 0,35 %; con la de
  $\nabla\cdot\sigma$ al 10 %, la del cortante entre 32 y 64 baja de 1,0 a 0,55 %. Las otras tres no bajan
  ninguna de las dos. En `psi`, extrapolarlas todas no sirve: con 64 pasos la caída de presión falla en un 147 %. Lo que
  BDF2 sí gana está en la presión y en el esfuerzo normal: con 6 anillos y 16 pasos, 2,1 y 2,6 % frente a 10,1 y 7,2 %
  de BDF1.
- **Los órdenes de la caída de presión, 4,2 y 3,5, no son los del esquema.** En el pulsátil los errores del paso y de la
  malla se compensan: con BDF2 y 3 anillos, el error sube de 2,0 a 3,5 y a 5,1 % con 16, 32 y 64 pasos; con 6 anillos y
  64 pasos es de 0,25 %. El del estacionario no se ha explicado.
- **El esfuerzo es de orden entre 1 y 2**, como toca a un gradiente de P1. `psi` es la peor porque le pesa más el paso:
  su estacionario no ha acabado a los 40 λ, y a los 80 λ el cortante baja de 3,9 a 1,8 % y el normal de 4,2 a 2,7 %.
- **Hasta qué Wi sirve.** Estacionario y pulsátil con `psi_rb`, de 3 a 6 anillos, error en % y orden:

  | flujo | Wi | $u$ | esfuerzo cortante | esfuerzo normal | caída de presión |
  |---|---|---|---|---|---|
  | estacionario, 60 λ | 3 | 9,8 → 2,2 (2,2) | 51 → 13 (2,0) | 24 → 5,1 (2,2) | 12 → 2,5 (2,3) |
  | | 5 | 19 → 4,5 (2,1) | 374 → 49 (2,9) | 85 → 13 (2,7) | 7,6 → 17 (−1,2) |
  | pulsátil, 2 ciclos | 3 | 11 → 2,9 (1,9) | 37 → 6,6 (2,5) | 16 → 2,8 (2,6) | 17 → 0,8 (4,4) |
  | | 5 | 14 → 3,7 (1,9) | 66 → 17 (2,0) | 19 → 4,0 (2,3) | 26 → 2,1 (3,6) |

  El cortante es lo primero que se pierde: con Wi = 3 el normal es 48 veces mayor en la pared, y basta con que el
  tensor gire 0,003 radianes para errar el cortante en un 13 %. Los dos ciclos del pulsátil duran 2,2 y 1,3 λ y empiezan
  en el flujo exacto, así que lo favorecen.
- **Estabilidad del estacionario.** Con 3 anillos `psi_rb` aguanta 120 λ con Wi = 3. Con Wi = 4, 5, 7 y 10 Newton deja
  de converger, aun con pasos 64 veces menores, a los 100, 70, 45 y 60 λ: el esfuerzo de un vértice del borde de la
  salida, donde esta se une a la pared, crece sin límite. Es la salida: en un tubo de 5 diámetros con celdas del
  mismo tamaño aguanta 120 λ hasta con Wi = 10, aunque el cortante ya falla en un 86 % con Wi = 5, y con 6 anillos el
  tubo corto aguanta Wi = 5 (cortante, 55 %). `exp` se para con Wi = 4 y `psi` con Wi = 7, a los 34 y 54 λ. En un
  cálculo con ε = 0, Wi = 3 es el límite de lo fiable, y con 6 anillos; el pulsátil no se paró hasta Wi = 10, pero
  solo se corrieron 2,7 λ.
- Cada paso con 6 anillos cuesta de 5 a 10 s de CPU, y hasta 19 s en los primeros de un estacionario, casi todo en el
  ensamblaje; con 3, menos de 1 s.
- El programa reduce el paso cuando Newton tarda 5 iteraciones, aunque converja. En un estudio de órdenes hay que
  quitarlo con `-al_newton_hard 100`, como hace el script; sin ello los «10 pasos» del estacionario eran 18.

## Transporte de un escalar

Solo el operador, con reacciones lineales genéricas. Las cinéticas están congeladas y ninguna prueba las juzga.
`ScalarTransportTest` es el único programa que incluye `Transport/AdvectionDiffusion.h`: los solvers escriben el operador
en su propio código.

| prueba | demuestra | control que falla |
|---|---|---|
| `ScalarTransportTest` | orden 2 en espacio (2D y 3D) y 1 en tiempo; norma que no crece; coeficientes comparados por valor | término antisimétrico fuera del residuo de SUPG con $\nabla\cdot a\ne0$: orden 1; sin él: la norma crece; historia integrada con un punto: un escalar uniforme deja de serlo |
| `ResidenceTimeTest` | la edad exacta de una corriente uniforme se conserva a redondeo; masa exacta | historia integrada con un punto: la edad deja de ser exacta |
| `KaplanMeierTest` | la fracción que queda tras un tiempo cuando algunas salidas no se ven, frente a una tabla publicada | contar como salidas las que no se ven: vida media 16 en lugar de 23 |
| `PathlinesShearTest` | la residencia y el tiempo en la lesión de `Pathlines3D` en una velocidad con trayectorias exactas | un subpaso por intervalo: error de 0,019 ciclos en lugar de 7·10⁻⁵ |

## Ventrículo 0D

| prueba | demuestra | control que falla |
|---|---|---|
| `CirculationTest` | BDF2 de paso variable, orden 2 también con pasos alternados; flujo exacto en un tubo de ley de potencia y de Cross | coeficientes de paso uniforme: orden 1; exponente 1 % distinto |
| `ThickSphereTest` | inflado de una esfera gruesa, orden 2; cociente de volúmenes de una pared escalada | radio medio, como si fuera delgada |
| `TerminalCompartmentTest` | pasos exactos del lecho coronario terminal; la vena no devuelve sangre | sin la viscosidad: error mayor que el 10 % |
| `HeartBeatTest` | tres latidos con los datos de los programas coronarios: cada paso converge, la válvula aórtica se abre y los latidos se acercan | una sola iteración de Newton |
| `PoroelasticWall_Layers.passive-inflation` | inflado de una esfera gruesa por capas, orden 2 | — |
| `PoroelasticWall_Layers.passive-equilibrium-shell` | el mismo inflado con doce puntos de Gauss, a redondeo | con menos puntos no llega al redondeo |
| `PoroelasticWallPrograms` | caudal coronario medio de `PoroelasticWall_Layers` y `PoroelasticWall_Radial`: cáscara a 10⁻⁶, pared de 16 celdas a 2·10⁻⁵ | la cáscara frente a la pared |
| `CCMLC2014Test`, `PoroelasticSphereTest` (`tests/unit`) | jacobianos fila a fila frente a diferencias, trayectoria de orden 2 | — |

## Scripts de figuras

| prueba | demuestra | control que falla |
|---|---|---|
| `PlotScripts` (`scripts/test_plots.py`) | media de una fase en dos trozos, viscosidad aparente de una ley de potencia, latido de cada fila de un CSV que crece, balance de sangre de una cáscara y del volumen de las salidas | trozos unidos por una recta; $\mu_{ap}=\mu$; 5 % más de espesor; 1 % menos de drenaje |

## Qué cubre cada solver

Hay dos clases de prueba. Las que usan una cabecera de `include/Copos` o el propio programa comprueban **el código** del
solver. `WallRecoveryTest`, `CouplingEnergyTest`, `ScalarTransportTest` y las `Viscoelastic*` arman su propio
problema (las últimas, una copia del paso plano implícito): comprueban **la fórmula**, y que el solver la use se ve
leyéndolo.

| solver | pruebas | sin cubrir |
|---|---|---|
| ventrículo 0D | `CirculationTest`, `HeartBeatTest`, las de `tests/unit` | — |
| `PoroelasticWall_{Radial,Layers}` | `ThickSphereTest` (radial), `TubeViscosityTest`, `TerminalCompartmentTest`, `PoroelasticWall_Layers.*` (capas), `PoroelasticWallPrograms` (los dos entre sí) | el flujo de sangre entre capas frente a una solución exacta |
| `CoronaryArtery` | `BackflowTest`, `WallRecoveryTest`; su energía, a mano | el orden de su paso de flujo, que es propio |
| fluido-estructura particionado | las de flujo y malla móvil, `CouplingEnergyTest`, `MultistepCouplingTest`, `TurekHronTest`, `FlexibleCavityTest`, `CoronaryTube*`; su energía, a mano | la geometría real |
| `AtriumFSI_Theta_PETSc_MPI` | las de flujo y malla móvil, `CouplingEnergyTest`, `CouplingConvergenceTest`, `ThickWallTest`, `AtriumChamber*` | un latido en la geometría real |
| poroelásticos explícito y monolítico | las mismas y `WallStressTest`; su energía y el arranque en la geometría real, a mano | un latido en la geometría real |
| fluido-estructura monolítico | `ReferenceALEFluidTest` (`tests/manufactured`): tangente, energía, geometría; su energía, a mano | orden de convergencia |
| `CoronarySolid`, `CoronaryArterySolid_PETSc_MPI` | `GeneralizedAlphaTest` prueba su paso de tiempo e `IncompressibleSolidTest`, la forma débil del primero | sin prueba del programa entero |
| `LeftAtrium2D` y sus tres variantes viscoelásticas | las de flujo, las de su tabla, `PlaneAtrium*Energy`, `PlaneAtrium*Channel` | la geometría real; los órdenes 2 y 3 del implícito se midieron a mano |
| `ArterialLesion2D`, `ArterialLesionAxi` | las de su tabla, `PulsatileInflowTest`, `PlanarWallShearTest`, `AxisymmetricWomersley*`, `AxisymmetricOldroyd*`, `PlaneWomersley*`, `AxisymmetricWallViscosity*`, `ConfinedCylinder*`, `planar_contraction.py`, `ViscoelasticEnergyTest`, `lesion_energy.py` | el orden del esfuerzo del polímero en el tubo solo se midió a mano |
| `ArterialLesion3D` | `PulsatileInflowTest`, `LogConformationTest`, `ArteryJacobian*`, `ArteryTube*`, `ArteryWallShearTest`, `ResidenceTimeTest`, `lesion_energy.py` | sin cota de energía demostrada; con paso variable, un paso que crece puede recibir más de lo guardado; los órdenes, `exp`, `psi` y Wi > 1 en el tubo se miden a mano, y con ε = 0 y Wi > 3 no es fiable; `gsptt` y `owens` frente a una solución exacta |
| `Atrium`, CPU y dispositivo | las de flujo, `AtriumRunTest`; los dos caminos coinciden hasta 5·10⁻¹¹ en P1 y P2 | la energía y el modo Newton se miden a mano; GPU real |
| `AneurysmFSI`, `KokkosAneurysmFSI` | `ctest -L aneurysm` | GPU real; varios procesos; una geometría de paciente |
| solvers `KokkosAtrium*` | `AtriumFlow_*`, `AtriumRheology_*`, `AtriumFSI_*`, `PTAGX_*` | GPU real; el fluido PTT de varios modos frente a una solución exacta |
| `Pathlines3D` | `KaplanMeierTest`, `PathlinesShearTest` | una velocidad que no sea paralela; su trazador, `Variational::Flow`, tiene pruebas en `tests/unit` |
| `ProteinTest`, `KokkosAtriumRemesh` | — | sin prueba propia |

### Los poroelásticos en la geometría real

Tres pasos sobre la coronaria con estenosis (14 021 vértices de sangre y 21 398 de pared) comprueban a mano que las mallas
tienen las etiquetas del programa y que cada sistema converge. El preesfuerzo se corta al 2 % de la presión arterial para
que la corrida dure unos minutos.

```sh
M=copos/solvers/coronary/cpu/poroelastic/meshes
gunzip -c $M/Stenosis80Fluid.mesh.gz > fluid.mesh
gunzip -c $M/Stenosis80Solid.mesh.gz > solid.mesh
mpirun -n 2 CoronaryArtery_Explicit_PoroElastic_MPI -coronary_fluid_mesh fluid.mesh -coronary_solid_mesh solid.mesh \
  -coronary_nsteps 3 -coronary_prestress_fraction 0.02 -coronary_prestress_steps 2 -coronary_prestress_ramp_steps 1000
```

El programa debe terminar con código 0 y una fila del CSV por paso. Con uno y con dos procesos, los caudales del tercer
paso coinciden a 6·10⁻⁶. `CoronaryArtery_Monolithic_PoroElastic_MPI` acepta las mismas opciones. No es un latido: el
caudal apenas arranca, y nada de esto se compara con una medida.
