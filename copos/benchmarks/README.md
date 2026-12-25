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

`StabilizedFlowEnergyTest` corre el paso estabilizado de los solvers (P1/P1 y P2/P1) con viscosidad 10⁻⁶ y Courant
inicial de 2 (Δt 0,1), 20 (Δt 1) y más con los pasos largos, sobre un cuadrado de 12 × 12 × 2 celdas. $E$ reúne energía
cinética, subescala y términos retrasados. En las pruebas de energía un resultado que no es un número también falla, y hay
una prueba que lo exige.

| caso | esquema de los solvers | control |
|---|---|---|
| caja cerrada, Δt 0,1 y 1 | $E$ baja en cada paso | sin término antisimétrico ni la estabilización que lo tapa (P2): energía cinética × 10⁵ en 30 pasos |
| caja cerrada, Δt 3, 10 y 100 | $E$ baja en cada paso | proyectar con los parámetros del paso nuevo, sin subescala convectiva: crece un 3,4, 7,2 y 2,1 % en un paso |
| malla móvil, celdas hasta 0,45 de su tamaño | $E$ baja en cada paso | el mismo que el primero: × 7·10³ |
| entrada y salida con presión que se invierte | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale: energía 2·10³ veces el trabajo en 60 pasos (P1), 3·10⁴ veces en 39 (P2) |

`CouplingEnergyTest` suelta una pared elástica deformada sobre un canal de fluido de la misma densidad, 200 pasos, con
Δt = 0,2, 0,05 y 0,01 y el parámetro Robin × 0,1, 1 y 10.

| caso | resultado |
|---|---|
| Robin-Robin, pared con punto medio | $E$ baja en cada paso: es el teorema |
| Robin-Robin, pared con Newmark (los solvers) | $E$ nunca supera la inicial; de 9 a 81 de los 200 pasos ganan, un 5 % como mucho |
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

En un barrido más amplio, hecho a mano, la fórmula anterior $\alpha\,\Pi[b^n]$ ganaba energía en 11 de 36 casos (hasta
137 % en un paso) y la actual en ninguno, tampoco con la malla deformada.

### El solver completo

`solver_energy.py` toma la salida de un programa que escribe la velocidad en cada paso y compara la energía cinética, más
la que salió por las fronteras, con el trabajo de las presiones. Necesita `h5py` y un solo proceso; es exacta con P1 y
dice poco con P2, porque solo lee los vértices. Las pruebas `PlaneAtrium*Energy` corren con ella los cuatro solvers planos
de la aurícula en cada `ctest`, si Python tiene `h5py`.

| solver, desde el reposo | energía usada, como máximo |
|---|---|
| los cuatro `LeftAtrium2D*`; presión de ±600 Pa que se invierte, Δt 0,02 s, 48 × 8 celdas | 89 a 90 % del trabajo |
| control: `LeftAtrium2D` sin amortiguar lo que entra (`PlaneAtriumEnergyControl`) | 127 %, y se detiene en el paso 18 al pasar de 1 m/s |
| `LeftAtrium2D` con la viscosidad dividida por 100, ±600 y ±2000 Pa (copia instrumentada) | 98 %; el esquema anterior, hasta 165 % |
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
| fluido-estructura monolítico | 99,4 % | ninguno; antes de corregir su Newton, 31 de 40 |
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
| `StabilizedFlowTest` | integradores tabulados = formas; balance de energía en malla móvil; recursión de la subescala; presión de orden 1 al acelerar | $\tau_p$ sin inercia: orden 0,43 |
| `ConvectiveSubscaleTest` | la subescala de cada celda: su media con radio, su recursión y el orden que declara | media sin el radio; sin memoria; función sin orden |
| `ExactFlowTest` | vórtices de Taylor y flujo de Ethier-Steinman: velocidad de orden 2; Womersley plano: orden 2 en espacio y 1 en tiempo; Poiseuille; una presión lineal es exacta en P1/P1 | gradiente de presión sin proyectar: orden 1; la mitad de la inercia: no converge |
| `GeneralizedNewtonianTest` | perfil exacto de un fluido que se adelgaza al cortar, orden 2 | exponente 1 % mayor: el error se estanca |
| `WallRecoveryTest` | esfuerzo de pared (P1 y P2) y gradiente recuperado (P2) exactos en su espacio | orden de cuadratura inferido |
| `OrthogonalProjectionTest` | la norma con radio se reparte entre la proyección y el resto; sigue un campo 10⁶ veces menor; conserva una función del espacio dada como código | sin el radio; con el criterio de divergencia de PETSc; sin declarar el orden |
| `TubeViscosityTest` | la viscosidad aparente tabulada da el caudal exacto del perfil en un tubo, al 0,1 %; fluido newtoniano y ley de potencia | tabla construida sin la derivada de la ley |

## Malla móvil y fluido-estructura

| prueba | demuestra | control que falla |
|---|---|---|
| `MovingMeshTest` | un flujo uniforme lo sigue siendo sobre una malla que se mueve; flujo de energía de la pared; par Robin; tracción de una presión | $\nabla\cdot w$ en la malla nueva; velocidad nodal de la malla; órdenes sin fijar; $p\,n$ promediado en los nodos |
| `InterfaceTest` | parejas de caras y de vértices entre las mallas de sangre y pared, con otra numeración; un punto conserva su posición al cambiar de malla | una malla desplazada una milésima: se rechaza |
| `SubscaleRecursionTest` | la subescala sigue su recursión exacta, igual con 1 y 2 procesos | recursión sin memoria; subescala proyectada |
| `WallStressTest` | tracción y esfuerzo cortante de la sangre en la pared, exactos para una velocidad de gradiente uniforme, también al crecer la malla | el gradiente en lugar de su parte simétrica |
| `AtriumFSI_ale` | malla móvil de la aurícula en dispositivo (solo si se compila con Kokkos): un flujo uniforme lo sigue siendo | volúmenes geométricos en lugar de los del paso |
| `AtriumFSI_{membrane,wall}` | leyes de la membrana y de la pared de la aurícula, en CPU | — |

## Fluidos viscoelásticos

| prueba | demuestra | control que falla |
|---|---|---|
| `LogConformationTest` | derivadas puntuales de $e^\psi$ frente a diferencias en 60 dígitos | diferencias en doble precisión; una derivada que no es un número |
| `PlanarLogConformationTest` | matrices de Newton de los solvers planos y axisimétrico = derivada del residuo | derivada de $e^\psi$ congelada |
| `ViscoelasticChannelTest` | órdenes del canal estacionario | entrada con el esfuerzo relajado |
| `ViscoelasticPressureTest` | la presión de un canal pulsátil baja con orden 1 con pasos menores que $\tau_1$ | $\tau_p$ sin inercia: orden −1,2 |
| `test_kolmogorov_viscoelastic` | flujo de Kolmogorov; se corre a mano | — |

## Transporte de un escalar

Solo el operador, con reacciones lineales genéricas. Las cinéticas están congeladas y ninguna prueba las juzga.

| prueba | demuestra | control que falla |
|---|---|---|
| `ScalarTransportTest` | orden 2 en espacio (2D y 3D) y 1 en tiempo; norma que no crece; coeficientes comparados por valor | término antisimétrico fuera del residuo de SUPG con $\nabla\cdot a\ne0$: orden 1; sin él: la norma crece; historia integrada con un punto: un escalar uniforme deja de serlo |
| `ResidenceTimeTest` | la edad exacta de una corriente uniforme se conserva a redondeo | historia integrada con un punto: la edad deja de ser exacta |

## Ventrículo 0D

| prueba | demuestra | control que falla |
|---|---|---|
| `CirculationTest` | BDF2 de paso variable, orden 2 también con pasos alternados; flujo exacto en un tubo de ley de potencia y de Cross | coeficientes de paso uniforme: orden 1; exponente 1 % distinto |
| `ThickSphereTest` | inflado de una esfera gruesa, orden 2 | radio medio, como si fuera delgada |
| `HeartBeatTest` | tres latidos con los datos de los programas coronarios: cada paso converge, la válvula aórtica se abre y los latidos se acercan | una sola iteración de Newton |
| `PoroelasticWall_Layers.passive-inflation` | inflado de una esfera gruesa por capas, orden 2 | — |
| `PoroelasticWall_Layers.passive-equilibrium-shell` | el mismo inflado con doce puntos de Gauss, a redondeo | con menos puntos no llega al redondeo |
| `PoroelasticWallPrograms` | caudal coronario medio de `PoroelasticWall_Layers` y `PoroelasticWall_Radial`: cáscara a 10⁻⁶, pared de 16 celdas a 2·10⁻⁵ | la cáscara frente a la pared |
| `CCMLC2014Test`, `PoroelasticSphereTest` (`tests/unit`) | jacobianos fila a fila frente a diferencias, trayectoria de orden 2 | — |

## Qué cubre cada solver

Hay dos clases de prueba. Las que usan una cabecera de `include/Copos` o el propio programa comprueban **el código** del
solver. `WallRecoveryTest`, `CouplingEnergyTest`, `ScalarTransportTest` y las `Viscoelastic*` arman su propio
problema (las últimas, una copia del paso plano implícito): comprueban **la fórmula**, y que el solver la use se ve
leyéndolo.

| solver | pruebas | sin cubrir |
|---|---|---|
| ventrículo 0D | `CirculationTest`, `HeartBeatTest`, las de `tests/unit` | — |
| `PoroelasticWall_{Radial,Layers}` | `ThickSphereTest` (radial), `PoroelasticWall_Layers.*` (capas), `PoroelasticWallPrograms` (los dos entre sí) | el flujo de sangre entre capas frente a una solución exacta |
| `CoronaryArtery` | `BackflowTest`, `WallRecoveryTest`; su energía, a mano | el orden de su paso de flujo, que es propio |
| fluido-estructura particionado | las de flujo y malla móvil, `CouplingEnergyTest`; su energía, a mano | la geometría real |
| poroelásticos explícito y monolítico | las mismas y `WallStressTest`; su energía y el arranque en la geometría real, a mano | un latido en la geometría real |
| fluido-estructura monolítico | `ReferenceALEFluidTest` (`tests/manufactured`): tangente, energía, geometría; su energía, a mano | orden de convergencia |
| `CoronarySolid`, `CoronaryArterySolid_PETSc_MPI` | — | sin prueba manufacturada propia |
| `LeftAtrium2D` y sus tres variantes viscoelásticas | las de flujo, las de su tabla, `PlaneAtrium*Energy` | la ecuación del esfuerzo de `…_viscous` y `…_logarithmic`, salvo su energía; la geometría real |
| `ArterialLesion2D`, `ArterialLesionAxi` | las de su tabla, `ViscoelasticEnergyTest`, `lesion_energy.py` | la forma axisimétrica y BDF2 solo se midieron a mano |
| `ArterialLesion3D` | `LogConformationTest`, `ResidenceTimeTest`, `lesion_energy.py` | sin cota de energía demostrada; con paso variable, un paso que crece puede recibir más de lo guardado |
| `Atrium`, CPU y dispositivo | las de flujo; los dos caminos coinciden hasta 5·10⁻¹¹ en P1 y P2 | la energía, el modo Newton y la comparación de los dos caminos se miden a mano; GPU real |
| solvers `KokkosAtrium*` | `AtriumFSI_*`, `PTAGX_*`, `AtriumRheology_owens` | GPU real |
| `ProteinTest`, `Pathlines3D`, `KokkosAtriumRemesh` | — | sin prueba propia |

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
