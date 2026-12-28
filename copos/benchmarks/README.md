# Pruebas manufacturadas

Cada prueba dice qué demuestra y lleva un **control**: la formulación equivocada que debe fallar. Las pocas que no lo
tienen llevan «—» en la tabla. Los números son medidos.

```sh
ctest --test-dir build/copos -L copos      # todas las de copos/
ctest --test-dir build/copos -L energy     # solo las de energía
# las de tests/, con -DRODIN_BUILD_UNIT_TESTS=ON -DRODIN_BUILD_MANUFACTURED_TESTS=ON:
ctest --test-dir build -R 'CCMLC2014|PoroelasticSphere|ReferenceALEFluid'
```

Etiquetas: `energy`, `flow`, `fsi`, `arteries`, `atrium`, `transport`, `ventricle` y `run`. Las de `run` revisan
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
| entrada y salida con presión que se invierte | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale: energía 2·10³ veces el trabajo en 60 pasos (P1), 3·10⁴ veces en 39 (P2) |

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
| `ConvectiveSubscaleTest` | la subescala de cada celda: su media con radio, su recursión y el orden que declara | media sin el radio; sin memoria; función sin orden |
| `ExactFlowTest` | vórtices de Taylor y flujo de Ethier-Steinman: velocidad de orden 2; Womersley plano: orden 2 en espacio y 1 en tiempo; Poiseuille; una presión lineal es exacta en P1/P1 | gradiente de presión sin proyectar: orden 1; la mitad de la inercia: no converge |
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
| `MovingMeshTest` | un flujo uniforme lo sigue siendo sobre una malla que se mueve; flujo de energía de la pared; par Robin; tracción de una presión | $\nabla\cdot w$ en la malla nueva; velocidad nodal de la malla; órdenes sin fijar; $p\,n$ promediado en los nodos |
| `WindkesselTest` | la salida de dos tubos y una capacidad da el paso exacto con sangre newtoniana (1e-6), la resistencia de Poiseuille, y se detiene sin solución | sin la presión del músculo la presión cambia más de un 10 % |
| `InterfaceTest` | parejas de caras y de vértices entre las mallas de sangre y pared, con otra numeración; un punto conserva su posición al cambiar de malla, y su partícula cuando los vértices de una se deslizan (1e-12) | una malla desplazada una milésima: se rechaza; el punto más cercano en el espacio se aleja 0,1 |
| `ExplicitCouplingTest` | los dos métodos en un modo de un tubo con 50 veces más masa de sangre que de pared: la energía no crece, solo Robin-Robin disipa en la interfaz, error de orden 1, θ es el del artículo y deja la mitad de diferencia entre las velocidades, y al iterar se llega a la solución acoplada | θ con una pared sin amortiguar; θ con dos correcciones y sangre muy ligera; Dirichlet-Neumann |
| `CouplingConvergenceTest` | los dos métodos con la solución manufacturada de He, Wick, Yue y Zheng: el error baja de 4 a 7 veces con h/2 y Δt/4 | sin actualizar la reacción el error no baja |
| `ThickWallTest` | la pared extruida es exacta sobre una cara plana y no se pliega sobre un surco; la ley con tensión previa es la derivada de su energía; la carga de la imagen no mueve la pared (1e-9) | la misma carga sin la tensión previa |
| `TurekHronTest` | el banco de pruebas de Turek y Hron, un canal con una viga elástica detrás de un círculo. CFD1, viga rígida: arrastre y sustentación a un 0,6 y un 0,8 % de la referencia, orden mayor que 1,6. CSM1, viga bajo su peso, P2: extremo a un 0,16 y un 0,09 %, orden 1,85. FSI1, acoplado con la misma densidad en los dos lados: a un 2 % en las fuerzas y a un 4 y un 7 % en el desplazamiento con la malla gruesa | gradiente de presión sin proyectar: error del arrastre 1,8 veces mayor (la sustentación no lo nota); elasticidad lineal: la viga no se acorta; viga P1: se dobla un 41 % menos; sin actualizar la tracción el fluido cruza la viga y la sustentación falla un 23 % |
| `FlexibleCavityTest` | cavidad con tapa oscilante y fondo flexible (Wall, Mok) en 16 × 16: en el séptimo periodo el centro del fondo late entre 0,211 y 0,258 m con media 0,234; las soluciones de Kratos y solids4foam en 96 × 96 dan de 0,206 a 0,284 con media 0,244 | sin actualizar la tracción el fluido cruza el fondo y la media falla un 38 % |
| `CoronaryTubeTheta`, `…ThetaP2P1`, `…ThetaAitken`, `…PoroelasticTheta`, `…PoroelasticSerialTheta` | los mismos programas del tubo con el método θ: límite de 0,05 para el volumen con seis correcciones, y en los poroelásticos el de Robin-Robin, 0,01 con 40 | Robin-Robin en P1/P1 no cumple 0,05 |
| `AtriumChamber`, `…Parallel`, `…Robin` | `AtriumFSI_Theta_PETSc_MPI` en una cámara pequeña, 40 pasos: el volumen que gana la luz es la sangre que entra (0,6 % del caudal con las tres correcciones de fábrica), y lo que falta es lo que cruza la pared | coeficiente de Robin 20 veces menor: 16 % |
| `AtriumChamberBeat` | el mismo programa, un latido entero con pasos de 5 ms: la pared no se pandea cuando la presión baja de la media (se mueve menos de un 10 % del radio) | sin la tensión previa se movía 5 cm (medido a mano) |
| `CoronaryTubeP1P1`, `…P2P1`, `…Aitken` | los programas explícitos de `solvers/coronary/cpu/fsi`, seis pasos en un tubo: las mallas de sangre y pared siguen juntas (2·10⁻¹⁶ del desplazamiento); el volumen que gana la luz es la sangre que entra (10, 9 y 0,3 % del caudal con seis correcciones); la presión de las salidas no oscila; el corazón que crece empuja la pared | una corrección por paso: 51 % en P1/P1; salida sin resistencia implícita: cada paso deshace el 74 % del cambio anterior; corazón con el signo contrario; Newton con una iteración: el programa se detiene con error |
| `CoronaryTubeVolume`, `…Poroelastic`, `…PoroelasticSerial`, `…Monolithic` | el mismo tubo con las dos caras de acuerdo (40 correcciones, u ocho pasadas de geometría): el volumen que gana la luz es la sangre que entra menos la que cruza las salidas, que se mueven con la pared (0,006 a 0,3 % del caudal) | con el flujo ∫u·n y el área de referencia en las salidas el error es del 8 al 22 % (medido a mano) |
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
`FlexibleCavityTest --gtest_also_run_disabled_tests` (unos nueve). FSI1, con Δt = 0,5 s y tres correcciones:

| celdas del fluido | arrastre (N/m) | sustentación (N/m) | $u_x$ (mm) | $u_y$ (mm) |
|---|---|---|---|---|
| 2 784 | 14,570 | 0,7791 | 0,02440 | 0,8505 |
| 11 136 | 14,381 | 0,7674 | 0,02336 | 0,8308 |
| 44 544 | 14,325 | 0,7656 | 0,02294 | 0,8256 |
| referencia (featflow, nivel 7+0) | 14,294 | 0,7637 | 0,02270 | 0,8209 |
| otro programa, P2/P1 estacionario, 15 107 celdas | 14,285 | 0,7644 | 0,02269 | 0,8181 |

Los errores bajan con orden de 1,0 a 1,5 entre las dos mallas finas. El estado final no depende del coeficiente de Robin
(400 a 2 000 Pa s/m) ni del paso (0,2 y 0,5 s) hasta un 0,1 %.

Cavidad, séptimo periodo, Δt = 0,05 s:

| malla | máximo (m) | mínimo (m) | media (m) |
|---|---|---|---|
| 16 × 16 | 0,2567 | 0,2091 | 0,2322 |
| 32 × 32 | 0,2706 | 0,2092 | 0,2394 |
| 64 × 64 | 0,2768 | 0,2089 | 0,2425 |
| Kratos, 96 × 96, Δt = 0,025 s | 0,2839 | 0,2059 | 0,2442 |
| solids4foam, 96 × 96, Δt = 0,025 s | 0,2861 | 0,2044 | 0,2445 |
| Kratos extrapolado a malla cero | 0,2818 | 0,2051 | 0,2430 |

En 32 × 32, un paso de 0,025 s cambia el máximo un 0,04 %: lo que falta es de la malla. En una malla gruesa COPOS se
queda corto más que los otros dos: en 64 × 64 el máximo de Kratos es 0,2850 y el de solids4foam 0,2870. El mínimo no
converge en estas mallas: está un 1,5 % por encima en las tres.

**Lo que no se reproduce todavía.** Con la viga rígida a Reynolds 200 (CFD3) la referencia oscila: arrastre 439 ± 6 y
sustentación −12 ± 438 N/m. `*VortexShedding`, P1/P1 con Euler implícito, se queda en un estado estacionario hasta 6 s:
arrastre 370,1 con 2 784 celdas y 416,6 con 11 136, con Δt = 2 ms. FSI3 (`*Oscillation`) en la malla gruesa es estable pero
tampoco vibra: la viga queda a −0,19 mm en lugar de moverse ± 34 mm. FSI2 (`-case 2`) no se ha corrido.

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
| `ViscoelasticKolmogorovTest` | el flujo de Kolmogorov, periódico y en 2 procesos, llega desde el reposo a su solución laminar: distancia menor que el 4 % | un paso de tiempo, sin polímero estirado: 88 % |
| `AxisymmetricWomersley*` | `ArterialLesionAxi` da el flujo pulsátil exacto de un tubo newtoniano; con BDF2 la mitad del paso baja el error de 1,6 % a 0,7 %. No llega a dividirlo entre 4, porque las proyecciones del paso anterior dejan un error de orden 1 que baja con la malla | BDF1: de 3,1 % a 1,8 % |
| `AxisymmetricOldroyd*` | lo mismo con un fluido de Oldroyd-B, con la mitad de la viscosidad en el polímero y λ = 0,3 períodos: de 11,5 % a 4,7 % con 8 celdas en el radio | la solución newtoniana: de 12,5 % a 7,9 % |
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
| fluido-estructura particionado | las de flujo y malla móvil, `CouplingEnergyTest`, `TurekHronTest`, `FlexibleCavityTest`, `CoronaryTube*`; su energía, a mano | la geometría real |
| `AtriumFSI_Theta_PETSc_MPI` | las de flujo y malla móvil, `CouplingEnergyTest`, `CouplingConvergenceTest`, `ThickWallTest`, `AtriumChamber*` | un latido en la geometría real |
| poroelásticos explícito y monolítico | las mismas y `WallStressTest`; su energía y el arranque en la geometría real, a mano | un latido en la geometría real |
| fluido-estructura monolítico | `ReferenceALEFluidTest` (`tests/manufactured`): tangente, energía, geometría; su energía, a mano | orden de convergencia |
| `CoronarySolid`, `CoronaryArterySolid_PETSc_MPI` | — | sin prueba manufacturada propia |
| `LeftAtrium2D` y sus tres variantes viscoelásticas | las de flujo, las de su tabla, `PlaneAtrium*Energy`, `PlaneAtrium*Channel` | la geometría real |
| `ArterialLesion2D`, `ArterialLesionAxi` | las de su tabla, `PulsatileInflowTest`, `PlanarWallShearTest`, `AxisymmetricWomersley*`, `AxisymmetricOldroyd*`, `AxisymmetricWallViscosity*`, `ConfinedCylinder*`, `planar_contraction.py`, `ViscoelasticEnergyTest`, `lesion_energy.py` | el orden del esfuerzo del polímero en el tubo solo se midió a mano |
| `ArterialLesion3D` | `PulsatileInflowTest`, `LogConformationTest`, `ArteryJacobian*`, `ArteryWallShearTest`, `ResidenceTimeTest`, `lesion_energy.py` | sin cota de energía demostrada; con paso variable, un paso que crece puede recibir más de lo guardado |
| `Atrium`, CPU y dispositivo | las de flujo, `AtriumRunTest`; los dos caminos coinciden hasta 5·10⁻¹¹ en P1 y P2 | la energía y el modo Newton se miden a mano; GPU real |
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
