# Protocolo de COPOS

COPOS (corazón, probabilidad, optimización, vascular) reúne los solvers cardiovasculares construidos sobre Rodin. Este
documento dice **cómo se trabaja** en ellos: qué se comprueba, en qué orden y con qué criterio. Une los protocolos de
los cuatro proyectos de origen (ventrículo 0D, aurícula en GPU, interacción fluido-estructura y fluidos viscoelásticos)
y los sustituye cuando discrepan. El mapa de solvers está en [README.md](README.md); qué hace cada programa, qué se
espera de él y qué se puede mejorar, en el [manual](doc/manual/manual.pdf); las reglas de escritura del código,
en [doc/agents](../doc/agents/README.md).

Se corrige en el mismo commit que haga falsa alguna de sus frases.

## 1. Las diez reglas

1. **Correcto antes que rápido.** Una mejora de tiempo nunca justifica perder una comprobación.
2. **Toda prueba lleva un control que falla.** Si ninguna formulación equivocada la hace fallar, no prueba nada. Y prueba
   el código que se usa: una copia de la discretización dentro de la prueba solo se prueba a sí misma.
3. **Medido, deducido o sin contrastar.** Se dice siempre cuál de los tres es. Nunca se presenta uno como otro.
4. **Un cambio cada vez.** Corregir, optimizar y limpiar van en commits separados.
5. **Que converja no lo valida.** Newton converge con un jacobiano incompleto, y un jacobiano exacto puede ser la
   derivada de una ecuación equivocada.
6. **La energía no se inventa.** Un esquema estabilizado se somete a su balance de energía durante muchos pasos, donde es
   más difícil: viscosidad casi nula, Courant mayor que uno, flujo que se invierte.
7. **Una fórmula, un sitio.** El mismo error estaba copiado en siete solvers. Lo compartido vive en `include/Copos`.
8. **Optimizar no cambia números.** Si los cambia, es un cambio numérico y se valida como tal.
9. **Una anomalía se explica antes de seguir.** A menudo está en el instrumento: malla, opciones, reparto de núcleos.
10. **Lo congelado no se toca** (sección 9).

## 2. Protocolo de un cambio

1. **Leer** lo que ya se sabe: este documento, el registro (sección 8) y el commit que introdujo la línea
   (`git log -S'<texto>' -- <archivo>`). Lo raro suele tener un motivo.
2. **Guardar la referencia**: el ejecutable y las salidas de antes.
3. **Escribir qué número debe moverse y cuál no**, antes de ejecutar.
4. **Escribir la prueba y verla fallar** en el código antiguo.
5. **Corregir** y verla pasar. Buscar la misma línea en los demás solvers: `git grep` en todas las ramas.
6. **Pasar el nivel de verificación** que corresponda (sección 3).
7. **Confirmar**: el mensaje dice por qué y cómo se comprobó. Actualizar el registro si hubo una lección.

## 3. Niveles de verificación

De lo barato a lo caro. Un cambio pasa los niveles que toca su término, y todos los anteriores.

| nivel | pregunta | criterio | control que debe fallar |
|---|---|---|---|
| V0 núcleo | ¿las derivadas puntuales son exactas? | diferencias en 60 dígitos, error de redondeo | un término menos |
| V1 jacobiano | ¿A es la derivada de F? | diferencias centradas, error ∝ h² hasta el redondeo, por bloques y con filas escaladas | coeficiente 1 % distinto |
| V2 identidades | ¿se conservan masa, energía, constantes, geometría? | a redondeo, o acotado cuando el esquema solo lo garantiza así | término quitado o de signo opuesto |
| V3 orden | ¿converge a la solución exacta? | orden observado en h y en Δt con solución manufacturada | orden perdido |
| V4 límites | ¿reproduce los casos conocidos? | Poiseuille, Womersley, esfera y tubo elásticos, circuito RC, límite newtoniano | parámetro mal leído |
| V5 procesos | ¿1 = 2 = 3 procesos? | diferencia al nivel del solver | desplazamientos globales |
| V6 dispositivo | ¿CPU = GPU? | misma forma, misma cuadratura, mismas cifras | — |

Las pruebas de COPOS corren con `ctest --test-dir <build>/copos -L copos`; los jacobianos del ventrículo 0D y el
fluido-estructura monolítico se prueban en `tests/`, con las de la biblioteca. Los comandos y la tabla de qué cubre a
cada solver están en [benchmarks/README.md](benchmarks/README.md).

### Diferencias finitas, bien hechas

- Estado y dirección **aleatorios y de tamaño apreciable**. En reposo, o con un incremento casi nulo, términos enteros
  se anulan y la prueba pasa sin comprobarlos.
- Se mira **el orden, no un número**. Si el error se estanca, falta un término, y el bloque donde se estanca dice en qué
  ecuación.
- No se perturban los valores de Dirichlet.
- Las filas se dividen por su escala: en un sistema con pascales y metros, una fila pequeña desaparece en la norma.
- Un `if` o un término nuevos necesitan una variante que los active.
- En los programas con pared, `-copos_jacobian_check N` hace todo esto después del solve número N, en la malla y con los
  procesos de la corrida, y se detiene si la tangente está mal. El control es la tangente de un estado a un 10 %.

## 4. Protocolo de energía

Es la prueba principal de todo esquema estabilizado. Se hace en tres pasos.

1. **Escribir la ley.** Se prueba el paso con la propia solución y se suman los términos. Para el paso estabilizado de
   flujo, con subescala convectiva $s$, $X_c=\sqrt{\tau_c}\,\nabla\cdot u$ y $X_p=\sqrt{\tau_p}\,\nabla p$:

   $$E=\tfrac{\rho}{2}\|u\|^2+\tfrac{\rho}{2}\|s\|^2+\tfrac{\Delta t}{2}\|X_c\|^2+\tfrac{\Delta t}{2}\|X_p\|^2 .$$

   Un fluido viscoelástico suma su energía elástica,
   $\frac{\eta_p}{2\lambda}\int\mathrm{tr}(c-\log c-I)$, y un cuadrado más por cada término que estabiliza el esfuerzo.

2. **Separar lo que tiene signo de lo que no.** La viscosidad y el término de entrada solo disipan, y cada proyección
   retrasada recibe como mucho lo que guardó el paso anterior. El cruce de la subescala con la proyección de la
   convección, $\rho(\xi^n,s^{n+1})$, no tiene signo: el esquema no tiene cota demostrada y por eso hay que **medir**.
3. **Someterlo** donde es más difícil, durante decenas o cientos de pasos:

| caso | qué se exige | control que debe explotar |
|---|---|---|
| caja cerrada, sin fuerzas | $E^{n+1}\le E^n$ en cada paso | sin el término antisimétrico |
| malla que se mueve | lo mismo, con la celda más pequeña registrada | el mismo |
| frontera abierta con flujo que se invierte | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale en lugar del que entra |
| pared elástica acoplada | la energía de fluido, pared e interfaz nunca supera la inicial | intercambio Dirichlet-Neumann explícito |
| fluido viscoelástico, λ y viscosidad extremas | $E^{n+1}\le E^n$ en cada paso | proyectar con los parámetros del paso nuevo |
| **solver completo**, presión que se invierte | energía cinética más la que salió ≤ trabajo de la presión | sin amortiguar lo que entra |
| escalar transportado | $\|c\|$ no crece con $a\cdot n=0$ | sin el término antisimétrico |

La fila «solver completo» se mide sobre la salida del propio programa con `benchmarks/energy/solver_energy.py` (o
`lesion_energy.py`), sin copiar su formulación. Es obligatoria para un solver que tenga su propio paso de flujo, y **cada
opción que cambia el paso cuenta como otro solver**: el modo Newton ganaba energía donde el normal no.

Paso a paso se mira $E$, no solo la energía cinética: en las coronarias con salidas que se mueven, dos o tres pasos de
200 devuelven a la sangre lo que guardaron las subescalas, y sin contarlas parecen una ganancia.

Esa medida es necesaria, no suficiente: lo que el solver disipa tapa una ganancia menor. Las impedancias de la aurícula
escondían una del 5 % del trabajo. Cuando importa, se suma también cada disipación y se exige que el balance cierre a
redondeo. Dos regímenes separan un esquema bueno de uno malo donde el caso normal no lo hace: viscosidad cien veces menor
(el esquema anterior usaba hasta 1,6 veces el trabajo; el actual, 0,98) y $\Delta t\gg\tau$.

**Dos mallas, no una.** Un esquema que pasa en una malla puede explotar en la siguiente: de los cuatro solvers planos de la
aurícula, todos estables con 48 × 8 celdas, dos explotan con 96 × 16. Antes de dar un solver por estable se repite la
prueba con la mitad de h, y el límite se da en números adimensionales (Courant, Weissenberg), no en pascales.

**Lo que la energía no ve.** Medido: usar la subescala de un paso antes o tomar la divergencia de la malla nueva no hace
explotar la energía. Se detectan con la recursión de la subescala y el flujo uniforme sobre malla móvil. La
estabilización de divergencia tapa la falta del término antisimétrico: ese control se hace sin ella. En un canal recto
lo que entra sale por el otro extremo: sin contar la energía que sale, el control de la frontera no fallaba.

Una energía que baja no prueba que la solución sea buena: un esquema demasiado disipativo también la baja. Por eso V2 va
acompañado de V3.

## 5. Reglas de formulación

**Flujo estabilizado**

- *Fronteras abiertas.* Con la normal hacia fuera, la convección deja $\frac{\rho}{2}\int_\Gamma (a\cdot n)|u|^2$. Lo que
  entra aporta energía sin cota, así que se amortigua $\max(-a\cdot n,0)$ en **toda** frontera con presión impuesta,
  entradas incluidas: `Copos::Flow::entering`. La convección, su mitad antisimétrica y la amortiguación usan **la misma
  velocidad**; en un paso de Newton, la del iterado, con su derivada (`Copos::Flow::enteringTangent`).
- *Subescalas.* Son ortogonales al espacio de elementos finitos: proyectarlas sobre él las borra. Se guardan por
  celda; en `ArterialLesion3D`, por punto de cuadratura.
- *Proyecciones retrasadas.* El término es $\sqrt{\tau^{n+1}}\,\Pi[\sqrt{\tau^n}\,b^n]$: se proyecta **antes** de actualizar los
  parámetros, y un término con velocidad convectiva se proyecta con la de su propio paso. Proyectar no aumenta una
  norma, así que un paso nunca recibe más de lo que guardó el anterior. Con $\tau\,\Pi[b^n]$ el viscoelástico ganaba
  hasta un 137 % en un paso. En una forma axisimétrica el producto de la proyección lleva el radio.
- *Orden 2 en el tiempo.* La proyección del último paso baja BDF2 a orden 1. Extrapolada lo recupera, pero ninguna
  extrapolación de orden 2 conserva esa cota y P1/P1 gana energía; la de una primera solución del mismo paso no ganó en
  ningún caso si esa primera parte de la última proyección. La velocidad que convecta también se toma del paso nuevo, con
  dos soluciones de Picard o una de Newton (Courant menor que 4): extrapolada, cambia el ritmo de una estela, y en P2/P1
  el término antisimétrico hace crecer las perturbaciones hasta que el flujo explota (`Copos/Flow/FlowIterations.h`). Con
  Reynolds de celda de varios cientos eso no basta: la forma antisimétrica es inestable con cualquier paso y necesita
  además la estabilización de la divergencia.
- *Parámetro de la presión.* Si se resta una proyección retrasada, $\tau_p$ incluye la inercia,
  $1/(\rho/\Delta t+\rho/\tau_1)$. Sin ella la presión de un flujo que acelera baja de orden 1 a 0,43, y en un canal
  pulsátil viscoelástico su error crece al acortar el paso. El término de $\nabla\cdot\sigma$ conserva $\tau_1/\rho$: con
  inercia su error sube.
- *Par P1/P1.* Resta la proyección del gradiente de presión, o una presión lineal deja de ser solución y el orden de la
  velocidad cae de 2 a 1.

**Malla móvil y fluido-estructura**

- Los dos lados de la interfaz usan una sola velocidad, $(d^{n+1}-d^n)/\Delta t$.
- Se intercambia la reacción variacional, $\lambda^k=\lambda^{k-1}+\alpha(u^k-\dot d^k)$, no una tracción proyectada.
- El orden de un paso particionado está en un solo lugar, `Coupling/ExplicitCoupling.h`: pared, malla, sangre y
  reacción. Un programa da sus cuatro piezas y no escribe el lazo. La excepción es
  `CoronaryArtery_Explicit_PoroElastic_MPI`, por la aceleración IQN: un cambio del orden se repite allí. Las condiciones
  de Robin y la reacción sí son las mismas en los dos programas poroelásticos, `Coronary/RobinInterface.h`. El método θ
  actualiza la reacción una vez más, antes de la sangre.
- θ pide una pared con Newmark γ ≥ 1. Con γ = ½ explota cuando la sangre pesa mucho más que la pared: radio espectral
  de hasta 1,41 por paso. El artículo no lo dice, porque su pared usa otro esquema. Robin-Robin admite cualquier γ ≥ ½
  y es el método por defecto, con tres correcciones por paso: disipa en la interfaz `α/2 |w − u|²` por paso, y θ no
  disipa nada. Con dos correcciones, θ puede explotar si la masa de la sangre es menor que 0,014 veces la de la pared.
- θ no se relaja: su reacción es la de la velocidad que la pared acaba de tener. Con Aitken explotaba.
- Con aceleración de la interfaz (IQN) la reacción y la velocidad extrapoladas ya no corresponden. θ usa entonces el dato
  que recibió la pared, $\lambda^*=g-\alpha\dot d$.
- Si la pared tiene más grado que la sangre, sus velocidades difieren dentro de cada cara en un $e$ de tamaño $h^2$ que no
  se va con las iteraciones, y la condición de Robin deja en la pared la carga $\alpha e$. La pared debe recibir
  $u+e$, con el $e$ de su última iteración. Medido con sangre P1 y pared P2: al multiplicar α por 10, un arranque
  convergido cambiaba un 7 %, y ahora menos de un 0,001 %. Los programas tienen paredes P1 y no lo necesitan.
- La aceleración ve la interfaz como un punto fijo $x=H(x)$: todo lo que pasa de una iteración a otra va en $x$. Con $e$
  fuera de $x$, el Newton de la pared dejaba de converger.
- Una pared que sale de una imagen ya está bajo presión. Se le da la tensión que equilibra esa presión
  (`Solid/Prestressed.h`): si solo se resta la carga, la pared se pandea en cuanto la presión baja de la media.
- Una tracción que se vuelve a integrar se obtiene de su carga con la matriz de masa de la interfaz. Dividir por el área de
  cada nodo cambia la carga: los acoplamientos explícito y monolítico diferían un 11 % en desplazamiento y ahora un 0,03 %.
- Fluido y pared arrancan en equilibrio: el primer caudal tiene que ser cero.
- El cambio de volumen y el flujo de la malla son los del paso completo (`MeshStepGeometry.h`), no $\nabla\cdot w$ en la
  malla nueva.
- Un tubo neo-Hookeano tiene una presión límite cercana a $\mu h/R$: se comprueba antes de culpar al solver.

**Cuadratura**

- Una función que se da como código no declara grado (un radio, una ley de viscosidad). La forma bilineal y la lineal
  eligen entonces órdenes distintos y dos términos que debían cancelarse no lo hacen. Se fija `setOrder` en los dos.
  Medido en la interfaz fluido-pared: con un punto de menos la energía llega a 2,3 veces la inicial.
- Tampoco lo declara un `VectorFunction` hecho de expresiones, aunque cada una lo tenga, ni `voigt()`. Rodin integra
  entonces la carga con el grado de la función de prueba. Daba hasta un 17 % de error en el esfuerzo de pared y un 60 % en
  el gradiente recuperado: órdenes 2K y 2K−1, siempre escritos.
- El residuo y su tangente llevan el mismo orden, o la tangente no es la derivada del residuo.
- Un integrador fusionado usa un solo orden para todos sus términos, el de la convección, 3K−1. En `CoronaryArtery` el
  término viscoso pasó así de orden 4 a 5, y los caudales y presiones cambian en 10⁻⁵ de su valor, no en el redondeo.
- No se ensamblan integrales multiplicadas por cero, ni una sola `Integral` para dos incógnitas.

**Log-conformación**

- Derivadas de la exponencial en forma cerrada (`LogConformation.h`), incluida la segunda en la tangente de
  $\nabla\cdot e^\psi$. Las diferencias finitas de autovalores fallan con $\psi$ grande.
- Límites obligatorios: ε = 0 da Oldroyd-B; λ → 0 da un fluido newtoniano de viscosidad η_s + η_p.
- El tensor de conformación $I+\frac{\lambda}{\eta_p}\sigma$ es definido positivo en todo fluido. Con $\psi$ lo es por
  construcción. La formulación en σ (`LeftAtrium2D_viscous`) lo pierde, con cualquier Δt, cuando λ·max|u|/H pasa de 0,4 (8
  celdas a lo ancho de un canal de semiancho H) o de 0,2 (16 celdas): desde ahí el resultado no es el de un fluido, aunque
  la energía no explote. Todo solver que use σ mide su menor autovalor y avisa.
- El acoplamiento semi-implícito (una iteración) no tiene ley de energía y pide un número de Courant max|u|·Δt/h menor
  que 4: explotó desde 4,9 en las tres mallas probadas. Para flujo fuerte se usa el solver implícito.

**Sistemas 0D**

- BDF2 con coeficientes de **paso variable**. Los uniformes, al cambiar Δt, dejan un error que no baja al refinar.
- Un paso rechazado se repite **entero** con el Δt menor: 3D, 0D, salidas y reloj. Repetir solo el 3D dejaba un 18 % de
  error en el caudal de ese paso.
- Residuo dividido por la escala de cada fila antes de medir la norma.

**Transporte de un escalar**

- Se verifica el operador (convección, difusión, reacción lineal genérica, estabilización) con soluciones
  manufacturadas. Sus constantes y términos de reacción están congelados.
- El término antisimétrico, en los solvers que lo tienen, actúa sobre $c-c_{in}$: sobre $c$, un escalar uniforme deja de
  serlo donde la divergencia discreta no es cero (en `Atrium` iba de 0,26 a 2,15 veces su valor). Dentro del residuo de
  SUPG da orden 2 aunque $\nabla\cdot a\ne0$, pero la norma de $c-c_{in}$ puede crecer; fuera, no crece nunca y el orden 2
  pide $\nabla\cdot a\approx0$.
- La historia de BDF y su término SUPG se integran con el orden de la masa: con un punto por celda queda un error
  multiplicado por $1/\Delta t$, que no baja al acortar el paso.

**Paralelo y dispositivo**

- Los campos de un bloque se leen con `Problem::getFieldOffset`, también el estado de SNES en cada iteración. Los
  desplazamientos globales solo valen con un proceso.
- `getDOFs()` puede devolver un búfer compartido: se copia antes de pedir otro.
- CPU y GPU fijan el mismo orden de cuadratura término a término.

## 6. Protocolo de rendimiento

1. **Perfilar primero** y optimizar lo que más pesa, medido.
2. **Contadores antes que tiempos**: iteraciones, ensamblados, evaluaciones, transferencias. No dependen de la máquina.
3. **Resultados idénticos**: mismas iteraciones, mismas cifras.
4. **Medir en igualdad**: misma máquina, malla y procesos, nada más corriendo, y repetir. Si la ganancia no supera la
   dispersión, se descarta.
5. **Una ganancia en CPU no es una ganancia en GPU.** Se dice dónde se midió.
6. **Rodin recorre la malla una vez por integral.** Una caché de los últimos puntos no sirve entre términos: un coeficiente
   caro se guarda para toda la malla y se invalida al cambiar el estado. Medido: 37 % menos de tiempo, mismas cifras.
7. **No factorizar dos veces casi la misma matriz.** En un paso acoplado se resuelve varias veces el mismo sistema.
   `Copos::Run::ReusedNewton` y `ReusedFactors` guardan la tangente o los factores y siguen resolviendo la ecuación
   actual con su tolerancia; si hacen falta muchas iteraciones, los rehacen. Medido en los programas FSI explícitos y
   poroelásticos: de 2 a 3 veces menos tiempo, mismas cifras.
   El solver vive fuera del bucle: uno nuevo por iteración repite el análisis de la matriz y pierde la solución de
   partida. `Copos::Run::solve(problema, prefijo)` crea uno y lo destruye, así que solo sirve para el arranque.
8. Lo que complica mucho el código por poca ganancia se rechaza y se anota, para no volver a intentarlo.

## 7. Trampas operativas

| síntoma | causa | remedio |
|---|---|---|
| varios ensayos a la vez van lentísimos | Open MPI los fija al mismo núcleo | `OMPI_MCA_hwloc_base_binding_policy=none` |
| `mpirun` se niega como root | protección de Open MPI | `OMPI_ALLOW_RUN_AS_ROOT=1`, `OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` |
| el compilador muere sin error propio | memoria: un driver grande usa de 3 a 5 GB | dos compilaciones a la vez como mucho en 15 GB |
| el driver no lee la malla, o CMake se detiene | puntero de Git LFS | `git lfs pull`; solo para compilar sin mallas, `-DRODIN_INSTALL_RESOURCES=OFF` |
| un merge limpio pierde una corrección | el archivo se dividió o movió en un lado | buscar por nombre cada función del otro lado |
| el jacobiano pasa con cualquier error | dirección demasiado pequeña | perturbación apreciable y control |
| `origin/<rama>` parece antigua | referencia local sin actualizar | `git ls-remote` |
| «terminado, código 0» y no hay resultado | el código es el del último comando | buscar en el registro la línea de éxito |
| un solver lineal no cambia la solución y no avisa | `Solver::KSP` parte de la última solución y no mira el motivo de parada; una carga 10⁵ veces menor «diverge» en la iteración 0 | `Copos::Flow::configureMassSolver`, que pone `ksp_divtol 1e30`, o partir de cero |
| un solver con la misma `rtol` es más rápido y menos exacto | GMRES y BiCGStab miden el residuo precondicionado; FGMRES, el que no lo está | comparar tiempos a igual error frente a una corrida con `rtol=1e-13`, no a igual tolerancia |
| dos corridas iguales con varios procesos difieren en los últimos dígitos | Scotch reparte la malla con varios hilos | `SCOTCH_PTHREAD_NUMBER=1` para comparar |
| un programa va con un proceso y aborta con varios | `MatSetOption` sobre una matriz MPI que aún no tiene tamaño | opción con prefijo (`mat_ignore_zero_entries`) y una prueba con dos procesos de cada programa |
| una opción no hace nada | está mal escrita y PETSc no avisa | leer el aviso del segundo paso (`warnUnreadOptions`) |
| y siguen difiriendo con Scotch fijo | MUMPS repartido suma los mensajes en el orden en que llegan | comparar con un proceso, o con `-pc_type redundant`: cada proceso factoriza la matriz entera |
| los solvers directos tardan varias veces más que en otra máquina | usan la BLAS de referencia | leer el aviso del arranque; instalar `libopenblas0-pthread` |
| una prueba pequeña tarda 20 veces más | un hilo por núcleo en cada proceso | `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` |

## 8. Registro de errores y lecciones

Lo que ya falló, de quien sea, para no repetirlo. Se añade una línea por lección, no por commit.

| qué pasó | cómo se vio | lección |
|---|---|---|
| Amortiguación de flujo inverso con el signo de la normal cambiado en la entrada, copiada en siete drivers de coronarias | balance de energía del término; la energía cinética explota | el signo se deduce de la normal, no del nombre de la frontera; una sola función |
| El jacobiano «pasaba» siempre | el control también pasaba | dirección apreciable y control obligatorio |
| Faltaba la segunda derivada de $e^\psi$ en la tangente de la divergencia | el error se estancaba en un bloque | mirar el orden por bloques |
| Derivada de volumen con la divergencia en la malla nueva | un flujo uniforme dejaba de serlo | la geometría se conserva con el paso completo |
| Subescala proyectada sobre el espacio de elementos finitos | la subescala guardada era casi nula | guardar por celda |
| Error de orden 1 del integrador al alternar Δt, solo visible en mallas de tiempo no uniformes | refinar no reducía el error | coeficientes de paso variable, prueba con pasos alternados |
| GCC 13 con `-O3` puso a cero un gradiente | la forma genérica y la especializada diferían | comparar dos caminos cuando un término desaparece |
| Un merge sin conflictos perdió cambios de un archivo dividido | buscar por nombre | compilar y probar tras cada merge |
| Un merge hizo un residuo 2,4 veces más lento sin cambiar un número | medición tras el merge | medir también después de integrar |
| Prueba de energía en malla móvil que explotaba con el esquema correcto | la malla de la prueba se invertía | registrar la celda más pequeña junto al resultado |
| Carga de interfaz integrada con menos puntos que la matriz | el caso con teorema ganaba energía | fijar el orden en los dos lados |
| Prueba de acoplamiento que crecía en línea recta | el sistema se ensamblaba una sola vez | si falla el caso que tiene teorema, el error está en la prueba |
| Los drivers poroelásticos arrancaban con −106 mL/min de caudal | en equilibrio el caudal debe ser cero | cuadratura común, paso de flujo compartido y tracción con la carga de la presión |
| Los mismos drivers explotaban o daban otra presión con dos procesos | comparar uno y dos procesos | el nivel V5 no se omite en un driver con MPI en el nombre |
| Los mismos drivers, y otros de coronarias, terminaban con código 0 aunque un sistema no convergiera | dejar un solver con una sola iteración | provocar el fallo de cada programa y mirar su código de salida |
| La presión de salida de `CoronaryArtery` en el CSV estaba 8500 Pa por debajo de la del campo 3D | compararla con la media del campo sobre la cara | lo que el CSV dice de un campo se compara con el campo |
| Las proyecciones retrasadas usaban los parámetros del paso nuevo en siete programas viscoelásticos | energía total en caja cerrada, seis regímenes | escribir la ley antes que el código |
| El esfuerzo de pared, y con él el TAWSS, sale bajo en $h/(2R)$ | tubo con solución exacta y tres mallas | la media del gradiente en las celdas de un vértice de pared no es el gradiente en la pared; se corrige con el balance de momento de esas celdas (`wall_shear=balance`) |
| Esfuerzo de pared P2 distinto en CPU y en dispositivo | comparar los dos caminos con P2, no solo con P1 | dos caminos que coinciden en P1 pueden diferir en P2 |
| Una prueba de transporte aceptaba factores equivocados en los coeficientes | alterar la fórmula y ver que seguía pasando | el orden no ve constantes: comparar también valores |
| Un orden de la presión salía alto porque el dominio encogía con la malla | dividir el error por el tamaño de la solución | dominio fijo en todo estudio de orden |
| Proyecciones tomadas con los parámetros del paso siguiente, también en `SplitSubscales` | energía de cada paso con sus propios parámetros: con Δt ≥ 3 crecía hasta un 2,8 % en un paso | se proyecta antes de actualizar; la prueba mide la energía que el paso guardó, no la que recibe el siguiente |
| El control de esa prueba cambiaba tres cosas a la vez y exageraba el defecto | repetir la medida con el código antiguo | el control es exactamente la fórmula antigua y nada más |
| Amortiguación de entrada integrada con orden 2K, y otra vez en malla móvil tras corregirla | entrada por entrada de la matriz contra el flujo exacto | `entering` y `meshTransport` declaran su orden; una corrección se prueba en cada forma de llamarla |
| El modo Newton amortiguaba lo que entra con la velocidad del paso anterior, en tres solvers | balance de energía del programa entero: 31 de 40 pasos la ganaban | un balance por cada opción, no solo por la de fábrica |
| Una prueba pasaba con un resultado que no era un número, y un programa seguía un paso más | inyectar un NaN, con uno y con dos procesos | un máximo puede perder un NaN, también el de PETSc entre procesos: se usa `benchmarks/Maximum.h`, `np.max` o `Copos::Run::getLargestEntry` |
| Cinco pruebas de energía recién escritas no se ejecutaban, sin aviso | leer la lista de `ctest -N`, no solo «100 % passed» | contar las pruebas: una que se omite en silencio no protege |
| Una corrección llegó a cinco programas y no a los otros ocho, que tenían su propia copia de la función | revisión del código ya unido | antes de corregir una copia, reunirlas en `include/Copos` (`MassSolver.h`) |
| Un solver pasaba la prueba de energía con un tensor imposible en el 44 % de los nodos | repetir la prueba con la mitad de h: explotaba, y el autovalor menor era negativo desde el cuarto paso | probar en dos mallas; medir también lo que debe tener signo |
| Un límite de velocidad fijo parecía una explosión del esquema | repetir el caso con los cuatro solvers: paraban todos en el mismo paso | leer por qué se detuvo un programa antes de decir que explotó |
| Un control dejó de fallar al mejorar el esquema o al declarar un orden | la suite completa tras el merge | un control fija sus órdenes de forma explícita; si deja de fallar se busca un caso más duro, no se quita |
| Un solver directo resolvía cada paso con los factores del primero y decía haber convergido | comparar LU con el iterativo | mirar la solución, no el mensaje |
| Una corrección comprobada solo en caja cerrada cambió la estabilidad del solver semi-implícito | energía del solver completo con presión que se invierte | probar también el programa entero, en su peor caso |
| Dos mallas que se mueven se pasaban los datos en el punto más cercano del espacio, no en la misma partícula | la potencia que sale de la sangre y la que entra en la pared diferían un 26 % | integrar la misma cantidad a los dos lados de la interfaz |
| Un equilibrio inicial de la pared que no convergía seguía adelante, con la carga a medias | exigir que Newton converja: la malla real se detiene | un cálculo que prepara a otro termina bien o detiene el programa |
| Un programa movía el corazón al revés que los demás | comparar el mismo caso en los cuatro programas | leer juntas las copias de una fórmula: la que discrepa se explica |
| El esfuerzo de pared con BDF2 usaba la velocidad que advecta el paso siguiente | canal con solución exacta: entre 0,5 y 1,4 veces | lo que se escribe de un paso se calcula con la velocidad de ese paso |
| El esfuerzo viscoelástico se imponía nulo también donde la sangre sale | canal desarrollado: 2,7 veces el esfuerzo de la pared | una condición de transporte se impone solo donde el fluido entra |
| El último ciclo quedaba incompleto cuando el paso no divide el período | contar ciclos en la salida | se cuenta el tiempo, no los pasos redondeados |
| Una opción mal escrita, o que ya nadie leía, no avisaba | dar al programa un nombre inventado | un nombre desconocido detiene el programa; una opción sin efecto se borra |
| En las salidas de la arteria el caudal era ∫u·n y la resistencia usaba el área de referencia, aunque la malla se mueve con la pared | el volumen de la luz frente al caudal, con la interfaz convergida: 20 % de error que no bajaba con más correcciones | en una frontera que se mueve el caudal es ∫(u−w)·n con el área actual; un error que no baja al converger está en las ecuaciones |
| Un solver lineal que terminaba con un código de error se daba por bueno: PETSc deja la razón en 0 | provocar el fallo del precondicionador | converger es una razón mayor que cero, y se mira también el código que devuelve `KSPSolve` |
| Los ensambladores de PETSc no aplicaban `PeriodicBC`, y no lo decían | el mismo problema con Eigen y con PETSc | un ensamblador aplica cada condición o la rechaza con un error |
| El método θ, estable en su artículo, explotaba con la pared de los solvers | la prueba de energía, no la de convergencia ni el tubo | un teorema vale para su esquema de tiempo: se repite la prueba de energía con el propio |
| Un solver P1/P1 nuevo corría sin estabilizar la presión: su factor vale 0 si no se pide, y ninguna prueba lo vio | leer el programa junto a otro que usa las mismas piezas | un programa nuevo se compara parámetro a parámetro con el anterior; la presión de cada nodo se mira contra la de sus vecinos |
| La aurícula con pared gruesa se deformaba 5 cm al bajar la presión; 40 pasos no lo mostraban | un latido entero | una prueba corta no ve un pandeo: la corrida pasa por la presión más baja del ciclo |
| Dos ramas que quitaban copias a la vez crearon tres pares de cabeceras iguales | buscar repeticiones otra vez después de unirlas | la limpieza se repite sobre el código ya unido |
| En la GPU el solver abortaba al ensamblar, después de compilar sin un aviso | comparar los kernels que lanza el programa con los que registra: faltaban 48 de 259 | los dos compiladores de CUDA pueden elegir ramas distintas; `dev/check_device_kernels.sh` lo comprueba sin tarjeta |
| La capa de pared se advectaba interpolando en el tetraedro que contiene el nivel: con la sangre parada el pie no era el propio nivel, sino una mezcla con los vecinos de la pared, y cada paso borraba un 10 % del gradiente | la prueba «advectar la capa de sangre que no se mueve no cambia nada», que exige cero exacto | una advección semi-lagrangiana sobre una superficie se resuelve en las coordenadas de la superficie; toda etapa de transporte lleva su prueba de desplazamiento nulo |
| Con el método θ, la aceleración cuasi-Newton actuaba dos veces en cada pasada del aneurisma: el caudal salía hasta un 100 % mal y el cambio de la pared decía que había convergido | comparar θ con Robin-Robin iterado hasta converger | acelerar solo donde se cierra la pasada (`Aneurysm/CouplingSweeps.h`); cada opción del acoplamiento se compara con la solución convergida |
| Tres pasadas fijas dejaban el acoplamiento del aneurisma sin converger, sin aviso | el volumen que cruza la pared y la energía de la interfaz con 3, 10 y 20 pasadas | iterar hasta una tolerancia y avisar al final de cuántos pasos no la alcanzan |
| La prueba de energía admitía un 2 % del trabajo de la entrada, que es casi todo presión media por volumen: pasaba sin la potencia viscosa | poner a cero un término de cada vez | la cota se compara con el término más pequeño que debe verse; calcular también la potencia de la estabilización hace que el balance cierre a 1e-11 |
| Un balance exacto no ve los datos de las fronteras: media presión del ventrículo, o una salida con los elementos de la otra, pasaban las nueve pruebas | introducir errores a propósito en el programa | comparar cada dato de frontera con su modelo corrido aparte, y dar valores distintos a las fronteras que se puedan confundir |
| Dos programas con distinta estabilización diferían un 6 % en energía, y no se sabía si eso era el paso de tiempo o un error | tres pasos de tiempo y la extrapolación a paso cero de cada uno | comparar los resultados extrapolados: la cota puede ser del 2 % y no del 6 % |
| La velocidad del pulso acertaba al 1 % porque dos errores se cancelaban con ese paso de tiempo | repetir con medio paso y un cuarto: 18,2, 17,3 y 16,7 m/s | un acierto se cree cuando mejora al refinar; separar el dato de la pared (compliancia) del de la sangre (inertancia) |
| La amortiguación tangencial de la entrada frenaba la velocidad absoluta en la GPU, no la relativa a la malla | arteria, malla y sangre que se trasladan juntas: la sangre no las seguía | toda prueba de malla móvil incluye el movimiento de cuerpo rígido |

## 9. Congelado

Se copia byte a byte y no se optimiza ni se reescribe: valores de parámetros, cinéticas y términos de reacción
(`include/Copos/Species`, `solvers/species`, `solvers/atrium/gpu/ptagx`), datos medidos (`*.dat`, `*.csv`) y bloques de
parámetros y forzamientos (`include/Copos/Ventricle/PoroelasticLV.h`). Aquí se corrige matemática y código. Una duda
sobre ese contenido se informa; no se cambia.

## 10. Conexión con Rodin y revisión mensual

COPOS vive en `copos/` y usa la biblioteca `src/Rodin` sin copiarla. Un cambio que sirva a toda la biblioteca se propone
en `develop`, no aquí. Los programas de `examples/Heart` viven ahora en `copos/` y se compilan con los ejemplos;
`RODIN_BUILD_COPOS=OFF` compila la biblioteca sin ellos. Esta rama también lleva cambios en `src/Rodin` (ensamblado, Heart, HDF5,
Kokkos, PETSc) que aún hay que proponer a `develop`; se ven con `git diff origin/develop -- src`. Antes de abrir esa propuesta se
da formato a `copos/` en un commit aparte (`dev/check_format.py --base origin/develop --fix`), sin tocar lo congelado:
hacerlo antes estorbaría al traer correcciones de las ramas, que tienen el formato antiguo.

Una vez al mes se traen las correcciones de las ramas de cada caso:

1. `git fetch origin '+refs/heads/*:refs/remotes/origin/*'`.
2. Integrar `develop` con un merge normal. Un archivo que allí siga en `examples/Heart` aquí está en `copos/`: Git sigue
   el cambio de nombre solo si el contenido se parece. Comprobar por nombre cada función nueva.
3. Para cada rama de la tabla, `git log --oneline <último revisado>..origin/<rama>` y clasificar: corrección numérica,
   mejora medida, modelo nuevo, sin relación.
4. Traer **solo** lo que traiga su prueba, o escribirla. Lo que no se pueda comprobar se anota como pendiente.
5. Compilar con `-DRODIN_BUILD_COPOS_TESTS=ON` y pasar `ctest -L copos` completo antes y después. Actualizar la tabla, el registro y este protocolo.
6. Una optimización como mucho, y solo si hay una que valga la pena. La lista de lo que falta está en el
   [manual](doc/manual/manual.pdf), en «Qué se puede mejorar». «Nada que cambiar» es un resultado válido.
7. Poner al día el manual: la ficha de cada programa que cambió.

La revisión trabaja en una rama propia y no reescribe la historia de nadie.

| rama | revisado hasta | estado en COPOS |
|---|---|---|
| `develop` | `f29b7d6d8f8` | integrada |
| `auditoria-modelos-0d` (ventrículo) | `c9df0812389` | integrada |
| `claude/lucid-sagan-w7sioe`, `model/AtriumKokkos` (GPU) | `2910ef17e80`, `af3769a944f` | integradas |
| `claude/modest-sagan-xeuwwe` (fluido-estructura) | `12c8d2e846b` | integrada |
| `claude/focused-keller-fie4ky`, `model/viscoelasticFluid` | `1ee2a30d35d`, `a5a5683ec54` | solo el código; las mallas de campaña (97 MB) quedan en su rama |
| `codex/coronary-ventricular-layers` | `df1ee5e49b6` | integrada: pared por capas |
| `model/Atrium` | `51f3dad12e9` | pendiente: su parte viscoelástica necesita antes las derivadas en forma cerrada |
| `model/AtriumFSI-VMS` | `2ac36bd02da` | pendiente: no cumple la conservación geométrica ni pondera las proyecciones |
| `CMBPEfluid` | `6d65a648117` | pendiente: muy detrás de `develop`; revisar por partes |
| `claude/project-thread-shlodf`, `atriumShell` | `086573292f9`, `b8630706620` | la activación, la ley activa y la circulación de `atriumShell` están en `KokkosAtriumElectromechanics`; la pared sigue siendo la membrana |
| `feature/AnisotropicEikonal` | `2417bf1741e` | pendiente: pertenece a la biblioteca, vigilar su paso a `develop` |

## 11. Cómo mejora este documento

Una regla entra cuando evitó o habría evitado un error real, y lleva su prueba. Sale cuando una prueba automática la
hace innecesaria. Si dos reglas se contradicen, se mide. Este documento debe poder leerse en diez minutos: al añadir,
se quita.
