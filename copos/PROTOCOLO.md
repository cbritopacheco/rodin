# Protocolo de COPOS

COPOS (corazón, probabilidad, optimización, vascular) reúne los solvers cardiovasculares construidos sobre Rodin. Este
documento dice **cómo se trabaja** en ellos: qué se comprueba, en qué orden y con qué criterio. Une los protocolos de
los cuatro proyectos de origen (ventrículo 0D, aurícula en GPU, interacción fluido-estructura y fluidos viscoelásticos)
y los sustituye cuando discrepan. El mapa de solvers está en [README.md](README.md); las reglas de escritura del código,
en [doc/agents](../doc/agents/README.md).

Se corrige en el mismo commit que haga falsa alguna de sus frases.

## 1. Las diez reglas

1. **Correcto antes que rápido.** Una mejora de tiempo nunca justifica perder una comprobación.
2. **Toda prueba lleva un control que falla.** Si ninguna formulación equivocada la hace fallar, no prueba nada.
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

Todo corre con `ctest --test-dir <build>/copos -L copos`. La tabla de qué prueba cubre cada solver está en
[benchmarks/README.md](benchmarks/README.md).

### Diferencias finitas, bien hechas

- Estado y dirección **aleatorios y de tamaño apreciable**. En reposo, o con un incremento casi nulo, términos enteros
  se anulan y la prueba pasa sin comprobarlos.
- Se mira **el orden, no un número**. Si el error se estanca, falta un término, y el bloque donde se estanca dice en qué
  ecuación.
- No se perturban los valores de Dirichlet.
- Las filas se dividen por su escala: en un sistema con pascales y metros, una fila pequeña desaparece en la norma.
- Un `if` o un término nuevos necesitan una variante que los active.

## 4. Protocolo de energía

Es la prueba principal de todo esquema estabilizado. Se hace en tres pasos.

1. **Escribir la ley.** Se prueba el paso con la propia solución y se suman los términos. Para el paso estabilizado de
   flujo, con subescala convectiva $s$, $X_c=\sqrt{\tau_c}\,\nabla\cdot u$ y $X_p=\sqrt{\tau_p}\,\nabla p$:

   $$E=\tfrac{\rho}{2}\|u\|^2+\tfrac{\rho}{2}\|s\|^2+\tfrac{\Delta t}{2}\|X_c\|^2+\tfrac{\Delta t}{2}\|X_p\|^2 .$$

2. **Separar lo que tiene signo de lo que no.** La viscosidad, la subescala y el término de entrada solo disipan. Las
   proyecciones retrasadas y la variación de $\tau$ en el tiempo no tienen signo garantizado: por eso hay que **medir**.
3. **Someterlo** donde es más difícil, durante cientos de pasos:

| caso | qué se exige | control que debe explotar |
|---|---|---|
| caja cerrada, sin fuerzas | $E^{n+1}\le E^n$ en cada paso | sin el término antisimétrico |
| malla que se mueve | lo mismo, con la celda más pequeña registrada | el mismo |
| frontera abierta con flujo que se invierte | energía cinética ≤ trabajo de la presión | amortiguar el flujo que sale en lugar del que entra |
| pared elástica acoplada | la energía de fluido, pared e interfaz no crece | intercambio Dirichlet-Neumann explícito |
| escalar transportado | $\|c\|$ no crece con $a\cdot n=0$ | sin el término antisimétrico |

**Lo que la energía no ve.** Medido: usar la subescala de un paso antes, proyectar sin $\sqrt\tau$ o tomar la divergencia de
la malla nueva no hace explotar la energía. Esos errores se detectan con la recursión de la subescala, el orden de
convergencia y el flujo uniforme sobre malla móvil. Y la estabilización de divergencia tapa la falta del término
antisimétrico: ese control se hace sin ella.

Una energía que baja no prueba que la solución sea buena: un esquema demasiado disipativo también la baja. Por eso V2 va
acompañado de V3.

## 5. Reglas de formulación

**Flujo estabilizado**

- *Fronteras abiertas.* Con la normal hacia fuera, la convección deja $\frac{\rho}{2}\int_\Gamma (a\cdot n)|u|^2$. Lo que
  entra aporta energía sin cota, así que se amortigua $\max(-a\cdot n,0)$ en **toda** frontera con presión impuesta,
  entradas incluidas: `Copos::Flow::entering`.
- *Subescalas.* Son ortogonales al espacio de elementos finitos: proyectarlas sobre él las borra. Se guardan por celda.
- *Proyecciones retrasadas.* Llevan $\sqrt\tau$ a los dos lados; así el término es un cuadrado y su energía telescopia.
- *Par P1/P1.* Resta la proyección del gradiente de presión, o una presión lineal deja de ser solución.

**Malla móvil y fluido-estructura**

- Los dos lados de la interfaz usan una sola velocidad, $(d^{n+1}-d^n)/\Delta t$.
- Se intercambia la reacción variacional, $\lambda^k=\lambda^{k-1}+\alpha(u^k-\dot d^k)$, no una tracción proyectada.
- El cambio de volumen y el flujo de la malla son los del paso completo (`MeshStepGeometry.h`), no $\nabla\cdot w$ en la
  malla nueva.
- Un tubo neo-Hookeano tiene una presión límite cercana a $\mu h/R$: se comprueba antes de culpar al solver.

**Cuadratura**

- Una función que se da como código no declara grado. La forma bilineal y la lineal eligen entonces órdenes distintos y
  dos términos que debían cancelarse no lo hacen. Se fija `setOrder` en los dos. Medido en la interfaz fluido-pared: con
  un punto de menos la energía llega a 2,3 veces la inicial.
- No se ensamblan integrales multiplicadas por cero, ni una sola `Integral` para dos incógnitas.

**Log-conformación**

- Derivadas de la exponencial en forma cerrada (`LogConformation.h`), incluida la segunda en la tangente de
  $\nabla\cdot e^\psi$. Las diferencias finitas de autovalores fallan con $\psi$ grande.
- Límites obligatorios: ε = 0 da Oldroyd-B; λ → 0 da un fluido newtoniano de viscosidad η_s + η_p.

**Sistemas 0D**

- BDF2 con coeficientes de **paso variable**. Los uniformes, al cambiar Δt, dejan un error que no baja al refinar.
- Residuo dividido por la escala de cada fila antes de medir la norma.

**Transporte de un escalar**

- Se verifica el operador (convección, difusión, reacción lineal genérica, estabilización) con soluciones
  manufacturadas. Sus constantes y términos de reacción están congelados.
- El término antisimétrico actúa sobre $c-c_{in}$ y entra también en el residuo de SUPG y en el de difusión transversal.

**Paralelo y dispositivo**

- Los campos de un bloque se leen con `Problem::getFieldOffset`. Los desplazamientos globales solo valen con un proceso.
- `getDOFs()` puede devolver un búfer compartido: se copia antes de pedir otro.
- CPU y GPU fijan el mismo orden de cuadratura término a término.

## 6. Protocolo de rendimiento

1. **Perfilar primero** y optimizar lo que más pesa, medido.
2. **Contadores antes que tiempos**: iteraciones, ensamblados, evaluaciones, transferencias. No dependen de la máquina.
3. **Resultados idénticos**: mismas iteraciones, mismas cifras.
4. **Medir en igualdad**: misma máquina, malla y procesos, nada más corriendo, y repetir. Si la ganancia no supera la
   dispersión, se descarta.
5. **Una ganancia en CPU no es una ganancia en GPU.** Se dice dónde se midió.
6. Lo que complica mucho el código por poca ganancia se rechaza y se anota, para no volver a intentarlo.

## 7. Trampas operativas

| síntoma | causa | remedio |
|---|---|---|
| varios ensayos a la vez van lentísimos | Open MPI los fija al mismo núcleo | `OMPI_MCA_hwloc_base_binding_policy=none` |
| `mpirun` se niega como root | protección de Open MPI | `OMPI_ALLOW_RUN_AS_ROOT=1`, `OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` |
| el compilador muere sin error propio | memoria: un driver grande usa de 3 a 5 GB | dos compilaciones a la vez como mucho en 15 GB |
| el driver no lee la malla | puntero de Git LFS | `git lfs pull`, o `-DRODIN_INSTALL_RESOURCES=OFF` |
| un merge limpio pierde una corrección | el archivo se dividió o movió en un lado | buscar por nombre cada función del otro lado |
| el jacobiano pasa con cualquier error | dirección demasiado pequeña | perturbación apreciable y control |
| `origin/<rama>` parece antigua | referencia local sin actualizar | `git ls-remote` |
| «terminado, código 0» y no hay resultado | el código es el del último comando | buscar en el registro la línea de éxito |

## 8. Registro de errores y lecciones

Lo que ya falló, de quien sea, para no repetirlo. Se añade una línea por lección, no por commit.

| qué pasó | cómo se vio | lección |
|---|---|---|
| Amortiguación de flujo inverso con el signo de la normal cambiado en la entrada, copiada en siete drivers de coronarias | balance de energía del término; la energía cinética llega a 10⁹ | el signo se deduce de la normal, no del nombre de la frontera; una sola función |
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
| Prueba pequeña al menos 7 veces más lenta | demasiados hilos para el problema | un hilo por prueba |

## 9. Congelado

Se copia byte a byte y no se optimiza ni se reescribe: valores de parámetros, cinéticas y términos de reacción
(`include/Copos/Species`, `solvers/species`, `solvers/atrium/gpu/ptagx`), datos medidos (`*.dat`, `*.csv`) y bloques de
parámetros y forzamientos (`include/Copos/Ventricle/PoroelasticLV.h`). Aquí se corrige matemática y código. Una duda
sobre ese contenido se informa; no se cambia.

## 10. Conexión con Rodin y revisión mensual

COPOS vive en `copos/` y usa la biblioteca `src/Rodin` sin copiarla. Un cambio que sirva a toda la biblioteca se propone
en `develop`, no aquí. `RODIN_BUILD_COPOS=OFF` deja Rodin como estaba.

Una vez al mes se traen las correcciones de las ramas de cada caso:

1. `git fetch origin '+refs/heads/*:refs/remotes/origin/*'`.
2. Integrar `develop` con un merge normal. Un archivo que allí siga en `examples/Heart` aquí está en `copos/`: Git sigue
   el cambio de nombre solo si el contenido se parece. Comprobar por nombre cada función nueva.
3. Para cada rama de la tabla, `git log --oneline <último revisado>..origin/<rama>` y clasificar: corrección numérica,
   mejora medida, modelo nuevo, sin relación.
4. Traer **solo** lo que traiga su prueba, o escribirla. Lo que no se pueda comprobar se anota como pendiente.
5. Pasar `ctest -L copos` completo antes y después. Actualizar la tabla, el registro y este protocolo.
6. Una optimización como mucho, y solo si hay una que valga la pena. «Nada que cambiar» es un resultado válido.

La revisión trabaja en una rama propia y no reescribe la historia de nadie.

| rama | revisado hasta | estado en COPOS |
|---|---|---|
| `develop` | `f29b7d6d8f8` | integrada |
| `auditoria-modelos-0d` (ventrículo) | `c9df0812389` | integrada |
| `claude/lucid-sagan-w7sioe`, `model/AtriumKokkos` (GPU) | `2910ef17e80`, `af3769a944f` | integradas |
| `claude/modest-sagan-xeuwwe` (fluido-estructura) | `12c8d2e846b` | integrada |
| `claude/focused-keller-fie4ky`, `model/viscoelasticFluid` | `d785f620948`, `a5a5683ec54` | solo el código; las mallas de campaña (97 MB) quedan en su rama |
| `codex/coronary-ventricular-layers` | `df1ee5e49b6` | ver el registro de integración del ventrículo |
| `model/Atrium` | `51f3dad12e9` | pendiente: su parte viscoelástica necesita antes las derivadas en forma cerrada |
| `model/AtriumFSI-VMS` | `2ac36bd02da` | pendiente: no cumple la conservación geométrica ni pondera las proyecciones |
| `CMBPEfluid` | `6d65a648117` | pendiente: muy detrás de `develop`; revisar por partes |
| `claude/project-thread-shlodf`, `atriumShell` | `086573292f9`, `b8630706620` | otra pared para la aurícula; se mantiene la membrana |
| `feature/AnisotropicEikonal` | `2417bf1741e` | pendiente: pertenece a la biblioteca, vigilar su paso a `develop` |

## 11. Cómo mejora este documento

Una regla entra cuando evitó o habría evitado un error real, y lleva su prueba. Sale cuando una prueba automática la
hace innecesaria. Si dos reglas se contradicen, se mide. Este documento debe poder leerse en diez minutos: al añadir,
se quita.
