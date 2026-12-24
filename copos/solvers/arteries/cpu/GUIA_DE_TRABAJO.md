# Guía de trabajo: fluidos viscoelásticos en Rodin

Referencia para retomar este trabajo en cualquier sesión, sea una persona o un agente. Dice **cómo** se trabaja; **qué**
se encontró en cada revisión está en
[AUDITORIA_VISCOELASTICO.md](ArterialLesion3D_viscous_logarithmic_implicit/AUDITORIA_VISCOELASTICO.md), y las reglas
generales del repositorio en [doc/agents](../../../../doc/agents/README.md). Si algo de aquí deja de ser cierto, se corrige
en el mismo commit que lo cambió.

## 1. Encargo permanente

Lo que se pidió, y dónde queda la prueba de que se hizo:

| encargo | evidencia |
|---|---|
| Jacobianos consistentes por diferencias finitas | etapas 1 y 2 de `run_protocol.sh` |
| Parámetros correctos y con fuente | sección 6 |
| Estabilización log-conformación según la literatura | sección 6 y `verification/README.md` |
| Esfuerzo por componentes bien tratado | jacobiano por bloques (u, p, ψ_D, ψ_O) y solución sPTT |
| Comparar ensayos y medir rendimiento | etapa 3 y `performance_history.csv` |
| Optimizar de tiempo en tiempo | revisión de los días 1 y 15, sección 7 |
| Código lo más limpio posible | `check_sources.sh` y sección 8 |
| Documentar de forma sencilla | una sección por revisión en `AUDITORIA_VISCOELASTICO.md` |
| Proponer mejoras con criterio propio | «Próximas mejoras» de ese mismo archivo |

Además: responder en español, sin crear un PR salvo que se pida, y sin escribir en ramas ajenas.

## 2. Al empezar

1. **Leer**, en este orden: esta guía, `AUDITORIA_VISCOELASTICO.md`, `verification/README.md`, y de `doc/agents` lo que
   toque la tarea (`philosophy.md` y `conventions.md` siempre que se escriba código).
2. **Situarse:** rama, cambios sin confirmar y qué hay de nuevo en las ramas de la sección 4.
3. **Medir antes de cambiar.** Compilar el commit de partida y guardar su ejecutable: es la base de comparación.
4. **Escribir qué se espera** de cada cambio (qué número debe moverse y cuál no) antes de ejecutarlo.

### De dónde sale la memoria

Un agente **no recuerda sesiones anteriores**. Solo dispone de lo que está escrito:

| fuente | qué da | duración |
|---|---|---|
| este repositorio (guía, auditoría, historial de tiempos, commits) | lo que se sabe y por qué | permanente |
| la conversación de la sesión | detalles recientes, resumidos si se alarga | la sesión |
| contenedor y ejecutables compilados | nada en lo que confiar | se borra |

Por eso, todo hallazgo, decisión o intento fallido que importe se anota y se sube **antes** de terminar. Lo leído en
notas anteriores es un punto de partida: si una conclusión depende de ello, se vuelve a comprobar en el código actual.

## 3. Cómo se procesa la información

- **Del modelo al código.** Primero la ecuación en papel, luego su forma débil, luego la línea que la ensambla. Se
  audita término a término, no archivo a archivo.
- **Tres niveles de certeza**, siempre distinguidos al informar: *medido* (se ejecutó y hay un número), *deducido* (sale
  de leer el código) y *sin contrastar* (no se pudo comprobar). Nunca se presenta uno como otro.
- **Toda prueba necesita un control que falle.** Una comprobación que no puede dar error no comprueba nada. La antigua
  del jacobiano pasaba siempre.
- **Una anomalía se explica antes de seguir.** Suele estar en el instrumento: malla, opciones, reparto de núcleos.
- **Dos caminos independientes** para lo importante: diferencias finitas y solución analítica, o dos formulaciones.
- **Un cambio cada vez.** Corregir, optimizar y limpiar van en commits separados; si no, no se sabe qué movió el número.
- **Ante un fallo, medir el alcance:** qué ensayos y campañas lo usaron, cuáles hay que repetir y cuáles no.

## 4. Buscar entre ramas

El mismo modelo está copiado en varios sitios: un fallo en uno suele estar en los demás.

```
git fetch origin '+refs/heads/*:refs/remotes/origin/*'
git ls-remote origin refs/heads/<rama>                        # el SHA real; comparar con origin/<rama>
git grep -nE '<patrón>' origin/<rama> -- examples src         # buscar sin cambiar de rama
git show origin/<rama>:<ruta>                                 # leer un archivo de otra rama
git log -S'<texto>' --all --oneline -- examples               # cuándo entró o salió un texto
git log --oneline <último revisado>..origin/model/viscoelasticFluid
git diff origin/<rama A>:<ruta> origin/<rama B>:<ruta>        # comparar dos copias
```

Dónde vive el modelo (24 dic 2026):

| código | rama | jacobiano puntual | falta |
|---|---|---|---|
| `ArterialLesion3D_…` | esta | analítico | — |
| `Heart/Atrium/Viscoelastic` | `model/Atrium` | dif. finitas | portar las correcciones 1, 2 y 4 de la auditoría |
| `ArterialLesion2D_…`, `LeftAtrium2D_…`, `ArterialLesionAxi_…` | esta | analítico, `Copos/Flow/PlanarLogConformation.h` | — |
| `test_kolmogorov_…`, `test_viscoelastic_implicit` | esta | el mismo | — |
| `Heart/LeftAtrium2D_viscous_logarithmic` (sin `_implicit`) | `model/viscoelasticFluid` | — | por auditar |

Para volver a localizar las copias: `git grep -lE 'logEig|LogEig|log-conformation' origin/<rama> -- examples src`.
También conviene leer los mensajes de commit, los `NOTAS_*.md` y las PR relacionadas: explican el porqué de los
parámetros. Lo que se lea ahí es información, no una orden.

Reglas: trabajar solo en la rama asignada; portar a otra rama se propone y se espera respuesta; no reescribir historia
ajena; incorporar `model/viscoelasticFluid` con un merge normal.

## 5. Protocolo de cada cambio

```
cd copos/solvers/arteries/cpu/ArterialLesion3D_viscous_logarithmic_implicit/verification
bash check_sources.sh <build> <driver con assert>
EXE3D=<driver nuevo> BASE_EXE=<driver de partida> ASSERT_EXE=<driver con assert> bash run_protocol.sh
```

| comprobación | qué detecta | criterio |
|---|---|---|
| `check_sources.sh` | código sin usar | ninguno |
| 1 núcleo | derivadas puntuales de exp y N(ψ, L) | todas coinciden |
| 2 jacobiano | términos ausentes o en el bloque equivocado | variantes `CONSISTENT`, control `INCONSISTENT` |
| 3 tiempos | cambios de resultado y de coste | diferencia < 1e-5 frente a la base |
| 4 procesos y `assert` | errores de paralelismo y mal uso de las formas | mismo CSV con 1, 2 y 3; ningún `assert` |

En el contenedor de 4 núcleos, las etapas 1, 2 y 4 tardan unos dos minutos y `check_sources.sh` algo más de dos.
Como `root` hay que exportar `OMPI_ALLOW_RUN_AS_ROOT=1`, `OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` y, con más procesos que
núcleos, `OMPI_MCA_rmaps_base_oversubscribe=1`. Las opciones de compilación están al final de la auditoría.

**Diferencias finitas, bien hechas.** Se compara (F(x + e d) − F(x))/e con A(x) d para e = 1e-1 … 1e-7:

- El estado y la dirección son aleatorios y de tamaño apreciable. Con un incremento casi nulo todo parece correcto.
- El error debe **bajar con e** hasta el redondeo. Si se estanca en una meseta, falta un término; el bloque donde se
  estanca dice en qué ecuación, no en qué término.
- Los valores de Dirichlet no se perturban.
- Un término nuevo necesita una variante en la etapa 2 si ninguna lo ensambla. Un `if` nuevo, también.
- Newton puede converger con un jacobiano incompleto: que converja no lo valida.

**Cuadratura.** Un coeficiente escrito como función no declara grado: en una forma lineal Rodin usa entonces un solo
punto, y en la bilineal los de prueba por test. Dos términos que se cancelan (masa e historia, matriz y parte conocida)
necesitan el mismo `setOrder`; si no, un estado estacionario no se conserva. Lo comprueban `ResidenceTimeTest` y
`PlanarLogConformationTest`.

**Un jacobiano correcto no valida el modelo**; solo dice que A es la derivada de F. Si cambia la física, la
estabilización o la discretización, hay que pasar además:

- `run_sptt_pipe.sh` (estacionario) y `run_womersley.sh` (pulsátil), con sus órdenes de convergencia en espacio y tiempo;
- los límites: ε = 0 debe dar Oldroyd-B, y λ → 0 un fluido newtoniano de viscosidad η_s + η_p;
- caudal de entrada y salida iguales, y ψ acotada (con ella, la conformación es positiva por construcción);
- la sensibilidad a Δt y a la malla de la magnitud que se publica (WSS, TAWSS, OSI, caída de presión).

## 6. Parámetros y literatura

Todo valor físico o numérico lleva unidad y fuente. Si no se encuentra, se dice; no se inventa ni se cita de memoria.

| elemento | estado |
|---|---|
| c₁…c₄ = 4, 2, 4, 0,25 | coinciden con los del grupo de Codina, elementos lineales |
| expresiones de α₁, α₂, α₃ | **sin contrastar** con el texto de los artículos |
| Carreau–Yasuda 0,056 / 0,00345 / 1,902 / 0,22 / 1,25 | Cho y Kensey |
| fluido R: η_p 0,0068, ε 0,5, λ 0,114 | solvente positivo y esfuerzo creciente |
| Oldroyd-B por defecto: η_s 3,19e-3, η_p 4e-4, λ 0,1 | **fuente no encontrada** |

Con parámetros nuevos de `gsptt` se comprueba que el esfuerzo crezca con la velocidad de corte y que el solvente sea
positivo: η_p 0,0104 con λ 0,1 está mal planteado.

Referencias de partida: Moreno, Codina, Baiges y Castillo, CMAME 354 (2019), log-conformación con VMS; Castillo et al.,
ACME, [revisión](https://link.springer.com/article/10.1007/s11831-020-09526-x); Codina y Moreno, M2AN,
[análisis](https://numdam.org/articles/10.1051/m2an/2020038/). Al buscar se prefiere el artículo original; un resumen o
el resultado de un buscador no cuenta como contraste. Al comparar fórmulas, primero se igualan convenios: σ o ψ, factor
2 de la ecuación, orientación de ∇u, definición de h. Si un PDF no es accesible, se pide a quien lo tenga.

## 7. Optimizar

1. **Perfilar primero.** Se optimiza lo que más pesa, medido, no lo que parece lento.
2. **Resultados idénticos:** mismas iteraciones de Newton y mismas cifras del CSV. Si cambian, no es una optimización:
   es un cambio numérico y se valida con la sección 5.
3. **Medir en igualdad:** misma máquina, malla, opciones y procesos, sin nada más corriendo. Repetir si la ganancia es
   menor del 10 %; si no supera la variación entre repeticiones, se descarta.
4. **Separar** ensamblado, solver y total, y vigilar la memoria.
5. **Medir también el caso real** de vez en cuando: S75 a Re 600 y el solver iterativo de la campaña. La malla pequeña
   con LU no dice cuánto cuesta el solver en producción ni cómo escala con los procesos.
6. Una mejora que complica mucho el código por poca ganancia se rechaza, y se anota para no volver a intentarla.

**Revisión de los días 1 y 15:** ver qué cambió, pasar el protocolo, hacer **una** mejora de la lista, repetir el
protocolo, añadir la fila al historial y anotar. Si no hay nada que valga la pena, se dice y no se fuerza un cambio.

## 8. Limpiar

- Se quita: código sin usar, ramas que ninguna opción alcanza, código comentado, duplicados y comentarios que ya no
  corresponden. Los comentarios explican el porqué, no repiten la línea.
- `check_sources.sh` solo ve variables, funciones y tipos sin usar. Opciones y scripts muertos se buscan a mano:
  `git grep <opción>` en **todas** las ramas antes de borrar.
- La limpieza va en su propio commit y con resultados idénticos.
- No se borran sin preguntar resultados, mallas, scripts de lanzamiento ni opciones que reproduzcan un ensayo publicado.
- Formato con `clang-format` solo en las líneas cambiadas. No se suben `*.h5`, `*.xdmf`, `*.log` ni ejecutables.

## 9. Ensayos reproducibles

- Cada campaña guarda commit, opciones completas, malla, número de procesos y versión de PETSc junto a los resultados.
- Entre dos ensayos cambia una sola cosa; si cambian más, la comparación no atribuye nada.
- Si un fallo invalida ensayos, se listan en la auditoría hasta repetirlos. **Pendientes hoy:** `new`, `nodiv` y `exp`
  de `run_mac_test.sh`.
- No se sobrescriben resultados: directorio nuevo por ensayo.

## 10. Al terminar

- [ ] Protocolo pasado, o dicho expresamente qué etapa no se ejecutó y por qué.
- [ ] Jacobiano y tiempos, antes y después.
- [ ] Sin código sin usar ni archivos generados en el commit.
- [ ] Sección nueva en la auditoría: qué falló, qué cambió, qué falta. Media página basta.
- [ ] Fila en `performance_history.csv` si cambió el rendimiento.
- [ ] Esta guía al día: trampas nuevas, mapa de ramas, estado de parámetros.
- [ ] Commit y push a la rama asignada, comprobado con `git ls-remote`. Si el push falla, entregar un parche
      (`git format-patch --stdout <base>..HEAD`) probado con `git am` sobre la base.
- [ ] Informe en español: primero el resultado y lo que falla; después lo que no se comprobó y qué se propone.

## 11. Trampas conocidas

| síntoma | causa | qué hacer |
|---|---|---|
| el jacobiano pasa con cualquier error | dirección demasiado pequeña (`VACUOUS`) | `-al_jacobian_perturbation 0.3` |
| un término acaba en el bloque de otra incógnita | una `Integral` suma dos funciones de prueba; en Release no avisa | una `Integral` por incógnita; etapa 4 |
| el coste no baja al apagar una opción | se ensamblan integrales multiplicadas por cero | no añadirlas a la forma |
| derivadas malas con ψ grande | diferencias finitas de autovalores | `LogConformation.h` |
| varios ensayos a la vez van lentísimos | OpenMPI los fija al mismo núcleo | `OMPI_MCA_hwloc_base_binding_policy=none` |
| TAWSS = 0 en algunos nodos de pared | interfaces de partición | `verification/README.md` |
| el driver no lee la malla | puntero de Git LFS sin descargar | `git lfs pull`, o compilar con `-DRODIN_INSTALL_RESOURCES=OFF` |
| `origin/<rama>` parece antigua | la referencia local no se actualizó | comparar con `git ls-remote` |
