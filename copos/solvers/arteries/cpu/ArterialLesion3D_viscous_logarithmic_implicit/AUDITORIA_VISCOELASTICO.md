# Auditoría del modelo viscoelástico 3D

Registro corto de las revisiones del driver `ArterialLesion3D_viscous_logarithmic_implicit`: qué se comprobó, qué
cambió y qué falta. Cada revisión añade una sección. El protocolo es `verification/run_protocol.sh`
(descrito en `verification/README.md`), y los tiempos se acumulan en `verification/performance_history.csv`.

## 24 dic 2026 — primera revisión

Base de comparación: commit `a5a5683e` de `model/viscoelasticFluid`.

### Fallos corregidos

1. **Faltaba un término en el jacobiano de `psi_rb`** (la formulación por defecto). El momento contiene
   σ̃ = s Dexp_ψ[ψ̃], y se derivaba ψ̃ pero no Dexp_ψ. Se añadió D²exp[δψ, ψ̃]. La solución convergida no cambia.
2. **`-al_subscale_time_residual 0` ensamblaba mal** (`psi_rb` y `exp`). Una sola `Integral` sumaba funciones de ψ_D y
   de ψ_O, y Rodin la ensambla en el bloque de una de ellas; lo comprueba un `assert` que Release desactiva. La opción
   está apagada por defecto, así que las campañas no se ven afectadas. **Sí lo están los ensayos `new`, `nodiv` y
   `exp` de `run_mac_test.sh`**, que resolvieron un sistema equivocado: hay que repetirlos.
3. **La comprobación del jacobiano no detectaba nada.** Usaba el primer incremento de Newton, tan pequeño en un paso
   suave que los términos no lineales quedan al nivel del redondeo. Con `-al_jacobian_perturbation 0.3` el estado y la
   dirección son aleatorios, y se imprime un veredicto.
4. **El jacobiano puntual dN/dψ se calculaba por diferencias finitas** y perdía precisión con ε = 0 y ψ grande (error
   del 400 % para autovalores 15, −6, −12). Ahora es analítico (`LogConformation.h`).

Error del jacobiano (fila del momento, estado aleatorio, mejor `e`):

| variante | antes | ahora |
|---|---|---|
| `psi_rb` (defecto) | 8,8e-4 | 1,0e-9 |
| `psi_rb`, `-al_subscale_time_residual 0` | 8,9e-4 | 1,0e-9 |
| `exp` | 1,2e-9 | 1,1e-9 |
| `exp`, `-al_subscale_time_residual 0` | 3,8e-5 (ψ: 2e-3) | 1,1e-9 |

Las 12 variantes del protocolo dan `CONSISTENT`; el control, sin D²exp, da `INCONSISTENT`, como debe.

### Rendimiento

`pipe_verification_rf0.5`, fluido R, 3 pasos, 2 procesos, cuadratura de orden 2 (la de `run_3d.sh`):

| | Newton | ensamblado (s) | solver (s) | total (s) |
|---|---|---|---|---|
| antes | 12 | 50,8 | 14,2 | 67,0 |
| ahora | 12 | 30,8 | 12,7 | 45,5 |

El tiempo total baja 1,47 veces y el ensamblado 1,65, con resultados iguales en las seis cifras del CSV. En un ciclo
completo (20 pasos) baja 1,44 veces (484 s a 335 s), con diferencias de 1e-7 y 65 iteraciones de Newton en vez de 67:
en este caso suave el término que faltaba en el jacobiano apenas se nota; su efecto en S75 está por medir. La mejora de
tiempo viene de tres cambios: derivadas analíticas en vez de 24 problemas de autovalores perturbados por punto; no ensamblar integrales
multiplicadas por cero; y plegar el esfuerzo de la subescala en una matriz por punto e incógnita.

### Revisado y correcto

- Ecuación de ψ, coeficiente c = 2(1 − λ₀/λ), factor PTT, y esfuerzo σ = (η_p/λ₀)(exp ψ − I).
- Tratamiento por componentes: bloques D = (xx, yy, zz) y O = (xy, xz, yz), pesos 1 y 2 en los productos, divergencia de
  cada bloque y acoplamiento D–O. Lo confirma además el jacobiano por bloques.
- Constantes de estabilización c₁…c₄ = 4, 2, 4, 0,25, las del grupo de Codina para elementos lineales.
- Carreau–Yasuda 0,056 / 0,00345 / 1,902 / 0,22 / 1,25 (Cho y Kensey).
- Solvente de `gsptt`: positivo y con esfuerzo creciente para η_p 0,0068, ε 0,5, λ 0,114. Se confirma que η_p 0,0104 con
  λ 0,1 está mal planteado, y que 0,0072 con ε 0,2 queda justo en el límite.

### Observaciones sin cambio de código

- **Peso de u₃ (div σ) en `psi_rb`.** La ecuación de ψ es el doble de la de σ, y `psi` lo compensa con un factor 2 que
  `psi_rb` no lleva. Es consistente en ambos casos. En el tubo sPTT (h/D = 0,2) la diferencia es pequeña, así que se
  mantiene el valor actual; `-al_stress_div_scale 2` da el otro.

| u₃ | e_u | e_σ | e_G | e_τw | Newton |
|---|---|---|---|---|---|
| ×1 (actual) | 6,16e-2 | 1,35e-1 | 1,13e-1 | −4,3 % | 91 |
| ×2 | 6,20e-2 | 1,30e-1 | 1,13e-1 | −3,9 % | 91 |

- **Parámetros por defecto de `OldroydB`** (η_s 3,19e-3, η_p 4e-4, λ 0,1): no se encontró su fuente. Conviene citarla o
  usar siempre los del fluido R.
- **Sin contrastar:** las expresiones exactas de α₁, α₂ y α₃ de los artículos de Moreno, Castillo y Codina. Los PDF no
  eran accesibles desde el entorno; se verificó su consistencia, no su igualdad con el texto.

### Añadido al protocolo

- **`verification/check_sources.sh`:** código sin usar (hoy, ninguno) y un driver con los `assert` de Rodin activos.
- **Etapa 4:** mismos resultados con 1, 2 y 3 procesos, y un paso de cada variante con `assert`. El driver original
  aborta en `Sum.h` también con las opciones por defecto: la suma mal formada estaba siempre, multiplicada por cero.
  El actual pasa en las 13 variantes.
- **Forma de trabajar:** en `../GUIA_DE_TRABAJO.md`.

### Próximas mejoras

Por orden de beneficio esperado:

1. **Integrador de elemento propio** para la ecuación de ψ y las subescalas. El perfil ya es plano: el coste está en
   evaluar expresiones genéricas función a función.
2. **Portar las correcciones 1, 2 y 4 a `Heart/Atrium`** (rama `model/Atrium`), que tiene el mismo código.
3. **Medir Newton en S75** (Re 600, fluido R) antes y después de la corrección 1, y **repetir los ensayos** sin ∂_tψ en la subescala, ahora que se ensamblan bien.
4. **Reducir `LogPoint`** (unos 3 KB por punto; la mitad solo la usa `exp`) y reutilizar la matriz de masa de las
   proyecciones.
5. **WSS por reacción** (residuo del momento) en lugar del gradiente recuperado, que es O(h) en la pared.
6. **TAWSS = 0 en las interfaces de partición** (véase `verification/README.md`).

### Compilar y ejecutar el protocolo

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DRODIN_USE_MPI=ON -DRODIN_USE_PETSC=ON -DRODIN_USE_SCOTCH=ON
ninja -C build ArterialLesion3D_viscous_logarithmic_implicit
BASE_EXE=<driver del commit de referencia> \
  bash copos/solvers/arteries/cpu/ArterialLesion3D_viscous_logarithmic_implicit/verification/run_protocol.sh
```

Si faltan los recursos de Git LFS, añadir `-DRODIN_INSTALL_RESOURCES=OFF`. `BASE_EXE` debe admitir `-al_max_steps`, es
decir, ser de este commit o posterior.

## 24 dic 2026 — segunda revisión: copias planas, cuadratura y almacenes

Base de comparación: commit `16b288481`. Los pares «antes → ahora» se midieron con los dos ejecutables.

### Fallos corregidos

1. **Los solvers planos y el axisimétrico derivaban el núcleo por diferencias finitas.** Con ε = 0 y autovalores
   (27, −9,3) la derivada tenía un error relativo de 2,8e3. Los cinco programas comparten ahora las derivadas
   analíticas, en `Copos/Flow/PlanarLogConformation.h`, con el caso plano como ψ = diag(P, t).
2. **Faltaba D²exp en div σ** en `ArterialLesion2D`, `LeftAtrium2D` y los dos programas de convergencia. La solución no
   cambia; Newton sí: 126 → 97 iteraciones en 20 pasos de un canal con Wi = 1, y 196 → 101 con casi toda la viscosidad
   en el polímero.
3. **La historia se integraba con menos puntos que su masa.** Pasaba en la edad de la sangre, en el número de agregados
   de `owens` y en el SUPG de las especies de `LeftAtrium2D`: su coeficiente, escrito como función, no declara grado, y
   Rodin usaba un solo punto. Un estado estacionario no se conservaba, y el error crecía al reducir Δt. Con edad exacta
   x/U: 0,063 con 8 pasos y 0,097 con 16; ahora, menos de 1e-11 con cualquiera. **Las edades calculadas antes hay que
   repetirlas**; el flujo no cambia. La condición de ψ en la salida usa ahora la regla de su par, pero solo actúa si hay
   reflujo, y el caso medido no lo tiene.

La regla común de cuadratura mueve algo el esfuerzo máximo: 0,2 % en el canal plano con Wi = 1 y 0,02 % en el
axisimétrico (`H_axi_coarse`, ocho pasos, las mismas iteraciones). En un canal con esquinas la diferencia crece al
refinar (0,7 %, 1,2 % y 1,6 % en tres mallas): el máximo está en la esquina y no converge con ninguna de las dos reglas
(0,39, 0,63 y 0,84 Pa). Con los órdenes antiguos, el núcleo nuevo repite el CSV antiguo del canal cifra a cifra.

### Rendimiento

- **Almacenes por punto del driver 3D:** una tabla por polítopo sustituye a los dos mapas hash. Las búsquedas bajan
  del 3,8–4,9 % al 1,0–1,5 % de las muestras del perfil, en cuatro pares de ejecuciones de un paso con un proceso. En el
  tiempo total con 2 procesos la diferencia queda dentro de la dispersión. Mismo CSV, byte a byte, en la tubería de
  verificación y en 9 variantes de formulación y fluido en la malla de control.
- **Una subescala leída donde no se guardó** valía cero sin aviso; ahora el programa se detiene. Con la regla cambiada a
  propósito, el driver anterior terminaba con una caída de presión un 7 % distinta.
- **Axisimétrico:** sin mejora de tiempo medible.

### Añadido a ctest

- `LogConformationTest`: también el caso plano; el control son las diferencias finitas antiguas.
- `PlanarLogConformationTest`: jacobiano ensamblado contra diferencias del residuo; el control congela Dexp.
- `ResidenceTimeTest`: conserva la edad estacionaria; el control es la forma anterior.
- `ViscoelasticChannelTest`: órdenes 2,00 (u), 1,01 (u en H1), 1,98 (p) y 1,56 (σ) en dos mallas. El control
  `ViscoelasticChannelControl` entra con ψ = 0 y baja a 0,52 en p y 0,55 en σ.

A mano, `test_kolmogorov_viscoelastic` con L = 1, Wi = 2 y n = 16 y 32 converge con orden 2 al flujo exacto (u 1,65e-2 →
4,1e-3; c 1,74e-2 → 4,4e-3).

### Sin comprobar

- `LeftAtrium2D` con su malla y sus presiones, que están en Git LFS: solo se ejecutó en un canal sintético.
- `owens` contra una solución exacta. La nueva cuadratura de su historia mueve λ máximo un 2 % y la caída de presión un
  0,14 % en tres pasos en la malla de control.
- La condición de ψ en la salida con reflujo.
