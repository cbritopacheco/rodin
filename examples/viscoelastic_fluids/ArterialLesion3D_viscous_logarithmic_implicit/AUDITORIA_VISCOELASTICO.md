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
3. **D²exp en los drivers planos** `ArterialLesion2D` y `LeftAtrium2D`: su término de div σ no la lleva.
4. **Medir Newton en S75** (Re 600, fluido R) antes y después de la corrección 1, y **repetir los ensayos** sin ∂_tψ en la subescala, ahora que se ensamblan bien.
5. **Reducir `LogPoint`** (unos 3 KB por punto; la mitad solo la usa `exp`) y reutilizar la matriz de masa de las
   proyecciones.
6. **WSS por reacción** (residuo del momento) en lugar del gradiente recuperado, que es O(h) en la pared.
7. **TAWSS = 0 en las interfaces de partición** (véase `verification/README.md`).

### Compilar y ejecutar el protocolo

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DRODIN_USE_MPI=ON -DRODIN_USE_PETSC=ON -DRODIN_USE_SCOTCH=ON
ninja -C build ArterialLesion3D_viscous_logarithmic_implicit
BASE_EXE=<driver del commit de referencia> \
  bash examples/viscoelastic_fluids/ArterialLesion3D_viscous_logarithmic_implicit/verification/run_protocol.sh
```

Si faltan los recursos de Git LFS, añadir `-DRODIN_INSTALL_RESOURCES=OFF`. `BASE_EXE` debe admitir `-al_max_steps`, es
decir, ser de este commit o posterior.
