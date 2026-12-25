# Cierre de pared para PTAGX-c v2.4: película multicelda con eliminación local

Banco plano 1D con la química real (`chemistry.inc`, sha256 `711b9c9c…7696`, coincide con el del procedimiento). Rama `claude/project-thread-n6cibb`, commit `d48de0b`. No se modificó ninguna tasa ni se añadió ningún parámetro bioquímico. No hay commits. No se portó nada a Kokkos.

Cada resultado lleva una etiqueta: **[R]** reproducido contra cifras del procedimiento, **[M]** medición nueva con este banco, **[E]** estimación o supuesto.

> **Actualización final: la numérica cerrada está en §10; el fundamento bioquímico en §11–§12** (la capacidad superficial de TM se reproduce y se separa en §12, con una alerta en cizalla alta y un error real en la rama volumétrica de la aplicación) (película G6/G4 móvil + banda exterior con corte fijo; el nivel de Xa solo como diagnóstico). La historia: §1 vale para lámina sin cizalla; §9 añade cizalla y nodos de Gauss; §10 cierra la banda exterior y responde a la pregunta del level set.
>
> **Actualización (ducto 2D, película móvil, Gauss).** La recomendación de §1 vale para la **lámina cerrada sin cizalla**. Con flujo, la película **no puede quedar fija**: error de hasta 31 % en el perfil ya a γ = 1 s⁻¹ y de varios miles de % a γ = 100 (§9). Con película **transportada**, **G4** (4 nodos de Gauss–Legendre, mismo estado y mismo coste de reacción que R4) sustituye a R4: converge con la malla donde R4 se estanca, y es mejor también en la lámina cerrada. **G6** es el candidato de precisión. Los cambios de tabla y de recomendación están en §9.

## 1. Recomendación

**Generalizar la película de una celda (A) a r celdas de pared, con el flujo J_X en la cara de pared y la misma eliminación local. Usar r = 4 por omisión.** A es el caso r = 1, así que se conserva como control.

| | A (r = 1) | **R4 (r = 4)** | P (malla P1 + banda) |
|---|---|---|---|
| Estado extra por nodo de pared | 7 | 28 | 0 |
| Sistema global | sólo sangre | sólo sangre | sólo sangre |
| Geometría necesaria | δ_a, S_a | δ_a, S_a | pesos de banda 3D (celdas cortadas) |
| Error máx. F(120 s), 240 escenarios | 9,4 % | **0,67 %** | 0,36 % (N = 48) |
| Error máx. F_banda(40 s) | 51,9 % | **3,8 %** | 1,5 % (N = 48) |
| Error máx. t_gel | 16,2 % | **2,3 %** | 11,4 %* (N = 48) |
| Error con N = 16 capas (F_banda 40 s) | 25,9 % | **4,3 %** | 6,2 % |
| ¿Baja con la malla? | no, meseta | meseta de 0,5–1,5 % | sí, a 0 |

\* El 11 % de P sale de escenarios de gel lento (200–400 s, E = 0,3), donde C(t) es casi plana en el umbral. F(120 s) coincide a 0,01 % en esos mismos casos. Lo trato como mal condicionamiento del observable, no como fallo de P.

Razones, ordenadas por peso:

1. **A tiene un error de cierre que la malla no corrige** [M]. Con N de 8 a 96 se queda en 8 % (F120), 25 % (F_banda 40 s) y 5–8 % en tiempos. Crece con δ/ℓ_X, justo en la estasis de la orejuela (δ → 68 µm).
2. **R4 converge al mismo continuo que P** [M]. R(r = 64, N = 192) y P(N = 384) dan F(120 s) = 74,2307 y 74,2312 nM en δ = 65 µm. La referencia no está sesgada hacia una familia.
3. **Es local.** P exige integrar celdas cortadas por la distancia a la pared en 3D (concavidades, trabéculas, δ variable). R4 sólo necesita δ_a y S_a, como A.
4. **Tolera mejor las mallas gruesas en F_banda y t_gel.** Con N ≤ 16 el error es 1,4–2,6 veces menor que el de P en F_banda(40 s) y 1,8 veces en t_gel. En F(120 s) P es mejor (0,70 frente a 1,25 % con N = 16). Ver §4.4.
5. **Coste pequeño** [E]. Con una malla extruida en capas normales, las celdas de pared son ≈ 5–8 % de las llamadas a `react`. Pasar de N = 48 a N = 24 capas ahorra más de lo que cuesta R4.

Alternativa: **P** es el método de precisión límite, pues converge a 0 sin meseta. Úsese como referencia de verificación en un ducto 3D, no como método de producción, mientras la integración de bandas cortadas no esté resuelta.

**Cuándo basta A.** Si los observables son el orden de respuesta a los tratamientos y F a 600 s, A es aceptable. Los 4 tratamientos conservan el orden en 330/330 pares (F120), 342/342 (F600) y 337/337 (t_gel) con **todos** los candidatos, A incluido. Para δ ≲ 27 µm (γ ≳ 10 s⁻¹), A da F120 ≤ 1,0 % y t_gel ≤ 8 %. Para localización o tiempo de depósito, o para δ > 40 µm, usar R4.

**Incertidumbre que ninguna malla reduce** [R]. La ubicación de la fuente de Xa (J_X/δ repartido frente a J_X en la pared) cambia F global hasta un 9,9 %, a δ = 65 µm. Es mayor que cualquier error numérico de R4 (≤ 0,7 %). Sólo la reduce un dato. R4 adopta el flujo en la pared. El mismo código admite `uniform` (fuente repartida) sin coste.

## 2. Algoritmo (generaliza 3.2)

Por punto de pared a, con celdas j = 1…r (1 en la pared, r junto a la traza), q_j = δ_a/r, y D común:

```text
g_j  = D / q                    # entre celdas
g_e  = 2 D / q                  # última celda -> traza del nodo i
B    = diag(q) + dt*(K_pelicula) + dt*g_e*e_r e_r^T      # r x r tridiagonal
v    = B^-1 e_r ;  eta = dt*g_e*(1 - dt*g_e*v_r)         # una vez
A[i,i] += eta                                            # una vez por conexión

cada paso, por especie:
    rhs_f = q*w*            ;  rhs_f[1] += dt*J_X   (sólo X)
    s     = B^-1 rhs_f                                    # r^2 operaciones
    rhs[i] += dt*g_e*s_r
resolver sangre
    w_d = s + dt*g_e*u_i*v                               # recuperación
reacción: sangre (chi=0, phi=1); cada celda con chi, phi de su propia T, fuente 0
```

Para r = 1 esto es exactamente el apartado 3.2 (η = m_w θ). Todo lo demás de 3.1, 3.3 y 3.4 queda igual. En producción, J_X pasa de `source = J_X/δ` a la fila 1 del lado derecho local.

## 3. Reproducción y verificación

**[R] Tabla 5.3 del procedimiento.** Las 30 cifras (A, D, U, R, P; δ = 26,57 y 65 µm; ×1 y ×30; 120 y 600 s; fila fina; histórico `extra=1`) se reproducen con error máximo 0,0007 %. Fuente: `repro_tabla53.csv`. El ZIP no estaba disponible, así que este banco es independiente y esa tabla es su validación.

**[M] Verificaciones** (`verificacion.py`):
- Eliminación local frente a sistema completo, con r = 1…4, celdas graduadas, Δt de 0,05 a 1 s: diferencia relativa 4,3e-16.
- Identidad de energía (3.4): residuo / E₀ = 3,6e-16.
- Control lineal de Xa: defecto 1,6e-13 (el procedimiento daba 1,31e-13).
- Invariantes no lineales en 24 corridas: G+M+F a 6e-14, M+F−C a 1e-16, (P+T−P₀)/P₀ ≤ 2e-13 (redondeo), c mínima 3e-184 nM.
- Δt de 0,025 a 1 s: positivo siempre. Los observables globales varían ≲ 2 %. El error de A es el mismo a cualquier Δt, así que es **error de cierre espacial** y no temporal.

**[M] Química 0D** (`test_quimica.py`) frente a `PTAGX_final.md` §6: t_C y t_F coinciden al 0,1 %. Queda un residuo de 0,04–0,09 s, que **no depende de Δt** y no sé explicar. No tengo su script de referencia, y no afecta a ninguna conclusión de este informe.

## 4. Mediciones nuevas

### 4.1 Barrido de 240 escenarios (`barrido_escenarios.csv`, `resumen_errores.csv`)
δ ∈ {10; 26,57; 40; 65} µm, j_X/j₀ ∈ {0,3; 1; 3; 10; 30}, 4 tratamientos (anti-IIa 34 nM, control, anti-Xa 2,4, warfarina 0,7), E ∈ {0,3; 0,8; 1}. N = 48, Δt = 0,1 s, extra = 0. Referencia R(64, N = 192, Δt = 0,025). Error máximo |%|:

| Modelo | F120 | F600 | F_banda 40 s | F_banda 120 s | t_gel | t_act |
|---|---:|---:|---:|---:|---:|---:|
| A | 9,39 | 2,42 | 51,9 | 21,8 | 16,2 | 12,9 |
| R2 | 2,33 | 0,60 | 16,5 | 6,4 | 5,5 | 4,9 |
| R3 | 1,09 | 0,41 | 6,8 | 3,1 | 3,6 | 2,5 |
| **R4** | **0,67** | 0,34 | 3,8 | 1,9 | 2,3 | 1,5 |
| R6 | 0,38 | 0,31 | 1,8 | 1,0 | 1,2 | 0,8 |
| P16 | 3,15 | 3,01 | 10,6 | 6,9 | 24,0 | 2,0 |
| P24 | 1,37 | 1,62 | 5,9 | 3,8 | 19,6 | 1,3 |
| P48 | 0,36 | 0,33 | 1,5 | 0,8 | 11,4 | 0,4 |

Medianas: A 0,6 / 5,8 / 3,1 % (F120, F_banda 40 s, t_gel). R4 0,11 / 0,55 / 0,23 %. Error de A por espesor (F120 / F_banda 40 s / t_gel): δ = 10 µm: 0,3 / 2,5 / 0,7 %. δ = 26,57: 1,0 / 11,8 / 8,0. δ = 40: 2,9 / 29,2 / 12,4. δ = 65: 9,4 / 51,9 / 16,2. Las celdas graduadas (ρ = 1,5–3) no ganan de forma sistemática, así que uso celdas uniformes.

### 4.2 Contraste analítico (`thiele_lineal.py`)
Xa lineal estacionario, con φ = δ/ℓ_X. Cociente de la media de Xa en A frente al exacto: 0,998 (10 µm), 0,988 (26,57), 0,976 (40), **0,950 (65, φ² = 0,92)**. Con r = 4: 0,9966 a 65 µm. El déficit de A ≈ φ²/12 concuerda en orden de magnitud con el error medido en Xa de la banda (−6 %) a δ = 65 µm. El error total de A es mayor porque la química no lineal amplifica la media.

### 4.3 Constante de Lévêque (`leveque_check.py`)
`filmThickness` usa c_L = Γ(2/3)/9^(1/3) = 0,651 para flujo de pared prescrito. Resolviendo la capa 2D con u = γy, el cociente numérico/fórmula converge a 1: 0,961, 0,981, 0,990 para 200, 400 y 800 puntos (primer orden). La constante es correcta.

### 4.4 Primer elemento de sangre (`estudio_h1.csv`, `estudio_malla_N.csv`)
Peor error entre F120, F_banda, t_gel y t_act, para δ = 26,57–65 µm:

| h1 (µm) | A | R4 | P |
|---:|---:|---:|---:|
| 5 | 25,6 | 1,8 | 1,0 |
| 10 | 25,9 | 2,3 | 2,5 |
| 20 | 26,8 | 3,8 | 6,0 |
| 40 | 31,2 | 9,9 | 27,2 |
| 80 | 45,3 | 27,0 | 13,1 |
| 160 | 60,7 | 45,6 | 51,7 |

La película **no rescata una malla gruesa**: con h1 ≳ 80 µm todos fallan, pues el gradiente de sangre (escala 50–250 µm) queda sin resolver. Regla práctica: h1 ≲ 0,4 δ_mín para P, y h1 ≲ 0,75 δ_mín para R4.

Con el mapa sinh (b = 1 mm), el máximo para N = 24 (h1 = 9,6 µm) es: R4 2,0 % y P 3,1 % en F_banda 40 s. Para N = 48: R4 1,5 % y P 0,8 %. N = 24 es un punto de partida razonable (en lugar de 48) si se usa R4. El procedimiento ya exige una prueba de resolución, así que esto sólo orienta.

### 4.5 Rutina histórica (`estudio_hist.csv`) [E]
Mi traducción 1D de `Chemistry::film` (película con sangre retrasada en el vecino interior) no es el operador 3D de producción. A δ = 65 µm, con N de 16 a 48, da F120 de −11,0 a −8,8 %, F_banda(40 s) de −30 a −26 % y t_gel de +11 a +9 %. Es peor que A simultánea (−8,0 %, −23 %, +7,6 %) y depende de N. Sirve sólo como indicio de que el cambio de partición temporal no es neutro.

## 5. Errores que cometí y qué cambió

1. **P daba 104,7 frente a 80,48 nM.** `np.ascontiguousarray` no copia: el mapa de sangre modificó y^d antes de calcular el mapa regulado. Lo detecté porque la tabla 5.3 era una prueba, y lo corregí. §4.2 del procedimiento exige que ambos mapas partan del mismo estado.
2. **Warfarina:** el P inicial debía ser (1−w)·P_ref. Lo corregí antes del barrido.
3. **Tiempos con muestreo de 1 s:** error de hasta ≈ 6 %. Pasé a interpolar el cruce de umbral en cada paso.
4. **Hipótesis H = 3D/δ para todas las especies:** la rechacé. Empeora (F_banda 40 s de −4 % a −10 %). El 2D/δ de A es el óptimo para una celda con flujo de pared, y el análisis de Padé lo explica (2D/δ para respuesta a flujo, 3D/δ para respuesta a traza).
5. **Hipótesis "P falla con δ pequeño":** falsa. Con δ = 3–10 µm queda ≤ 1,4 %. El outlier era el mal condicionamiento del umbral.
6. **Prueba de lavado tangencial (no válida):** apliqué λ = γy/ξ sólo a las celdas resueltas, con δ de Lévêque. Eso cuenta dos veces el lavado que ya codifica δ(γ), y sobreestima la pérdida convectiva real (en la capa de Lévêque u∂ₓc ≈ (u/3x)c). Con ella A sale 1–3 órdenes de magnitud mal a γ ≥ 100 s⁻¹, pero **eso es un artefacto del diseño**. No lo uso. R4 y P concuerdan con la referencia en ella, lo que sólo prueba coherencia entre cierres. Hace falta una referencia 2D (`estudio_wash.csv` queda como diagnóstico, no como evidencia).
7. **`capacity()` del histórico** omitía la película. Lo corregí antes de citar la sección 4.5.

## 6. Contraste con la literatura

Sólo pude leer resúmenes, no los textos completos.
- Kuharsky y Fogelson (2001, [Biophys J](https://pmc.ncbi.nlm.nih.gov/articles/PMC1301304)) suponen una capa fina bien mezclada. Es la hipótesis de A. Mi resultado cuantifica cuándo falla: φ = δ/ℓ_X ≳ 0,6, es decir, cuando la reacción compite con la difusión a través de la capa (criterio de Thiele).
- Leiderman y Fogelson (2011, [artículo](https://pmc.ncbi.nlm.nih.gov/articles/pmid/20439306)) resuelven la zona de reacción espacialmente. R_r con r → ∞ y P equivalen a esa descripción en 1D.
- Hansen, Arzani y Shadden (2019, [IJNMBE](https://doi.org/10.1002/cnm.3148)) piden mallas muy finas junto a la pared. Coincide con §4.4: la película no sustituye la resolución cercana a la pared.
- Lévêque, c_L: verificado numéricamente (§4.3).

## 7. Qué no se ha probado

- **Geometría 3D**: curvatura, trabéculas, δ variable a lo largo de la pared, cruces de normales, ALE. El banco es una lámina plana cerrada.
- **Transporte tangencial y cizalla real**: medido en un ducto 2D idealizado en §9; no en geometría 3D.
- **Hemodinámica de la orejuela y flujo normal en la interfaz** (apartado 5 del 6).
- **Datos experimentales.** Todo es contraste entre discretizaciones de la misma hipótesis.
- **Coste real en GPU** [E]: la fracción de celdas de pared supone malla extruida (≈ 1/(N+25) de los nodos). En una malla de tetraedros no estructurada será distinta.
- El ZIP `PTAGX_pared_pruebas.zip` y el chat enlazado no estaban accesibles. No tengo `anterior/`, `local_sinh.py` ni `desplaza.py`. Q-pies-w y SL-P1 (apartado 3.1) no están cubiertos: el banco es de difusión y reacción en reposo.
- Cota del procedimiento (1 % en F media, 2 % en el mapa): R4 cumple F con N ≥ 24. El mapa 3D no se evaluó.

## 8. Archivos

`bench1d.py` (banco), `chem.py` y `chem_shim.cpp` (química), `repro_tabla.py`, `verificacion.py`, `sweep.py` + `analiza_barrido.py`, `malla_h1.py`, `malla_N.py`, `mallas_dt.py {dt,hist,wash}`, `thiele_lineal.py`, `leveque_check.py`, `coste.py`, `test_quimica.py`. Requisitos: Python 3.12, NumPy, SciPy, pandas, g++ C++17. Reproducción: ver `README.md`.

## 9. Ducto 2D con cizalla, película móvil y nodos de Gauss

Pedido: reproducir por separado el banco de `PTAGX_pelicula_Gauss.md` y ensayar R4 fija, R4 móvil, G4, G6 y una referencia P1 resuelta con transporte en la franja. Sus programas y CSV no se ejecutaron: lo reproduje con mi propio ducto (`duct2d.py`, advección upwind implícita en x con nx = 80, Couette u = γy, canal 10 × 1 mm, parche activo [2,5; 7,5] mm con E = 0,8 y E = 0 fuera, ξ = 5 mm, δ = `filmThickness(γ, ξ)`, anti-IIa 0 y 34 nM, flujos ×1 y ×30, γ ∈ {0; 0,1; 1; 10; 100}). Mis nodos de película se desplazan con u = γ·y_nodo, pero con mi operador, no con su traslación exacta. Cambia el operador numérico, no el modelo.

**Verificaciones previas** [M]. Con γ = 0 el ducto reproduce la lámina 1D por columna (4 decimales). `repro_tabla.py` sigue en 0,0007 % tras añadir los nodos de Gauss. Equivalencia reducida/completa 6,5e-16 y balance de energía 3,6e-16. Un campo uniforme se conserva a 1e-18 con la traslación del caso pulsátil.

### 9.1 Reproducción de sus cifras [R]

Máximo, sobre 20 escenarios (γ × flujo × anti-IIa), de la discrepancia del perfil F_banda(x) frente a R64 móvil, que es su referencia (`ducto_gauss_metricas.csv`):

| Modelo | 10 s (mío / suyo) | 40 s | 120 s |
|---|---|---|---|
| R4 móvil | 20,77 / 20,77 | 6,42 / 6,60 | 6,57 / 6,73 |
| G4 | 9,71 / 9,71 | 1,75 / 1,86 | 1,89 / 2,02 |
| R8 móvil | 4,37 / 4,37 | 1,58 / 1,65 | 1,62 / 1,68 |
| G6 | 1,39 / 1,40 | 0,81 / 0,84 | 0,88 / 0,91 |

Con γ = 1, ×1, 34 nM, 120 s: R4 **fija** 31,2 % (suyo 31,23), R4 móvil 0,58 % (0,57) y G4 0,14 % (0,14). **Sus conclusiones se confirman en lo que dependía del cierre**: la película fija falla y G4 supera a R4 móvil en 20/20 escenarios. Las diferencias de 0,1–0,2 puntos a 40 y 120 s vienen de mi operador de advección en x.

### 9.2 Hallazgos que cambian la conclusión [M]

1. **La película fija ya falla a γ = 1** (31 %; a γ = 10: 330 %; a γ = 100: más de 4000 %). El error crece con γ porque el Xa de pared se acumula en la película en vez de ser arrastrado aguas abajo. Es el mismo orden que su resultado.
2. **Su referencia R64 móvil y la P1 resuelta coinciden hasta 0,2 %** a γ ≤ 1 y 0,6 % a γ = 10 (`R64mov` frente a `P1ref`). A γ = 100 la discrepancia llega a 4,3 %, pero eso es el error de la malla de sangre de P1 con N = 96, no del cierre (ver 3). Con malla igual, R64 y P1 dan el mismo resultado hasta 0,1 % también en flujo pulsátil. Su referencia no está sesgada por el cierre.
3. **R4 móvil se estanca con la malla; G4 y G6 convergen** (`ducto_conv100.csv`, referencia P1 con N = 384, dt = 0,00625 s, banda móvil; perfil F_banda a 120 s, γ = 100, ×30):

| N de sangre | 48 | 96 | 192 |
|---|---:|---:|---:|
| P1 | 51,6 | 12,9 | 3,1 |
| R4 móvil | 2,2 | 2,9 | **5,7** |
| G4 | 11,4 | 6,0 | 3,0 |
| G6 | 10,3 | 4,9 | 1,9 |
| R64 móvil | 9,3 | 4,0 | 1,0 |

   R4 parece el mejor con malla gruesa, pero es una cancelación de errores: no baja al refinar. A γ = 10, ×1 va de 0,2 a 0,95 y a 1,4 %. Es una meseta de ≈ 1–6 %, como el 1,5 % de F_banda que ya veía en 1D. G4 y G6 siguen a R64 (G6 ≈ 1,9 % frente a 1,0 % del límite R64 con N = 192). La referencia P1 tiene un error propio de ≈ 1 % con N = 384, por el escalado N⁻².
4. **A γ = 100 la malla de sangre domina todo.** P1 con N = 48 está a 52 % de la solución convergida, y con 96 a 13 %. Los cierres de película no lo arreglan: la película resuelve el reparto de masa dentro de δ, no el gradiente de Lévêque dentro de la sangre vecina. Un cierre exacto no sirve con un primer elemento grueso (confirma §4.4 y su prueba de una celda de 160 µm).
5. **G4 contra R4 en la lámina cerrada 1D** (240 escenarios, N = 48, `barrido_gauss1d.csv`, error máx. %):

| | F120 | F600 | F_banda 40 s | F_banda 120 s | t_gel | t_act |
|---|---:|---:|---:|---:|---:|---:|
| R4 | 0,67 | 0,34 | 3,76 | 1,90 | 2,26 | 1,54 |
| **G4** | 0,55 | 0,32 | **1,59** | 0,94 | 1,30 | 0,90 |
| R6 | 0,38 | 0,31 | 1,76 | 0,97 | 1,19 | 0,77 |
| G6 | 0,37 | 0,31 | 1,11 | 0,49 | 0,85 | 0,53 |

   G4 iguala a R6 con 4 celdas. Es mejor que R4 incluso sin flujo.
6. **Inversión de flujo** (γ(t) = media + amp·cos 2πt, T = 1 s, `ducto_pulsatil_metricas.csv`; δ de la media del ciclo de |γ|): con un traslado de signo libre, R4 fija da 8–53 %. R4 móvil y G4 quedan en 0,5–9,6 % frente a P1 fino, con el mismo valor que R64 móvil a 0,3 puntos (la diferencia con P1 es la malla N = 48, dt = 0,05). Con oscilación de amplitud 100, todos los modelos dan 18–46 % frente a P1 fino (N = 192), pero P1 N = 96 también da 6–24 %: es la malla (N = 96, dt = 0,025, `p2.py`: G4 8,47 %, P1 8,34 %, R64 8,37 %, a N = 96).
7. **Parche no uniforme.** El parche [2,5; 7,5] mm con E = 0 aguas arriba y abajo no cambia nada de lo anterior. Además, el barrido 2D de H = 3 mm con escalón de E (0,8 → 0,3), γ ∈ {1, 10, 100}, ×1, ×10, ×30 (`ducto_resultados.pkl`, `ducto_metricas.csv`) da el mismo orden: A fija 13 / 385 / 11250 % en D (γ = 1/10/100), R4 fija 14 / 352 / 8602 %, A móvil 4,8 / 27 / 75 %, **R4 móvil 0,3 / 1,3 / 5,3 %**, P1 N = 48 0,3 / 2,4 / 23 %. El tiempo de activación (mapa) tiene mediana de error 0,20 % con R4 móvil y 9 % con A fija; el umbral desajustado en 3 de 1390 columnas con R4 móvil.
8. **Sensibilidad a δ** (γ = 10, ×1; `regulacion_delta.csv`): F(120 s) cambia +45 % (δ = 15 µm) y −30 % (δ = 65 µm) frente a δ = 26,57 µm, igual en P1 y G4 (±1,2 puntos). **Sin regulación** (χ = 0, φ = 1), F no cambia con δ (0,0 % en P1 y 0,8–0,9 % en G4). La dependencia con δ es toda regulación (trombomodulina, proteína C) en la zona de reacción, no un artefacto del cierre. Si δ fuera una incertidumbre geométrica, entra en F con ese peso.

### 9.3 Recomendación revisada

- **Para cizalla (ducto, orejuela): película móvil con nodos de Gauss, G4 por omisión** y **G6 como candidato de precisión**. G4 tiene el mismo estado (4 niveles × 7 especies) y el mismo coste de reacción que R4, y sólo cambia posiciones, masas (w_i δ) y conductancias.
- **R4 uniforme queda sólo para sin flujo** (lámina cerrada, estasis). Con flujo se estanca. En lámina sin cizalla, G4 también es mejor.
- A y R4 fijas **no** son aceptables con cizalla.
- Coste [E]: G4 requiere desplazar la película con la velocidad del nivel (7 escalares por nivel). En 3D hace falta la conectividad tangencial en la pared y una regla para δ variable. Esto no es gratis y no afirmo ventaja de coste en GPU: no medí nada de GPU.
- La malla de sangre sigue siendo la limitación a γ ≳ 30. Ni G6 la corrige.

### 9.4 No hecho en esta ronda
- Ítems 2 y 3 del documento (flujo normal en el techo con δ variable, capacidad dependiente del tiempo): sólo medí la dependencia con δ (§9.2.8).
- Incertidumbre temporal del umbral de gel en el ducto: sólo la mediana y los desajustes en el mapa de activación.
- Parches asimétricos aguas arriba/abajo por separado, y su prueba de una celda de 160 µm (no la repetí).
- 3D, datos y GPU, igual que §7.
- Hay un pequeño error mío: el barrido 2D usó dt y N distintos en candidatos y referencia a γ = 100, donde la malla domina (§9.2.4). Las cifras de γ = 100 de §9.2.7 son más débiles que las de γ ≤ 10.
- Scripts: `duct2d.py`, `ducto_barrido.py`, `ducto_analiza.py`, `ducto_gauss.py`, `analiza_gauss.py`, `sweep_gauss1d.py`, `ducto_pulsatil.py`, `analiza_pulsatil.py`, `ducto_conv100.py`, `regulacion_delta.py`.

## 10. Banda exterior, nivel de Xa y modelo final

Pedido (documento `PTAGX_nivel.md` + pregunta sobre un *level set* en la película): ¿puede el perfil de Xa informar a la malla de la capa límite? Reproduje su banco con mi ducto (sus programas no se ejecutaron) y completé las pruebas que su documento deja pendientes. Scripts: `nivel_malla.py`, `nivel_repro.py`, `nivel_final.py`; datos: `nivel_repro.csv`, `nivel_final_ABCD.csv`. `bench1d.Slab` acepta ahora `bmesh=(centros, masas)`: sangre por celdas centradas (la tabla 5.3 sigue en 0,0007 %).

### 10.1 Reproducción de su banco [R]

Su banco: canal 10 × 1 mm, parche [2,5; 7,5] mm (E = 0,8), película G6 móvil en [0, δ] y 8 puntos exteriores en [δ, δ+160 µm] según la regla; referencia R64 + 48 celdas graduadas; 40 escenarios + 6 finos. Con mi operador de advección:

| Regla exterior | mediana 120 s (mía / suya) | máx 120 s | máx fino |
|---|---|---|---|
| G8 | 0,876 / 0,888 | 7,41 / 7,49 | 7,64 / 7,57 |
| **doble_delta (corte fijo en 2δ)** | **0,431 / 0,439** | **3,02 / 2,91** | 3,25 / 3,17 |
| doble_nivel (corte en δ+ℓ_X) | 0,443 / 0,453 | 13,99 / 14,59 | 15,23 / 15,64 |
| doble_pared (corte en δ+h_X) | 0,498 / 0,508 | 5,48 / 4,85 | 5,46 / 5,12 |
| doble_XM | 0,698 / 0,693 | 13,81 / 14,59 | 15,23 / 15,64 |
| sinh_delta | 0,497 / 0,504 | 3,54 / 3,59 | 3,98 / 4,02 |
| sinh_nivel | 0,477 / 0,483 | 3,08 / 3,04 | 3,47 / 3,46 |

Coinciden además: el corte fijo mejora a G8 en 38/40 casos (38/40 suyo); sus máximos a 10 y 40 s, 1,65/2,92 frente a 1,45/2,73 suyos; ℓ_M ≥ 160 µm en 15/40 casos (15 suyo); h_X a γ = 1 con mín/med/máx 18,08/47,07/54,21 µm (17,99/47,06/54,23 suyos); y el mecanismo del peor caso de `doble_nivel`: a γ = 100, ×30, el piloto da ℓ_X = 7,98 µm (7,54 suyo) y dedicar 4 de 8 puntos a esos 8 µm deja 4 para los 152 restantes.

### 10.2 Respuesta a la pregunta del level set [M]

**Sí se puede medir; no conviene retroalimentarlo a la malla.** La función de nivel φ_X = X − X_b − (X_w − X_b)/e con la convención 1/e es barata (no exige transportar otra variable) y reproduce bien el alcance real del Xa, que difiere de δ (a γ = 1, h_X va de 18 a 54 µm con δ = 39,4 µm). Pero usarla para **colocar la cuadratura** pierde frente al corte geométrico fijo en los extremos: 14,0 % frente a 3,0 % a cizalla alta. La razón es estructural, no de implementación: ℓ_X se hace pequeña justo cuando el lavado es fuerte, y concentrar puntos ahí desarma la resolución del resto de la banda, donde M y la trombina siguen teniendo estructura (ℓ_M > 160 µm en 15/40 casos). Queda como **diagnóstico**: detectar columnas donde h_X ≫ δ o h_X ≪ δ avisa de que una sola longitud describe mal la pared, sin tocar la discretización.

### 10.3 Pruebas de cierre que su documento dejaba pendientes [M]

Todas con referencia R64 móvil + 48 graduadas a iguales nx y dt (`nivel_final_ABCD.csv`).

1. **Variantes de la regla** (40 escenarios): el corte en 2δ con grupos 4+4 es el óptimo probado. Corte en 3δ: mediana 1,19 (peor). Repartos 5+3 y 3+5: 0,61 y 0,59 (peores). Nada supera a doble_delta (0,43).
2. **Película G4 frente a G6** con la misma banda: G4 da mediana 0,60 y máx 4,0 % a 120 s, pero 9,7 % a 10 s. **El transitorio temprano exige G6** (1,65 % a 10 s); si solo importan 40–120 s, G4 vale.
3. **Flujo pulsátil e inversión** (γ(t) = media + amp·cos 2πt, T = 1 s; osc10, osc30, 3±30, 10±10; ×1 y ×30): las reglas fijas aguantan. doble_delta máx 2,4 %, sinh_delta máx 1,7 %, sin fallo nuevo. La fragilidad del nivel no se probó aquí porque ya quedó descartada en estacionario.
4. **Espesor de la banda b**: con b = 80 µm todo ≤ 3,7 %. Con b = 320 µm, G8 se desploma (22,7 %), doble_delta sube a 5,1 % y **sinh_delta es la más robusta frente al aumento de b (3,0 %)**, porque gradúa con escala δ independiente de b. Es error de discretización, no inestabilidad: con m_i > 0 y g_i > 0 la matriz implícita conserva la estructura de M-matriz. El b = 160 µm de su banco no es universal: si la banda ha de ser gruesa, usar sinh_delta.
5. **Refinado por separado** (γ = 100, ×30): dt de 0,1 a 0,025 no mueve el error (3,00 → 2,87) y nx de 80 a 320 tampoco (3,00 → 2,91): **el ≈3 % restante es resolución normal de la banda**. Con 16 puntos (8+8, mismo corte) baja a 0,96 %; pasar la película de G6 a G8 solo da 2,6 %.
6. **Contraste cruzado y activación**: el candidato coincide con la familia P1 resuelta independiente a 0,24–1,93 % (γ ≤ 10); a γ = 100 la diferencia (5–10 %) es el error de malla propio de P1 N = 96 ya medido en §9. Mapas de tiempo de activación frente a la referencia: mediana 0,07–0,08 %, máx 1,0 %, 0 desajustes de umbral en 480 columnas.

### 10.4 Modelo final

Columna de pared, de la pared hacia la sangre:

1. **Película móvil en [0, δ]** con **nodos de Gauss–Legendre**: posiciones q_iδ, masas w_iδ, conductancias D/(y_{i+1}−y_i), último nodo unido al primer punto exterior. **G6** por omisión en el banco (y siempre que importe t ≤ 10 s); **G4** como variante económica para observables a 40–600 s. J_X en la cara de pared; eliminación local idéntica a R_r; **regulación χ/φ solo en [0, δ]**; cada nodo se transporta con u(q_iδ); δ = `filmThickness` con la media del ciclo de |γ|.
2. **Primera banda exterior [δ, δ+b]**, si la malla de sangre es gruesa: con b ≈ 160 µm, **8 puntos en dos grupos de Gauss de 4 con corte fijo en 2δ** (doble_delta, máx 3,0 %); con 16 puntos, 1,0 %. Si b ≳ 300 µm, **graduación sinh de escala δ** (sinh_delta, la más robusta frente al aumento de b: 3,0 %; doble 5,1 %, G8 22,7 %). Estos puntos son celdas de sangre normales (sin regulación), también advectadas con u(y_i).
3. **Resto de la sangre**: celdas geométricas (8 µm × 1,25) o la malla graduada del proyecto. A γ ≳ 30 la malla de sangre sigue siendo el límite (§9.2.4); ningún cierre de pared lo corrige.
4. **El nivel de Xa queda como diagnóstico** (§10.2), nunca como entrada de la malla ni de la química: sustituir δ por h_X en la regulación cambiaría el volumen regulado y reabriría la validación (lo advierte su §2 y no lo probé).
5. Verificación: P1 resuelta (o R64 + banda graduada fina) como referencia, nunca como producción.

Esto deja sin cambios la conclusión de §9 (película fija inaceptable con cizalla; Gauss mejor que uniforme a igual estado) y la de §1 para lámina sin cizalla (donde G4 también supera a R4).

### 10.5 No probado
- Pared curva, 3D, aurícula, datos fisiológicos, GPU (igual que §7/§9.4). El remapeo conservativo Q_ij de su §2 (puntos móviles durante la simulación) queda aplazado, como su propio documento decide.
- Las variantes con piloto a 10 s (doble_XM10, doble_X10) y el corte 2δ con piloto: solo probé el corte 2δ estacionario (peor).
- Sensibilidad de la convención 1/e a otros niveles.
- La equivalencia de mis cifras con las suyas es a mi operador de advección (upwind implícito frente a su traslación exacta); en estacionario introduce 0,1–0,6 puntos de diferencia en los máximos.

## 11. Fundamento bioquímico del espesor regulado

Pedido (revisión del colaborador): δ determina a la vez el alcance del transporte de Xa y la extensión de la regulación por trombomodulina (TM) y proteína C, sin justificación de que ambas longitudes coincidan. Su prueba: variar solo el espesor regulado a 0,9δ/δ/1,1δ (γ = 10, ×1, 34 nM, 120 s) cambia F en +7,81/−6,46 %. Scripts: `regulacion_fundamento.py` → `regulacion_fundamento.csv`. Nada de `chemistry.inc` se tocó: χ y φ se recalculan con las fórmulas del propio código (φ reconstruida desde χ coincide con `chiphi` a 1e-16) y solo cambia la geometría de aplicación.

**Qué son χ y φ en el código.** χ = b·K_TM/(K_TM+T), b = 1 − 0,7E, es una *partición de equilibrio* («a partition, not a sink»): la fracción del T local retenida por TM, con saturación K_TM = 10 nM. φ = (1 + r_C·χ·d/K_TM)⁻¹ es el freno de proteína C. Ambas se aplican por volumen en [0, δ]: la capacidad total de TM por unidad de área resulta ser Σ_TM ∝ χ·δ_reg, creciente con el espesor regulado y, vía δ(γ), **decreciente con la cizalla**. Fisiológicamente la TM es una proteína de membrana endotelial: su densidad superficial σ_TM la fija el endotelio (y su estado: b = 1 − 0,7E ya codifica que el endocardio activado expone menos TM), no el flujo.

### 11.1 Mediciones [R/M]

Ducto del banco del nivel (p1, N = 96, dt = 0,05, nx = 80), F media del canal a 120 s:

| Prueba | Resultado |
|---|---|
| T1 [R] espesor regulado 0,9δ/1,1δ, cierre actual (γ=10, ×1) | **+7,73 / −6,41 %** (revisor: +7,81/−6,46) |
| T1 con aporte ×30 | ±0,4 % (revisor: ≈0,4 %) |
| T2 [M] ídem conservando Σ_TM = χ·δ (χ′ = χ·δ/δ_reg) | **no colapsa a ×1**: −5,3/+5,6 % (cambia de signo); a ×30 sí: ±0,13 % |
| T3 [M] ancla de Σ_TM frente a γ: Σ ∝ δ(γ) (actual) frente a Σ = χ·ℓ_X fija (estasis) | F cambia **−12 % (γ=1), −80 % (γ=10), −93 % (γ=100)**, con y sin anti-IIa |
| T4 [M] alcance del freno φ hasta 2δ y 4δ (χ fijo en δ) | −0,26 / −0,27 %: **irrelevante** |

### 11.2 Lectura

1. **La sensibilidad del régimen marginal es estructural, no solo de magnitud.** A ×1 (cerca del umbral de ignición) ni el cierre actual ni la conservación ingenua de capacidad son insensibles al espesor regulado (±6–8 % y ±5,5 % con signo opuesto); el valor depende de *cómo* se reparte la TM, no solo de cuánta hay. A ×30 (régimen saturado) todo es insensible (≤0,4 %). La incertidumbre es del régimen y supera el error numérico que §10 dejó en <1 %: el revisor tiene razón.
2. **El ancla de Σ_TM frente a γ es la palanca grande.** El cierre actual hace que la capacidad reguladora caiga con la cizalla (Σ ∝ δ(γ) ∝ γ^(−1/3) en el término de Lévêque); si la física correcta es σ_TM constante de superficie, F a γ = 10–100 estaría sobreestimada en un factor ≈5–14 en el régimen marginal. **La respuesta del depósito a la cizalla es en parte una hipótesis sobre la TM, no un resultado calculado.** Para el artículo, esto debe declararse.
3. **El alcance de φ no es el problema** (T4): el freno actúa donde viven las tasas procoagulantes, que están en la película. La elección actual queda justificada a posteriori. La semivida larga de la APC hace su alcance largo, pero sin tasas que frenar fuera de la película el efecto es ≤0,3 %.
4. Esto explica la sensibilidad a δ de §9.2.8 (+45/−30 % con ±δ/2): era la capacidad de TM arrastrada por δ, no el transporte.

### 11.3 Propuesta (sin especies nuevas, sin constantes cinéticas nuevas)

Reinterpretar el término de TM como **ligadura superficial de Langmuir**: capacidad por área σ_TM·q(T_w), q = K_TM/(K_TM+T_w) — las mismas funciones `sequestered`/`proteinCBrake`, aplicadas como condición de contorno en el primer nodo de la película (como J_X), no como fracción volumétrica en [0, δ_reg]. El único dato nuevo es el **ancla de calibración** σ_TM = χ·δ_cal, que no es una constante nueva sino la pregunta «¿a qué δ se validó la química?» (estasis → ℓ_X = 67,8 µm; flujo a γ_cal → δ(γ_cal)). El K_TM = 10 nM del código ya es del orden de la K_d de T–TM publicada (nM), y las densidades de TM endotelial publicadas (≈10⁴–10⁵ copias por célula) acotan σ_TM de forma independiente. Ventaja estructural: con la regulación anclada a la superficie, **δ deja de arrastrar la bioquímica** y queda como longitud puramente de transporte/numérica, lo que además simplifica el problema 2 del revisor (δ variable sobre pared curva), porque la capacidad reguladora ya no varía con δ(x).

**Discriminador propuesto**: las dos anclas difieren en F(γ) por factores 5–14 a ×1; un canal de microfluídica con superficie funcionalizada con TM (o endotelizada), midiendo fibrina a 120 s en γ ∈ {1…100} s⁻¹, las separa con holgura. En lo computacional el banco ya está listo (`DuctReg` en `regulacion_fundamento.py`: espesor regulado, capacidad y alcance de φ separables).

### 11.4 Precisiones matemáticas adoptadas (del revisor)
- «única estable» → «la más robusta frente al aumento de b»: el 22,7 % de G8 es error de discretización; con m_i > 0 y g_i > 0, A = M + Δt BᵀGB conserva estructura de M-matriz y la disipación del subproblema difusivo.
- η > 0: con B = C + Δt g_e e_r e_rᵀ y C = M + Δt K ≻ 0, Sherman–Morrison da v_r = e_rᵀB⁻¹e_r = (e_rᵀC⁻¹e_r)/(1 + Δt g_e e_rᵀC⁻¹e_r) < 1/(Δt g_e), luego η = Δt g_e (1 − Δt g_e v_r) > 0: la eliminación local conserva la estructura favorable del operador difusivo.
- Invariantes: G+M+F y M+F−C se conservan **localmente en la reacción**; en transporte, al ser F inmóvil, lo verificado es el **balance integral con los flujos de entrada y salida** (así se midió: defecto ≤1,5e-13).
- Presentación: **cierre subresuelto con enriquecimiento normal y condensación local**, no «independencia de malla»: reduce la exigencia de resolución normal de la malla volumétrica, pero resuelve la estructura normal con grados de libertad auxiliares.

### 11.5 Literatura (solo resúmenes) [E]
- Esmon: vía TM–proteína C–EPCR; TM ligada a la membrana endotelial.
- Kuharsky y Fogelson (2001): tratan la TM como densidad superficial en su capa fina — antecedente directo de 11.3.
- Jordan y Chaikof (2011); Leiderman y Fogelson: generación de trombina sobre superficies con TM bajo flujo; la regulación depende de σ_TM, del transporte y de la cizalla.
- Semivida plasmática de la APC ≈ 15–20 min → alcance largo del freno, coherente con ℓ_M > 160 µm (15/40 casos, §10) y con la insensibilidad de T4.
- En fibrilación auricular hay remodelado endocárdico con TM reducida: σ_TM(E) como parámetro central, medible y dependiente de la enfermedad, encaja con el uso previsto de PTAGX.

## 12. Capacidad superficial de TM: reproducción, separación y alerta

Pedido (documento `PTAGX_pared_TM.md` + ZIP): evaluar la fórmula de capacidad superficial Γ₀ sin calibrarla con la fibrina del modelo de partida, separar sus dos modificaciones antes de adoptarla, y revisar la equivalencia de las dos ramas de la aplicación. Sus programas no se ejecutaron; su `chemistry.inc` coincide (sha256). Scripts: `regulacion_tm.py` → `regulacion_tm.csv`.

### 12.1 La rama volumétrica de la aplicación pierde la regulación [R]

Verificado en el código real (rama `claude/project-thread-n6cibb`, commit `d48de0b`): `ptagx/film.inc` construye película solo donde δ_c < h_w («the film goes where delta_c < h_w»), y el paso volumétrico de `AtriumThrombosis.cpp` (línea 759) llama `kin.react(value, F, C, dt, flux·source(i))` con los valores por omisión χ = 0, φ = 1. Donde la malla resuelve δ, la regulación de TM y proteína C desaparece, con el aporte de Xa correctamente balanceado — tal como advierte el §1 del documento. Cota del efecto, con los datos de su `efectos.csv` [datos de terceros, no reproducidos]: quitar la regulación entera (modo 3) multiplica F por hasta 6,6 (mediana 1,18, 16 casos); la partición χ es la pieza dominante (modo 1: hasta 6,5), el freno φ es menor (modo 2: ≤1,6). La ley de regulación debe estar presente a ambos lados del cambio de rama, como pide el documento.

### 12.2 Reproducción de su tabla de `ancho.csv` [R]

Mi banco p1 (N = 96, dt = 0,05, nx = 80; el suyo: banda resuelta de 60 celdas): F a 120 s con f = δ_reg/δ_c y sensibilidad a f = 0,9/1,1 (mío / suyo):

| γ × m | F v2.4 | F Γ₀=40 | v2.4: 0,9/1,1 | Γ₀=40: 0,9/1,1 |
|---|---|---|---|---|
| 1 × 1 | 307 / 306,7 | 322,6 / 322,3 | +2,3/−2,1 / +2,3/−2,1 | +0,0/+0,1 / +0,0/+0,1 |
| 10 × 1 | 9,01 / 8,88 | 10,7 / 10,5 | +7,7/−6,4 / +7,8/−6,4 | +0,3/+0,6 / +0,3/+0,6 |
| 100 × 1 | 0,0039 / 0,0036 | 0,0045 / 0,0041 | +10,2/−7,2 / +9,9/−6,9 | −0,3/+2,7 / −0,8/+3,1 |
| 100 × 30 | 70,9 / 59,8 | 27,9 / 22,9 | +3,3/−2,3 / +3,3/−2,2 | **−12,4/+14,9 / −12,5/+15,2** |

(1×30 y 10×30: ≤±0,4 % en ambos cierres y bancos.) Tercera reproducción cruzada entre bancos independientes; los niveles difieren 1–4 % (18 % a γ=100 ×30, donde la malla de sangre domina, §9.2.4), las sensibilidades coinciden a ~0,3 puntos. **La alerta de su última fila se confirma.**

### 12.3 Separación de las dos modificaciones [M]

Con capacidad nueva + freno local v2.4 (`mixchi`) y con partición v2.4 + señal integral (`mixphi`):

| γ × m | v2.4 | Γ₀ completa | solo partición Γ₀ (mixchi) | solo señal integral (mixphi) |
|---|---|---|---|---|
| 10 × 1 | +7,7/−6,4 | +0,3/+0,6 | **+0,1/+0,7** | +7,8/−6,5 |
| 100 × 30 | +3,3/−2,3 | −12,4/+14,9 | **−12,1/+15,2** | +3,9/−2,9 |

**Las dos cosas — la insensibilidad en régimen moderado y la alerta — vienen de la partición con capacidad finita.** La señal integral de proteína C es secundaria (se comporta como v2.4 y en sus datos el modo 4 apenas mueve F).

### 12.4 Anatomía de la alerta [M]

- No es la homogeneización de T: evaluar la raíz con la T de la traza de pared y aplicarla uniforme mantiene la alerta (−11,8/+13,3).
- Es S = Γ₀·b/H misma: a γ = 100, S = 4e-10·0,44/1,56e-5 ≈ 11 nM ≈ K_TM. La incertidumbre de la anchura regulada se convierte en incertidumbre de **concentración local de sitios** en el flanco empinado de la isoterma (S ~ K ~ T_w). A γ ≤ 10, S ≫ K y la conversión es benigna.
- En ese mismo punto, Γ₀ ∈ {10, 40, 70} fmol/cm² da F = 104,5 / 27,9 / 8,7 nM (×12 de rango) con sensibilidades ±3,4/±14/±14 %. **En el régimen de cizalla alta con aporte alto, la identificabilidad de Γ₀ domina sobre todo lo demás** (numérica incluida), como el propio documento anticipa («pendiente de identificación»).
- Eliminar H del cierre exigiría una formulación superficial genuina (B en mol/m² como estado de contorno con almacenamiento y transporte de la fracción móvil), que el documento ya señala como el coste de la interpretación de adsorción real. Las intervenciones probadas aquí no la sustituyen.

### 12.5 Decisión que propongo

1. **Adoptar la dirección** (capacidad superficial finita): resuelve la objeción estructural de §11 (Σ_TM ∝ δ(γ)) y da la insensibilidad a δ_reg en los regímenes γ ≤ 10 donde el modelo opera en la orejuela (estasis y cizallas bajas).
2. **No adoptar todavía la fórmula como definitiva**: en γ alto × aporte alto queda gobernada por Γ₀ y por S ~ K. Separar en el artículo: partición con capacidad (adoptable) frente a señal integral de PC (prescindible por ahora: no aporta y añade acoplo por columna).
3. **Corregir primero la rama volumétrica de la aplicación** (12.1): es un error presente hoy, de efecto hasta ×6,6 según sus propios datos, independiente de qué cierre se elija.
4. Identificar Γ₀ con datos (TM inmovilizada bajo flujo, orejuela humana — las referencias de su §4), reservando casos para validación; sin ajustar a la fibrina del propio modelo, como exige el documento.

## 13. Implementación de `column_g6` en Rodin (entrega 1–2 de `Claude_PTAGX_1D.md`)

Pedido: implementar la variante `column_g6` en `examples/Kokkos/Heart`, conservando el camino histórico, con las entregas en orden (1: mapa y auditoría; 2: difusión 1D e interfaz en CPU con T01–T07 y control cruzado plano). Entorno registrado: rama `claude/inspiring-heisenberg-w5xr7x` (el ejemplo Heart importado de `claude/project-thread-n6cibb`, commit `d48de0b`, sin cambios), g++ 13.3.0 (Ubuntu 24.04), `-O3 -std=c++17`, doble precisión, sin Kokkos (los tests PTAGX compilan con el stub serie del propio ejemplo). `sha256(ptagx/chemistry.inc) = 711b9c9c…` — coincide con la huella del documento: no hay diff que explicar.

### 13.1 Auditoría previa (§1.3 del documento) [R]

| Punto | Ruta y línea | Prueba |
|---|---|---|
| `buildFilm` activa película solo si δ_c < h_w | `ptagx/film.inc:97-102` | «the film goes where delta_c < h_w»; `delta[i]=0` si no |
| Al desactivarla se reparte la dosis y `react` pierde χ, φ | `AtriumThrombosis.cpp:1450-1453` (reparto `layerSource`) y `:759` (`kin.react(value,F,C,dt,flux·source(i))`) | valores por omisión `chi=0, phi=1` en `chemistry.inc:146-147`; la dosis se conserva (chequeo impreso «dose … (1 = exact)») pero la regulación desaparece en la rama volumétrica |
| `diffuseSpecies` explícita, por defecto apagada, recorta negativos | `AtriumThrombosis.cpp:915` (Euler explícito P1 agrupado), `:467` (`bool diffusion = false`), `:1001-1002` (`value > 0 ? value : 0`) | el recorte no es conservativo |
| `locateFoot` proyecta a una cara al agotarse el paseo | `ptagx/foot.inc:60-71` | tras 512 pasos o frontera: b<0 se recorta a 0 y renormaliza; una coordenada −0,06 se convertiría en pie válido |

`proteinC` está **activada** por omisión en la configuración recibida (`chemistry.inc:44`, `bool proteinC = true`; llave de configuración `apc`, `AtriumThrombosis.cpp:1216`) — control distinto de apagar χ, como pide el §0.

### 13.2 Mecanismos de transferencia existentes en Rodin (§2)

- `Rodin::Location::AABB` (`src/Rodin/Location/AABB.h`): localizador BVH con fase ancha/estrecha, recorte de sobrepaso y repliegue exhaustivo — **reutilizable** como búsqueda global robusta que le falta a `locateFoot`; solo CPU → mapa en preproceso, índices y pesos compactos a `Kokkos::View`.
- `Rodin::Advection::Lagrangian` (`src/Rodin/Advection/Lagrangian.h`): advección SL variacional con políticas de golpe de frontera (desplazamiento interior, corrección de Taylor) — reutilizable para la integración de trayectorias; **no** trasladar automáticamente garantías de positividad.
- `Rodin::Adaptation::DeformationMap` (`src/Rodin/Adaptation/DeformationMap.h`): Φ(x)=x+u con localización y propiedad del punto deformado — el patrón para la copia desplazada de la malla de especies (§3.2 del documento).

### 13.3 Banco `verification/` del paquete CMAME [R]

Ejecutado completo (846 filas, 282 corridas): `check.py` **verifica todo el conjunto**. Medianas/máximos de la serie `grid` a 10/40/120 s idénticos a los del documento: G6 (6+4+4) 0,398/1,453 · 0,275/2,733 · **0,439/2,913 %**; G16 0,305/1,396 · 0,245/0,907 · **0,219/0,977 %**. `transfer`/`patch` ≤ 1e-11; `steady` converge monótono en dt=0; balance ≤ 1,1e-13, sin negativos.

### 13.4 Entrega 2: `ptagx/column.inc` + `test_column.cpp` [M]

Nuevos ficheros (el resto del ejemplo intacto; registrado en `CMakeLists.txt` como `TestPTAGX_column`):
- **`ptagx/column.inc`**: regla de la columna (`buildColumnRule`: r=6 Gauss en [0,δ], 4+4 con corte en 2δ, o 2k sin corte si b≤δ; `gaussLegendre` por Newton), factores de Thomas LDLᵀ del bloque de niveles B=M+ΔtK con el contacto ℓ=Δt·g_e, vector de respuesta v=B⁻¹e, **η=ℓ·1ᵀM_fB⁻¹e** (forma sin cancelación, exacta porque B·1=M·1+ℓe), `columnSolve` en sitio, y `reactColumn` (χ, φ de v2.4 solo en niveles regulados; `source=0`, `xaDone=false`).
- **`test_column.cpp`** (CPU, ~1,2 s): T02 masas y exactitud Gauss (grado 11); T03 estado constante exacto a través de la interfaz (8,9e-16); T04 Schur vs solve directo ≤ 3,5e-16 en tres pasos 0,001/0,1/1 con datos no uniformes, defecto de inventario y energía ≤ 2e-16 contra las escalas físicas y problema de dosis pura exacto; T05 punto fijo del splitting 1,8e-16, drenaje=dosis, perfil cosh a **0,334 %** (dt=0,1) y 0,342 % (dt=0,025); T06 G+M+F conservado 1,2e-16/200 pasos, ΔF=0 sin precursor, decaimiento X^n=X⁰(1+kΔt)⁻ⁿ exacto; T07 q_X→0 suprime ambas rutas (razón 0, P intacto), límites anti-IIa (I=0, T=0, I≫T, T≫I, cota ≤ min(T,I)); T08/T10 canal Couette del banco: γ=0 exacto, auditoría de advección 2,1e-14, sin negativos, y el **control cruzado plano**: R64 banda 226,7102 nM, G6 230,1514 nM, error 1,5179 % — los tres idénticos al `channel.csv` del banco en todos los dígitos impresos (constantes de regresión embebidas con tolerancia 0,5 % / 0,15 pt).

Decisiones: la condensación local separada de la advección (el documento §5); carga de Xa en la primera fila una sola vez; la masa de traza queda en la línea de volumen (sin masa adicional de banda al nodo de traza, §3); `M_PI` evitado (`acos(-1)`) por `-std=c++17` estricto. No se tocó `AtriumThrombosis.cpp` ni se cambió la producción por defecto, como exige el §7.

### 13.5 Entrega 3 (núcleo): el ducto extruido 1D/3D — `ptagx/column3d.inc` + `test_column3d.cpp` [M]

El primer solver de geometría mixta del §3.2: volumen tetraédrico de Freudenthal desde el plano de traza $y=\delta+b$ hasta $H$ (planos $y$ geométricos 8 µm × 1,25), columnas colgando de la pared bajo él, una por vértice de la triangulación de traza con su área tributaria $A_a=\sum|f|/3$ y normal verificada con punto de prueba y el localizador real (`locateFoot` de `ptagx/foot.inc`, sin modificar). Las tres transferencias del §4 en su versión estacionaria: pies SL-P1 del volumen con auditoría de reconstrucción (un pie recortado cuenta como fallo, no como pie válido); pies de los niveles interpolados en la capa con la **inversión del prisma** $x(\lambda,\theta)$ del §4.2 (Newton, residuo físico, sin extrapolación silenciosa; `invertPrism` en `column3d.inc`); intercambio 1D/3D con un nodo de traza por columna, $A_a\eta$ en su diagonal y $A_a\ell\,e^TB^{-1}r_f$ en su carga, dentro de una difusión implícita P1 completa (Cholesky en banda, factorizada una vez). Química v2.4 con χ, φ **solo** en los niveles regulados; dosis como funcional de borde del primer nivel, equivalente en dosis total al banco (indicador de celda interpolado P1).

Resultados (g++ 13.3.0, 8,5 s el test entero, 51+20 comprobaciones):
- T01: pesos del prisma sesgado reproducidos ≤ 1,2e-16, partición de la unidad ≤ 1,1e-16, punto exterior rechazado, localización desde celda lejana ≤ 1,7e-18.
- T02: tetraedros y masas agrupadas llenan la caja ≤ 2e-16, áreas tributarias llenan la pared (exacto), **columnas + volumen = ducto completo** (exacto), sondas normales caen en el fluido (243/243).
- T03/T08: con γ=0 y con γ=10 (pies activos, 20 pasos) el plasma constante es punto fijo exacto (deriva ≤ 2e-14): partición de la unidad de los pies + constante exacta a través de la interfaz condensada.
- T10/T12-lite, γ=10 ×1, I=34, 120 s: **G6 banda 229,97 nM y R64 226,53 nM — a 0,08 % del banco plano** (230,15/226,71, que no tiene difusión axial ni malla 3D); **brecha G6 vs R64 en el ducto 1,5195 % frente a 1,5179 % del banco plano**; sin fallos de pie, sin negativos, K sin positivos fuera de diagonal (0 en esta malla) — medido e informado como pide el §5, sin corrección de grafo en el método base.
- Hallazgo explicado (no nota al pie): las diagonales de Freudenthal rompen la simetría z del operador P1 y un problema z-invariante desarrolla un sesgo de 0,78 % entre filas z; es propiedad de la malla, **idéntico con ambas reglas** (G6 0,0078, R64 0,0078, diferencia < 1e-5), así que no contamina la comparación.

### 13.6 Pendiente (entregas 3 resto, 4–5) y comando preparado

Del ducto a la aurícula real falta, en orden: (a) flujo con recirculación y velocidad normal real (pies que cruzan la interfaz, reflujo mitral: T08 completo y T09) usando `traceFoot`/caché por fase ya existentes; (b) columnas sobre la superficie endocárdica anatómica (δ_a y E por vértice ya los calcula `buildFilm`; detección de intersecciones y pared opuesta del §3.4) con la copia desplazada de la malla de especies (`Adaptation::DeformationMap`); (c) **corregir la rama volumétrica** (13.1) para que la regulación exista a ambos lados del cambio δ_c<h_w; (d) porte Kokkos (índices y pesos compactos a `Kokkos::View`, sin objetos host en kernels) con tiempos por fase; (e) T11/T12 en mallas sesgadas y la orejuela. Integración: `TestPTAGX_column` y `TestPTAGX_column3d` registrados; `ctest -R PTAGX_column`. No se declara verificada la rama de producción con este banco.

## 13.7 El modelo en la aurícula real: estasis sobre `Coarse.mesh` [M]

Pedido del usuario: comprobar que el modelo funciona en la aurícula real. El caso completo con flujo **no puede correrse en este contenedor**: el ejecutable de producción exige Kokkos 4.2 + KokkosKernels (no instalados; `RODIN_USE_KOKKOS=OFF`), y el ciclo de velocidades (`cycle=<fichero>`) es un dato del usuario que no está en el repositorio. Lo que sí está publicado es la malla anatómica (`Coarse.mesh`, rama `model` vía LFS, 31 MB, mm, atributos: pared 4, venas 1/2/3/5, mitral 6, según `AtriumFlow.cpp:34,308`). Con ella corrí el cierre `column_g6` **sobre la aurícula real en el límite de estasis** (γ=0, el régimen trombótico relevante y el único consistente sin ciclo), con la herramienta CPU nueva `column_atrium.cpp` (registrada como `PTAGXColumnAtrium`; no es test de ctest porque necesita la malla):

- **Malla real**: 140 259 vértices, 683 704 tetraedros, |Ω| = 104,6 ml, 0 invertidos; pared de 48 207 vértices y 125,6 cm². **K tiene positivos fuera de diagonal (máx 5,3e-4)**: el control de grafo del §5 deja de ser teórico en la anatomía [M]; aun así la corrida no produjo ningún negativo (mín = 0 en 1200 pasos).
- **Auditoría de encaje (§3.4)** con δ(0)=ℓ_X=67,8 µm, b=160 µm: 47 411 vértices aceptan la columna completa, 2 con b reducido, 0 imposibles; 801 quedan en ley de pared (bordes de venas/mitral y los relajados). Las 47 413 normales de la triangulación apuntaban hacia fuera y el sondeo del §3 las orientó todas hacia la sangre.
- **Desplazamiento armónico de la copia de especies (§3.2)**, aperturas y anillos protegidos: 4 rondas (176→8→2→0 tetraedros invertidos, relajando 154 longitudes), 1764 iteraciones de CG; |Ω′| + volumen barrido = |Ω| con defecto **0,021 %** — la verificación Σm=|Ω| por subregiones del §3.3.
- **Corrida de estasis**, 120 s, dt=0,1, parche sintético E=0,8 en la bolsa más profunda de la pared (2,7 cm², 2,15 % — el E real necesita la etapa de flujo): difusión implícita CG-Jacobi (tol 1e-12, 5,7 iteraciones/solve: el sistema es de masa dominante en malla milimétrica), 47 406 columnas condensadas en sus trazas (3 cubetas de longitud → 3 factorizaciones), regulación v2.4 en los niveles regulados **y en los vértices de ley de pared** (dosis directa + χ, φ en el vértice): refinar o no encajar la columna nunca elimina la ley de pared, la corrección del §13.1.
- **Resultados**: media de banda en la zona activada a 120 s = **7688 nM — exactamente 2×3844,07 = 7688,1 nM, la predicción del banco 1D en estasis** (las columnas son casi independientes sin flujo y la difusión lateral ~105 µm es despreciable frente al parche): el modelo en la anatomía real reproduce la física 1D verificada con 4 cifras. Inventario de G+M+F conservado a **2,2e-10** relativo en 1200 pasos (limitado por la tolerancia del CG). Depósito total 0,141 nmol. Tiempos por fase: carga 1,3 s, encaje 0,1 s, desplazamiento 6,5 s, preparación 1,3 s, corrida 321 s (34 114 iteraciones CG). Mapa por vértice en `atrium_estasis.csv`.

**Qué falta para el caso real con flujo**: el ciclo de velocidades almacenado (`cycle=`) o la etapa de flujo PETSc/GPU, la E real (TAWSS + residencia), el porte Kokkos de las columnas, y los pies 3D con reflujo mitral (T08 completo/T09). El camino del documento sigue siendo correrlo con `AtriumThrombosis` una vez instalado Kokkos (`campaign/install_rodin_gpu.sh`); esta corrida demuestra que la geometría de columnas, el desplazamiento de la copia de especies y la química regulada funcionan sobre la anatomía real.
