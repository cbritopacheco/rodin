# PTAGX-c: el modelo final (v2.4 implementada)

Este documento fija el modelo de coagulación que resuelve `AtriumThrombosis.cpp`
en la GPU (Kokkos/CUDA). La química está en `ptagx/chemistry.inc`; el
transporte, la película de pared y las salidas, en `AtriumThrombosis.cpp` y
`ptagx/film_measure.inc`. Parte de la propuesta PTAGX_v24.pdf (26 páginas) y
de la v2.2, que era el código vigente.

**Sobre la v2.3.** No había código de la v2.3 en ninguna rama ni worktree; el
código era la v2.2. Implementé sobre la v2.2 los cambios de la v2.3 (M1 y la
conversión C) y los de la v2.4 que se describen abajo. Con `precursor=0` el
modelo es exactamente la v2.3 (F = C).

## 1. Variables

| Símbolo | Qué es | Dónde vive |
|---|---|---|
| P, T | protrombina y trombina total | sangre (transporte + difusión D) |
| G | fibrinógeno | sangre (D_G) |
| X | factor Xa | sangre (D_X) |
| M | precursor soluble de fibrina (monómero/protofibrilla), en equivalentes de fibrinógeno | sangre (D_M = D_G) |
| F | depósito de fibrina (el "coágulo") | inmóvil |
| C | conversión acumulada, C = ∫R_F dt | inmóvil (diagnóstico) |

La antitrombina se cierra algebraicamente: A = A_0 − P_0 + P + T (exacto
porque D_P = D_T = D_A). En la pared hay una película de espesor δ con su
propio P, T, G, X, M, F y C.

## 2. Ecuaciones

Trombina activa (no unida al anti-IIa), unión 1:1 rápida y finita con I_T
total y K_d:

    K B = (T − B)(I_T − B),  d = T − B
    a = T − I_T − K,  h = sqrt(a² + 4 K T)
    d = 2 K T/(h − a)  si a ≤ 0,   d = (a + h)/2  si a > 0     (forma estable)

En la pared, la trombomodulina reparte la trombina (no la destruye):

    z = (1 − χ) d,   χ = b K_TM/(K_TM + T_w),   b = 1 − β E

En el volumen χ = 0 y φ = 1.

Velocidades:

    q_X  = 1/(1 + C_X/K_app,X)                       anti-Xa directo
    θ(z) = ε + (1 − ε) z/(K_T + z)                   cofactor Va
    R    = φ q_X [k_a z²/(K_T + z) + κ θ(z) X] P/P_ref        (M1)
    R_I  = k_on (1 + α_II) A d
    R_X  = k_XI φ (1 − w) z − k_dX (1 + α_X) X  (+ dosis de pared j_X E/δ)
    R_F  = k_F z G/(K_G + G)
    R_p  = k_p M²

    dP/dt = −R           dT/dt = R − R_I        dX/dt = R_X
    dG/dt = −R_F         dM/dt = R_F − R_p      dF/dt = R_p     dC/dt = R_F

Freno de la proteína C, solo en la película:

    φ = (1 + r_C χ d_w/K_TM)^−1,   r_C = 1 − w,   φ ∈ [1/2, 1]

Warfarina w: P_0 → (1 − w) P_ref, y k_XI y r_C por (1 − w). P_ref = 1.4 µM es
fijo.

Eje de ganancia (ec. 7): k_a = (1 − f) a y k_XI = f a k_dX/((1 − ε) κ), con
a = 0.035 1/s y f = `f_xi` (0 por omisión).

Película de pared:

    δ dc_w/dt = J + δ S(c_w) − (2 D_c/δ)(c_w − c_int),   J_X = j_X E
    1/δ = c_L (γ_w/(D_X ξ))^(1/3) + sqrt(k_dX/D_X),   c_L = Γ(2/3)/9^(1/3) = 0.651

La constante es la de Lévêque con flujo de pared prescrito, y va con D_X.
Antes era 0.538 con D. Con los valores por omisión y ξ = 5 mm, δ vale 67.8,
39.4, 26.6, 15.6 y 8.3 µm para γ = 0, 1, 10, 100 y 1000 1/s (tabla de la
sección 21; lo comprueba `test_film`).

**La columna 1D resuelta (`layer=column`, por omisión desde esta versión).**
La película de arriba es la forma agrupada de la capa: un solo valor por
vértice. Ahora cada vértice de la pared lleva su propia columna de
`layer_r` + 2·`layer_k` niveles de cuadratura a lo largo de su normal
interior, en [0, L] con L = mín(`layer_reach`·δ, `layer_margin`·h_w), de los
que los `layer_r` primeros caen dentro de δ y los 2k restantes son la zona
de empalme hasta la traza del volumen, en h_w. Un paso de la columna es:

1. advección a lo largo de la pared, cada nivel con la sangre de su altura
   (`layer_advect=1`): el desplazamiento se integra en el volumen y su parte
   tangencial se lleva sobre la triangulación de la pared, de modo que un
   nivel cuya sangre no se mueve se queda exactamente donde estaba;
2. difusión normal implícita (Thomas), con la dosis j_X·E·p_X(t) en s = 0 y
   el contacto dt·D/(h_w − s_último) con la traza del paso anterior;
3. la reacción de la sección 2 nivel a nivel, con χ y φ en los niveles
   regulados y con χ = 0, φ = 1 más allá de δ, igual que en el volumen.

Con un solo nivel en δ/2 la columna se reduce **exactamente** a la película
de arriba, contacto 2D/δ incluido (`test_layer`, L02), así que las dos
opciones son el mismo modelo con distinta resolución, no dos modelos. Lo que
la columna entrega al fluido va a los mismos vecinos y por la misma regla
conservativa (ecs. 26-27). `layer=film` recupera la capa agrupada de las
campañas anteriores y `layer=none` reparte la dosis en el volumen.

**Paso de tiempo.** Euler implícito con los coeficientes congelados al inicio
del paso, especie por especie (X, luego P, T por la cuadrática de la
inhibición, luego G, luego M, que es implícito en k_p M Mⁿ⁺¹). Es positivo
para cualquier dt y conserva exactamente G + M + F y el cierre de A. El
transporte es semi-lagrangiano con los pies guardados por fase (FootCache),
igual que en la v2.2.

## 3. Constantes y opciones (`clave=valor`)

| Clave | Valor por omisión | Significado |
|---|---|---|
| `k_p` | 1e3 m³ mol⁻¹ s⁻¹ (1e-3 nM⁻¹s⁻¹) | depósito R_p = k_p M² |
| `precursor` | 1 | 0: F = C (v2.3), sin M |
| `i_iia` | 0 mol/m³ | I_T del anti-IIa (34 nM = 3.4e-5) |
| `kd_iia` | 1e-5 mol/m³ (10 nM) | K_d de su unión |
| `c_xa` | 0 | C_X/K_app,X del anti-Xa |
| `warfarin`, `hep_iia`, `hep_xa` | 0 | igual que en la v2.2 |
| `c_iia` | — | **ya no existe**: detiene la corrida con un mensaje que apunta a `i_iia` |

El resto de las constantes no cambia respecto de la v2.2:

- P_0 = 1.4 µM, A_0 = 2.8 µM, G_0 = 7.35 µM;
- k_on = 7.1, k_F = 42, K_G = 3.6 µM, K_T = 10 nM;
- κ = 10, ε = 0.1, k_dX = 0.01;
- K_TM = 10 nM, β = 0.7;
- D = 4.6e-11 m²/s.

La ignición se mide ahora con la trombina **activa** d ≥ 100 nM. Sin anti-IIa,
d = T y el criterio es el mismo de antes.

## 4. Qué adopté de la v2.4 y por qué

1. **M1.** q_X multiplica las dos rutas de activación de protrombina, y φ
   frena toda R, no solo una parte. Esto es consistente: el anti-Xa inhibe la
   protrombinasa, que es el mismo complejo en las dos rutas.
2. **Anti-IIa con unión finita** en lugar del reservorio c_IIa/K_i.
   - Con el reservorio, el fármaco nunca se saturaba.
   - Con la unión finita, a trombina alta el fármaco se agota y d → T − I_T.
     Así se explica que el anti-IIa tenga un pico de T total más alto que el
     control, porque la trombina unida cuenta en T.
   - La forma escrita es estable: no resta números casi iguales.
3. **Precursor M y depósito F = ∫k_p M² dt**, separados de la conversión C.
   - F tiene ahora un retraso de polimerización: t_F − t_C ≈ 2–3 s con
     k_p = 1e-3 nM⁻¹s⁻¹.
   - M se transporta: el flujo puede lavar la fibrina soluble antes de que se
     deposite.
   - C sirve de diagnóstico del tiempo de coagulación.
4. **χ y φ con la trombina activa.** χ no cambia. φ usa d_w y r_C = 1 − w.
5. **Lévêque con c_L = 0.651 y D_X.** Corrige la constante (la condición de
   pared es de flujo, no de concentración) y la difusividad (la que importa en
   la película es la de Xa).

## 5. Qué no usé

- **Pulso de TFPI (M2).** Agrega una especie y dos constantes sin datos para
  fijarlas. El retraso inicial ya lo dan ε y la dosis de pared.
- **Esquema de elementos finitos con viscosidad de arista.** Nuestro transporte
  semi-lagrangiano ya es positivo e incondicionalmente estable, y es mucho más
  rápido en la GPU porque reutiliza los pies guardados.
- **Modelo reducido con η.** Es la fracción depositada de un compartimento
  bien mezclado, Ḟ = η R_F con η(Da), Da = k_p R_F τ_ℓ². Pide un tiempo de
  renovación local τ_ℓ, que en la aurícula no se conoce. Aquí M se transporta
  explícitamente, que es lo que η aproxima, y solo cuesta una especie más.
- **Edad con difusión D_τ.** τ_R se calcula como en la v2.2, por advección
  con su arranque. D_τ = D_X da un Péclet enorme en la orejuela, y el propio
  documento lo plantea como prueba de sensibilidad, no como parte del modelo.
- **Ley de reservorio c_IIa.** Queda reemplazada por la unión finita (punto 2).

## 6. Validación (CPU, `bash gpu_tests.sh` los corre todos)

`test_v24` reproduce el banco del reactor de la sección 20 del documento:
600 s, fuente de 0.0025 nM/s, t_C y t_F cuando se alcanza G_0/2.

| Caso | t_C (s) | t_F (s) | T máx (nM) | d máx (nM) | F(120 s) (nM) |
|---|---|---|---|---|---|
| Control | 59.30 | 61.41 | 311.77 | 311.77 | 7325.12 |
| Anti-IIa, I = 34 nM, K = 10 nM | 98.86 | 101.47 | 333.90 | 300.99 | 6474.41 |
| Anti-Xa, C/K = 2.5 | 109.07 | 112.27 | 40.17 | 40.17 | 4443.59 |

- Coincide con el documento al 0.01 s y al 0.1 nM.
- El balance G + M + F se cumple a 2e-10 nM.
- El error en t_F se reduce a la mitad al reducir dt a la mitad (orden 1
  frente a la referencia Radau 101.47121 s).

Además:

- **Unión.** La tabla d(T = 1, 10, 100, 292 nM) = 0.23, 2.72, 70.24, 259.26 nM
  coincide; sin fármaco, d = T.
- **k_p.** Con k_p = 1e-4, 1e-3 y 1e-2 nM⁻¹s⁻¹, t_F = 106.86, 101.47 y 99.69 s,
  con t_C igual en los tres. Con `precursor=0` se cumple F = C.
- **M1.** Con un anti-Xa ideal, T no crece.
- **Los otros ocho tests** (`owens`, `formulation`, `chem`, `film`, `mesh`,
  `residence`, `distal`, `e1`) están adaptados a las 5 especies y pasan sin
  avisos de compilación.
- **`test_formulation`.** Compara contra un RK4 escrito aparte con las
  ecuaciones de la sección 2 (incluida la unión, escrita con la raíz clásica)
  y da orden 1 en dt en los 7 casos.
- **E1 (trombograma, 5 pM de FT).** Lag 1.61 min, pico 311.7 nM y ETP
  1595 nM·min, dentro de los rangos de ELSA-Brasil.
- **`TestPTAGXSpeciesKokkos`** (solo en la GPU). Comprueba la conservación de
  G + M + F con volumen y capa, la positividad, que la caché de pies
  equivale al trazado directo, que advectar la capa de sangre que no se mueve
  no cambia nada (exactamente cero) y que la columna y la película coinciden
  en el Xa de pared dentro de un factor cinco.
- **`test_layer`** (25 comprobaciones, en CPU). La cuadratura de la columna,
  la reducción exacta a la película con un nivel, el balance de la etapa de
  difusión, el perfil lineal exacto de un flujo de pared, la regulación
  confinada a [0, δ], G + M + F sobre la cuadratura, la positividad con
  dt = 100 s, los pesos de un triángulo y el paseo por la triangulación.

## 7. Fármacos a igual efecto (`run_farmacos.sh`)

Los niveles por omisión se recalibraron para la v2.4. El criterio es que el
tiempo de coagulación 0D (C = G_0/2 con 5 pM de FT) sea 1.8 veces el del
control (59 s → 107 s):

| Fármaco | Nivel v2.2 | Nivel v2.4 | Efecto 0D en v2.4 |
|---|---|---|---|
| Anti-Xa | c_xa = 2.5 | `XA=2.4` | 1.81× |
| Anti-IIa | c_iia = 3.4 | `IIA=43` nM (I_T, K_d = 10 nM) | 1.80× |
| Warfarina | w = 0.7 | `W=0.7` | 1.80× |

- Con la unión finita, I/K = 3.4 ya no es equivalente: daba 1.67×.
- Las especies se guardan como `ptagx_v24_<ritmo>_d<dosis>_<fármaco>`, así que
  no se mezclan con las corridas de la v2.2 en la misma carpeta. El flujo sí
  se reutiliza.
- `plot_farmacos.py` lee la columna `maxActive`. Para las corridas viejas se
  usa `--prefix ptagx`.

## 8. Salidas nuevas

- **CSV `_species.csv`.** Las columnas de siempre van al principio y en el
  mismo orden; `fibrin` es ahora el depósito F. Al final se agregan
  `maxActive`, `conversion`, `conversionRegion` y `precursor` (∫M).
- **XDMF.** Agrega los campos `precursor` y `conversion`.
- **Log.** Informa la trombina activa y el depósito.

## 9. Costo en la GPU

- **Especies por vértice.** Pasan de 4 a 5 (+M), con el formato AoS `NS i + k`
  de la v2.2 optimizada. El transporte, la película y la difusión leen y
  escriben un 25 % más.
- **Unión.** Cuesta una raíz por vértice y paso, que es despreciable.
- **Cálculo fuera de las especies.** La caché de pies, la reunión de la
  película sin atómicas y el ensamblado fusionado no cambian.
- **Estimación.** Del orden de +15 a 20 % del tiempo de la etapa de especies
  (unos 366 s por 1200 s de sangre en la 5070 Ti con la malla fina). Hay que
  medirlo.
- **Máximos.** Se reducen uno por llamada, porque varios reductores Max en
  una misma llamada requieren un Kokkos reciente.
- **Compilación.** No pude compilar con Kokkos/CUDA aquí (Mac sin Kokkos):
  `gpu_tests.sh` compila y corre la prueba en la GPU.
