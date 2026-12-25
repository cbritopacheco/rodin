# ArterialLesionAxi: fluidos y verificación

Flujo pulsátil en un tubo con una lesión, en el medio plano (x, r). Las ecuaciones y las opciones están en los comentarios de `../PlaneArtery.h` y del `.cpp`.

## Fluidos (`-al_fluid`)

| valor | modelo |
|---|---|
| `sptt` (por defecto) | solvente newtoniano más un modo sPTT, con ψ como incógnita |
| `cy` | Carreau–Yasuda generalizado, sin ψ: una solución lineal por paso |
| `gsptt` | un modo sPTT más un solvente η_s(g) = η_CY(g) − η_p/f(g). En corte estacionario su viscosidad es exactamente η_CY, así que `cy` es el mismo fluido sin memoria. Exige λ₀ = λ, y el programa comprueba al empezar que η_s > 0 |

- `-al_eta_ref` es la viscosidad que define Re y Wo. Con 0 se toma η_s + η_p en `sptt` y η_∞ en los otros dos. Con `-al_eta_ref 0.00345` los tres fluidos corren con el mismo flujo físico.
- En `cy` y `gsptt` el modo medio de la entrada es el perfil estacionario de Carreau–Yasuda. Los modos que oscilan son de Womersley con η_∞, que es una aproximación.
- `-al_inlet_developed_conformation 1` impone en la entrada la conformación del corte estacionario de ese perfil, y no ψ = 0. Con λŪ/D ≫ 1 el fluido relajado necesita cerca de λŪ de tubo para desarrollarse.
- `maxTAWSSLesion` y `maxOSILesion` de la tabla son los máximos sobre la lesión. Los globales incluyen la zona de la entrada, donde el esfuerzo aún se desarrolla.

## Verificación en el tubo recto

Malla H axisimétrica con factor 0,25 (3 700 vértices, 5 elementos en el radio), Re 50 con η_ref = 3,45 mPa·s, Wo 2, caudal constante.

| prueba | resultado |
|---|---|
| `cy` contra la ecuación radial integrada en Python | Δp 53,55 Pa contra 53,76 (−0,4 %) |
| `gsptt` con entrada desarrollada | Δp 53,76 Pa, igual que `cy` al 0,4 %; máx. σ 2,0 a 2,3 Pa contra 2,09 en la pared |
| `gsptt` con entrada relajada | Δp 52,07 Pa (−2,8 %): el fluido no se desarrolla en los 35 D del tubo |
| TAWSS sobre la zona de la lesión (exacto: 0,384 Pa) | `cy` 0,3827; `gsptt` 0,3841 |
| Newton con `gsptt` | 3 a 5 iteraciones, cuadrático |

La prueba `AxisymmetricWallViscosityTest` de `copos/benchmarks` comprueba en cada `ctest` la viscosidad de la pared con BDF2.

## Scripts

- `run_axi_re.sh <Re>`: casos pulsátiles a un Re, para varios fluidos y geometrías. `FLUIDS="N CY"` corre los dos fluidos baratos.
- `run_axi_sweep.sh`, `run_axi_convergence.sh`, `run_axi_queue.sh`: barridos, convergencia en malla y paso, y cola de casos.

Con λ de varios latidos (`gsptt` con λ = 4,83 s) hay que mirar en la tabla que un ciclo repite al anterior: 8 ciclos es una estimación.
