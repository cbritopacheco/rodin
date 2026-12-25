# Banco plano de pared PTAGX-c v2.4

Requisitos: Linux, Python 3, NumPy, SciPy, pandas, g++ (C++17). `chem.py` compila `chem_shim.cpp`
(que incluye `chemistry.inc` sin cambios, con comprobación de sha256) en un directorio temporal.
Ejecutar desde esta carpeta, con `python3 <script>` (no con `-I`).

```bash
python3 repro_tabla.py          # 30 cifras de la tabla 5.3 (error maximo 0,0007 %)
python3 verificacion.py         # eliminacion = sistema completo, energia, control lineal, invariantes
python3 test_quimica.py         # reactor 0D de PTAGX_final.md
python3 sweep.py                # 2160 corridas, ~11 min con 4 nucleos -> barrido_escenarios.csv
python3 analiza_barrido.py      # resumen_errores.csv y tablas del informe
python3 malla_h1.py             # primer elemento de sangre
python3 malla_N.py              # N y b de la malla sinh
python3 mallas_dt.py dt         # y: hist, wash (wash no es concluyente, ver INFORME.md 5.6)
python3 thiele_lineal.py; python3 leveque_check.py; python3 coste.py
```

Modelos en `bench1d.Slab`: `model="film"` con `r` celdas (r=1 es A; `src` = `react` | `uniform` | `wall`),
`model="p1"` (banda P1), `model="hist"` (traduccion 1D de la rutina historica). Ver `INFORME.md`.

Ducto 2D, pelicula movil y Gauss (INFORME.md §9): usar `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`.
```
python3 ducto_barrido.py; python3 ducto_analiza.py        # escalon de E, H=3 mm
python3 ducto_gauss.py;   python3 analiza_gauss.py        # banco del documento de Gauss
python3 sweep_gauss1d.py                                  # G4/G6 en lamina cerrada
python3 ducto_pulsatil.py; python3 analiza_pulsatil.py    # inversion de flujo
python3 ducto_conv100.py; python3 regulacion_delta.py
```
`Duct(..., advfilm=True, fgauss=True, patch=(x0,x1), pulse=(media,amp,T), regulate=False)`.

Banda exterior y nivel de Xa (INFORME.md §10):
```
python3 nivel_repro.py           # reproduce el banco de PTAGX_nivel.md (46 casos x 8 reglas)
python3 nivel_analiza.py
python3 nivel_final.py ABCD      # variantes, pulsatil, espesor b, refinado separado
```
`Slab(..., bmesh=(centros, masas))`: sangre por celdas centradas; `nivel_malla.py` construye
las bandas (doble_delta, sinh_delta, graduada) y mide h_X, l_X, l_M.
