# COPOS

![COPOS: el símbolo y el nombre bajo la nieve, como en la terminal](doc/copos.gif)

Solvers cardiovasculares sobre Rodin: **co**razón, **p**robabilidad, **o**ptimización, va**s**cular. Antes de cambiar
algo, lee [PROTOCOLO.md](PROTOCOLO.md). Si es tu primera vez, empieza por el [manual](doc/manual/manual.pdf): cómo se usa
cada programa, qué se espera de él, sus límites y qué se puede mejorar.

```
copos/
  include/Copos/   cabeceras compartidas: Aneurysm, Coupling, Flow, Solid, Ventricle, Coronary, Transport, Species, Run
  solvers/         un solver por programa: <aplicación>/<cpu|gpu>
  run/             saludo que da cada programa al arrancar
  benchmarks/      pruebas manufacturadas de cada formulación, con su control
  doc/manual/      manual de uso en PDF, con su fuente
  doc/logo/        logo y símbolo en SVG, para fondo claro y oscuro
```

## Compilar y comprobar

```sh
cmake -G Ninja -B build -DCMAKE_BUILD_TYPE=Release -DRODIN_USE_MPI=ON -DRODIN_USE_PETSC=ON -DRODIN_USE_SCOTCH=ON \
      -DRODIN_BUILD_COPOS_TESTS=ON -DRODIN_INSTALL_RESOURCES=OFF   # y -DRODIN_USE_KOKKOS=ON para los de dispositivo
cmake --build build --target copos/all -j2   # los drivers grandes usan de 3 a 5 GB cada uno
ctest --test-dir build/copos -L copos        # todas las pruebas de COPOS
ctest --test-dir build/copos -L energy       # si la energía explota o no
```

Los programas quedan en `build/copos/bin`. `-DRODIN_BUILD_COPOS=OFF` compila Rodin sin COPOS. Lo que necesita una
biblioteca ausente (PETSc, MPI, Kokkos) no se compila.

## Solvers en CPU

| aplicación | programa | formulación | procesos |
|---|---|---|---|
| ventrículo | `CCMLC2014_0D`, `PoroelasticSphere_0D` | sistema algebraico-diferencial de 9 incógnitas, BDF de paso variable, Newton escalado | 1 |
| coronaria, flujo | `CoronaryArtery` | P2/P1, viscosidad dependiente del corte, acoplado al ventrículo 0D | MPI |
| coronaria, pared | `CoronarySolid`, `CoronaryArterySolid_PETSc_MPI` | hiperelástico, incompresible (u-p) y compresible (nu = 0,3), Newmark | 1, MPI |
| coronaria, fluido-estructura | `CoronaryArtery_FSI_PETSc_MPI` | monolítico sobre la configuración de referencia | MPI |
| | `CoronaryArtery_FSI_Theta_PETSc_Seq` | particionado θ (He, Wick, Yue y Zheng, 2026), P1/P1, subescalas ortogonales | 1 |
| | `CoronaryArtery_FSI_Explicit_PETSc_Seq`, `…_P1P1_PETSc_Seq` | particionado Robin-Robin, subescalas ortogonales | 1 |
| | `CoronaryArtery_FSI_Explicit_PETSc_MPI` | particionado Robin-Robin con relajación de Aitken, P2/P1 sin subescalas; el completo es `…_PETSc_Seq` | 1 |
| coronaria, pared poroelástica | `CoronaryArtery_Explicit_PoroElastic[_MPI]`, `CoronaryArtery_Monolithic_PoroElastic_MPI`, `PoroelasticWall_{Radial,Layers}` | lazo cerrado con el ventrículo 0D; pared independiente, radial o por capas | 1, MPI |
| arterias, viscoelástico | `ArterialLesion{2D,3D,Axi}_viscous_logarithmic_implicit` | log-conformación, Newton, subescalas ortogonales | MPI |
| | `Pathlines3D` | posproceso: trayectorias en un campo de velocidad guardado | 1 |
| aurícula | `Atrium` | P1 o P2/P1, paso de Oseen o Newton; con `-atrium_device` el paso de flujo va al dispositivo | MPI |
| | `LeftAtrium2D`, `LeftAtrium2D_viscous`, `…_logarithmic`, `…_logarithmic_implicit` | sección plana: newtoniano generalizado y viscoelástico. Con flujo fuerte, el `…_implicit`: `…_viscous` solo sirve con λ·max\|u\|/H pequeño y `…_logarithmic` pide Courant menor que 4 | MPI |
| aurícula, fluido-estructura | `AtriumFSI_Theta_PETSc_MPI` | particionado θ, P1/P1, pared neo-Hookeana gruesa extruida desde la superficie, con la tensión de la imagen; ventrículo 0D | MPI |
| aneurisma, fluido-estructura | `AneurysmFSI` | arteria con saco y dos salidas: Robin-Robin, P1/P1 con sangre newtoniana, Carreau-Yasuda o viscoelástica (Owens, Oldroyd-B); pared de cuñas (d, p), Mooney-Rivlin en el saco (`H` o `S`) y neo-Hooke en la arteria; precarga, ventrículo 0D a la entrada y windkessel de tres elementos: [README](solvers/aneurysm/cpu/README.md) | 1 |
| transporte | `ProteinTest` | escalares transportados con SUPG y difusión transversal | 1 |

Todos los programas particionados usan `Copos/Coupling/ExplicitCoupling.h` y eligen el método con una opción:
`-coronary_coupling robin` o `theta` (`-atrium_coupling` en la aurícula, `-aneurysm_coupling` en el aneurisma).

### Figuras y estudios

Python con `numpy`, `pandas` y `matplotlib`. Cada script explica sus opciones al principio del archivo.

| script, en `solvers/` | qué hace |
|---|---|
| `ventricle/cpu/PoroelasticSphere_0D_Plot.py`, `coronary/cpu/flow/Plot.py` | figuras, medidas de cada latido y errores de balance de una corrida; `--watch 5` la sigue mientras corre |
| `coronary/cpu/flow/nonnewtonian_comparison.py` | viscosidad aparente en las salidas de `CoronaryArtery` frente a la newtoniana |
| `coronary/cpu/poroelastic/run_*.sh` y `postprocess/` | campañas de la pared poroelástica: [README_PoroElastic.md](solvers/coronary/cpu/poroelastic/README_PoroElastic.md) |
| `atrium/cpu/LeftAtrium2D/make_la2d_mesh.py` | malla plana de dos coordenadas para `LeftAtrium2D` |
| `aneurysm/make_aneurysm_mesh.py` | malla de la bifurcación con saco, o de un tubo recto, con las etiquetas de los dos programas (necesita `gmsh`) |
| `aneurysm/cpu/run_studies.sh` | los seis casos (H y S con las tres reologías) y los estudios largos del aneurisma |
| `atrium/cpu/LeftAtrium2D/valve_check.py` | sangre que cruza la mitral cerrada en el CSV de `LeftAtrium2D` |

## Solvers en GPU

| aplicación | programa | formulación |
|---|---|---|
| aurícula, flujo | `KokkosAtriumFlow`, `KokkosAtriumFlowPETSc` | newtoniano, dominio fijo |
| aurícula, reología | `KokkosAtriumRheologyPETSc` | newtoniano, Carreau-Yasuda y log-conformación por características |
| aurícula, transporte y pared | `KokkosAtriumThrombosisPETSc` | los fluidos anteriores, escalares sobre un ciclo grabado y pared de membrana |
| aurícula, electromecánica | `KokkosAtriumElectromechanics` | pared sola: activación eikonal, tensión activa de las fibras y cavidad con circulación, sin resolver el flujo |
| aneurisma, fluido-estructura | `KokkosAneurysmFSI` | los mismos casos, opciones y pared que `AneurysmFSI`; la sangre, su esfuerzo y la malla van en el dispositivo y la pared en la CPU: [README](solvers/aneurysm/gpu/README.md) |
| mallas | `KokkosAtriumRemesh` | refinamiento graduado (CPU, MMG) |
| aurícula, cierre de pared | `PTAGXColumnAtrium` | columnas del modelo de especies sobre la malla real, sin flujo (CPU); su estudio está en `solvers/atrium/gpu/ptagx_pared/` |

No hay solver de GPU para ventrículo (un sistema denso de 9×9 por paso no lo necesita), coronarias ni lesiones de arterias.
