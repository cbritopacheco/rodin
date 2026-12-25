# Ventricular wall layers in the coronary manuscript

`PoroelasticWall_Layers` reproduces the pressure-driven comparison in Section 5.1. The wall contracts actively in all heartbeat runs. The inputs are simulated healthy and severe-stenosis beats from the poroelastic closed-loop calculation. Each model receives the same ventricular and aortic pressure histories for a given case. The healthy coronary resistance fits are held fixed across valve settings and wall thicknesses.

The [layer driver](../PoroelasticWall_Layers.cpp) uses one contractile unit driven by mid-surface stretch. Each radial cell has a local blood balance and exchanges fluid with its neighbours. The reference-volume mean of the pore pressure loads the aggregate six-terminal bed. In the [3D coronary FSI driver](../CoronaryArtery_Monolithic_PoroElastic_MPI.cpp), Shell-1 supplies the myocardial pressure and attachment target. The layered comparisons run as a separate executable.

## Reproduce Figure 7

From the repository root, with COPOS configured in a release build:

```sh
cmake --build build --target PoroelasticWall_Layers
study=copos/solvers/coronary/cpu/poroelastic/wall-layers
bin=build/copos/bin/PoroelasticWall_Layers
python3 "$study/compare_layers.py" "$bin" results/wall-layers
```

The Python script uses the standard library. It writes one final beat and one diagnostics file per case. The summary in `results/wall-layers/volumes.csv` gives forward and reverse volume per beat in microlitres and their percentage differences from the 64-cell radial reference at each thickness. Zero crossings are interpolated before integration.

## Run one case

```sh
mkdir -p results/wall-layers
"$bin" 4 0.00025 7574990765.171287 -1 "$study/higher_severity_forcing.csv" \
  results/wall-layers/shell4.csv results/wall-layers/shell4-diagnostics.csv
```

The first argument selects the ventricular model.

| Argument | Wall model |
|---|---|
| `0` | Shell-1 with a single blood content and the mid-surface stress closure |
| Positive integer | Number of radial finite volumes with independent blood contents. Use `2`, `4` or `16` for the displayed shells and `64` for their radial reference. A value of `1` uses one radial cell with the finite-volume mechanics. |
| `uniform:4` | Four mechanical cells constrained to share one blood content, for the matched storage control in the Discussion |
| `shell-gauss:N` | Single blood content with radial equilibrium integrated at N Gauss points |

Subsequent arguments give the time step in seconds, healthy total terminal resistance in Pa s per cubic metre, pressure coefficient, forcing CSV, waveform CSV and diagnostics CSV. A negative pressure coefficient selects the poroelastic load. For the proportional law use mode `0` with its own resistance and coefficient from the comparison script. An optional final thickness factor scales the reference thickness at fixed mid-surface radius. Substitute `healthy_forcing.csv` to run a healthy beat. `"$bin" --passive-inflation` and `"$bin" --passive-equilibrium-shell` compare the wall with the exact inflation of a thick sphere and return 1 when it misses it.

The two forcing files are generated from the [archived healthy calibration and pressure histories](https://github.com/cbritopacheco/coronary-barnafi/tree/8b8c2e1acdec43db0e9df2678d6b67d80f124a43/output/0d-terminal-waveform-calibration). The driver selects Rodin's `paper` parameter set for the archived benchmark. The [manuscript benchmark archive](https://github.com/cbritopacheco/coronary-barnafi/tree/8b8c2e1acdec43db0e9df2678d6b67d80f124a43/output/1d-radial-benchmark) contains the original comparison data and plotting code.
