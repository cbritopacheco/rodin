"""Reproduce the severe-stenosis wall-thickness comparison in Figure 7."""
import argparse
import csv
from pathlib import Path
import subprocess


FORCING = Path(__file__).with_name("higher_severity_forcing.csv")
FIT_PORO = "7574990765.171287"
FIT_PROP = "7758377373.926733"
ALPHA = "0.5082532849523609"


def beat_volumes(path):
    """Integrate both flow directions over the periodic, piecewise-linear beat."""
    with path.open(newline="") as stream:
        samples = [(float(row["phase_s"]), float(row["inflow_m3_s"]))
                   for row in csv.DictReader(stream)]
    prev_t, prev_q = 0.0, samples[-1][1]
    forward = reverse = 0.0
    for t, q in samples:
        dt = t - prev_t
        if prev_q * q < 0:
            dt0 = dt * abs(prev_q) / (abs(prev_q) + abs(q))
            forward += 0.5 * (dt0 * max(prev_q, 0) + (dt-dt0) * max(q, 0))
            reverse += 0.5 * (dt0 * max(-prev_q, 0) + (dt-dt0) * max(-q, 0))
        else:
            area = 0.5 * dt * (prev_q + q)
            forward += max(area, 0)
            reverse += max(-area, 0)
        prev_t, prev_q = t, q
    return forward * 1e9, reverse * 1e9


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    models = [("Radial", 64, FIT_PORO, "-1"), ("Proportional", 0, FIT_PROP, ALPHA),
              ("Shell-1", 0, FIT_PORO, "-1")]
    models.extend((f"Shell-{n}", n, FIT_PORO, "-1") for n in (2, 4, 16))
    summary = []
    for thickness in ("0.90", "1.00", "1.05"):
        volumes = {}
        for name, cells, resistance, alpha in models:
            stem = f"{name}_h{thickness}"
            wave = args.output / f"{stem}.csv"
            diagnostics = args.output / f"{stem}_diagnostics.csv"
            subprocess.run([args.binary.resolve(), str(cells), "0.00025", resistance,
                            alpha, FORCING, wave, diagnostics, thickness], check=True)
            volumes[name] = beat_volumes(wave)
        ref_forward, ref_reverse = volumes["Radial"]
        for name, (forward, reverse) in volumes.items():
            summary.append((thickness, name, forward, reverse,
                            100 * (forward / ref_forward - 1),
                            100 * (reverse / ref_reverse - 1)))
    with (args.output / "volumes.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("thickness_factor", "model", "forward_uL", "reverse_uL",
                         "forward_error_pct", "reverse_error_pct"))
        writer.writerows(summary)


if __name__ == "__main__":
    main()
