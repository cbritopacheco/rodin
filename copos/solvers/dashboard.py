"""Figures and tables of the CSV that a 0D or coupled simulation writes.

A script gives to `main` three things that describe its program:

  derive(data)   changes units and adds columns to the table of the CSV,
  windows        {title: [panel, ...]}; `series`, `beats`, `loops`, `histogram` and
                 `correlation` make the panels,
  metrics(beat)  {name: value} for the rows of one beat; `limits` and `phases` help.

The column "beat" numbers the heart beats from 0 and "tau" is the time inside them.
By default a script saves a PNG for each window, summary.csv (statistics of every
column) and beats.csv (one column of metrics for each beat). The options --show and
--watch open the windows instead; --watch also reads a CSV that is still growing.
"""
import argparse
import io
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples"))
from plot_style import apply_style, turbo_colors  # noqa: E402

PERIOD = 0.85           # duration of a beat [s]
SYSTOLE = (0.15, 0.45)  # from the start of the activation to the end of the relaxation [s]
SHADE = {"color": "0.92", "lw": 0, "zorder": 0}


# ---- Panels: functions of the axes and the table -----------------------------------
def series(title, unit, *columns):
    """Columns against time, with systole shaded."""
    def panel(ax, data):
        for start in PERIOD * data["beat"].unique():
            ax.axvspan(start + SYSTOLE[0], start + SYSTOLE[1], **SHADE)
        for column in columns:
            ax.plot(data["t"], data[column], label=column)
        ax.set(title=title, xlabel="t [s]", ylabel=unit, xlim=(0, data["t"].max()))
        ax.legend(fontsize=7)
    return panel


def _by_beat(ax, data, x, y):
    groups = data.groupby("beat")
    for (beat, rows), color in zip(groups, turbo_colors(len(groups))):
        ax.plot(rows[x], rows[y], color=color, label=f"beat {beat}")
    ax.legend(fontsize=7)


def beats(title, unit, column):
    """A column against the time inside the beat, one curve for each beat."""
    def panel(ax, data):
        ax.axvspan(*SYSTOLE, **SHADE)
        _by_beat(ax, data, "tau", column)
        ax.set(title=title, xlabel="time in the beat [s]", ylabel=unit)
    return panel


def loops(title, x, y, xlabel, ylabel):
    """A column against another one, one curve for each beat."""
    def panel(ax, data):
        _by_beat(ax, data, x, y)
        ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    return panel


def histogram(column):
    def panel(ax, data):
        ax.hist(data[column].dropna(), bins=60)
        ax.set(xlabel=column, ylabel="steps")
    return panel


def correlation(*columns):
    """Matrix of the correlations between columns."""
    def panel(ax, data):
        image = ax.imshow(data[list(columns)].corr(), vmin=-1, vmax=1)
        ax.set_xticks(range(len(columns)), columns, rotation=90, fontsize=6)
        ax.set_yticks(range(len(columns)), columns, fontsize=6)
        ax.figure.colorbar(image, ax=ax, label="correlation")
    return panel


# ---- Metrics of a beat -------------------------------------------------------------
def limits(beat, *columns):
    return {f"{column} {name}": getattr(beat[column], name)()
            for column in columns for name in ("min", "max")}


def phases(beat, column):
    """Mean of a flow, its systolic and diastolic means, and its peak over the mean."""
    flow, systole = beat[column], beat["tau"].between(*SYSTOLE, inclusive="left")
    return {f"{column} mean": flow.mean(),
            f"{column} systolic mean": flow[systole].mean(),
            f"{column} diastolic mean": flow[~systole].mean(),
            f"{column} peak/mean": flow.max() / flow.mean()}


# ---- The script --------------------------------------------------------------------
def read(path, derive):
    """Table of the complete lines of a CSV, which a program may be writing."""
    text = path.read_text()
    data = pd.read_csv(io.StringIO(text[:text.rfind("\n") + 1]))
    # A row is the end of its step, so t = PERIOD closes the first beat.
    data["beat"] = (np.ceil(data["t"] / PERIOD - 1e-9) - 1).astype(int)
    data["tau"] = data["t"] - PERIOD * data["beat"]
    derive(data)
    return data


def draw(figure, title, panels, data):
    figure.clear()
    figure.suptitle(title)
    for i, panel in enumerate(panels):
        panel(figure.add_subplot(-(-len(panels) // 3), min(3, len(panels)), i + 1), data)
    figure.canvas.draw_idle()


def main(description, derive, windows, metrics):
    parser = argparse.ArgumentParser(description=description,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--outdir", type=Path,
                        help="folder of the figures and tables (default: next to the CSV, "
                             "<name>_figures)")
    parser.add_argument("--show", action="store_true", help="open the windows, save nothing")
    parser.add_argument("--watch", type=float, metavar="SECONDS",
                        help="open the windows and read the CSV again after this time")
    args = parser.parse_args()

    apply_style()
    data = read(args.csv, derive)
    for title, panels in windows.items():
        rows, columns = -(-len(panels) // 3), min(3, len(panels))
        figure = plt.figure(title, figsize=(6 * max(columns, 2), 4.5 * max(rows, 2)),
                            layout="constrained")
        draw(figure, title, panels, data)

    if args.watch:
        plt.show(block=False)
        while plt.get_fignums():
            plt.gcf().canvas.start_event_loop(args.watch)
            data = read(args.csv, derive)
            for title in plt.get_figlabels():
                draw(plt.figure(title), title, windows[title], data)
    elif args.show:
        plt.show()
    else:
        outdir = args.outdir or args.csv.with_name(args.csv.stem + "_figures")
        outdir.mkdir(parents=True, exist_ok=True)
        for title in windows:
            plt.figure(title).savefig(outdir / f"{title.lower().replace(' ', '_')}.png", dpi=150)
        data.describe().T.to_csv(outdir / "summary.csv", index_label="column")
        table = pd.DataFrame({f"beat {beat}": metrics(rows)
                              for beat, rows in data.groupby("beat")})
        table.to_csv(outdir / "beats.csv", index_label="metric")
        print(table.to_string(float_format="{:.5g}".format))
        print(f"wrote {outdir}")
