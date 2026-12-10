#!/usr/bin/env python3
"""Figuras de las corridas de AtriumThrombosis (PTAGX-c v2.2).

    python3 plot_thrombosis.py --dir ~/runs/v22_fine [--out figs] [--region x,y,z,r]

Lee <dir>/ptagx_<ritmo>_d<dosis>_species.csv (y los campos XDMF/HDF5 si hay
h5py) y escribe en <dir>/<out>, en PDF y PNG:

  series     contra el tiempo de sangre, una curva por dosis: trombina máxima
             (con el umbral de 100 nM), fibrina en la orejuela, fracción de la
             fibrina que está en la orejuela e I_dist (por encima de 1 el
             frente es distal);
  dosis      contra j_X: tiempo de encendido, trombina final, fibrina en la
             orejuela y su fracción, un marcador por ritmo;
  pared      fibrina de la película en la pared de la orejuela al final de
             cada corrida, mirada desde fuera, con la misma escala (necesita h5py);
  index.html la tabla de thrombosis_summary.py y todas las figuras.
"""
import argparse
import csv
import glob
import html
import os
import re
import sys

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit("Falta matplotlib: pip install matplotlib numpy h5py")

BURST = 1e-4  # 100 nM, en mol/m^3
STYLE = {"FA": "-", "SR": "--"}
MARK = {"FA": "o", "SR": "s"}
NAMES = {"FA": "FA", "SR": "RS"}
COLOUR = {"FA": "#c0392b", "SR": "#2471a3"}

plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight"})


def load(d, rhythms=None):
    runs = {}
    for f in sorted(glob.glob(os.path.join(d, "ptagx_*_species.csv"))):
        m = re.match(r"ptagx_([A-Za-z]+)_d([0-9.]+)_species\.csv$", os.path.basename(f))
        if not m or (rhythms and m.group(1) not in rhythms):
            continue
        with open(f) as h:
            r = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(h)]
        if r:
            runs[(m.group(1), float(m.group(2)))] = {
                k: np.array([x[k] for x in r]) for k in r[0]}
    return runs


def colours(doses):
    cmap = plt.get_cmap("viridis")
    n = max(len(doses) - 1, 1)
    return {d: cmap(0.9 * i / n) for i, d in enumerate(sorted(doses))}


def ignition(s):
    hit = np.nonzero(s["maxThrombin"] >= BURST)[0]
    return s["tBlood"][hit[0]] if len(hit) else np.nan


def save(fig, out, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"))
    plt.close(fig)
    return f"{name}.png"


def series(runs, out):
    doses = sorted({d for _, d in runs})
    col = colours(doses)
    fig, ax = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    for (rh, d), s in sorted(runs.items()):
        t = s["tBlood"] / 60
        kw = dict(color=col[d], ls=STYLE.get(rh, "-"), lw=1.6)
        ax[0, 0].semilogy(t, np.maximum(1e6 * s["maxThrombin"], 1e-6), **kw)
        ax[0, 1].plot(t, 1e12 * s["fibrinRegion"], **kw)
        ax[1, 0].plot(t, 100 * s["fibrinFraction"], **kw)
        lit = s["maxThrombin"] >= BURST
        ax[1, 1].plot(t[lit], s["distalIndex"][lit], **kw)
    ax[0, 0].axhline(1e6 * BURST, color="0.4", lw=0.8, ls=":")
    ax[0, 0].text(0.01, 1e6 * BURST, " 100 nM", va="bottom", color="0.4",
                  transform=ax[0, 0].get_yaxis_transform())
    ax[1, 1].axhline(1, color="0.4", lw=0.8, ls=":")
    ax[0, 0].set_ylabel("trombina máxima (nM)")
    ax[0, 1].set_ylabel("fibrina en la orejuela (pmol)")
    ax[1, 0].set_ylabel("fibrina en la orejuela (% del total)")
    ax[1, 1].set_ylabel("I_dist tras el encendido")
    for a in ax[1]:
        a.set_xlabel("tiempo de sangre (min)")
    handles = [plt.Line2D([], [], color=col[d], lw=2, label=f"{d:g}") for d in doses]
    rhythms = sorted({rh for rh, _ in runs})
    if len(rhythms) > 1:
        handles += [plt.Line2D([], [], color="k", ls=STYLE.get(r, "-"), label=NAMES.get(r, r))
                    for r in rhythms]
    fig.legend(handles=handles, title="j_X / Kastrup", loc="center left",
               bbox_to_anchor=(1.0, 0.5))
    fig.suptitle("PTAGX-c v2.2: evolución por dosis", x=0.02, ha="left", fontweight="bold")
    return save(fig, out, "series")


def dose_response(runs, out):
    fig, ax = plt.subplots(1, 4, figsize=(14, 3.4))
    for rh in sorted({rh for rh, _ in runs}):
        ds = sorted(d for r, d in runs if r == rh)
        S = [runs[(rh, d)] for d in ds]
        kw = dict(marker=MARK.get(rh, "o"), ls=STYLE.get(rh, "-"), label=NAMES.get(rh, rh),
                  color=COLOUR.get(rh, "0.3"))
        ign = np.array([ignition(s) for s in S]) / 60
        ax[0].plot(ds, ign, **kw)
        never = np.isnan(ign)
        ax[0].plot(np.array(ds)[never], np.full(never.sum(), 0.96), MARK.get(rh, "o"),
                   mfc="none", color=kw["color"], transform=ax[0].get_xaxis_transform())
        ax[1].plot(ds, [1e6 * s["maxThrombin"][-1] for s in S], **kw)
        ax[2].plot(ds, [1e12 * s["fibrinRegion"][-1] for s in S], **kw)
        ax[3].plot(ds, [100 * s["fibrinFraction"][-1] for s in S], **kw)
    ax[0].set_ylabel("encendido (min)\nmarcador vacío arriba = no enciende")
    ax[1].set_ylabel("trombina máxima final (nM)")
    ax[1].set_yscale("log")
    ax[1].axhline(1e6 * BURST, color="0.4", lw=0.8, ls=":")
    ax[2].set_ylabel("fibrina en la orejuela (pmol)")
    ax[3].set_ylabel("en la orejuela (% del total)")
    for a in ax:
        a.set_xscale("log")
        a.set_xlabel("j_X / Kastrup")
    ax[0].legend()
    fig.suptitle("Respuesta a la dosis", x=0.02, ha="left", fontweight="bold")
    fig.tight_layout()
    return save(fig, out, "dosis")


def boundary(T):
    """Triángulos de la frontera de una malla de tetraedros (caras que no se comparten)."""
    F = np.concatenate([T[:, [0, 1, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 3]], T[:, [1, 2, 3]]])
    key = np.sort(F, axis=1)
    _, first, count = np.unique(key, axis=0, return_index=True, return_counts=True)
    return F[first[count == 1]]


def wall(d, runs, out, region):
    """Fibrina de la película en la pared de la orejuela al final de cada corrida."""
    try:
        import h5py
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    except ImportError:
        print("  sin h5py: no hago la figura de la pared (pip install h5py)")
        return None
    panels, geometry = [], {}
    for rh, dose in sorted(runs):
        p = os.path.join(d, f"ptagx_{rh}_d{dose:g}")
        if not os.path.exists(p + ".xdmf"):
            continue
        frames = len(re.findall(r'Time Value="', open(p + ".xdmf").read()))
        last = next((k for k in range(frames - 1, -1, -1)
                     if os.path.exists(f"{p}.film_fibrin.{k:06d}.h5")), None)
        if last is None:
            continue
        with h5py.File(p + ".mesh.h5", "r") as m:
            X = m["Mesh/Geometry/Vertices"][:]
            n = len(X)
            if n not in geometry:
                T = m["Mesh/XDMF/Topology"][:].reshape(-1, 5)[:, 1:].astype(np.int64)
                geometry[n] = (X, boundary(T))
        with h5py.File(f"{p}.film_fibrin.{last:06d}.h5", "r") as h:
            F = h["GridFunction/Values/Data"][:].ravel()
        panels.append((rh, dose, n, F))
    if not panels:
        print("  no encuentro campos film_fibrin en los .h5")
        return None
    X, tri = geometry[panels[0][2]]
    centre = X.mean(axis=0)
    if region:
        laa, r = np.array(region[:3]), region[3]
    else:
        laa, r = centre, 0.25 * np.ptp(X, axis=0).max()
    # La pared cerca de la orejuela, mirada desde fuera del atrio.
    view = laa - centre
    view /= np.linalg.norm(view) or 1
    azim = np.degrees(np.arctan2(view[1], view[0]))
    elev = np.degrees(np.arcsin(np.clip(view[2], -1, 1)))
    top = max(np.percentile(np.concatenate([F for *_, F in panels]), 99.5), 1e-30)
    norm = matplotlib.colors.Normalize(0, top)
    cmap = plt.get_cmap("inferno")
    cols = min(len(panels), 3)
    rows = -(-len(panels) // cols)
    fig = plt.figure(figsize=(4.2 * cols, 4 * rows))
    for i, (rh, dose, n, F) in enumerate(panels):
        X, tri = geometry[n]
        sel = tri[np.linalg.norm(X[tri].mean(axis=1) - laa, axis=1) < 2.5 * r]
        ax = fig.add_subplot(rows, cols, i + 1, projection="3d")
        pc = Poly3DCollection(X[sel], facecolors=cmap(norm(F[sel].mean(axis=1))),
                              edgecolor="none")
        ax.add_collection3d(pc)
        pts = X[sel].reshape(-1, 3)
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(lo[1], hi[1])
        ax.set_zlim(lo[2], hi[2])
        ax.set_box_aspect(hi - lo)
        ax.view_init(elev=elev, azim=azim)
        ax.set_axis_off()
        ax.set_title(f"{NAMES.get(rh, rh)}  j_X = {dose:g}× Kastrup", fontsize=10)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=fig.axes, shrink=0.6,
                 label="ΔF de la película (mol/m²)", format="%.1e")
    fig.suptitle("Fibrina en la pared de la orejuela, al final", x=0.02, ha="left",
                 fontweight="bold")
    return save(fig, out, "pared")


def page(d, out, figs):
    summ = os.path.join(d, "summary.md")
    text = open(summ).read() if os.path.exists(summ) else ""
    def inline(s):
        s = html.escape(s)
        s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
        return re.sub(r"`(.+?)`", r"<code>\1</code>", s)

    body, table = [], False
    for line in text.splitlines():
        if line.startswith("|"):
            if not table:
                body.append("<table>")
                table = True
            if not line.startswith("|---"):
                cells = [inline(c.strip()) for c in line.strip("|").split("|")]
                body.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
            continue
        if table:
            body.append("</table>")
            table = False
        if line.startswith("#"):
            body.append(f"<h2>{html.escape(line.lstrip('# '))}</h2>")
        elif line.strip():
            body.append(f"<p>{inline(line.lstrip('- '))}</p>")
    if table:
        body.append("</table>")
    rows = "\n".join(body)
    imgs = "\n".join(f'<figure><img src="{f}"></figure>' for f in figs if f)
    with open(os.path.join(out, "index.html"), "w") as h:
        h.write(f"""<!DOCTYPE html><html lang="es"><meta charset="utf-8">
<title>PTAGX-c v2.2: resultados</title>
<style>body{{font:15px/1.5 system-ui,sans-serif;max-width:1200px;margin:2em auto;padding:0 1em;color:#222}}
table{{border-collapse:collapse;margin:1em 0;font-size:14px}}td{{border-bottom:1px solid #ddd;padding:4px 10px}}
tr:first-child td{{font-weight:600;border-bottom:2px solid #444}}img{{max-width:100%}}
figure{{margin:2em 0}}code{{background:#f3f3f3;padding:0 3px}}</style>
<h1>PTAGX-c v2.2: resultados</h1><p><code>{html.escape(os.path.abspath(d))}</code></p>
{imgs}
{rows}
</html>""")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".")
    ap.add_argument("--out", default="figs")
    ap.add_argument("--rhythms", default="FA", help="ritmos a mostrar, p. ej. 'FA' o 'FA SR'")
    ap.add_argument("--region", default="44,188.4,-197.3,13",
                    help="la orejuela, x,y,z,r en unidades de la malla; '' para no usarla")
    ap.add_argument("--only-wall", action="store_true",
                    help="sólo la figura de la pared (lee los campos: lo más lento)")
    a = ap.parse_args()
    runs = load(a.dir, a.rhythms.split())
    if not runs:
        sys.exit(f"no hay ptagx_*_species.csv en {a.dir}")
    out = os.path.join(a.dir, a.out)
    os.makedirs(out, exist_ok=True)
    region = [float(x) for x in a.region.split(",")] if a.region else None
    if not a.only_wall:
        series(runs, out)
        dose_response(runs, out)
    if a.only_wall:
        wall(a.dir, runs, out, region)
    figs = [f for f in ("series.png", "dosis.png", "pared.png")
            if os.path.exists(os.path.join(out, f))]
    page(a.dir, out, figs)
    print(f"  {len(figs)} figuras e index.html en {out}")


if __name__ == "__main__":
    main()
