#!/usr/bin/env python3
"""Renders 3D de las corridas de AtriumThrombosis, para presentar.

    python3 render_atrium.py --dir ~/runs/v22_fine [--rhythm FA] [--out render]
        [--size 3840x2160] [--movie auto] [--region x,y,z,r] [--light]

Por cada dosis, al final de la ventana de sangre, y desde dos cámaras (la
orejuela desde fuera y el atrio entero):

  - la pared del atrio, translúcida, con la fibrina de la película (Delta F)
    encima donde la hay;
  - el coágulo: isosuperficie de la fibrina del volumen;
  - la nube de trombina por encima de 100 nM, semitransparente;
  - líneas de corriente del flujo, por |u|, si los campos traen la velocidad.

Todas las dosis con la misma escala de colores y los mismos niveles, para que
se puedan comparar. Escribe en <dir>/<out>:

  <ritmo>_d<dosis>_orejuela.png, <ritmo>_d<dosis>_atrio.png
  montaje_orejuela.png, montaje_atrio.png   todas las dosis en una lámina 16:9
  <ritmo>_d<dosis>.mp4                      la evolución en el tiempo (--movie)

Necesita pyvista y h5py (y imageio-ffmpeg para el video). Sin pantalla usa
EGL con la GPU NVIDIA, o OSMesa; render_atrium.sh lo arregla solo.
"""
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np

try:
    import h5py
    import pyvista as pv
except ImportError as e:
    sys.exit(f"Falta {e.name}: pip install pyvista h5py imageio-ffmpeg")

BURST = 1e-4  # 100 nM, en mol/m^3
THEMES = {
    "dark": dict(bg="#04060b", top="#1b2333", text="white", wall="#c8ccd4"),
    "light": dict(bg="white", top="#e9edf3", text="#1a1a1a", wall="#8a8f99"),
}


# ------------------------------------------------------------------ lectura
def runs_in(d, rhythm):
    out = {}
    for f in glob.glob(os.path.join(d, f"ptagx_{rhythm}_d*.xdmf")):
        m = re.match(rf"ptagx_{rhythm}_d([0-9.]+)\.xdmf$", os.path.basename(f))
        if m:
            out[float(m.group(1))] = f[: -len(".xdmf")]
    return dict(sorted(out.items()))


def frames(prefix):
    """(índice, tiempo de sangre en s) de los cuadros que tienen especies."""
    times = [float(t) for t in re.findall(r'Time Value="([^"]+)"', open(prefix + ".xdmf").read())]
    offset = 0.0
    csvf = prefix + "_species.csv"
    if os.path.exists(csvf):
        with open(csvf) as h:
            first = next(csv.DictReader(h), None)
        if first:
            offset = float(first["t"]) - float(first["tBlood"])
    return [(k, t - offset) for k, t in enumerate(times)
            if os.path.exists(f"{prefix}.thrombin.{k:06d}.h5")]


def field(prefix, name, k):
    f = f"{prefix}.{name}.{k:06d}.h5"
    if not os.path.exists(f):
        return None
    with h5py.File(f, "r") as h:
        return h["GridFunction/Values/Data"][:]


_meshes = {}


def surface(g):
    s = g.extract_surface(algorithm="dataset_surface")
    return s.compute_normals(auto_orient_normals=True)


def mesh(prefix):
    with h5py.File(prefix + ".mesh.h5", "r") as m:
        X = m["Mesh/Geometry/Vertices"][:]
        key = (len(X), float(X.sum()))
        if key not in _meshes:
            T = m["Mesh/XDMF/Topology"][:].reshape(-1, 5)[:, 1:].astype(np.int64)
            cells = np.hstack([np.full((len(T), 1), 4), T]).ravel()
            g = pv.UnstructuredGrid(cells, np.full(len(T), pv.CellType.TETRA, np.uint8), X)
            _meshes[key] = (g, surface(g))
    g, s = _meshes[key]
    return g.copy(deep=False), s.copy(deep=False)


def load(prefix, k):
    g, s = mesh(prefix)
    for name in ("thrombin", "fibrin", "film_fibrin", "velocity"):
        v = field(prefix, name, k)
        if v is None:
            continue
        g.point_data[name] = v if v.ndim == 2 and v.shape[1] == 3 else v.ravel()
    if "film_fibrin" in g.point_data:
        s = surface(g)
    return g, s


# ------------------------------------------------------------------ escena
class Look:
    """Escalas y cámaras comunes a todas las dosis."""

    def __init__(self, scenes, region):
        g = scenes[0][0]
        self.centre = np.array(g.center)
        self.size = g.length
        if region:
            self.laa, self.r = np.array(region[:3]), region[3]
        else:
            self.laa, self.r = self.centre, 0.15 * self.size
        film = np.concatenate([s.point_data.get("film_fibrin", np.zeros(1)) for _, s in scenes])
        fib = np.concatenate([g.point_data.get("fibrin", np.zeros(1)) for g, _ in scenes])
        self.film = max(float(np.percentile(film[film > 0], 99.5)) if (film > 0).any() else 0, 1e-30)
        top = float(fib.max())
        # El coágulo: el mismo nivel para todas las dosis, un décimo de la mayor.
        self.clot = 0.1 * top if top > 0 else None
        speed = [np.linalg.norm(g.point_data["velocity"], axis=1)
                 for g, _ in scenes if "velocity" in g.point_data]
        self.speed = max(float(np.percentile(np.concatenate(speed), 99)), 1e-6) if speed else None
        out = self.laa - self.centre
        self.out = out / (np.linalg.norm(out) or 1)

    def camera(self, pl, which):
        up = np.array([0, 0, 1.0])
        if abs(self.out @ up) > 0.9:
            up = np.array([0, 1.0, 0])
        side = np.cross(self.out, up)
        if which == "orejuela":
            focus = self.laa + 0.2 * (self.centre - self.laa)
            pos = focus + self.size * (self.out + 0.25 * up)
            half = 2.4 * self.r
        else:
            focus = self.centre
            pos = focus + self.size * (0.75 * self.out + 0.45 * side + 0.35 * up)
            half = 0.5 * self.size
        pl.camera_position = [tuple(pos), tuple(focus), tuple(up)]
        b = np.ravel(np.column_stack([focus - half, focus + half]))
        pl.reset_camera(bounds=b)
        # reset_camera deja margen para una esfera; el atrio no la llena.
        pl.camera.zoom(2.0 if which == "orejuela" else 2.3)


def bare(m):
    """La geometría sola: sin campos, para que el color sea el que se pide."""
    return pv.PolyData(m.points, m.faces) if m.n_points else m


def scene(pl, g, s, look, theme, flow=True, scale=1.0, legend=True):
    """legend=False: sin barras de color (otro panel de la lámina las lleva)."""
    T = THEMES[theme]
    # Pared: vidrio esmerilado.
    pl.add_mesh(bare(s), color=T["wall"], opacity=0.13, smooth_shading=True, specular=0.6,
                specular_power=40, show_scalar_bar=False)
    bars = dict(color=T["text"], vertical=True, height=0.32, width=0.025, position_x=0.92,
                title_font_size=int(18 * scale), label_font_size=int(16 * scale),
                n_labels=3, fmt="%.1e", font_family="arial")
    if "film_fibrin" in s.point_data:
        patch = s.threshold(0.04 * look.film, scalars="film_fibrin")
        if patch.n_cells:
            # Un poco hacia dentro de la sangre: si coincide con la pared, parpadea.
            patch = patch.extract_surface(algorithm="dataset_surface")
            patch.points -= 0.002 * look.size * patch.point_normals
            pl.add_mesh(patch, scalars="film_fibrin", cmap="inferno", clim=(0, look.film),
                        smooth_shading=True, specular=0.4, ambient=0.15, show_scalar_bar=legend,
                        scalar_bar_args=dict(bars, title="ΔF pared\n(mol/m²)",
                                             position_y=0.55))
    if "thrombin" in g.point_data and g.point_data["thrombin"].max() > BURST:
        cloud = g.contour([BURST], scalars="thrombin")
        if cloud.n_points:
            pl.add_mesh(bare(cloud.smooth(n_iter=30)), color="#ffb000", opacity=0.28,
                        smooth_shading=True, specular=0.2)
    if look.clot and "fibrin" in g.point_data and g.point_data["fibrin"].max() > look.clot:
        clot = g.contour([look.clot], scalars="fibrin")
        if clot.n_points:
            pl.add_mesh(bare(clot.smooth(n_iter=50)), color="#c1121f", smooth_shading=True,
                        specular=0.8, specular_power=60, ambient=0.1)
    if flow and look.speed and "velocity" in g.point_data:
        u = g.point_data["velocity"]
        if np.abs(u).max() > 0:
            g.point_data["speed"] = np.linalg.norm(u, axis=1)
            rng = np.random.default_rng(1)
            seeds = pv.PolyData(g.points[rng.choice(g.n_points, 350, replace=False)])
            lines = g.streamlines_from_source(seeds, vectors="velocity",
                                              integration_direction="both",
                                              max_steps=4000, max_length=2 * g.length,
                                              initial_step_length=0.5)
            if lines.n_points:
                pl.add_mesh(lines.tube(radius=0.0016 * look.size), scalars="speed",
                            cmap="GnBu_r" if theme == "dark" else "Blues", opacity=0.45,
                            clim=(0, look.speed), smooth_shading=True, show_scalar_bar=legend,
                            scalar_bar_args=dict(bars, title="|u|\n(m/s)", fmt="%.2f",
                                                 position_y=0.12))


def plotter(size, theme):
    T = THEMES[theme]
    pl = pv.Plotter(off_screen=True, window_size=size)
    pl.set_background(T["bg"], top=T["top"])
    pl.enable_depth_peeling(number_of_peels=8)
    pl.enable_anti_aliasing("ssaa")
    pl.enable_lightkit()
    return pl


def label(pl, text, theme, scale=1.0):
    pl.add_text(text, position=(0.03, 0.92), viewport=True, font_size=int(18 * scale),
                color=THEMES[theme]["text"], font="arial")


# ------------------------------------------------------------------ productos
def stills(runs, rhythm, look, scenes, out, size, theme):
    made = {"orejuela": [], "atrio": []}
    for (dose, prefix), (g, s, t) in zip(runs.items(), scenes):
        for view in made:
            pl = plotter(size, theme)
            scale = size[0] / 1920
            scene(pl, g, s, look, theme, flow=(view == "atrio"), scale=scale)
            label(pl, f"{rhythm}  ·  j_X = {dose:g}× Kastrup  ·  {t / 60:.0f} min", theme, scale)
            look.camera(pl, view)
            path = os.path.join(out, f"{rhythm}_d{dose:g}_{view}.png")
            pl.screenshot(path)
            pl.close()
            made[view].append((dose, path))
            print(f"  {os.path.basename(path)}")
    return made


def montage(made, rhythm, out, theme):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = THEMES[theme]
    for view, items in made.items():
        if not items:
            continue
        n = len(items)
        cols = n if n < 4 else (2 if n == 4 else 3)
        rows = -(-n // cols)
        fig = plt.figure(figsize=(16, 9), facecolor=T["bg"])
        for i, (dose, path) in enumerate(items):
            ax = fig.add_subplot(rows, cols, i + 1)
            ax.imshow(plt.imread(path))
            ax.set_axis_off()
            ax.set_title(f"{dose:g}× Kastrup", color=T["text"], fontsize=14)
        fig.suptitle(f"PTAGX-c v2.2 · {rhythm} · coágulo y fibrina en la pared por dosis de j_X",
                     color=T["text"], fontsize=18, fontweight="bold", x=0.02, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        path = os.path.join(out, f"montaje_{view}.png")
        fig.savefig(path, dpi=200, facecolor=T["bg"])
        plt.close(fig)
        print(f"  {os.path.basename(path)}")


def movie(prefix, rhythm, dose, look, out, size, theme, fps):
    fr = frames(prefix)
    if len(fr) < 2:
        print(f"  {os.path.basename(prefix)}: un solo cuadro con especies, sin video")
        return
    path = os.path.join(out, f"{rhythm}_d{dose:g}.mp4")
    pl = plotter(size, theme)
    try:
        pl.open_movie(path, framerate=fps, quality=9)
    except Exception as e:  # sin imageio-ffmpeg
        print(f"  sin video ({e}); pip install imageio-ffmpeg")
        pl.close()
        return
    look.camera(pl, "orejuela")
    base = pl.camera_position
    scale = size[0] / 1920
    for i, (k, t) in enumerate(fr):
        pl.clear_actors()
        for title in list(pl.scalar_bars.keys()):
            pl.remove_scalar_bar(title)
        g, s = load(prefix, k)
        scene(pl, g, s, look, theme, flow=False, scale=scale)
        label(pl, f"{rhythm}  ·  j_X = {dose:g}× Kastrup  ·  t = {t / 60:4.1f} min", theme, scale)
        pl.camera_position = base
        pl.camera.azimuth = 25 * i / max(len(fr) - 1, 1) - 12.5
        for _ in range(max(1, int(round(fps * 0.5)))):
            pl.write_frame()
    pl.close()
    print(f"  {os.path.basename(path)} ({len(fr)} cuadros)")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".")
    ap.add_argument("--rhythm", default="FA")
    ap.add_argument("--out", default="render")
    ap.add_argument("--size", default="3840x2160")
    ap.add_argument("--region", default="44,188.4,-197.3,13",
                    help="la orejuela, x,y,z,r en unidades de la malla; '' para no usarla")
    ap.add_argument("--movie", default="auto",
                    help="dosis del video; 'auto' = la menor que enciende; 'no' = sin video")
    ap.add_argument("--fps", type=int, default=24)
    ap.add_argument("--light", action="store_true", help="fondo claro (para imprimir)")
    a = ap.parse_args()
    theme = "light" if a.light else "dark"
    size = [int(x) for x in a.size.lower().split("x")]
    runs = runs_in(a.dir, a.rhythm)
    if not runs:
        sys.exit(f"no hay ptagx_{a.rhythm}_d*.xdmf en {a.dir}")
    out = os.path.join(a.dir, a.out)
    os.makedirs(out, exist_ok=True)
    scenes = []
    for dose, prefix in runs.items():
        fr = frames(prefix)
        if not fr:
            sys.exit(f"{prefix}: no hay cuadros con especies")
        k, t = fr[-1]
        g, s = load(prefix, k)
        scenes.append((g, s, t))
    region = [float(x) for x in a.region.split(",")] if a.region else None
    look = Look([(g, s) for g, s, _ in scenes], region)
    made = stills(runs, a.rhythm, look, scenes, out, size, theme)
    montage(made, a.rhythm, out, theme)
    if a.movie != "no":
        if a.movie == "auto":
            lit = [d for (d, p), (g, _, _) in zip(runs.items(), scenes)
                   if "thrombin" in g.point_data and g.point_data["thrombin"].max() >= BURST]
            dose = lit[0] if lit else list(runs)[-1]
        else:
            dose = float(a.movie)
        if dose in runs:
            movie(runs[dose], a.rhythm, dose, look, out, size, theme, a.fps)
    print(f"  listo: {out}")


if __name__ == "__main__":
    main()
