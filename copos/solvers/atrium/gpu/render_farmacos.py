#!/usr/bin/env python3
"""Renders 3D de la fibrina en la pared del atrio, sin fármaco y con fármaco.

    python3 render_farmacos.py --dir ~/runs/v22_fine --dose 0.3
        [--prefix ptagx_v24] [--rhythm FA] [--cases none,w]
        [--size 3840x2160] [--video-size 1920x1080] [--seconds 24] [--fps 30]
        [--turns 1] [--lines 320] [--no-video]

Lee las corridas de run_farmacos.sh, <prefijo>_<ritmo>_d<dosis>_<caso>.xdmf, y
escribe en <dir>/render_farmacos_d<dosis>/:

  <caso>_atrio.png, <caso>_orejuela.png   cada caso al final, 4K, fondo
                                          transparente, sin texto;
  lamina_atrio.png, lamina_orejuela.png   los casos lado a lado, con títulos y
                                          escalas, fondo transparente;
  escala_fibrina.png, escala_flujo.png    las barras de color, por separado;
  evolucion.mp4                           la fibrina de la pared creciendo
                                          mientras el atrio gira (fondo blanco:
                                          un mp4 no lleva transparencia).

La escena: la pared como vidrio, las líneas de corriente del flujo por |u| y
la fibrina de la película (delta F, mol/m^2) sobre la pared, con una escala
lineal común a todos los casos: la opacidad sube con F, así que la pared limpia
no tapa nada. El flujo es el mismo en todos los casos (el coágulo no lo
cambia), así que las líneas se trazan una vez.

Paquetes: pyvista h5py matplotlib imageio imageio-ffmpeg. Sin pantalla usa EGL
con la GPU NVIDIA; si falla, anteponer xvfb-run -a.
"""
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np

if not os.environ.get("DISPLAY"):
    os.environ.setdefault("VTK_DEFAULT_OPENGL_WINDOW", "vtkEGLRenderWindow")

try:
    import h5py
    import matplotlib
    import pyvista as pv
except ImportError as e:
    sys.exit(f"Falta {e.name}: pip install pyvista h5py matplotlib imageio imageio-ffmpeg")

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

NAMES = {"none": "Sin fármaco", "xa": "Anti-Xa", "iia": "Anti-IIa", "w": "Warfarina"}
INK, MUTED = "#1d1f24", "#6b7280"
GLASS = "#aeb6c2"
# Fibrina: de un rosa pálido a un granate, como un coágulo.
FIBRIN = LinearSegmentedColormap.from_list(
    "fibrina", ["#fde3d3", "#f6a582", "#de5b4a", "#b11d2b", "#5e0016"])
# Opacidad de la fibrina a lo largo de su escala: la pared limpia no se pinta.
FIBRIN_ALPHA = [0.0, 0.55, 0.8, 0.92, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
FLOW = LinearSegmentedColormap.from_list(
    "flujo", ["#cfe0f1", "#8db7dc", "#4a86c0", "#1d5a9c", "#0b2f63"])
# La dirección de la cámara del render anterior (render_atrium.py) para este atrio.
ATRIUM_VIEW = np.array([0.16, 0.69, -0.71])


# ------------------------------------------------------------------ lectura
def frames(prefix):
    """(índice, tiempo de sangre en s) de los cuadros con la película."""
    times = [float(t) for t in re.findall(r'Time Value="([^"]+)"', open(prefix + ".xdmf").read())]
    offset = 0.0
    with open(prefix + "_species.csv") as h:
        first = next(csv.DictReader(h), None)
    if first:
        offset = float(first["t"]) - float(first["tBlood"])
    return [(k, t - offset) for k, t in enumerate(times)
            if os.path.exists(f"{prefix}.film_fibrin.{k:06d}.h5")]


def values(prefix, name, k):
    with h5py.File(f"{prefix}.{name}.{k:06d}.h5", "r") as h:
        return h["GridFunction/Values/Data"][:]


def summary(prefix):
    """Ignición (s) y fibrina de la orejuela al final (mol), de la corrida."""
    ignition, region = None, None
    if os.path.exists(prefix + ".log"):
        m = re.search(r"ignited at t = ([0-9.eE+-]+)", open(prefix + ".log").read())
        ignition = float(m.group(1)) if m else None
    with open(prefix + "_species.csv") as h:
        rows = list(csv.DictReader(h))
    if rows and "fibrinRegion" in rows[-1]:
        region = float(rows[-1]["fibrinRegion"])
    return ignition, region


class Case:
    def __init__(self, key, prefix, ids):
        self.key, self.prefix, self.ids = key, prefix, ids
        self.frames = frames(prefix)
        if not self.frames:
            sys.exit(f"{prefix}: no hay cuadros con la película")
        self.times = np.array([t for _, t in self.frames])
        self.cache = {}
        self.ignition, self.region = summary(prefix)

    def at(self, i):
        k = self.frames[i][0]
        if k not in self.cache:
            self.cache[k] = values(self.prefix, "film_fibrin", k).ravel()[self.ids]
        return self.cache[k]

    def interpolated(self, t):
        i = int(np.searchsorted(self.times, t))
        if i <= 0:
            return self.at(0)
        if i >= len(self.times):
            return self.at(len(self.times) - 1)
        t0, t1 = self.times[i - 1], self.times[i]
        s = (t - t0) / (t1 - t0) if t1 > t0 else 1.0
        return (1 - s) * self.at(i - 1) + s * self.at(i)

    def note(self):
        parts = []
        parts.append(f"ignición {self.ignition / 60:.1f} min".replace(".", ",")
                     if self.ignition is not None else "no enciende")
        if self.region is not None:
            parts.append(f"fibrina en la orejuela {1e9 * self.region:.1f} nmol".replace(".", ","))
        return "  ·  ".join(parts)


# ------------------------------------------------------------------ escena
class Look:
    """La geometría (pared, capa de fibrina, líneas) y las cámaras, comunes."""

    def __init__(self, prefix, region, lines):
        with h5py.File(prefix + ".mesh.h5", "r") as m:
            X = m["Mesh/Geometry/Vertices"][:]
            T = m["Mesh/XDMF/Topology"][:].reshape(-1, 5)[:, 1:].astype(np.int64)
        cells = np.hstack([np.full((len(T), 1), 4), T]).ravel()
        grid = pv.UnstructuredGrid(cells, np.full(len(T), pv.CellType.TETRA, np.uint8), X)
        wall = grid.extract_surface(pass_pointid=True, algorithm="dataset_surface")
        self.ids = np.asarray(wall.point_data["vtkOriginalPointIds"])
        wall = wall.smooth_taubin(n_iter=40, pass_band=0.08)
        wall = wall.compute_normals(auto_orient_normals=True, split_vertices=False)
        self.centre = np.array(wall.center)
        self.size = wall.length
        self.glass = pv.PolyData(wall.points, wall.faces)
        # La fibrina, apenas hacia la sangre: sobre la pared misma parpadea.
        layer = pv.PolyData(wall.points - 0.0015 * self.size * wall.point_normals, wall.faces)
        layer.point_data["Normals"] = wall.point_normals
        layer.point_data.active_normals_name = "Normals"
        self.layer = layer
        # La orejuela: --region en mm, la salida del solver en metros.
        laa, r = np.array(region[:3]), region[3]
        if np.abs(laa).max() > 20 * np.abs(np.array(wall.bounds)).max():
            laa, r = 1e-3 * laa, 1e-3 * r
        self.laa, self.r = laa, r
        self.up = np.array([0.0, 0.0, 1.0])
        out = ATRIUM_VIEW / np.linalg.norm(ATRIUM_VIEW)
        self.side = np.cross(out, self.up)
        self.view = 0.75 * out + 0.45 * self.side + 0.35 * self.up
        self.lines, self.speed = None, None
        if lines > 0 and os.path.exists(f"{prefix}.velocity.000000.h5"):
            self.trace(grid, prefix, lines)

    def trace(self, grid, prefix, n):
        k = len(glob.glob(f"{prefix}.velocity.*.h5")) - 1
        u = values(prefix, "velocity", k).reshape(-1, 3)
        if not np.abs(u).max() > 0:
            return
        grid.point_data["velocity"] = u
        rng = np.random.default_rng(7)
        seeds = pv.PolyData(grid.points[rng.choice(grid.n_points, n, replace=False)])
        lines = grid.streamlines_from_source(seeds, vectors="velocity",
                                             integration_direction="both", max_steps=4000,
                                             max_length=2 * grid.length,
                                             initial_step_length=0.5)
        if not lines.n_points:
            return
        lines.point_data["speed"] = np.linalg.norm(lines.point_data["velocity"], axis=1)
        self.speed = max(float(np.percentile(lines.point_data["speed"], 99)), 1e-6)
        self.lines = lines.tube(radius=0.0011 * self.size, n_sides=14)

    def atrium(self, angle=0.0):
        c, s = np.cos(angle), np.sin(angle)
        v = self.view
        rotated = np.array([c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]])
        half = 0.5 * self.size
        return self.centre + self.size * rotated, self.centre, half, 2.3

    def appendage(self):
        out = self.laa - self.centre
        out /= np.linalg.norm(out)
        focus = self.laa + 0.2 * (self.centre - self.laa)
        return focus + self.size * (out + 0.25 * self.up), focus, 2.4 * self.r, 1.5


class Stage:
    """Un plotter con la escena; la fibrina se cambia en su sitio."""

    def __init__(self, look, size, hi, flow, background="white"):
        self.look = look
        pl = pv.Plotter(off_screen=True, window_size=list(size))
        pl.set_background(background)
        pl.enable_depth_peeling(number_of_peels=10)
        pl.enable_anti_aliasing("ssaa")
        pl.enable_lightkit()
        pl.add_mesh(look.glass, color=GLASS, opacity=0.16, smooth_shading=True,
                    specular=0.6, specular_power=40, show_scalar_bar=False)
        if flow and look.lines is not None:
            pl.add_mesh(look.lines, scalars="speed", cmap=FLOW, clim=(0, look.speed),
                        opacity=0.5, smooth_shading=True, specular=0.3,
                        show_scalar_bar=False)
        layer = look.layer.copy()
        layer.point_data["F"] = np.zeros(layer.n_points)
        # smooth_shading=True haría que add_mesh dibuje una copia, y show() no
        # le llegaría: las normales ya vienen en la capa y el sombreado se pide
        # aparte.
        self.actor = pl.add_mesh(layer, scalars="F", cmap=FIBRIN, clim=(0, hi),
                                 opacity=FIBRIN_ALPHA, smooth_shading=False, ambient=0.2,
                                 diffuse=0.85, specular=0.35, specular_power=25,
                                 show_scalar_bar=False)
        self.actor.prop.interpolation = "phong"
        self.pl = pl

    def show(self, F):
        data = self.actor.mapper.dataset
        data.point_data["F"][:] = F
        data.point_data["F"].Modified()
        data.Modified()

    def image(self, camera, transparent=False):
        pos, focus, half, zoom = camera
        self.pl.camera_position = [tuple(pos), tuple(focus), tuple(self.look.up)]
        self.pl.reset_camera(bounds=np.ravel(np.column_stack([focus - half, focus + half])))
        self.pl.camera.zoom(zoom)
        self.pl.render()
        return self.pl.screenshot(return_img=True, transparent_background=transparent)

    def close(self):
        self.pl.close()


# ------------------------------------------------------------------ láminas
def crop(img, pad=0.03):
    """Recorta el margen transparente, dejando un poco de aire."""
    alpha = img[..., 3] if img.shape[2] == 4 else (img[..., :3] < 250).any(axis=2)
    rows, cols = np.where(alpha > 0)
    if not len(rows):
        return img
    p = int(pad * max(img.shape[:2]))
    r0, r1 = max(rows.min() - p, 0), min(rows.max() + p, img.shape[0])
    c0, c1 = max(cols.min() - p, 0), min(cols.max() + p, img.shape[1])
    return img[r0:r1, c0:c1]


def style():
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"]})


def colorbar(ax, cmap, hi, label, scale, unit=1.0):
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, hi * unit))
    cb = plt.colorbar(sm, cax=ax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=INK, labelsize=11 * scale, length=0, pad=4 * scale)
    cb.set_label(label, color=INK, fontsize=12 * scale, labelpad=6 * scale)
    return cb


def sheet(cases, imgs, path, title, subtitle, hi, speed):
    style()
    scale = 1.6
    fig = plt.figure(figsize=(16, 9), dpi=240)
    fig.patch.set_alpha(0)
    fig.text(0.035, 0.935, title, color=INK, fontsize=19 * scale, fontweight="bold")
    fig.text(0.035, 0.892, subtitle, color=MUTED, fontsize=12 * scale)
    n = len(cases)
    width = 0.93 / n
    for i, (c, img) in enumerate(zip(cases, imgs)):
        x = 0.035 + i * width
        fig.text(x, 0.815, NAMES.get(c.key, c.key), color=INK, fontsize=16 * scale,
                 fontweight="bold")
        fig.text(x, 0.782, c.note(), color=MUTED, fontsize=11 * scale)
        ax = fig.add_axes([x, 0.16, width - 0.01, 0.6])
        ax.imshow(crop(img))
        ax.set_axis_off()
    colorbar(fig.add_axes([0.08, 0.085, 0.36, 0.022]), FIBRIN, hi,
             "Fibrina depositada en la pared, ΔF (µmol/m²)", scale, unit=1e6)
    if speed:
        colorbar(fig.add_axes([0.56, 0.085, 0.36, 0.022]), FLOW, speed,
                 "Velocidad de la sangre, |u| (m/s)", scale)
    fig.savefig(path, transparent=True)
    plt.close(fig)
    print(f"  {os.path.basename(path)}", flush=True)


def bar_image(cmap, hi, label, path, unit=1.0):
    style()
    fig = plt.figure(figsize=(6, 1.1), dpi=300)
    fig.patch.set_alpha(0)
    colorbar(fig.add_axes([0.05, 0.55, 0.9, 0.22]), cmap, hi, label, 1.0, unit)
    fig.savefig(path, transparent=True)
    plt.close(fig)
    print(f"  {os.path.basename(path)}", flush=True)


# ------------------------------------------------------------------ productos
def stills(cases, look, out, size, hi, title, subtitle):
    for view, flow in (("atrio", True), ("orejuela", False)):
        imgs = []
        for c in cases:
            st = Stage(look, size, hi, flow)
            st.show(c.at(len(c.frames) - 1))
            cam = look.atrium() if view == "atrio" else look.appendage()
            img = st.image(cam, transparent=True)
            st.close()
            path = os.path.join(out, f"{c.key}_{view}.png")
            plt.imsave(path, img)
            print(f"  {os.path.basename(path)}", flush=True)
            imgs.append(img)
        sheet(cases, imgs, os.path.join(out, f"lamina_{view}.png"), title, subtitle,
              hi, look.speed if flow else None)


def font(size):
    from PIL import ImageFont
    from matplotlib import font_manager
    for name in ("Helvetica", "Arial", "DejaVu Sans"):
        try:
            f = font_manager.findfont(font_manager.FontProperties(family=name),
                                      fallback_to_default=False)
            return ImageFont.truetype(f, size)
        except Exception:
            continue
    return ImageFont.load_default()


def video(cases, look, out, size, hi, title, seconds, fps, turns):
    import imageio.v2 as imageio
    from PIL import Image, ImageDraw
    W, H = size
    n = len(cases)
    top, bottom = int(0.13 * H), int(0.13 * H)
    panel = (W // n, H - top - bottom)
    stages = [Stage(look, panel, hi, True) for _ in cases]
    path = os.path.join(out, "evolucion.mp4")
    try:
        writer = imageio.get_writer(path, fps=fps, codec="libx264", quality=9,
                                    macro_block_size=8, pixelformat="yuv420p")
    except Exception as e:
        print(f"  sin video ({e}): pip install imageio imageio-ffmpeg")
        return
    # Las barras de color, hechas una vez.
    style()
    fig = plt.figure(figsize=(W / 100, bottom / 100), dpi=100)
    colorbar(fig.add_axes([0.06, 0.55, 0.38, 0.16]), FIBRIN, hi,
             "Fibrina en la pared, ΔF (µmol/m²)", W / 1920, unit=1e6)
    if look.speed:
        colorbar(fig.add_axes([0.56, 0.55, 0.38, 0.16]), FLOW, look.speed,
                 "|u| (m/s)", W / 1920)
    fig.canvas.draw()
    bars = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3])
    plt.close(fig)
    big, mid, small = font(int(0.030 * H)), font(int(0.024 * H)), font(int(0.019 * H))
    end = max(c.times[-1] for c in cases)
    total = int(seconds * fps)
    hold = int(1.5 * fps)
    for i in range(total + hold):
        s = min(i / max(total - 1, 1), 1.0)
        t = s * end
        angle = 2 * np.pi * turns * s
        canvas = Image.new("RGB", (W, H), "white")
        draw = ImageDraw.Draw(canvas)
        for j, (c, st) in enumerate(zip(cases, stages)):
            st.show(c.interpolated(t))
            img = st.image(look.atrium(angle))
            canvas.paste(Image.fromarray(img[..., :3]), (j * panel[0], top))
            x = j * panel[0] + int(0.04 * panel[0])
            draw.text((x, int(0.035 * H)), NAMES.get(c.key, c.key), fill=INK, font=big)
            if c.ignition is None:
                state = "no enciende"
            elif t >= c.ignition:
                state = f"encendida a los {c.ignition / 60:.1f} min".replace(".", ",")
            else:
                state = "aún sin ignición"
            draw.text((x, int(0.035 * H) + int(0.04 * H)), state, fill=MUTED, font=small)
        clock = f"t = {t / 60:4.1f} min de sangre".replace(".", ",")
        tw = draw.textlength(clock, font=mid)
        draw.text((W - tw - int(0.03 * W), int(0.04 * H)), clock, fill=INK, font=mid)
        # Avance, una línea fina bajo el título.
        y = top - int(0.012 * H)
        draw.line([(int(0.03 * W), y), (W - int(0.03 * W), y)], fill="#e3e6ea", width=3)
        draw.line([(int(0.03 * W), y), (int(0.03 * W + s * (W - 0.06 * W)), y)],
                  fill="#b11d2b", width=3)
        canvas.paste(bars, (0, H - bottom))
        draw.text((int(0.03 * W), H - int(0.03 * H)), title, fill=MUTED, font=small)
        writer.append_data(np.asarray(canvas))
        if i % fps == 0:
            print(f"  video {i}/{total + hold}", flush=True)
    writer.close()
    for st in stages:
        st.close()
    print(f"  evolucion.mp4 ({(total + hold) / fps:.0f} s)", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".")
    ap.add_argument("--dose", default="0.3")
    ap.add_argument("--prefix", default="ptagx_v24", help="ptagx para las corridas v2.2")
    ap.add_argument("--rhythm", default="FA")
    ap.add_argument("--cases", default="none,w")
    ap.add_argument("--region", default="44,188.4,-197.3,13",
                    help="la orejuela, x,y,z,r en mm")
    ap.add_argument("--size", default="3840x2160")
    ap.add_argument("--video-size", default="1920x1080")
    ap.add_argument("--seconds", type=float, default=24)
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--turns", type=float, default=1)
    ap.add_argument("--lines", type=int, default=320, help="líneas de corriente; 0 sin")
    ap.add_argument("--no-video", action="store_true")
    a = ap.parse_args()
    size = [int(x) for x in a.size.lower().split("x")]
    vsize = [int(x) for x in a.video_size.lower().split("x")]
    prefixes = {}
    for key in a.cases.split(","):
        p = os.path.join(a.dir, f"{a.prefix}_{a.rhythm}_d{a.dose}_{key}")
        if os.path.exists(p + ".xdmf"):
            prefixes[key] = p
        else:
            print(f"  falta {p}.xdmf: sin ese caso")
    if not prefixes:
        sys.exit("no hay corridas")
    out = os.path.join(a.dir, f"render_farmacos_d{a.dose}")
    os.makedirs(out, exist_ok=True)
    lock = os.path.join(out, ".corriendo")
    if os.path.exists(lock):
        try:
            os.kill(int(open(lock).read()), 0)
            sys.exit(f"ya hay un render corriendo (pid {open(lock).read().strip()})")
        except (ValueError, ProcessLookupError, PermissionError):
            pass
    open(lock, "w").write(str(os.getpid()))
    try:
        print("  leyendo la malla y trazando las líneas de corriente...", flush=True)
        first = next(iter(prefixes.values()))
        look = Look(first, [float(x) for x in a.region.split(",")], a.lines)
        cases = [Case(k, p, look.ids) for k, p in prefixes.items()]
        hi = max(float(np.percentile(c.at(len(c.frames) - 1), 99.7)) for c in cases)
        hi = max(hi, 1e-30)
        model = "v2.4" if a.prefix.endswith("v24") else "v2.2"
        title = f"PTAGX-c {model} · {a.rhythm} · j_X = {a.dose}× Kastrup"
        end = max(c.times[-1] for c in cases)
        subtitle = f"Fibrina en la pared a los {end / 60:.0f} min de sangre; misma escala y cámara en todos los casos"
        stills(cases, look, out, size, hi, title, subtitle)
        bar_image(FIBRIN, hi, "Fibrina depositada en la pared, ΔF (µmol/m²)",
                  os.path.join(out, "escala_fibrina.png"), unit=1e6)
        if look.speed:
            bar_image(FLOW, look.speed, "Velocidad de la sangre, |u| (m/s)",
                      os.path.join(out, "escala_flujo.png"))
        if not a.no_video:
            video(cases, look, out, vsize, hi, title, a.seconds, a.fps, a.turns)
    finally:
        os.remove(lock)
    print(f"  listo: {out}", flush=True)


if __name__ == "__main__":
    main()
