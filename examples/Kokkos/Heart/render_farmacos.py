#!/usr/bin/env python3
"""Renders 3D de la fibrina en la pared del atrio, sin fármaco y con cada uno.

    python3 render_farmacos.py --dir ~/runs/v22_fine --dose 0.3
        [--prefix ptagx_v24] [--rhythm FA] [--cases none,xa,iia,w]
        [--size 3840x2160] [--video-size 1920x1080] [--seconds 20] [--fps 30]
        [--turns 1] [--decades 3] [--dark] [--no-video]

Lee las corridas de run_farmacos.sh, <prefijo>_<ritmo>_d<dosis>_<caso>.xdmf, y
escribe en <dir>/render_farmacos_d<dosis>/:

  <caso>_orejuela.png, <caso>_atrio.png   cada caso al final, en 4K, con fondo
                                          transparente (para poner en láminas);
  lamina_orejuela.png, lamina_atrio.png   los casos juntos, 16:9, una escala;
  evolucion.mp4                           la fibrina de la pared creciendo en
                                          el tiempo mientras el atrio gira.

La pared lleva la fibrina de la película (delta F, mol/m^2) en escala
logarítmica de --decades décadas bajo el máximo de todos los casos: con una
escala lineal los fármacos, con 10 a 20 veces menos fibrina, no se verían. Todos
los casos comparten escala y cámara. Los campos se guardan cada 100 s de sangre
(species_every=100 de run_farmacos.sh); el video interpola entre ellos, y lo
dice en la imagen.

Paquetes: pyvista h5py matplotlib imageio imageio-ffmpeg. Sin pantalla usa EGL con la
GPU NVIDIA (VTK_DEFAULT_OPENGL_WINDOW=vtkEGLRenderWindow); si no hay, xvfb-run.
"""
import argparse
import csv
import os
import re
import sys

if not os.environ.get("DISPLAY"):
    os.environ.setdefault("VTK_DEFAULT_OPENGL_WINDOW", "vtkEGLRenderWindow")

import numpy as np

try:
    import h5py
    import matplotlib
    import pyvista as pv
except ImportError as e:
    sys.exit(f"Falta {e.name}: pip install pyvista h5py matplotlib imageio imageio-ffmpeg")

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm  # noqa: E402

LABELS = {"none": "Sin fármaco", "xa": "Anti-Xa", "iia": "Anti-IIa", "w": "Warfarina"}
# inferno sin su extremo casi negro, que sobre el fondo oscuro desaparece.
CMAP = ListedColormap(plt.get_cmap("inferno")(np.linspace(0.2, 1.0, 256)), "fibrina")
THEMES = {
    "dark": dict(bg="#07090f", top="#1a2130", text="#f2f2f2", muted="#9aa3b2",
                 wall="#cdbfb6"),
    "light": dict(bg="#ffffff", top="#e6e8ec", text="#191919", muted="#5c6370",
                  wall="#d6c8bf"),
}


# ------------------------------------------------------------------ lectura
def frames(prefix):
    """(índice, tiempo de sangre en s) de los cuadros que traen la película."""
    xdmf = open(prefix + ".xdmf").read()
    times = [float(t) for t in re.findall(r'Time Value="([^"]+)"', xdmf)]
    offset = 0.0
    with open(prefix + "_species.csv") as h:
        first = next(csv.DictReader(h), None)
    if first:
        offset = float(first["t"]) - float(first["tBlood"])
    out = [(k, t - offset) for k, t in enumerate(times)
           if os.path.exists(f"{prefix}.film_fibrin.{k:06d}.h5")]
    return [(k, t) for k, t in out if t >= 0]


def values(prefix, name, k):
    with h5py.File(f"{prefix}.{name}.{k:06d}.h5", "r") as h:
        return h["GridFunction/Values/Data"][:].ravel()


def wall(prefix):
    """La superficie del atrio, suavizada, y el vértice del volumen de cada punto."""
    with h5py.File(prefix + ".mesh.h5", "r") as m:
        X = m["Mesh/Geometry/Vertices"][:]
        T = m["Mesh/XDMF/Topology"][:].reshape(-1, 5)[:, 1:].astype(np.int64)
    cells = np.hstack([np.full((len(T), 1), 4), T]).ravel()
    g = pv.UnstructuredGrid(cells, np.full(len(T), pv.CellType.TETRA, np.uint8), X)
    s = g.extract_surface(pass_pointid=True)
    ids = np.asarray(s.point_data["vtkOriginalPointIds"]).copy()
    s = s.triangulate().smooth_taubin(n_iter=30, pass_band=0.05)
    s.clear_data()
    s = s.compute_normals(auto_orient_normals=True, split_vertices=False)
    return s, ids


def summary(prefix):
    """Fibrina de la pared (total y en la orejuela) al final, e ignición."""
    with open(prefix + "_species.csv") as h:
        rows = list(csv.DictReader(h))
    last = rows[-1] if rows else {}
    ign = None
    if os.path.exists(prefix + ".log"):
        m = re.search(r"ignited at t = ([0-9.eE+-]+)", open(prefix + ".log").read())
        ign = float(m.group(1)) if m else None
    return dict(film=float(last.get("fibrinFilm", 0) or 0),
                filmRegion=float(last.get("fibrinFilmRegion", 0) or 0), ignition=ign)


class Case:
    def __init__(self, key, prefix, ids):
        self.key, self.prefix, self.ids = key, prefix, ids
        self.frames = frames(prefix)
        if not self.frames:
            sys.exit(f"{prefix}: no hay cuadros con la película")
        self.times = np.array([t for _, t in self.frames])
        self.cache = {}
        self.info = summary(prefix)

    def at(self, i):
        k = self.frames[i][0]
        if k not in self.cache:
            self.cache[k] = values(self.prefix, "film_fibrin", k)[self.ids]
        return self.cache[k]

    def interpolated(self, t):
        """delta F en el tiempo t, lineal entre los dos cuadros que lo rodean."""
        j = int(np.searchsorted(self.times, t))
        if j <= 0:
            return self.at(0)
        if j >= len(self.times):
            return self.at(len(self.times) - 1)
        a = (t - self.times[j - 1]) / (self.times[j] - self.times[j - 1])
        return (1 - a) * self.at(j - 1) + a * self.at(j)


# ------------------------------------------------------------------ escena
class Stage:
    """Un plotter por caso, con la pared y su escala; la cámara la fija Orbit."""

    def __init__(self, surface, size, theme, lo, hi):
        T = THEMES[theme]
        self.lo, self.hi = lo, hi
        self.mesh = surface.copy()
        self.mesh.point_data["F"] = np.full(self.mesh.n_points, 0.5 * lo)
        pl = pv.Plotter(off_screen=True, window_size=list(size))
        pl.set_background(T["bg"])  # liso, igual a la lámina: los paneles no se notan
        pl.enable_anti_aliasing("ssaa")
        pl.enable_lightkit()
        try:  # sombras de contacto en los pliegues: le dan volumen a la pared
            pl.enable_ssao(radius=0.015 * surface.length, bias=0.002 * surface.length,
                           kernel_size=128)
        except Exception:
            pass
        actor = pl.add_mesh(self.mesh, scalars="F", cmap=CMAP, log_scale=True, clim=(lo, hi),
                            below_color=T["wall"], smooth_shading=True, ambient=0.18,
                            diffuse=0.85, specular=0.35, specular_power=24,
                            show_scalar_bar=False)
        # La malla que dibuja el mapper: según la versión, add_mesh copia la nuestra.
        self.drawn = actor.mapper.dataset
        self.pl = pl

    def show(self, F):
        self.drawn.point_data["F"] = np.where(F > self.lo, F, 0.5 * self.lo)
        self.drawn.set_active_scalars("F")
        self.drawn.Modified()

    def image(self, camera, transparent=False):
        """camera: (posición, foco, arriba, caja a encuadrar, zoom)."""
        pos, focus, up, box, zoom = camera
        self.pl.camera_position = [pos, focus, up]
        self.pl.camera.view_angle = 30
        self.pl.reset_camera(bounds=box)  # conserva la dirección, ajusta la distancia
        self.pl.camera.zoom(zoom)
        self.pl.render()
        return self.pl.screenshot(return_img=True, transparent_background=transparent)

    def close(self):
        self.pl.close()


class Orbit:
    """Cámaras: de frente a la orejuela, y girando alrededor del eje del atrio."""

    def __init__(self, surface, region):
        self.centre = np.array(surface.center)
        self.radius = 0.5 * surface.length
        self.box = surface.bounds
        laa = np.array(region[:3]) if region else self.centre + [self.radius, 0, 0]
        self.laa, self.r = laa, (region[3] if region else 0.3 * self.radius)
        out = laa - self.centre
        up = np.array([0.0, 0.0, 1.0])
        out -= (out @ up) * up
        if np.linalg.norm(out) < 1e-9:
            out = np.array([1.0, 0.0, 0.0])
        self.out = out / np.linalg.norm(out)
        self.up = up
        self.side = np.cross(up, self.out)

    def atrium(self, angle=0.0, lift=0.25):
        v = np.cos(angle) * self.out + np.sin(angle) * self.side + lift * self.up
        v /= np.linalg.norm(v)
        pos = self.centre + 3 * self.radius * v
        # reset_camera encuadra la esfera que envuelve la caja; el atrio no la llena.
        return (tuple(pos), tuple(self.centre), tuple(self.up), self.box, 1.45)

    def appendage(self):
        focus = self.laa + 0.25 * (self.centre - self.laa)
        v = self.out + 0.3 * self.up + 0.2 * self.side
        v /= np.linalg.norm(v)
        half = 1.8 * self.r
        box = np.ravel(np.column_stack([focus - half, focus + half]))
        return (tuple(focus + 3 * self.radius * v), tuple(focus), tuple(self.up), box, 1.3)


# ------------------------------------------------------------------ lámina
class Sheet:
    """La lámina 16:9: título, un panel por caso y la barra de color común."""

    def __init__(self, cases, title, theme, lo, hi, width_px, dpi=100):
        T = THEMES[theme]
        self.T = T
        n = len(cases)
        cols = n if n <= 2 else (2 if n == 4 else 3)
        rows = -(-n // cols)
        w = width_px / dpi
        self.fig = plt.figure(figsize=(w, w * 9 / 16), dpi=dpi, facecolor=T["bg"])
        scale = w / 19.2
        self.scale = scale
        top, bottom = 0.85, 0.13
        gs = self.fig.add_gridspec(rows, cols, left=0.02, right=0.98, top=top, bottom=bottom,
                                   wspace=0.01, hspace=0.16)
        self.axes, self.images = [], []
        for i, c in enumerate(cases):
            ax = self.fig.add_subplot(gs[i // cols, i % cols])
            ax.set_axis_off()
            name = LABELS.get(c.key, c.key)
            ax.set_title(name, color=T["text"], fontsize=17 * scale, fontweight="bold",
                         loc="left", pad=4 * scale)
            self.axes.append(ax)
            self.images.append(None)
        self.fig.text(0.02, 0.955, title, color=T["text"], fontsize=22 * scale,
                      fontweight="bold", va="center")
        self.sub = self.fig.text(0.02, 0.915, "", color=T["muted"], fontsize=14 * scale,
                                 va="center")
        cax = self.fig.add_axes([0.30, 0.055, 0.40, 0.022])
        cb = self.fig.colorbar(plt.cm.ScalarMappable(norm=LogNorm(lo, hi), cmap=CMAP),
                               cax=cax, orientation="horizontal")
        cb.outline.set_visible(False)
        cb.ax.tick_params(colors=T["text"], labelsize=12 * scale, length=0)
        cb.set_label("fibrina en la pared, δF (mol/m²)", color=T["text"],
                     fontsize=13 * scale, labelpad=4 * scale)
        self.notes = [ax.text(0.0, 0.01, "", transform=ax.transAxes, color=T["muted"],
                              fontsize=12 * scale, va="bottom") for ax in self.axes]
        self.bar = None

    def fill(self, imgs, subtitle, notes=None, progress=None):
        for i, img in enumerate(imgs):
            if self.images[i] is None:
                self.images[i] = self.axes[i].imshow(img, interpolation="antialiased")
            else:
                self.images[i].set_data(img)
            if notes:
                self.notes[i].set_text(notes[i])
        self.sub.set_text(subtitle)
        if progress is not None:
            if self.bar is None:
                self.fig.add_artist(plt.Rectangle((0.02, 0.89), 0.96, 0.004,
                                                  transform=self.fig.transFigure,
                                                  color=self.T["top"]))
                self.bar = plt.Rectangle((0.02, 0.89), 0, 0.004,
                                         transform=self.fig.transFigure, color="#f8a13f")
                self.fig.add_artist(self.bar)
            self.bar.set_width(0.96 * progress)

    def array(self):
        self.fig.canvas.draw()
        return np.asarray(self.fig.canvas.buffer_rgba())[..., :3].copy()

    def save(self, path):
        self.fig.savefig(path, facecolor=self.T["bg"])


# ------------------------------------------------------------------ productos
def note(c):
    i = c.info
    ign = f"ignición {i['ignition']:.0f} s" if i["ignition"] is not None else "no enciende"
    return f"{ign}  ·  pared {i['film']:.2e} mol, orejuela {i['filmRegion']:.2e} mol"


def stills(cases, surface, orbit, out, size, theme, lo, hi, title):
    shots = {"orejuela": orbit.appendage(), "atrio": orbit.atrium(angle=np.radians(35))}
    pics = {v: [] for v in shots}
    for c in cases:
        st = Stage(surface, size, theme, lo, hi)
        st.show(c.at(len(c.frames) - 1))
        for view, cam in shots.items():
            img = st.image(cam, transparent=True)
            path = os.path.join(out, f"{c.key}_{view}.png")
            plt.imsave(path, img)
            # En la lámina, sobre su fondo.
            a = img[..., 3:4] / 255.0
            bg = np.array(matplotlib.colors.to_rgb(THEMES[theme]["bg"])) * 255
            pics[view].append((img[..., :3] * a + bg * (1 - a)).astype(np.uint8))
            print(f"  {os.path.basename(path)}")
        st.close()
    tEnd = max(c.times[-1] for c in cases)
    for view, imgs in pics.items():
        sheet = Sheet(cases, title, theme, lo, hi, size[0])
        sheet.fill(imgs, f"al final: {tEnd / 60:.0f} min de sangre  ·  "
                         f"{'la orejuela' if view == 'orejuela' else 'el atrio entero'}",
                   notes=[note(c) for c in cases])
        path = os.path.join(out, f"lamina_{view}.png")
        sheet.save(path)
        plt.close(sheet.fig)
        print(f"  {os.path.basename(path)}")


def video(cases, surface, orbit, out, size, theme, lo, hi, title, seconds, fps, turns):
    try:
        import imageio.v2 as imageio
        writer = imageio.get_writer(os.path.join(out, "evolucion.mp4"), fps=fps,
                                    codec="libx264", quality=9, macro_block_size=8,
                                    ffmpeg_params=["-pix_fmt", "yuv420p"])
    except Exception as e:
        print(f"  sin video ({e}): pip install imageio imageio-ffmpeg")
        return
    n = len(cases)
    cols = n if n <= 2 else (2 if n == 4 else 3)
    rows = -(-n // cols)
    panel = (int(size[0] * 0.96 / cols), int(size[1] * 0.75 / rows))
    stages = [Stage(surface, panel, theme, lo, hi) for _ in cases]
    sheet = Sheet(cases, title, theme, lo, hi, size[0])
    t0 = min(c.times[0] for c in cases)
    t1 = max(c.times[-1] for c in cases)
    every = np.median(np.diff(cases[0].times)) if len(cases[0].times) > 1 else 0
    total = int(round(seconds * fps))
    hold = int(round(1.5 * fps))  # al final se queda quieto un momento
    for i in range(total + hold):
        u = min(i / max(total - 1, 1), 1.0)
        t = t0 + (t1 - t0) * (3 * u * u - 2 * u ** 3)  # empieza y termina suave
        cam = orbit.atrium(angle=2 * np.pi * turns * u,
                           lift=0.25 + 0.12 * np.sin(2 * np.pi * u))
        imgs = []
        for c, st in zip(cases, stages):
            st.show(c.interpolated(t))
            imgs.append(st.image(cam))
        sheet.fill(imgs, f"t = {t / 60:4.1f} min de sangre"
                         + (f"  ·  campos cada {every:.0f} s, interpolados" if every else ""),
                   progress=(t - t0) / max(t1 - t0, 1e-9))
        writer.append_data(sheet.array())
        if i % fps == 0:
            print(f"  video {i}/{total + hold}", end="\r", flush=True)
    writer.close()
    for st in stages:
        st.close()
    plt.close(sheet.fig)
    print(f"\n  evolucion.mp4 ({(total + hold) / fps:.0f} s)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", default=os.path.expanduser("~/runs/v22_fine"))
    ap.add_argument("--dose", required=True)
    ap.add_argument("--prefix", default="ptagx_v24", help="ptagx para las corridas v2.2")
    ap.add_argument("--rhythm", default="FA")
    ap.add_argument("--cases", default="none,xa,iia,w")
    ap.add_argument("--region", default="44,188.4,-197.3,13",
                    help="la orejuela, x,y,z,r en mm (como region= del solver); '' sin ella")
    ap.add_argument("--size", default="3840x2160", help="las imágenes fijas")
    ap.add_argument("--video-size", default="1920x1080")
    ap.add_argument("--seconds", type=float, default=20, help="duración del giro")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--turns", type=float, default=1, help="vueltas del atrio en el video")
    ap.add_argument("--decades", type=float, default=3, help="décadas de la escala de color")
    ap.add_argument("--dark", action="store_true", help="fondo oscuro en vez de blanco")
    ap.add_argument("--no-video", action="store_true")
    a = ap.parse_args()
    theme = "dark" if a.dark else "light"
    size = [int(x) for x in a.size.lower().split("x")]
    vsize = [int(x) for x in a.video_size.lower().split("x")]

    prefixes = {}
    for key in a.cases.split(","):
        p = os.path.join(a.dir, f"{a.prefix}_{a.rhythm}_d{a.dose}_{key}")
        if os.path.exists(p + ".xdmf") and os.path.exists(p + "_species.csv"):
            prefixes[key] = p
        else:
            print(f"  falta {p}.xdmf: sin ese caso")
    if not prefixes:
        sys.exit("no hay ninguna corrida")
    print("  leyendo la malla...")
    surface, ids = wall(next(iter(prefixes.values())))
    cases = [Case(k, p, ids) for k, p in prefixes.items()]

    final = np.concatenate([c.at(len(c.frames) - 1) for c in cases])
    if not (final > 0).any():
        sys.exit("ningún caso tiene fibrina en la pared")
    hi = float(np.percentile(final[final > 0], 99.5))
    lo = hi / 10 ** a.decades
    region = [float(x) for x in a.region.split(",")] if a.region else None
    if region and surface.length < 1 and max(abs(x) for x in region) > 1:
        region = [1e-3 * x for x in region]  # la salida está en metros, --region en mm
    orbit = Orbit(surface, region)
    out = os.path.join(a.dir, f"render_farmacos_d{a.dose}")
    os.makedirs(out, exist_ok=True)
    # Dos copias a la vez escribirían el mismo video: la segunda se va.
    lock = os.path.join(out, ".corriendo")
    if os.path.exists(lock):
        other = open(lock).read().strip()
        if other.isdigit() and os.path.exists(f"/proc/{other}"):
            sys.exit(f"ya hay un render en curso (pid {other}); espera o detenlo")
    open(lock, "w").write(str(os.getpid()))
    model = "v2.4" if a.prefix.endswith("v24") else "v2.2"
    title = (f"Fibrina en la pared del atrio  ·  {a.rhythm}  ·  "
             f"j_X = {a.dose}× Kastrup  ·  PTAGX-c {model}")
    stills(cases, surface, orbit, out, size, theme, lo, hi, title)
    if not a.no_video:
        video(cases, surface, orbit, out, vsize, theme, lo, hi, title, a.seconds, a.fps,
              a.turns)
    os.remove(lock)
    print(f"  listo: {out}")


if __name__ == "__main__":
    main()
