#!/usr/bin/env python3
"""Renders 3D de la fibrina en el atrio, sin fármaco y con un fármaco, lado a lado.

    python3 render_farmacos.py --dir ~/runs/v22_fine --dose 0.3
        [--cases none,w] [--prefix ptagx_v24] [--rhythm FA]
        [--size 3840x2160] [--video-size 1920x1080] [--seconds 20] [--fps 30]
        [--turns 1] [--dark] [--no-video]

La escena es la de render_atrium.py, la misma para los casos y con la misma
escala: la pared como vidrio, la fibrina de la película encima (delta F), el
coágulo del volumen en rojo, la nube de trombina sobre 100 nM y las líneas de
corriente por |u|. Escribe en <dir>/render_farmacos_d<dosis>/:

  <caso>_atrio.png, <caso>_orejuela.png   cada caso al final, 4K, fondo
                                          transparente;
  lamina_atrio.png, lamina_orejuela.png   los casos lado a lado, 4K, fondo
                                          transparente;
  evolucion.mp4                           la fibrina de la pared creciendo
                                          mientras el atrio gira, los casos
                                          lado a lado.

Los campos se guardan cada 100 s de sangre (species_every=100 de
run_farmacos.sh); el video interpola entre ellos y lo dice en la imagen.

Paquetes: pyvista h5py imageio imageio-ffmpeg. Sin pantalla usa EGL con la GPU
NVIDIA; si falla, anteponer xvfb-run -a.
"""
import argparse
import os
import sys

if not os.environ.get("DISPLAY"):
    os.environ.setdefault("VTK_DEFAULT_OPENGL_WINDOW", "vtkEGLRenderWindow")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

import render_atrium as ra  # noqa: E402

pv = ra.pv
LABELS = {"none": "Sin fármaco", "xa": "Anti-Xa", "iia": "Anti-IIa", "w": "Warfarina"}


# ------------------------------------------------------------------ casos
class Case:
    """Una corrida: sus cuadros, la última escena y la película de cada cuadro."""

    def __init__(self, key, prefix):
        self.key, self.prefix = key, prefix
        self.name = LABELS.get(key, key)
        self.frames = ra.frames(prefix)
        if not self.frames:
            sys.exit(f"{prefix}: no hay cuadros con especies")
        self.times = np.array([t for _, t in self.frames])
        # La última escena: la de las imágenes fijas y la que fija la escala.
        self.g, self.s = ra.load(prefix, self.frames[-1][0])
        self.cache = {}

    def film(self, i):
        k = self.frames[i][0]
        if k not in self.cache:
            v = ra.field(self.prefix, "film_fibrin", k)
            self.cache[k] = np.zeros(self.g.n_points) if v is None else v.ravel()
        return self.cache[k]

    def film_at(self, t):
        """delta F de cada vértice en t, lineal entre los cuadros que lo rodean."""
        j = int(np.searchsorted(self.times, t))
        if j <= 0:
            return self.film(0)
        if j >= len(self.times):
            return self.film(len(self.times) - 1)
        a = (t - self.times[j - 1]) / (self.times[j] - self.times[j - 1])
        return (1 - a) * self.film(j - 1) + a * self.film(j)

    def caption(self):
        with open(self.prefix + "_species.csv") as h:
            last = list(ra.csv.DictReader(h))[-1]
        log = open(self.prefix + ".log").read() if os.path.exists(self.prefix + ".log") else ""
        m = ra.re.search(r"ignited at t = ([0-9.eE+-]+)", log)
        ign = f"ignición a los {float(m.group(1)) / 60:.1f} min" if m else "no enciende"
        return f"{ign}  ·  fibrina en la pared {float(last.get('fibrinFilm', 0)):.2e} mol"


def plotter(size, theme):
    """Un panel. Los casos lado a lado se juntan como imágenes: el SSAA de VTK
    solo funciona con un renderer por ventana."""
    pl = pv.Plotter(off_screen=True, window_size=list(size))
    T = ra.THEMES[theme]
    if theme == "light":
        pl.set_background("white")
    else:
        pl.set_background(T["bg"], top=T["top"])
    pl.enable_depth_peeling(number_of_peels=8)
    pl.enable_anti_aliasing("ssaa")
    pl.enable_lightkit()
    return pl


def imsave(path, img):
    import imageio.v2 as imageio
    imageio.imwrite(path, img)


def text(pl, s, theme, scale, pos, size):
    return pl.add_text(s, position=pos, viewport=True, font_size=int(size * scale),
                       color=ra.THEMES[theme]["text"], font="arial")


# ------------------------------------------------------------------ fijas
def stills(cases, look, out, size, theme, title):
    scale = size[0] / 1920
    n = len(cases)
    for view in ("atrio", "orejuela"):
        # Cada caso solo, con fondo transparente.
        for c in cases:
            pl = plotter(size, theme)
            ra.scene(pl, c.g, c.s, look, theme, flow=(view == "atrio"), scale=scale)
            look.camera(pl, view)
            path = os.path.join(out, f"{c.key}_{view}.png")
            pl.screenshot(path, transparent_background=True)
            pl.close()
            print(f"  {os.path.basename(path)}")
        # Lado a lado: una escala, las barras solo en el último panel.
        panel = (size[0] // n, size[1])
        imgs = []
        for i, c in enumerate(cases):
            pl = plotter(panel, theme)
            ra.scene(pl, c.g, c.s, look, theme, flow=(view == "atrio"), scale=scale * 0.8,
                     legend=(i == n - 1))
            if i == 0:
                text(pl, title, theme, scale, (0.06, 0.94), 13)
            text(pl, c.name, theme, scale, (0.06, 0.87), 20)
            text(pl, c.caption(), theme, scale, (0.06, 0.83), 10)
            look.camera(pl, view)
            imgs.append(pl.screenshot(return_img=True, transparent_background=True))
            pl.close()
        path = os.path.join(out, f"lamina_{view}.png")
        imsave(path, np.hstack(imgs))
        print(f"  {os.path.basename(path)}")


# ------------------------------------------------------------------ video
class Wall:
    """La superficie de un caso, fija, para poner encima la película de cada cuadro."""

    def __init__(self, g):
        s = g.extract_surface(pass_pointid=True)
        self.ids = np.asarray(s.point_data["vtkOriginalPointIds"])
        s.clear_data()
        self.surface = s.compute_normals(auto_orient_normals=True, split_vertices=False)

    def patch(self, F, look):
        s = self.surface
        s.point_data["film_fibrin"] = F[self.ids]
        p = s.threshold(0.04 * look.film, scalars="film_fibrin")
        if not p.n_cells:
            return None
        p = p.extract_surface(algorithm="dataset_surface")
        p.points -= 0.002 * look.size * p.point_normals  # hacia la sangre: no parpadea
        return p


def video(cases, look, out, size, theme, title, seconds, fps, turns):
    path = os.path.join(out, "evolucion.mp4")
    scale = size[0] / 1920
    n = len(cases)
    try:
        import imageio.v2 as imageio
        writer = imageio.get_writer(path, fps=fps, codec="libx264", quality=9,
                                    macro_block_size=8, ffmpeg_params=["-pix_fmt", "yuv420p"])
    except Exception as e:
        print(f"  sin video ({e}): pip install imageio imageio-ffmpeg")
        return
    panel = (size[0] // n, size[1])
    pls = [plotter(panel, theme) for _ in cases]
    T = ra.THEMES[theme]
    bars = dict(color=T["text"], vertical=True, height=0.3, width=0.03, position_x=0.88,
                title_font_size=int(14 * scale), label_font_size=int(12 * scale),
                n_labels=3, fmt="%.1e", font_family="arial")
    walls = [Wall(c.g) for c in cases]
    clocks, patches = [], [None] * n
    # Lo que no cambia: la pared de vidrio y las líneas de corriente del ciclo.
    for i, (c, pl) in enumerate(zip(cases, pls)):
        flow = c.g.copy(deep=False)
        for key in ("film_fibrin", "thrombin", "fibrin"):
            flow.point_data.pop(key, None)
        ra.scene(pl, flow, ra.bare(c.s), look, theme, flow=True, scale=scale * 0.8,
                 legend=(i == n - 1))
        if i == 0:
            text(pl, title, theme, scale, (0.05, 0.94), 12)
        text(pl, c.name, theme, scale, (0.05, 0.87), 18)
        clocks.append(text(pl, "", theme, scale, (0.05, 0.05), 12))
    t0 = min(c.times[0] for c in cases)
    t1 = max(c.times[-1] for c in cases)
    every = np.median(np.diff(cases[0].times)) if len(cases[0].times) > 1 else 0
    total = int(round(seconds * fps))
    hold = int(round(1.5 * fps))  # al final se queda quieto un momento
    for f in range(total + hold):
        u = min(f / max(total - 1, 1), 1.0)
        t = t0 + (t1 - t0) * (3 * u * u - 2 * u ** 3)  # arranca y termina suave
        ang = 360 * turns * u
        imgs = []
        for i, (c, w, pl) in enumerate(zip(cases, walls, pls)):
            if patches[i] is not None:
                pl.remove_actor(patches[i])
                patches[i] = None
            p = w.patch(c.film_at(t), look)
            if p is not None:
                patches[i] = pl.add_mesh(
                    p, scalars="film_fibrin", cmap="inferno", clim=(0, look.film),
                    smooth_shading=True, specular=0.4, ambient=0.15,
                    show_scalar_bar=(i == n - 1),
                    scalar_bar_args=dict(bars, title="ΔF pared\n(mol/m²)", position_y=0.55))
            clocks[i].SetInput(f"t = {t / 60:4.1f} min de sangre"
                               + (f"   (campos cada {every:.0f} s, interpolados)"
                                  if every and i == 0 else ""))
            # El encuadre de la imagen fija del atrio, girado alrededor de su eje.
            pl.camera.view_angle = 30  # zoom() divide el ángulo: se repone cada cuadro
            look.camera(pl, "atrio")
            pl.camera.Azimuth(ang)
            pl.camera.Elevation(8 * np.sin(np.radians(ang)))
            pl.camera.OrthogonalizeViewUp()
            pl.render()  # sin esto, desde el segundo cuadro la cámara se ignora
            imgs.append(pl.screenshot(return_img=True))
        writer.append_data(np.hstack(imgs))
        if f % fps == 0:
            print(f"  video {f}/{total + hold}", end="\r", flush=True)
    writer.close()
    for pl in pls:
        pl.close()
    print(f"\n  evolucion.mp4 ({(total + hold) / fps:.0f} s)")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.expanduser("~/runs/v22_fine"))
    ap.add_argument("--dose", required=True)
    ap.add_argument("--cases", default="none,w", help="none, xa, iia, w, separados por coma")
    ap.add_argument("--prefix", default="ptagx_v24", help="ptagx para las corridas v2.2")
    ap.add_argument("--rhythm", default="FA")
    ap.add_argument("--region", default="44,188.4,-197.3,13",
                    help="la orejuela, x,y,z,r en mm (como region= del solver)")
    ap.add_argument("--size", default="3840x2160")
    ap.add_argument("--video-size", default="1920x1080")
    ap.add_argument("--seconds", type=float, default=20, help="duración del giro")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--turns", type=float, default=1)
    ap.add_argument("--dark", action="store_true", help="fondo oscuro en vez de blanco")
    ap.add_argument("--no-video", action="store_true")
    a = ap.parse_args()
    theme = "dark" if a.dark else "light"
    size = [int(x) for x in a.size.lower().split("x")]
    vsize = [int(x) for x in a.video_size.lower().split("x")]

    cases = []
    for key in a.cases.split(","):
        p = os.path.join(a.dir, f"{a.prefix}_{a.rhythm}_d{a.dose}_{key}")
        if os.path.exists(p + ".xdmf") and os.path.exists(p + "_species.csv"):
            print(f"  leyendo {os.path.basename(p)}")
            cases.append(Case(key, p))
        else:
            print(f"  falta {p}.xdmf: sin ese caso")
    if not cases:
        sys.exit("no hay ninguna corrida")
    region = [float(x) for x in a.region.split(",")] if a.region else None
    if region and cases[0].g.length < 1:
        region = [1e-3 * x for x in region]  # la salida del solver está en metros
    look = ra.Look([(c.g, c.s) for c in cases], region)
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
    title = f"PTAGX-c {model}  ·  {a.rhythm}  ·  j_X = {a.dose}× Kastrup"
    stills(cases, look, out, size, theme, title)
    if not a.no_video:
        video(cases, look, out, vsize, theme, title, a.seconds, a.fps, a.turns)
    os.remove(lock)
    print(f"  listo: {out}")


if __name__ == "__main__":
    main()
