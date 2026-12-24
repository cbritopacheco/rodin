#!/usr/bin/env python3
"""
atrium_paths_movie.py -- video sobrio de trayectorias en el atrio mientras gira.

    python3 atrium_paths_movie.py [--dir ~/runs/fa] [--run movie_TVE_trc] [--out trayectorias.mp4]
                                  [--cycles 2] [--turns 1] [--jobs 4]

Partículas que entran por las venas pulmonares, con una estela corta, coloreadas
por la rapidez, sobre fondo oscuro; la pared translúcida; la cámara da --turns
vueltas alrededor del eje largo de la aurícula durante --cycles ciclos (el ciclo
de datos se repite). Textos: solo qué se muestra (--caption) y la barra de color
(--label); --clock agrega t/T y el caudal mitral; --light, fondo blanco.

Datos: una corrida con salida densa (make_movie_data.sh: cada 5 ms). Las
trayectorias se calculan una vez (RK2) y se guardan junto al video.
Requisitos: pip install pyvista h5py scipy, y ffmpeg.
"""
import argparse
import os
import pickle
import shutil
import subprocess
import sys
import warnings
from multiprocessing import Pool

import numpy as np

warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atrium_cinema as C  # noqa: E402
from atrium_post import Locator, Setting  # noqa: E402

S = {}


def init(a):
    os.chdir(os.path.expanduser(a.dir))
    st = Setting(a.mesh, [float(x) for x in a.laa.split(",")])
    S["st"] = st
    S["rims"] = st.wall.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False)
    S["tracks"] = pickle.load(open(a.tracks, "rb"))
    S["a"] = a


def render(k):
    a, st = S["a"], S["st"]
    out = os.path.join(a.tmp, f"frame_{k:05d}.png")
    if os.path.exists(out):
        return out
    light = a.light
    bg = "white" if light else C.BG
    fg, dim = ("#222222", "#666666") if light else (C.FG, C.DIM)
    pl = pv.Plotter(off_screen=True, window_size=a.size, lighting="three lights")
    pl.set_background(bg)
    pl.add_mesh(st.wall, color="#8c939e" if light else C.WALL, opacity=a.wall, smooth_shading=True,
                specular=0.6, specular_power=40, ambient=0.08)
    pl.add_mesh(S["rims"], color="#4a4f57" if light else "#dfe5f0", line_width=1.8 * a.size[1] / 1080,
                opacity=min(1.0, 4 * a.wall + 0.2))
    poly, heads = C.tails(S["tracks"], k, a.ntail)
    if poly is not None:
        pl.add_mesh(poly, scalars="speed", cmap=a.cmap, clim=a.clim, opacity="alpha", line_width=a.line_width,
                    lighting=False, show_scalar_bar=False)
    if heads is not None and heads.n_points:
        pl.add_mesh(heads, scalars="speed", cmap=a.cmap, clim=a.clim, point_size=a.point_size,
                    render_points_as_spheres=True, show_scalar_bar=False)
    ang = a.angle0 + 360.0 * a.turns * k / a.nframes
    pos, focal = C.pose_wide(st, ang, a.dist)
    if a.elev:
        e = np.deg2rad(a.elev)
        pos = focal + np.cos(e) * (pos - focal) + np.sin(e) * np.linalg.norm(pos - focal) * (-st.e1)
    pl.camera.position = tuple(pos)
    pl.camera.focal_point = tuple(focal)
    pl.camera.up = tuple(-st.e1)
    pl.camera.view_angle = 30.0
    pl.renderer.ResetCameraClippingRange()
    try:
        pl.enable_anti_aliasing("ssaa")
    except Exception:
        pass
    img = pl.screenshot(return_img=True)
    pl.close()
    H, W = img.shape[:2]
    sc = H / 1080
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100, facecolor=bg)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img)
    ax.axis("off")
    if a.caption:
        fig.text(0.04, 0.93, a.caption, color=fg, fontsize=26 * sc, weight="light")
    cax = fig.add_axes([0.04, 0.885, 0.16, 0.012])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=a.cmap, norm=mcolors.Normalize(*a.clim)), cax=cax,
                      orientation="horizontal")
    cb.outline.set_visible(False)
    cax.tick_params(colors=dim, labelsize=11 * sc, length=0)
    cax.set_xlabel(a.label, color=dim, fontsize=12 * sc, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    if a.clock:
        tau = (k % a.percycle) / a.percycle
        tc, qc = a.wave
        axq = fig.add_axes([0.73, 0.055, 0.23, 0.10], facecolor="none")
        axq.plot(tc, qc, color=dim, lw=1.2 * sc)
        axq.fill_between(tc, 0, qc, where=tc <= tau, color=C.ACCENT, alpha=0.25, lw=0, interpolate=True)
        axq.plot([tau], [np.interp(tau, tc, qc)], "o", color=C.ACCENT, ms=7 * sc)
        axq.set_xlim(0, 1)
        axq.set_ylim(min(0, qc.min()) * 1.1, qc.max() * 1.15)
        axq.axis("off")
        fig.text(0.73, 0.165, a.flow_label, color=dim, fontsize=13 * sc)
        fig.text(0.04, 0.06, f"t/T = {tau:.2f}", color=fg, fontsize=20 * sc)
    fig.savefig(out, facecolor=bg, dpi=100)
    plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.expanduser("~/runs/fa"))
    ap.add_argument("--run", default=None, help="por defecto movie_TVE_trc, o movie_TVE")
    ap.add_argument("--mesh", default="Atrium.mesh")
    ap.add_argument("--laa", default="44,188.4,-197.3,13")
    ap.add_argument("--out", default="trayectorias.mp4")
    ap.add_argument("--cycles", type=int, default=2, help="ciclos cardíacos en el video")
    ap.add_argument("--turns", type=float, default=1.0, help="vueltas de la cámara en todo el video")
    ap.add_argument("--angle0", type=float, default=0.0)
    ap.add_argument("--elev", type=float, default=10.0, help="elevación de la cámara (grados)")
    ap.add_argument("--zoom", type=float, default=1.0, help="distancia relativa de la cámara")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--slow", type=int, default=0, help="cuadros de video por cuadro de datos (0: automático)")
    ap.add_argument("--seed", type=int, default=40, help="partículas por vena por cuadro de datos")
    ap.add_argument("--tail", type=float, default=0.06, help="largo de la estela (s de flujo)")
    ap.add_argument("--sub", type=int, default=2, help="subpasos RK2 por cuadro de video")
    ap.add_argument("--cmap", default="cool")
    ap.add_argument("--clim", default=None, help="mín,máx de la rapidez (m/s); por defecto 0 y 0,7 del p99,5")
    ap.add_argument("--label", default="|u| (m/s)", help="texto de la barra de color")
    ap.add_argument("--caption", default="Trayectorias desde las venas pulmonares", help="'' para quitarlo")
    ap.add_argument("--clock", action="store_true", help="agrega t/T y el caudal mitral")
    ap.add_argument("--flow-label", default="caudal mitral")
    ap.add_argument("--wall", type=float, default=0.12, help="opacidad de la pared")
    ap.add_argument("--light", action="store_true", help="fondo blanco (por defecto oscuro)")
    ap.add_argument("--size", default="1920x1080")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--max-frames", type=int, default=0, help="solo para probar")
    ap.add_argument("--crf", type=int, default=16)
    ap.add_argument("--preset", default="slow")
    ap.add_argument("--keep", action="store_true", help="no borrar los PNG")
    a = ap.parse_args()
    if not shutil.which("ffmpeg"):
        sys.exit("Falta ffmpeg: sudo apt install ffmpeg")
    a.out = os.path.abspath(a.out)
    a.dir = os.path.abspath(os.path.expanduser(a.dir))
    os.chdir(a.dir)
    a.size = tuple(int(x) for x in a.size.lower().split("x"))
    scale = a.size[1] / 1080
    a.line_width, a.point_size = 2.0 * scale, 5.0 * scale
    if a.run is None:
        a.run = "movie_TVE_trc" if os.path.exists("movie_TVE_trc.xdmf") else "movie_TVE"
    if not os.path.exists(C.parts(a.run)[0] + ".xdmf"):
        sys.exit(f"No encuentro {a.run}.xdmf en {a.dir} (¿terminó make_movie_data.sh?)")

    frames = [f for f in C.frames_of(a.run) if f[0] > 0]
    t0 = frames[0][0]
    one = [f for f in frames if f[0] < t0 + 0.85 - 1e-9]
    C.G["one"] = one
    dtout = float(np.median(np.diff([f[0] for f in one])))
    if not a.slow:
        a.slow = max(2, int(round(0.010 / dtout))) if dtout < 0.02 else max(2, int(round(dtout / 0.005)))
    a.nframes = len(one) * a.slow * a.cycles
    a.ntail = max(2, int(round(a.tail / (dtout / a.slow))))
    print(f"{a.run}: {len(one)} cuadros por ciclo, salida cada {1e3 * dtout:.0f} ms; video de "
          f"{a.nframes / a.fps:.1f} s ({a.cycles} ciclos, {a.turns:g} vueltas)")

    mesh = C.read_mesh(a.run)
    st = Setting(a.mesh, [float(x) for x in a.laa.split(",")])
    a.dist = a.zoom * 0.48 * st.wall.length / np.tan(np.deg2rad(15))
    if a.clim:
        a.clim = tuple(float(x) for x in a.clim.split(","))
    else:
        us = [np.percentile(np.linalg.norm(C.load(f, "velocity"), axis=1), 99.5)
              for f in one[:: max(1, len(one) // 6)]]
        a.clim = (0.0, float(np.ceil(20 * 0.7 * np.max(us)) / 20))
    a.percycle = len(one) * a.slow
    if a.clock:
        import csv
        byt = {}
        for q in C.parts(a.run):
            for r in csv.DictReader(open(q + ".csv")):
                byt[round(float(r["t"]), 9)] = r
        ts = np.array(sorted(byt))
        sel = (ts >= one[0][0] - 1e-9) & (ts <= one[-1][0] + 1e-9)
        tc = (ts[sel] - (one[0][0] - dtout)) / (len(one) * dtout)
        a.wave = (tc, np.array([float(byt[t]["qOut"]) for t in ts[sel]]) * 1e6)
    a.tracks = os.path.splitext(a.out)[0] + f".{a.run}.s{a.slow}.c{a.cycles}.n{a.seed}.tracks.pkl"
    if not os.path.exists(a.tracks):
        loc = Locator(mesh)
        rng = np.random.default_rng(7)

        def seeds(g, span):
            if span is None:
                return C.opening_seeds(st, loc, a.seed, rng), None, None
            if g % a.slow:
                return None
            return (C.opening_seeds(st, loc, a.seed, rng),)
        print("  trayectorias...", flush=True)
        tr = C.track(loc, st, a.nframes, a.slow, seeds, a.sub, "venas")
        pickle.dump(tr, open(a.tracks, "wb"))
    ks = list(range(a.nframes))
    if a.max_frames:
        ks = ks[:: max(1, len(ks) // a.max_frames)][: a.max_frames]
    a.tmp = a.out + ".frames"
    os.makedirs(a.tmp, exist_ok=True)
    print(f"  {len(ks)} cuadros a {a.size[0]}x{a.size[1]}, {a.jobs} procesos", flush=True)
    with Pool(a.jobs, initializer=init, initargs=(a,)) as pool:
        files = []
        for n, f in enumerate(pool.imap(render, ks, chunksize=2)):
            files.append(f)
            if n % 50 == 0:
                print(f"    cuadro {n}/{len(ks)}", flush=True)
    lst = a.out + ".list"
    with open(lst, "w") as f:
        for p in files:
            f.write(f"file '{p}'\nduration {1 / a.fps:.6f}\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", lst,
                    "-r", str(a.fps), "-c:v", "libx264", "-preset", a.preset, "-crf", str(a.crf),
                    "-pix_fmt", "yuv420p", "-movflags", "+faststart", a.out], check=True)
    os.remove(lst)
    if not a.keep:
        shutil.rmtree(a.tmp)
    print(f"Video: {a.out}")


if __name__ == "__main__":
    main()
