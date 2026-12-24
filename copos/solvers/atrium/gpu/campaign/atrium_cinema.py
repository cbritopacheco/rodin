#!/usr/bin/env python3
"""
atrium_cinema.py -- video de conferencia (1920x1080) de un ciclo en el atrio.

    python3 atrium_cinema.py [--dir ~/runs/fa] [--run movie_TVE_trc] [--out atrium_cinema.mp4]
                             [--lang es|en] [--quality draft|final] [--jobs 4]

Secuencia, con la cámara en un solo recorrido continuo:
  título      la aurícula gira, aparecen las venas, la válvula mitral y la orejuela;
  volumen     un ciclo: |u| renderizado en volumen (los chorros de las venas);
  vórtices    un ciclo: isosuperficies del criterio Q coloreadas por |u|;
  trayectorias un ciclo: partículas que entran por las venas, con estela; al final
              la cámara se acerca a la orejuela;
  orejuela    un ciclo: edad de la sangre renderizada en volumen (si la corrida
              tiene trazadores; si no, tamaño de agregado n/n_st(0), y si no,
              zonas lentas) y partículas sembradas en la orejuela;
  cierre      la cámara se aleja; mensajes (--message) y créditos.
Abajo, en todos: el caudal mitral del ciclo con el instante, y t/T.

Datos: una corrida con salida densa (output_every=5: 170 cuadros por ciclo),
p. ej. la de make_movie_data.sh (con trazadores, la edad de la orejuela). Con
menos cuadros el movimiento se interpola linealmente (--slow).

Precálculo (se guarda junto al video y se reutiliza): pesos de interpolación de
la malla a una grilla regular (--vox mm) para el volumen, y las trayectorias de
las partículas (RK2, secuencial). Luego cada cuadro se dibuja en paralelo.

--quality draft: 960x540, sin antialiasing, para revisar encuadres en minutos.
--shots title,volume,vortices,paths,laa,end elige y ordena las tomas.

Requisitos: pip install pyvista matplotlib h5py scipy, y ffmpeg.
"""
import argparse
import csv
import os
import pickle
import re
import shutil
import subprocess
import sys
import warnings
from multiprocessing import Pool

import numpy as np

warnings.filterwarnings("ignore")
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from atrium_post import Locator, Setting, n_st, parts, tets  # noqa: E402

BG = "#07090d"
FG = "#eef0f4"
DIM = "#9aa1b2"
ACCENT = "#ff9a4a"
WALL = "#b9c3d6"

TEXT = {
    "es": {
        "volume": "Velocidad de la sangre",
        "vortices": "Estructuras de vórtice (criterio Q)",
        "paths": "Trayectorias desde las venas pulmonares",
        "laa_age": "Orejuela izquierda: edad de la sangre",
        "laa_n": "Orejuela izquierda: tamaño de los agregados de glóbulos rojos",
        "laa_slow": "Orejuela izquierda: sangre casi detenida",
        "pv": "venas pulmonares", "mv": "válvula mitral", "laa": "orejuela",
        "flow": "caudal mitral", "speed": "|u| (m/s)", "age": "edad (s)", "n": "n / n$_{st}$(0)",
        "slow": "1 − |u|/u$_c$",
    },
    "en": {
        "volume": "Blood velocity",
        "vortices": "Vortex structures (Q-criterion)",
        "paths": "Pathlines from the pulmonary veins",
        "laa_age": "Left atrial appendage: age of the blood",
        "laa_n": "Left atrial appendage: red-cell aggregate size",
        "laa_slow": "Left atrial appendage: nearly stagnant blood",
        "pv": "pulmonary veins", "mv": "mitral valve", "laa": "appendage",
        "flow": "mitral flow", "speed": "|u| (m/s)", "age": "age (s)", "n": "n / n$_{st}$(0)",
        "slow": "1 − |u|/u$_c$",
    },
}

G = {}  # estado por proceso


# ------------------------------------------------------------------ datos
def frames_of(prefix):
    out = {}
    for q in parts(prefix):
        times = [float(t) for t in re.findall(r'Time Value="([^"]+)"', open(q + ".xdmf").read())]
        for k, t in enumerate(times):
            if os.path.exists(f"{q}.velocity.{k:06d}.h5"):
                out[round(t, 9)] = (t, q, k)       # la parte posterior manda
    return [out[t] for t in sorted(out)]


def load(fr, name):
    f = f"{fr[1]}.{name}.{fr[2]:06d}.h5"
    if not os.path.exists(f):
        return None
    return h5py.File(f, "r")["GridFunction/Values/Data"][:]


def field(i, frac, name):
    """Campo en el instante i + frac (cuadros de datos), interpolado linealmente."""
    one = G["one"]
    a = load(one[i % len(one)], name)
    if a is None or not frac:
        return a
    b = load(one[(i + 1) % len(one)], name)
    return a if b is None else (1 - frac) * a + frac * b


def read_mesh(run):
    m = h5py.File(parts(run)[0] + ".mesh.h5", "r")
    X = m["Mesh/Geometry/Vertices"][:]
    unit = 1e-3 if np.ptp(X, axis=0).max() > 1.0 else 1.0
    T = m["Mesh/XDMF/Topology"][:].reshape(-1, 5)[:, 1:].astype(np.int64)
    cells = np.hstack([np.full((len(T), 1), 4), T]).ravel()
    mesh = pv.UnstructuredGrid(cells, np.full(len(T), pv.CellType.TETRA, np.uint8), X * unit)
    mesh.field_data["T"] = T.ravel()
    return mesh


# ------------------------------------------------------------------ cámara
def unit(v):
    return v / np.linalg.norm(v)


def smooth(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def pose_wide(st, angle, dist):
    c = np.array(st.wall.center)
    a = np.deg2rad(angle)
    view = np.cos(a) * st.normal + np.sin(a) * st.e2
    return c + dist * view, c


def pose_laa(st, angle, dist):
    c = np.array(st.wall.center)
    out = unit(st.laa_c - c)
    d0 = unit(out + 0.8 * st.normal)
    a = np.deg2rad(angle)                        # giro alrededor de e1 (vertical de pantalla)
    k = -st.e1
    d = d0 * np.cos(a) + np.cross(k, d0) * np.sin(a) + k * (k @ d0) * (1 - np.cos(a))
    return st.laa_c + dist * d, st.laa_c.copy()


def blend(p, q, s):
    s = smooth(s)
    return (1 - s) * p[0] + s * q[0], (1 - s) * p[1] + s * q[1]


# ------------------------------------------------------------------ precálculo
def voxel_weights(mesh, h, path):
    if os.path.exists(path):
        return dict(np.load(path))
    lo, hi = np.array(mesh.bounds[::2]), np.array(mesh.bounds[1::2])
    lo, hi = lo - 2 * h, hi + 2 * h
    dims = np.ceil((hi - lo) / h).astype(int) + 1
    axes = [lo[d] + h * np.arange(dims[d]) for d in range(3)]
    mg = np.meshgrid(*axes, indexing="ij")
    P = np.column_stack([g.ravel(order="F") for g in mg])
    loc = Locator(mesh)
    T = loc.T
    idx, verts, bary = [], [], []
    print(f"  grilla de volumen {dims[0]}x{dims[1]}x{dims[2]} ({h * 1e3:.2f} mm): ubicando puntos...", flush=True)
    for s in range(0, len(P), 100000):
        c, b = loc.find(P[s:s + 100000])
        ok = c >= 0
        idx.append(np.where(ok)[0].astype(np.int32) + s)
        verts.append(T[c[ok]].astype(np.int32))
        bary.append(b[ok].astype(np.float32))
    w = {"dims": dims, "origin": lo, "h": np.array(h), "idx": np.concatenate(idx),
         "verts": np.concatenate(verts), "bary": np.concatenate(bary)}
    np.savez(path, **w)
    print(f"  {len(w['idx'])} de {len(P)} puntos dentro del atrio", flush=True)
    return w


def to_grid(values, w, box=None):
    """Campo escalar de vértices -> pv.ImageData (fuera del atrio: 0). box: (i0,i1) por eje."""
    dims = w["dims"]
    full = np.zeros(int(np.prod(dims)), np.float32)
    full[w["idx"]] = np.einsum("pa,pa->p", w["bary"], values[w["verts"]])
    origin = np.array(w["origin"], float)
    h = float(w["h"])
    if box is not None:
        full = full.reshape(dims, order="F")
        sl = tuple(slice(a, b) for a, b in box)
        full = full[sl]
        dims = np.array(full.shape)
        origin = origin + h * np.array([a for a, _ in box])
        full = full.ravel(order="F")
    g = pv.ImageData(dimensions=tuple(int(d) for d in dims), spacing=(h, h, h), origin=tuple(origin))
    g.point_data["s"] = full
    return g


def laa_box(w, st, factor=1.7):
    origin, h, dims = np.array(w["origin"]), float(w["h"]), w["dims"]
    lo = np.floor((st.laa_c - factor * st.laa_r - origin) / h).astype(int)
    hi = np.ceil((st.laa_c + factor * st.laa_r - origin) / h).astype(int) + 1
    return [(max(0, lo[d]), min(int(dims[d]), hi[d])) for d in range(3)]


def opening_seeds(st, loc, n, rng):
    """n puntos al azar por vena, 0,4 mm dentro del dominio."""
    out = []
    tri_all = st.F[:, :3] - 1
    for lab in (1, 2, 3, 5):
        sel = st.F[:, 3] == lab
        if not sel.any():
            continue
        tri = st.V[tri_all[sel]]
        area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
        k = rng.choice(len(tri), n, p=area / area.sum())
        r1, r2 = rng.random(n), rng.random(n)
        flip = r1 + r2 > 1
        r1[flip], r2[flip] = 1 - r1[flip], 1 - r2[flip]
        p = tri[k, 0] + r1[:, None] * (tri[k, 1] - tri[k, 0]) + r2[:, None] * (tri[k, 2] - tri[k, 0])
        inward = unit(np.array(st.wall.center) - st.openings[lab])
        out.append(p + 4e-4 * inward)
    P = np.concatenate(out)
    c, _ = loc.find(P)
    return P[c >= 0]


def advect(loc, x, U0, U1, th0, th1, dt):
    """Un paso RK2 con la velocidad interpolada en el tiempo entre U0 (th=0) y U1 (th=1)."""
    def vel(p, th):
        c, b = loc.find(p)
        v = np.zeros_like(p)
        ok = c >= 0
        if ok.any():
            v[ok] = (1 - th) * loc.interp(U0, c[ok], b[ok]) + th * loc.interp(U1, c[ok], b[ok])
        return v, ok

    v1, _ = vel(x, th0)
    v2, ok = vel(x + 0.5 * dt * v1, 0.5 * (th0 + th1))
    return x + dt * v2, ok, np.linalg.norm(v2, axis=1)


def track(loc, st, nvid, slow, seeds_fn, sub, label):
    """Trayectorias en los nvid cuadros de video de un ciclo: lista de (ids, pos, rapidez)."""
    one = G["one"]
    period_frames = len(one)
    dts = np.diff([f[0] for f in one])
    dtd = float(np.median(dts))
    ops = np.array([st.openings[l] for l in st.openings if l != 4])
    x, ids, spd = seeds_fn(0, None)
    next_id = len(x)
    ids = np.arange(next_id)
    spd = np.zeros(len(x))
    out = [(ids.copy(), x.astype(np.float32), spd.astype(np.float16))]
    cache = {}

    def U(i):
        i %= period_frames
        if i not in cache:
            cache.clear() if len(cache) > 3 else None
            cache[i] = load(one[i], "velocity")
        return cache[i]

    for g in range(1, nvid):
        tv0, tv1 = (g - 1) / slow, g / slow                        # en cuadros de datos
        for s in range(sub):
            a = tv0 + (tv1 - tv0) * s / sub
            b = tv0 + (tv1 - tv0) * (s + 1) / sub
            i = int(np.floor(a))
            th0, th1 = a - i, b - i
            xn, ok, sp = advect(loc, x, U(i), U(i + 1), th0, th1, (b - a) * dtd)
            c, _ = loc.find(xn)
            lost = c < 0
            if lost.any():
                near = np.min(np.linalg.norm(xn[lost][:, None] - ops[None], axis=2), axis=1) < 0.6 * st.D_m
                keep = ~lost
                keep[np.where(lost)[0][~near]] = True              # en la pared: se queda
                xn[np.where(lost)[0][~near]] = x[np.where(lost)[0][~near]]
                x, ids, sp = xn[keep], ids[keep], sp[keep]
            else:
                x = xn
            spd = sp
        new = seeds_fn(g, (tv0, tv1))
        if new is not None and len(new[0]):
            x = np.concatenate([x, new[0]])
            ids = np.concatenate([ids, np.arange(next_id, next_id + len(new[0]))])
            spd = np.concatenate([spd, np.zeros(len(new[0]))])
            next_id += len(new[0])
        out.append((ids.copy(), x.astype(np.float32), spd.astype(np.float16)))
        if g % 50 == 0:
            print(f"    {label}: cuadro {g}/{nvid}, {len(x)} partículas", flush=True)
    return out


def tails(tracks, k, ntail):
    """Estelas que terminan en el cuadro k: PolyData de líneas con 'alpha' y 'speed'."""
    ids_k, pos_k, spd_k = tracks[k]
    if len(ids_k) == 0:
        return None, None
    j0 = max(0, k - ntail)
    W = np.full((k - j0 + 1, len(ids_k), 3), np.nan, np.float32)
    for j in range(j0, k + 1):
        ids_j, pos_j, _ = tracks[j]
        if len(ids_j) == 0:
            continue
        loc = np.searchsorted(ids_j, ids_k)
        loc = np.clip(loc, 0, len(ids_j) - 1)
        hit = ids_j[loc] == ids_k
        W[j - j0, hit] = pos_j[loc[hit]]
    valid = ~np.isnan(W[..., 0])
    count = valid.sum(axis=0)
    pts, lines, alpha, speed = [], [], [], []
    base = 0
    L = W.shape[0]
    for p in np.where(count >= 2)[0]:
        seg = W[valid[:, p], p]
        n = len(seg)
        pts.append(seg)
        lines.append(np.concatenate([[n], base + np.arange(n)]))
        alpha.append(np.linspace(0.05, 1, L)[-n:])
        speed.append(np.full(n, float(spd_k[p])))
        base += n
    heads = pv.PolyData(pos_k.astype(float))
    heads.point_data["speed"] = spd_k.astype(float)
    if not pts:
        return None, heads
    poly = pv.PolyData(np.concatenate(pts).astype(float), lines=np.concatenate(lines))
    poly.point_data["alpha"] = np.concatenate(alpha)
    poly.point_data["speed"] = np.concatenate(speed)
    return poly, heads


# ------------------------------------------------------------------ dibujo
def plotter(size, ssaa):
    pl = pv.Plotter(off_screen=True, window_size=size, lighting="three lights")
    pl.set_background(BG)
    if ssaa:
        try:
            pl.enable_anti_aliasing("ssaa")
        except Exception:
            pass
    return pl


def add_wall(pl, st, opacity):
    pl.add_mesh(st.wall, color=WALL, opacity=opacity, smooth_shading=True, specular=0.6,
                specular_power=40, ambient=0.08)
    pl.add_mesh(st.rims, color="#dfe5f0", line_width=1.8, opacity=min(1.0, 4 * opacity + 0.2))


def set_camera(pl, pos, focal, st, shift=0.0):
    """shift > 0 corre el objeto hacia la derecha de la pantalla (en distancias focales)."""
    pos, focal = np.asarray(pos, float), np.asarray(focal, float)
    if shift:
        right = unit(np.cross(focal - pos, -st.e1))
        off = shift * np.linalg.norm(focal - pos) * right
        pos, focal = pos - off, focal - off
    pl.camera.position = tuple(pos)
    pl.camera.focal_point = tuple(focal)
    pl.camera.up = tuple(-st.e1)
    pl.camera.view_angle = 30.0
    pl.renderer.ResetCameraClippingRange()


def project(pl, pts):
    ren = pl.renderer
    out = []
    for p in pts:
        ren.SetWorldPoint(*p, 1.0)
        ren.WorldToDisplay()
        x, y, z = ren.GetDisplayPoint()
        out.append((x, y))
    return out


def render(job):
    a = G["args"]
    st, mesh, w = G["st"], G["mesh"], G["w"]
    out = os.path.join(a.tmp, f"frame_{job['g']:05d}.png")
    if os.path.exists(out):
        return out
    size = a.size
    shot, i, frac = job["shot"], job["i"], job["frac"]
    pl = plotter(size, a.ssaa)
    labels = []
    cbar = None
    if shot in ("title", "end"):
        add_wall(pl, st, a.wall * 1.6)
        u = field(i, frac, "velocity")
        sp = np.linalg.norm(u, axis=1)
        g = to_grid(sp, w)
        pl.add_volume(g, scalars="s", cmap="inferno", clim=(0, a.umax), opacity=list(0.5 * a.vol_ramp),
                      show_scalar_bar=False, shade=False)
        if shot == "title":
            labels = [(st.openings[l], TEXT[a.lang]["pv"] if l == a.pv_label else None) for l in (1, 2, 3, 5)
                      if l in st.openings]
            labels = [x for x in labels if x[1]] + [(st.mitral, TEXT[a.lang]["mv"]), (st.laa_c, TEXT[a.lang]["laa"])]
    elif shot == "volume":
        add_wall(pl, st, a.wall)
        sp = np.linalg.norm(field(i, frac, "velocity"), axis=1)
        pl.add_volume(to_grid(sp, w), scalars="s", cmap="inferno", clim=(0, a.umax), opacity=list(a.vol_ramp),
                      show_scalar_bar=False, shade=False)
        cbar = ("inferno", 0, a.umax, TEXT[a.lang]["speed"])
    elif shot == "vortices":
        add_wall(pl, st, a.wall)
        m = mesh.copy(deep=False)
        m.point_data["velocity"] = field(i, frac, "velocity")
        d = m.compute_derivative(scalars="velocity", qcriterion=True, gradient=False)
        iso = d.contour([a.qlevel], scalars="qcriterion")
        if iso.n_points:
            iso.point_data["speed"] = np.linalg.norm(iso.point_data["velocity"], axis=1)
            pl.add_mesh(iso, scalars="speed", cmap="inferno", clim=(0, a.umax), smooth_shading=True,
                        specular=0.6, specular_power=35, ambient=0.12, show_scalar_bar=False)
        cbar = ("inferno", 0, a.umax, TEXT[a.lang]["speed"])
    elif shot == "paths":
        add_wall(pl, st, a.wall)
        poly, heads = tails(G["paths"], job["k"], a.ntail)
        if poly is not None:
            pl.add_mesh(poly, scalars="speed", cmap="cool", clim=(0, 0.7 * a.umax), opacity="alpha",
                        line_width=a.line_width, show_scalar_bar=False, lighting=False)
        if heads is not None and heads.n_points:
            pl.add_mesh(heads, scalars="speed", cmap="cool", clim=(0, 0.7 * a.umax), point_size=a.point_size,
                        render_points_as_spheres=True, show_scalar_bar=False)
        cbar = ("cool", 0, 0.7 * a.umax, TEXT[a.lang]["speed"])
    elif shot == "laa":
        add_wall(pl, st, a.wall * 1.2)
        vals, cm, lo, hi, lab = laa_scalar(i, frac)
        g = to_grid(vals, w, G["box"])
        pl.add_volume(g, scalars="s", cmap=cm, clim=(lo, hi), opacity=list(a.laa_ramp), show_scalar_bar=False,
                      shade=False)
        poly, heads = tails(G["laa"], job["k"], a.ntail)
        if poly is not None:
            pl.add_mesh(poly, scalars="alpha", cmap=mcolors.ListedColormap(["#bfe9ff"]), opacity="alpha",
                        line_width=0.8 * a.line_width, lighting=False, show_scalar_bar=False)
        if heads is not None and heads.n_points:
            pl.add_mesh(heads, color="#e6f6ff", point_size=0.8 * a.point_size, render_points_as_spheres=True)
        cbar = (cm, lo, hi, lab)
    set_camera(pl, job["pos"], job["focal"], st, job["shift"])
    pl.render()
    xy = project(pl, [p for p, _ in labels]) if labels else []
    img = pl.screenshot(return_img=True)
    pl.close()
    compose(img, job, cbar, [(x, y, t) for (x, y), (_, t) in zip(xy, labels)], out)
    return out


def laa_scalar(i, frac):
    a = G["args"]
    T_ = TEXT[a.lang]
    if a.laa_field == "age":
        v = field(i, frac, "age")
        return v, "magma", 0.0, a.age_max, T_["age"]
    if a.laa_field == "n":
        v = field(i, frac, "aggregate_size") / n_st(0.0)
        return v, "YlOrBr_r", 0.0, 1.0, T_["n"]
    sp = np.linalg.norm(field(i, frac, "velocity"), axis=1)
    return np.clip(1 - sp / a.u_slow, 0, 1), "magma", 0.0, 1.0, T_["slow"]


def compose(img, job, cbar, labels, out):
    a = G["args"]
    T_ = TEXT[a.lang]
    H, W = img.shape[:2]
    s = H / 1080
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100, facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img)
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    fs = lambda x: x * s  # noqa: E731
    al = job["labels"]
    for x, y, t in labels:
        if al <= 0:
            break
        yy = H - y
        ax.plot([x, x + 60 * s], [yy, yy - 45 * s], color=FG, lw=0.8 * s, alpha=al)
        ax.plot([x], [yy], "o", color=ACCENT, ms=5 * s, alpha=al)
        ax.text(x + 64 * s, yy - 48 * s, t, color=FG, fontsize=fs(17), alpha=al, va="bottom")
    if job["shot"] == "title":
        ta = job["text"]
        fig.text(0.055, 0.83, a.title, color=FG, fontsize=fs(40), alpha=ta, weight="light")
        fig.text(0.055, 0.775, a.subtitle, color=DIM, fontsize=fs(20), alpha=ta)
        fig.text(0.055, 0.06, a.credit, color=DIM, fontsize=fs(15), alpha=ta)
    elif job["shot"] == "end":
        ta = job["text"]
        y = 0.80
        for line in a.message:
            fig.text(0.055, y, line, color=FG, fontsize=fs(28), alpha=ta, weight="light")
            y -= 0.07
        fig.text(0.055, 0.06, a.credit, color=DIM, fontsize=fs(15), alpha=ta)
    else:
        cap = job["caption"]
        fig.text(0.04, 0.93, cap, color=FG, fontsize=fs(26), weight="light", alpha=job["text"])
        if cbar is not None:
            cax = fig.add_axes([0.04, 0.885, 0.16, 0.012])
            cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cbar[0], norm=mcolors.Normalize(cbar[1], cbar[2])),
                              cax=cax, orientation="horizontal")
            cb.outline.set_visible(False)
            cax.tick_params(colors=DIM, labelsize=fs(11), length=0)
            cax.set_xlabel(cbar[3], color=DIM, fontsize=fs(12), labelpad=2)
            cb.ax.xaxis.set_label_position("top")
        # Reloj del ciclo: caudal mitral con el instante.
        axq = fig.add_axes([0.73, 0.055, 0.23, 0.10], facecolor="none")
        tc, qc = a.wave
        axq.plot(tc, qc, color=DIM, lw=1.2 * s)
        tau = job["phase"]
        axq.fill_between(tc, 0, qc, where=tc <= tau, color=ACCENT, alpha=0.25, lw=0, interpolate=True)
        axq.plot([tau], [np.interp(tau, tc, qc)], "o", color=ACCENT, ms=7 * s)
        axq.set_xlim(0, 1)
        axq.set_ylim(min(0, qc.min()) * 1.1, qc.max() * 1.15)
        axq.axis("off")
        fig.text(0.73, 0.165, T_["flow"], color=DIM, fontsize=fs(13))
        fig.text(0.04, 0.06, f"t/T = {tau:.2f}", color=FG, fontsize=fs(20))
    fig.savefig(out, facecolor=BG, dpi=100)
    plt.close(fig)
    if job["fade"] < 1:
        from matplotlib.image import imread, imsave
        im = imread(out)[..., :3]
        bg = np.array(mcolors.to_rgb(BG))
        imsave(out, job["fade"] * im + (1 - job["fade"]) * bg)


# ------------------------------------------------------------------ guion
def timeline(a, st, n_data):
    """Lista de cuadros: toma, instante de datos, cámara, fundidos y textos."""
    fps, slow = a.fps, a.slow
    cyc = n_data * slow                          # cuadros de video por ciclo
    L = st.wall.length
    D = a.zoom * 0.62 * L / np.tan(np.deg2rad(15))
    Dl = a.laa_zoom * 2.0 * st.laa_r / np.tan(np.deg2rad(15))
    T_ = TEXT[a.lang]
    cap_laa = T_[{"age": "laa_age", "n": "laa_n", "slow": "laa_slow"}[a.laa_field]]
    spec = {
        "title": (int(a.title_s * fps), None),
        "volume": (cyc, T_["volume"]),
        "vortices": (cyc, T_["vortices"]),
        "paths": (cyc, T_["paths"]),
        "laa": (cyc, cap_laa),
        "end": (int(a.end_s * fps), None),
    }
    shots = [s for s in a.shots.split(",") if s in spec]
    # Ángulo de órbita continuo en las tomas amplias.
    total_wide = sum(spec[s][0] for s in shots if s != "laa")
    jobs, g, done_wide = [], 0, 0
    for s in shots:
        n, cap = spec[s]
        for k in range(n):
            f = k / max(n - 1, 1)
            ang = a.orbit0 + a.orbit * (done_wide + k) / max(total_wide - 1, 1) if s != "laa" else 0.0
            wide = pose_wide(st, ang, D * (1.0 if s in ("title", "end") else 0.93))
            if s == "laa":
                pos = pose_laa(st, -a.laa_orbit / 2 + a.laa_orbit * f, Dl)
            elif s == "paths" and "laa" in shots:
                pos = blend(wide, pose_laa(st, -a.laa_orbit / 2, Dl), (f - 0.72) / 0.28)
            elif s == "end" and "laa" in shots:
                prev = pose_laa(st, a.laa_orbit / 2, Dl)
                pos = blend(prev, wide, f / 0.6)
            else:
                pos = wide
            if s in ("title", "end"):
                i, frac, phase = 0, 0.0, 0.0
            else:
                tv = k / slow
                i, frac = int(np.floor(tv)), tv - np.floor(tv)
                phase = k / cyc
            sec = k / fps
            fade = 1.0
            shift = 0.0
            if s == "title":
                shift = a.shift * (1 - smooth((sec - (n / fps - 1.5)) / 1.5))
            elif s == "end":
                shift = a.shift * smooth((sec - 0.3) / 1.5)
            if s == "title":
                fade = smooth(sec / 1.0)
                text = smooth((sec - 0.8) / 1.0)
                lab = smooth((sec - 2.2) / 0.8) * (1 - smooth((sec - (n / fps - 1.2)) / 0.6))
            elif s == "end":
                fade = 1 - smooth((sec - (n / fps - 1.5)) / 1.5)
                text = smooth((sec - 0.8) / 1.0)
                lab = 0.0
            else:
                fade = min(smooth(sec / 0.4), smooth((n / fps - sec) / 0.4)) if a.dips else 1.0
                text = smooth(sec / 0.6) * (1 - smooth((sec - (n / fps - 0.8)) / 0.6))
                lab = 0.0
            jobs.append({"g": g, "shot": s, "k": k, "i": i, "frac": frac, "phase": phase,
                         "pos": pos[0], "focal": pos[1], "shift": shift, "fade": fade, "text": text, "labels": lab,
                         "caption": cap})
            g += 1
        if s != "laa":
            done_wide += n
    return jobs


# ------------------------------------------------------------------ principal
def init(a):
    os.chdir(os.path.expanduser(a.dir))
    G["args"] = a
    G["one"] = a.one
    G["mesh"] = read_mesh(a.run)
    st = Setting(a.mesh, [float(x) for x in a.laa.split(",")])
    st.rims = st.wall.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False)
    G["st"] = st
    G["w"] = dict(np.load(a.cache + ".vox.npz"))
    G["box"] = laa_box(G["w"], st)
    tr = pickle.load(open(a.cache_tracks, "rb"))
    G["paths"], G["laa"] = tr.get("paths"), tr.get("laa")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.expanduser("~/runs/fa"))
    ap.add_argument("--run", default=None, help="por defecto movie_TVE_trc, o movie_TVE")
    ap.add_argument("--mesh", default="Atrium.mesh")
    ap.add_argument("--laa", default="44,188.4,-197.3,13", help="centro y radio de la orejuela (mm)")
    ap.add_argument("--out", default="atrium_cinema.mp4")
    ap.add_argument("--lang", default="es", choices=("es", "en"))
    ap.add_argument("--quality", default="final", choices=("draft", "final"))
    ap.add_argument("--shots", default="title,volume,vortices,paths,laa,end")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--slow", type=int, default=0, help="cuadros de video por cuadro de datos (0: automático)")
    ap.add_argument("--title-s", type=float, default=6.0)
    ap.add_argument("--end-s", type=float, default=7.0)
    ap.add_argument("--orbit0", type=float, default=-35.0)
    ap.add_argument("--orbit", type=float, default=160.0, help="grados de órbita en las tomas amplias")
    ap.add_argument("--laa-orbit", type=float, default=40.0)
    ap.add_argument("--zoom", type=float, default=1.0, help="distancia relativa de las tomas amplias")
    ap.add_argument("--laa-zoom", type=float, default=1.0)
    ap.add_argument("--wall", type=float, default=0.07, help="opacidad de la pared")
    ap.add_argument("--vol-gain", type=float, default=1.0, help="factor de opacidad de los volúmenes")
    ap.add_argument("--shift", type=float, default=0.22, help="corrimiento a la derecha en título y cierre")
    ap.add_argument("--laa-field", default="auto", choices=("auto", "age", "n", "slow"))
    ap.add_argument("--vox", type=float, default=0.45, help="resolución del volumen (mm)")
    ap.add_argument("--seed", type=int, default=40, help="partículas por vena por cuadro de datos")
    ap.add_argument("--laa-seed", type=float, default=1.0, help="espaciado de las semillas en la orejuela (mm)")
    ap.add_argument("--tail", type=float, default=0.08, help="largo de la estela (s de flujo)")
    ap.add_argument("--sub", type=int, default=2, help="subpasos RK2 por cuadro de video")
    ap.add_argument("--qplus", type=float, default=None, help="umbral Q en (U_m/D_m)^2")
    ap.add_argument("--dips", action="store_true", help="fundido a negro entre tomas")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--max-frames", type=int, default=0, help="solo para probar")
    ap.add_argument("--crf", type=int, default=16)
    ap.add_argument("--preset", default=None, help="x264 (por defecto: veryfast en draft, slow en final)")
    ap.add_argument("--keep", action="store_true", help="no borrar los PNG")
    ap.add_argument("--title", default=None)
    ap.add_argument("--subtitle", default=None)
    ap.add_argument("--credit", default="O. Ruz · CFDLab, Universidad de Santiago de Chile · Rodin + Kokkos (GPU)")
    ap.add_argument("--message", action="append", default=None, help="línea del cierre (repetible)")
    ap.add_argument("--pv-label", type=int, default=1, help="etiqueta de la vena que lleva el rótulo")
    a = ap.parse_args()
    if not shutil.which("ffmpeg"):
        sys.exit("Falta ffmpeg: sudo apt install ffmpeg")
    a.out = os.path.abspath(a.out)
    os.chdir(os.path.expanduser(a.dir))
    if a.run is None:
        a.run = "movie_TVE_trc" if os.path.exists("movie_TVE_trc.xdmf") else "movie_TVE"
    es = a.lang == "es"
    a.title = a.title or ("Flujo sanguíneo en la aurícula izquierda" if es else "Blood flow in the left atrium")
    a.subtitle = a.subtitle or (
        "Sangre tixotrópico-viscoelástica (Owens) · baja carga, sin contracción auricular · 2 M elementos"
        if es else "Thixotropic-viscoelastic blood (Owens) · low load, no atrial contraction · 2 M elements")
    a.message = a.message or ([
        "El adelgazamiento de la sangre fija la estasis en la orejuela.",
        "La memoria de los agregados actúa allí como viscosidad.",
    ] if es else [
        "Shear thinning sets the stasis in the appendage.",
        "The memory of the aggregates acts there as viscosity.",
    ])
    draft = a.quality == "draft"
    a.size = (960, 540) if draft else (1920, 1080)
    a.ssaa = not draft
    a.preset = a.preset or ("veryfast" if draft else "slow")
    a.line_width = 1.2 if draft else 2.0
    a.point_size = 3.0 if draft else 5.0

    frames = [f for f in frames_of(a.run) if f[0] > 0]
    if len(frames) < 2:
        sys.exit(f"{a.run}: no hay cuadros.")
    period = 0.85
    t0 = frames[0][0]
    a.one = [f for f in frames if f[0] < t0 + period - 1e-9]
    dtout = float(np.median(np.diff([f[0] for f in a.one])))
    if not a.slow:
        a.slow = max(1, int(round(0.010 / dtout))) if dtout < 0.02 else max(1, int(round(dtout / 0.005)))
        a.slow = max(a.slow, 2)
    print(f"{a.run}: {len(a.one)} cuadros en el ciclo, salida cada {1e3 * dtout:.0f} ms; "
          f"{a.slow} cuadros de video por cuadro de datos ({len(a.one) * a.slow / a.fps:.1f} s por ciclo)")
    if dtout > 0.02:
        print("  aviso: salida poco densa; el movimiento se interpola (ver make_movie_data.sh)")
    G["one"] = a.one
    has = lambda n: os.path.exists(f"{a.one[0][1]}.{n}.{a.one[0][2]:06d}.h5")  # noqa: E731
    if a.laa_field == "auto":
        a.laa_field = "age" if has("age") else ("n" if has("aggregate_size") else "slow")
    print(f"  orejuela: {a.laa_field}")

    # Caudal mitral del ciclo.
    byt = {}
    for q in parts(a.run):
        for r in csv.DictReader(open(q + ".csv")):
            byt[round(float(r["t"]), 9)] = r
    ts = np.array(sorted(byt))
    sel = (ts >= a.one[0][0] - 1e-9) & (ts <= a.one[-1][0] + 1e-9)
    t_start = a.one[0][0] - dtout
    tc = (ts[sel] - t_start) / (len(a.one) * dtout)
    a.wave = (tc, np.array([float(byt[t]["qOut"]) for t in ts[sel]]) * 1e6)

    mesh = read_mesh(a.run)
    st = Setting(a.mesh, [float(x) for x in a.laa.split(",")])
    q0 = max(float(r["qOut"]) for r in byt.values())
    scale = (q0 / st.mitral_area / st.D_m) ** 2
    qs, us = [], []
    for fr in a.one[:: max(1, len(a.one) // 6)]:
        u = load(fr, "velocity")
        m = mesh.copy(deep=False)
        m.point_data["velocity"] = u
        d = m.compute_derivative(scalars="velocity", qcriterion=True, gradient=False)
        qq = np.asarray(d["qcriterion"])
        qs.append(np.percentile(qq[qq > 0], 97))
        us.append(np.percentile(np.linalg.norm(u, axis=1), 99.5))
    a.qlevel = a.qplus * scale if a.qplus else float(np.median(qs))
    a.umax = float(np.max(us))
    a.u_slow = 0.02 * a.umax / 0.5 if a.umax > 0 else 0.01
    a.vol_ramp = np.clip(a.vol_gain * np.array([0, 0, 0.004, 0.012, 0.03, 0.06, 0.10, 0.16, 0.24, 0.34]), 0, 1)
    a.laa_ramp = np.clip(a.vol_gain * np.array([0, 0, 0, 0, 0.02, 0.06, 0.12, 0.20, 0.30, 0.42]), 0, 1)
    print(f"  Q = {a.qlevel:.3g} s^-2; |u| hasta {a.umax:.2f} m/s")

    # Precálculo: volumen y trayectorias.
    a.cache = os.path.splitext(a.out)[0] + f".{a.run}.{a.vox:g}mm"
    w = voxel_weights(mesh, a.vox * 1e-3, a.cache + ".vox.npz")
    if a.laa_field == "age":
        box = laa_box(w, st)
        ages = []
        for fr in a.one[:: max(1, len(a.one) // 4)]:
            g_ = to_grid(load(fr, "age"), w, box)
            v = np.asarray(g_["s"])
            ages.append(np.percentile(v[v > 0], 99) if (v > 0).any() else 1.0)
        a.age_max = float(np.max(ages))
        print(f"  edad hasta {a.age_max:.1f} s en la orejuela")
    n_data = len(a.one)
    nvid = n_data * a.slow
    a.ntail = max(2, int(round(a.tail / (dtout / a.slow))))
    trk_path = a.cache + f".s{a.slow}.tracks.pkl"
    a.cache_tracks = trk_path
    if os.path.exists(trk_path):
        tr = pickle.load(open(trk_path, "rb"))
    else:
        loc = Locator(mesh)
        rng = np.random.default_rng(7)
        tr = {}
        shots = a.shots.split(",")
        if "paths" in shots:
            def seeds(g, span):
                if span is None:
                    p = opening_seeds(st, loc, a.seed, rng)
                    return p, None, None
                if (g % a.slow) != 0:
                    return None
                return (opening_seeds(st, loc, a.seed, rng),)
            print("  trayectorias desde las venas...", flush=True)
            tr["paths"] = track(loc, st, nvid, a.slow, seeds, a.sub, "venas")
        if "laa" in shots:
            hh = a.laa_seed * 1e-3
            gg = np.arange(-st.laa_r, st.laa_r + hh / 2, hh)
            P = np.stack(np.meshgrid(gg, gg, gg, indexing="ij"), -1).reshape(-1, 3)
            P = P[np.linalg.norm(P, axis=1) < st.laa_r] + st.laa_c
            c, _ = loc.find(P)
            P = P[c >= 0]

            def seeds_laa(g, span):
                return (P, None, None) if span is None else None
            print(f"  trayectorias en la orejuela ({len(P)} partículas)...", flush=True)
            tr["laa"] = track(loc, st, nvid, a.slow, seeds_laa, a.sub, "orejuela")
        pickle.dump(tr, open(trk_path, "wb"))

    jobs = timeline(a, st, n_data)
    if a.max_frames:
        step = max(1, len(jobs) // a.max_frames)
        jobs = jobs[::step][: a.max_frames]
        for n_, j in enumerate(jobs):
            j["g"] = n_
    a.tmp = os.path.abspath(a.out + ".frames")
    os.makedirs(a.tmp, exist_ok=True)
    print(f"  {len(jobs)} cuadros, {len(jobs) / a.fps:.1f} s a {a.fps} cuadros/s, {a.size[0]}x{a.size[1]}; "
          f"{a.jobs} procesos", flush=True)
    if a.jobs > 1:
        with Pool(a.jobs, initializer=init, initargs=(a,)) as pool:
            for k, _ in enumerate(pool.imap(render, jobs, chunksize=2)):
                if k % 25 == 0:
                    print(f"    cuadro {k}/{len(jobs)}", flush=True)
    else:
        init(a)
        for k, j in enumerate(jobs):
            render(j)
            if k % 25 == 0:
                print(f"    cuadro {k}/{len(jobs)}", flush=True)
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i",
           os.path.join(a.tmp, "frame_%05d.png"), "-c:v", "libx264", "-preset", a.preset, "-crf", str(a.crf),
           "-pix_fmt", "yuv420p", "-movflags", "+faststart", a.out]
    subprocess.run(cmd, check=True)
    if not a.keep:
        shutil.rmtree(a.tmp)
    print(f"Video: {a.out}")


if __name__ == "__main__":
    main()
