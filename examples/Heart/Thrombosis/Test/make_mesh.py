#!/usr/bin/env python3
"""Structured triangular meshes (MEDIT, Dimension 2) for the PTAGP tests.

A rectangle [0, Lx] x [0, Ly] split into quads and each quad into two
triangles. Spacing in y grows geometrically from the bottom wall (first cell
hy0); spacing in x is hx_patch over the patch [x0, x1] (plus a margin) and
grows geometrically to hx_far elsewhere. Boundary labels:

  left  (x = 0)          --left   (default 1, inlet)
  right (x = Lx)         --right  (default 2, outlet)
  bottom outside patch   --bottom (default 3, inert wall)
  bottom on the patch    --patch-label (default 5, reactive wall)
  bottom on 2nd patch    --patch2-label (default 6), span [--x2, --x3]
  top   (y = Ly)         --top    (default 4)

Coordinates are written in metres.
"""
import argparse
import numpy as np


def graded(length, h0, ratio, hmax):
    """Nodes 0..length with first spacing h0, growth ratio, cap hmax."""
    xs = [0.0]
    h = h0
    while xs[-1] + h < length * (1 - 1e-12):
        xs.append(xs[-1] + h)
        h = min(h * ratio, hmax)
    # absorb the remainder into the last cell(s)
    if length - xs[-1] < 0.5 * h and len(xs) > 1:
        xs[-1] = length
    else:
        xs.append(length)
    return np.array(xs)


def x_nodes(Lx, x0, x1, margin, hp, hfar, ratio, x2=0.0, x3=0.0):
    if x3 > x2:  # two patches: one refined span covering both
        x0, x1 = min(x0, x2), max(x1, x3)
    if x1 <= x0:  # no patch: uniform hfar
        n = max(1, int(round(Lx / hfar)))
        return np.linspace(0.0, Lx, n + 1)
    a, b = max(0.0, x0 - margin), min(Lx, x1 + margin)
    core = np.unique(np.concatenate([
        np.linspace(a, x0, max(1, int(round((x0 - a) / hp))) + 1),
        np.linspace(x0, x1, max(1, int(round((x1 - x0) / hp))) + 1),
        np.linspace(x1, b, max(1, int(round((b - x1) / hp))) + 1)]))
    left = a - graded(a, hp * ratio, ratio, hfar)[::-1] if a > 0 else np.array([])
    right = b + graded(Lx - b, hp * ratio, ratio, hfar) if b < Lx else np.array([])
    return np.unique(np.concatenate([left, core, right]))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--Lx", type=float, required=True)
    ap.add_argument("--Ly", type=float, required=True)
    ap.add_argument("--x0", type=float, default=0.0, help="patch start (m)")
    ap.add_argument("--x1", type=float, default=0.0, help="patch end (m)")
    ap.add_argument("--x2", type=float, default=0.0, help="second patch start (m)")
    ap.add_argument("--x3", type=float, default=0.0, help="second patch end (m)")
    ap.add_argument("--patch2-label", type=int, default=6)
    ap.add_argument("--margin", type=float, default=0.0)
    ap.add_argument("--hx-patch", type=float, default=5e-6)
    ap.add_argument("--hx-far", type=float, default=50e-6)
    ap.add_argument("--rx", type=float, default=1.1, help="x growth ratio")
    ap.add_argument("--nx", type=int, default=0, help="uniform x divisions (overrides)")
    ap.add_argument("--hy0", type=float, default=2e-6)
    ap.add_argument("--ry", type=float, default=1.08)
    ap.add_argument("--hy-max", type=float, default=50e-6)
    ap.add_argument("--left", type=int, default=1)
    ap.add_argument("--right", type=int, default=2)
    ap.add_argument("--bottom", type=int, default=3)
    ap.add_argument("--top", type=int, default=4)
    ap.add_argument("--patch-label", type=int, default=5)
    ap.add_argument("--patch-all", action="store_true",
                    help="the whole bottom wall is the patch")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()

    if a.nx > 0:
        x = np.linspace(0.0, a.Lx, a.nx + 1)
    else:
        x = x_nodes(a.Lx, a.x0, a.x1, a.margin, a.hx_patch, a.hx_far, a.rx, a.x2, a.x3)
    y = graded(a.Ly, a.hy0, a.ry, a.hy_max)
    nx, ny = len(x), len(y)
    X, Y = np.meshgrid(x, y, indexing="xy")  # (ny, nx)
    vid = lambda i, j: j * nx + i + 1  # 1-based

    tris = []
    for j in range(ny - 1):
        for i in range(nx - 1):
            a00, a10, a01, a11 = vid(i, j), vid(i + 1, j), vid(i, j + 1), vid(i + 1, j + 1)
            if (i + j) % 2 == 0:
                tris += [(a00, a10, a11), (a00, a11, a01)]
            else:
                tris += [(a00, a10, a01), (a10, a11, a01)]

    def on_patch(xm):
        return a.patch_all or (a.x0 - 1e-15 <= xm <= a.x1 + 1e-15)

    def on_patch2(xm):
        return a.x3 > a.x2 and (a.x2 - 1e-15 <= xm <= a.x3 + 1e-15)

    def bottom_label(xm):
        if on_patch(xm):
            return a.patch_label
        if on_patch2(xm):
            return a.patch2_label
        return a.bottom

    edges = []
    for i in range(nx - 1):
        xm = 0.5 * (x[i] + x[i + 1])
        edges.append((vid(i, 0), vid(i + 1, 0), bottom_label(xm)))
        edges.append((vid(i, ny - 1), vid(i + 1, ny - 1), a.top))
    for j in range(ny - 1):
        edges.append((vid(0, j), vid(0, j + 1), a.left))
        edges.append((vid(nx - 1, j), vid(nx - 1, j + 1), a.right))

    with open(a.out, "w") as f:
        f.write("MeshVersionFormatted 2\n\nDimension 2\n\n")
        f.write(f"Vertices\n{nx * ny}\n")
        for xx, yy in zip(X.ravel(), Y.ravel()):
            f.write(f"{xx:.12e} {yy:.12e} 0\n")
        f.write(f"\nTriangles\n{len(tris)}\n")
        for t in tris:
            f.write(f"{t[0]} {t[1]} {t[2]} 1\n")
        f.write(f"\nEdges\n{len(edges)}\n")
        for e in edges:
            f.write(f"{e[0]} {e[1]} {e[2]}\n")
        f.write("\nEnd\n")
    hx = np.diff(x)
    print(f"{a.out}: {nx}x{ny} nodes, {len(tris)} triangles; "
          f"hx in [{hx.min()*1e6:.2f}, {hx.max()*1e6:.2f}] um, "
          f"hy in [{np.diff(y).min()*1e6:.2f}, {np.diff(y).max()*1e6:.2f}] um")


if __name__ == "__main__":
    main()
