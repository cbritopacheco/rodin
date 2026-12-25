#!/usr/bin/env python3
"""Write a conforming synthetic coronary (lumen and wall) in MEDIT format.

The meshes shipped with the coronary examples need Git LFS. This tube carries the
same attributes, so every coronary FSI driver runs on it:

  python3 dev/fsi/coronary_tube.py OUT p2p1    FSIFluid.mesh, FSISolid.mesh
  python3 dev/fsi/coronary_tube.py OUT p1p1    Stenosis80.mesh, Prismatic80.mesh
  python3 dev/fsi/coronary_tube.py OUT merged  MergedFSI.mesh

OUT is usually <run>/resources/examples/Heart/CoronaryArtery, and the drivers run
from <run>/bin. Lengths are in millimetres.
"""
import argparse
import itertools
import math

parser = argparse.ArgumentParser(description=__doc__,
    formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("out")
parser.add_argument("variant", choices=("p2p1", "p1p1", "merged"))
parser.add_argument("divisions", nargs="*", type=int, default=[2, 8, 6, 1],
    help="lumen radial, circumferential, axial and wall radial cells")
arguments = parser.parse_args()
out, var = arguments.out, arguments.variant
nr, nt, nz, nw = arguments.divisions
R, T, L = 1.5, 0.5, 12.0
FL = dict(fsi=2, inlet=4, out=[7, 8, 9, 10, 14, 15])
SO = {
    "p2p1": dict(fsi=2, inlet=17, out=[18, 19, 20, 21, 22, 31], outer=3, contact=110),
    "p1p1": dict(fsi=1, inlet=150, out=[151, 152, 153, 154, 155, 156], outer=2,
        contact=101),
    "merged": dict(fsi=2, inlet=17, out=[17] * 6, outer=3, contact=3),
}[var]


def disk():
    """Points (r, theta) and triangles of the lumen: a fan at the axis and rings of cells."""
    points = [(0.0, 0.0)]
    rings = []
    for r in range(1, nr + 1):
        rings.append(list(range(len(points), len(points) + nt)))
        points += [(r / nr * R, 2 * math.pi * t / nt) for t in range(nt)]
    triangles = [(0, rings[0][t], rings[0][(t + 1) % nt]) for t in range(nt)]
    for a, b in itertools.pairwise(rings):
        for t in range(nt):
            u = (t + 1) % nt
            triangles += [(a[t], b[t], b[u]), (a[t], b[u], a[u])]
    return points, triangles


def annulus():
    """Points (r, theta) and triangles of the wall."""
    points = [(R + T * w / nw, 2 * math.pi * t / nt) for w in range(nw + 1) for t in range(nt)]
    triangles = []
    for w in range(nw):
        for t in range(nt):
            u = (t + 1) % nt
            a, b, c, d = w * nt + t, w * nt + u, (w + 1) * nt + t, (w + 1) * nt + u
            triangles += [(a, c, d), (a, d, b)]
    return points, triangles


# Turns a prism (bottom 0 1 2, top 3 4 5) so that a given vertex comes first.
TURNS = [(0, 1, 2, 3, 4, 5), (1, 2, 0, 4, 5, 3), (2, 0, 1, 5, 3, 4),
         (3, 5, 4, 0, 2, 1), (4, 3, 5, 1, 0, 2), (5, 4, 3, 2, 1, 0)]


def determinant(a, b, c, d):
    """Six times the signed volume of a tetrahedron."""
    x, y, z = ([q - p for p, q in zip(a, v)] for v in (b, c, d))
    return (x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0])
            + x[2] * (y[0] * z[1] - y[1] * z[0]))


def extrude(points, triangles, labels):
    """Vertices, tetrahedra and labelled boundary triangles of the section along the axis.

    Every face of a prism is cut from its vertex with the least key (layer, angle,
    radius). The keys do not depend on the mesh, so the lumen and the wall conform.
    """
    N = len(points)
    vertices, keys = [], []
    for k in range(nz + 1):
        for r, theta in points:
            vertices.append((r * math.cos(theta), r * math.sin(theta), L * k / nz))
            keys.append((k, round(theta, 9), round(r, 12)))

    cells, faces = [], {}
    for k in range(nz):
        for triangle in triangles:
            prism = [i + layer * N for layer in (k, k + 1) for i in triangle]
            first = min(range(6), key=lambda i: keys[prism[i]])
            p = [prism[i] for i in TURNS[first]]
            if min(keys[p[1]], keys[p[5]]) < min(keys[p[2]], keys[p[4]]):
                cut = [(0, 1, 2, 5), (0, 1, 5, 4), (0, 4, 5, 3)]
            else:
                cut = [(0, 1, 2, 4), (0, 4, 2, 5), (0, 4, 5, 3)]
            for tetrahedron in cut:
                cell = [p[i] for i in tetrahedron]
                volume = determinant(*(vertices[i] for i in cell))
                assert abs(volume) > 1e-9
                if volume < 0:
                    cell[0], cell[1] = cell[1], cell[0]
                cells.append(cell)
                for i, j, l in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
                    face = cell[i], cell[j], cell[l]
                    faces.setdefault(tuple(sorted(face)), []).append(face)
    assert max(map(len, faces.values())) == 2
    return vertices, cells, [(face[0], label([vertices[i] for i in key], labels))
                             for key, face in faces.items() if len(face) == 1]


def label(face, labels):
    """Label of a boundary triangle: inlet, one of six sectors of the outlet, or side."""
    x, y, z = (sum(c) / 3 for c in zip(*face))
    if max(v[2] for v in face) < 1e-9:
        return labels["inlet"]
    if min(v[2] for v in face) > L - 1e-9:
        return labels["out"][int(math.atan2(y, x) % (2 * math.pi) / (math.pi / 3)) % 6]
    if min(math.hypot(*v[:2]) for v in face) > R + T - 1e-9:
        touches = x > 0.8 * (R + T) and abs(z - L / 2) < L / nz
        return labels["contact" if touches else "outer"]
    return labels["fsi"]


def write(name, vertices, cells, faces):
    with open(f"{out}/{name}.mesh", "w", encoding="ascii") as f:
        f.write(f"MeshVersionFormatted 2\nDimension 3\nVertices\n{len(vertices)}\n")
        for x in vertices:
            f.write("%.16e %.16e %.16e 0\n" % x)
        for kind, items in (("Tetrahedra", cells), ("Triangles", faces)):
            f.write(f"{kind}\n{len(items)}\n")
            for nodes, tag in items:
                f.write(" ".join(str(i + 1) for i in nodes) + f" {tag}\n")
        f.write("End\n")
    print(name, len(vertices), "vertices", len(cells), "cells", len(faces), "faces")


parts = [(extrude(*disk(), FL), 1), (extrude(*annulus(), SO), 2)]
if var != "merged":
    names = ("FSIFluid", "FSISolid") if var == "p2p1" else ("Stenosis80", "Prismatic80")
    for name, ((vertices, cells, faces), ref) in zip(names, parts):
        write(name, vertices, [(cell, ref) for cell in cells], faces)
else:
    index, points, cells, faces = {}, [], [], {}

    def merge(x):
        """Number of a vertex in the merged mesh."""
        key = tuple(round(c, 9) for c in x)
        if key not in index:
            index[key] = len(points)
            points.append(x)
        return index[key]

    for (vertices, part, boundary), ref in parts:
        cells += [([merge(vertices[i]) for i in cell], ref) for cell in part]
        for face, tag in boundary:
            nodes = [merge(vertices[i]) for i in face]
            faces.setdefault(tuple(sorted(nodes)), (nodes, tag))
    write("MergedFSI", points, cells, faces.values())
