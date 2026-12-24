#!/usr/bin/env python3
"""Coarse structured pipe mesh for the Jacobian check (run_protocol.sh).

The finite-difference check of the Newton matrix does not need an accurate
flow, only every term of the formulation, so a mesh of a few hundred
tetrahedra is enough. Diameter 1, -2 <= x <= 2; labels as in the other meshes
of the driver: 1 inlet, 2 outlet, 3 wall, 5 wall of the lesion (|x| < 1), 10
volume.

    python3 make_check_mesh.py out.mesh [layers]
"""
import math
import sys


def main():
    out = sys.argv[1]
    layers = int(sys.argv[2]) if len(sys.argv) > 2 else 8

    # The disc: centre, 6 nodes at R/2, 12 at R.
    disc = [(0.0, 0.0)]
    disc += [(0.25 * math.cos(math.pi * k / 3), 0.25 * math.sin(math.pi * k / 3)) for k in range(6)]
    disc += [(0.5 * math.cos(math.pi * k / 6), 0.5 * math.sin(math.pi * k / 6)) for k in range(12)]
    inner = lambda k: 1 + k % 6
    outer = lambda k: 7 + k % 12
    triangles = []
    for k in range(6):
        triangles += [(0, inner(k), inner(k + 1)),
                      (inner(k), outer(2 * k), outer(2 * k + 1)),
                      (inner(k), outer(2 * k + 1), inner(k + 1)),
                      (inner(k + 1), outer(2 * k + 1), outer(2 * k + 2))]

    n = len(disc)
    xs = [-2.0 + 4.0 * i / layers for i in range(layers + 1)]
    vertices = [(x, y, z) for x in xs for y, z in disc]

    def volume(t):
        a, b, c, d = (vertices[i] for i in t)
        u, v, w = ([q[i] - a[i] for i in range(3)] for q in (b, c, d))
        return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
                + u[2] * (v[0] * w[1] - v[1] * w[0]))

    # A prism over the triangle a < b < c is cut into three tetrahedra; the
    # increasing order makes the cuts of neighbouring prisms agree.
    tetrahedra, faces = [], []
    for i in range(layers):
        for tri in triangles:
            a, b, c = (i * n + v for v in sorted(tri))
            for t in ((a, b, c, c + n), (a, b, b + n, c + n), (a, a + n, b + n, c + n)):
                tetrahedra.append(t if volume(t) > 0 else (t[1], t[0], t[2], t[3]))
        label = 5 if abs(0.5 * (xs[i] + xs[i + 1])) < 1.0 else 3
        for k in range(12):
            a, b = sorted((outer(k), outer(k + 1)))
            a, b = a + i * n, b + i * n
            faces += [(a, b, b + n, label), (a, a + n, b + n, label)]
    faces += [(*tri, 1) for tri in triangles]
    faces += [(*(v + layers * n for v in tri), 2) for tri in triangles]

    with open(out, "w") as f:
        f.write("MeshVersionFormatted\n2\n\nDimension\n3\n\nVertices\n%d\n" % len(vertices))
        f.writelines("%.17g %.17g %.17g 0\n" % v for v in vertices)
        f.write("\nTetrahedra\n%d\n" % len(tetrahedra))
        f.writelines("%d %d %d %d 10\n" % tuple(v + 1 for v in t) for t in tetrahedra)
        f.write("\nTriangles\n%d\n" % len(faces))
        f.writelines("%d %d %d %d\n" % (a + 1, b + 1, c + 1, l) for a, b, c, l in faces)
        f.write("\nEnd\n")
    print("%s: %d vertices, %d tetrahedra" % (out, len(vertices), len(tetrahedra)))


if __name__ == "__main__":
    main()
