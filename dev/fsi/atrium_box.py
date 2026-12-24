#!/usr/bin/env python3
"""Write a box with the boundary labels of the atrial meshes in MEDIT format.

The atrial meshes need Git LFS. This box lets every atrial driver run without
them: the four veins (1, 2, 3, 5) are squares on the top face, the mitral plane
(6) a square on the bottom one, and the rest is wall (4). Lengths are in
millimetres.

  python3 dev/fsi/atrium_box.py OUT.mesh [cells per side, a multiple of 6]

An opening needs a vertex off the wall to let the fluid through. With 6 cells per
side the veins have none, so P1 velocities need 12, the default. P2 velocities
have the edges and also work with 6.
"""
import itertools
import sys

SIDE = 40.0

if len(sys.argv) < 2:
    sys.exit(__doc__)
n = int(sys.argv[2]) if len(sys.argv) > 2 else 12
if n % 6:
    sys.exit("The number of cells per side must be a multiple of 6.")


def vertex(i, j, k):
    return 1 + i + (n + 1) * (j + (n + 1) * k)


def label(points):
    """Label of a boundary triangle from its vertices in cell units."""
    lows = [min(p[a] for p in points) * 6 // n for a in range(3)]
    if all(p[2] == n for p in points) and lows[0] in (1, 4) and lows[1] in (1, 4):
        return {(1, 1): 1, (4, 1): 2, (1, 4): 3, (4, 4): 5}[lows[0], lows[1]]
    if all(p[2] == 0 for p in points) and lows[0] in (2, 3) and lows[1] in (2, 3):
        return 6
    return 4


tetrahedra, triangles = [], []
for cell in itertools.product(range(n), repeat=3):
    for order in itertools.permutations(range(3)):
        corner = list(cell)
        points = [tuple(corner)]
        for axis in order:
            corner[axis] += 1
            points.append(tuple(corner))
        even = order in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
        tetrahedra.append(points if even else [points[1], points[0], *points[2:]])
        for skipped in range(4):
            face = points[:skipped] + points[skipped + 1:]
            if any(len({p[a] for p in face}) == 1 and face[0][a] in (0, n)
                   for a in range(3)):
                triangles.append((face, label(face)))

with open(sys.argv[1], "w") as out:
    out.write("MeshVersionFormatted 2\nDimension 3\n")
    out.write(f"Vertices\n{(n + 1) ** 3}\n")
    for k, j, i in itertools.product(range(n + 1), repeat=3):
        out.write(f"{i * SIDE / n} {j * SIDE / n} {k * SIDE / n} 0\n")
    out.write(f"Tetrahedra\n{len(tetrahedra)}\n")
    for points in tetrahedra:
        out.write(" ".join(str(vertex(*p)) for p in points) + " 1\n")
    out.write(f"Triangles\n{len(triangles)}\n")
    for points, tag in triangles:
        out.write(" ".join(str(vertex(*p)) for p in points) + f" {tag}\n")
    out.write("End\n")
