#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Proposes where the activation enters an atrium for KokkosAtriumElectromechanics.

The program starts the wave at two sites that are known in one atrium, that of
AtriumShell. This script lays that atrium over another one, by a rotation, a scale and a
translation, and takes the points of the wall nearest to the carried sites, and to the
tip of the appendage. The four veins and the mitral ring give the first position, for
every way of matching the veins, and the nearest points of the two walls refine the best
of them; the match with the smallest distance between the walls is kept.

It is a proposal from the shape, not a measure of the patient: look at the distance and
at the picture (--picture) before using it. Numbers beside the openings are their labels.

Usage: activation_sites.py REFERENCE.mesh MESH... [--picture FILE.png]

REFERENCE.mesh is an atrium in the coordinates of AtriumShell (Fine15M.mesh or
AtriumShell_Wedges_1mm.mesh). A line of settings of the program is printed per mesh.
"""
import argparse
import itertools
import pathlib

import numpy as np
from scipy.spatial import cKDTree

SITES = {"bachmann_site": (7.324, 236.891, -166.819), "septal_site": (-14.8, 206.085, -186.147),
         "wall_apex": (46.39638367, 187.44307667, -205.03317767)}
APEX_RADIUS = 3.0  # of the patch of wall_apex, in the units of the reference
VEINS, MITRAL, WALL = (1, 2, 3, 5), 6, 4
SAMPLES = 1200     # vertices of each wall that are compared
ITERATIONS = 40    # of the refinement
MATCHES = 6        # of the veins that are refined: those whose centres fit best


def read_faces(path):
    """The vertices and the labelled faces of a MEDIT text file, as triples and label."""
    with open(path, encoding="utf-8", errors="replace") as file:
        words = file.read().split()
    vertices, faces, i = None, [], 0
    width = {"Vertices": 4, "Triangles": 4, "Quadrilaterals": 5, "Tetrahedra": 5, "Wedges": 7,
             "Prisms": 7, "Edges": 3}
    while i < len(words):
        name = words[i]
        i += 1
        if name not in width:
            continue
        count, i = int(words[i]), i + 1
        table = words[i:i + count * width[name]]
        i += count * width[name]
        if name == "Vertices":
            vertices = np.array(table, float).reshape(-1, 4)[:, :3]
        elif name in ("Triangles", "Quadrilaterals"):
            rows = np.array(table, int).reshape(count, width[name])
            faces += [(row[:-1] - 1, row[-1]) for row in rows]
    if vertices is None or not faces:
        raise SystemExit(f"{path}: no vertices or faces in it")
    return vertices, faces


class Atrium:
    """The wall of an atrium and the centres of its openings."""

    def __init__(self, path):
        self.x, faces = read_faces(path)
        parts = {}
        for corners, label in faces:
            parts.setdefault(label, set()).update(corners.tolist())
        if WALL not in parts:
            raise SystemExit(f"{path}: no face of the wall, of label {WALL}")
        self.wall = np.array(sorted(parts[WALL]))
        self.triangles = np.array([c for c, label in faces if label == WALL])
        self.centres = {}
        for label in (*VEINS, MITRAL):
            rim = sorted(parts.get(label, set()) & parts[WALL])
            if not rim:
                raise SystemExit(f"{path}: the opening {label} does not touch the wall")
            self.centres[label] = self.x[rim].mean(axis=0)
        self.tree = cKDTree(self.x[self.wall])


def similarity(a, b):
    """The scale, rotation and translation that carry the points a nearest to b."""
    ma, mb = a.mean(axis=0), b.mean(axis=0)
    u, s, vt = np.linalg.svd((b - mb).T @ (a - ma))
    sign = np.diag([1, 1, np.sign(np.linalg.det(u @ vt))])
    rotation = u @ sign @ vt
    scale = np.trace(np.diag(s) @ sign) / ((a - ma) ** 2).sum()
    return scale, rotation, mb - scale * rotation @ ma


def carry(transform, points):
    """Applies a similarity to rows of points."""
    scale, rotation, shift = transform
    return scale * np.asarray(points) @ rotation.T + shift


def align(reference, other):
    """The best similarity, and the distance between the walls of every match."""
    rng = np.random.default_rng(0)
    pick = rng.permutation(len(reference.wall))[:SAMPLES]
    samples = reference.x[reference.wall[pick]]
    targets = other.x[other.wall[rng.permutation(len(other.wall))[:SAMPLES]]]
    marks = np.array([reference.centres[v] for v in (*VEINS, MITRAL)])
    starts = []
    for order in itertools.permutations(VEINS):
        ends = np.array([other.centres[v] for v in (*order, MITRAL)])
        transform = similarity(marks, ends)
        starts.append((np.linalg.norm(carry(transform, marks) - ends), order, ends, transform))
    found = []
    starts.sort(key=lambda start: start[0])
    for _, order, ends, transform in starts[:MATCHES]:
        for _ in range(ITERATIONS):
            moved = carry(transform, samples)
            _, near = other.tree.query(moved)
            back = cKDTree(moved)
            _, nearest = back.query(targets)
            a = np.vstack([samples, samples[nearest], np.repeat(marks, SAMPLES // 50, axis=0)])
            b = np.vstack([other.x[other.wall[near]], targets, np.repeat(ends, SAMPLES // 50, axis=0)])
            transform = similarity(a, b)
        moved = carry(transform, samples)
        out, back = other.tree.query(moved)[0], cKDTree(moved).query(targets)[0]
        openings = np.linalg.norm(carry(transform, marks) - ends, axis=1).mean()
        found.append(((out.mean() + back.mean()) / 2 + openings / 10, order, transform,
                      (out.mean() + back.mean()) / 2, openings))
    return sorted(found, key=lambda match: match[0])


def draw(path, atria):
    """Draws the walls with their sites from two directions."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figure = plt.figure(figsize=(9, 4.2 * len(atria)))
    for row, (name, atrium, sites) in enumerate(atria):
        for column, view in enumerate(((20, -60), (20, 120))):
            axes = figure.add_subplot(len(atria), 2, 2 * row + column + 1, projection="3d")
            x = atrium.x
            axes.plot_trisurf(x[:, 0], x[:, 1], x[:, 2], triangles=atrium.triangles[:, :3],
                              color="#c9ccd1", alpha=0.35, linewidth=0)
            for (key, point), color in zip(sites.items(), ("#257de0", "#f47230", "#00b894")):
                axes.scatter(*point, color=color, s=45, label=key, depthshade=False)
            for label, centre in atrium.centres.items():
                axes.text(*centre, str(label), fontsize=8)
            axes.view_init(*view)
            axes.set_box_aspect(np.ptp(x[atrium.wall], axis=0))
            axes.set_axis_off()
            axes.set_title(name, fontsize=9)
            if row == 0 and column == 0:
                axes.legend(fontsize=7, loc="upper left")
    figure.tight_layout()
    figure.savefig(path, dpi=110)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", maxsplit=1)[0])
    parser.add_argument("reference")
    parser.add_argument("meshes", nargs="+")
    parser.add_argument("--picture")
    options = parser.parse_args()
    reference = Atrium(options.reference)
    drawn = [(pathlib.Path(options.reference).name, reference, SITES)]
    for path in options.meshes:
        other = Atrium(path)
        first, second = align(reference, other)[:2]
        _, order, transform, distance, openings = first
        sites, moved = {}, {}
        for key, site in SITES.items():
            away, near = other.tree.query(carry(transform, site))
            sites[key], moved[key] = other.x[other.wall[near]], away
        name = pathlib.Path(path).name
        drawn.append((name, other, sites))
        print(f"# {name}: scale {transform[0]:.2f}; walls {distance:.1f} apart in the mean and "
              f"openings {openings:.1f} (next match: {second[3]:.1f} and {second[4]:.1f}); "
              f"veins {' '.join(map(str, VEINS))} are here {' '.join(map(str, order))}; "
              "sites moved onto the wall "
              f"by {', '.join(f'{away:.1f}' for away in moved.values())}")
        print(" ".join(f"{key}=" + ",".join(f"{value:.6g}" for value in point) +
                       (f",{APEX_RADIUS * transform[0]:.3g}" if key == "wall_apex" else "")
                       for key, point in sites.items()))
    if options.picture:
        draw(options.picture, drawn)


if __name__ == "__main__":
    main()
