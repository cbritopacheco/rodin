#!/usr/bin/env python3
"""Energy balance of a whole flow solver, computed from its own output.

A stabilized step that starts from rest can only use the energy that the
pressures give to it. With the outward flows q_in and q_out of the csv,

  rho/2 ||u^n||^2 + sum_k dt_k F^k
    <=  W^n = - sum_k dt_k (p_in^k q_in^k + p_out^k q_out^k),
  F^k = rho/2 int_Gamma max(u^{k-1}.n, 0) |u^k|^2,

where F is the kinetic energy that leaves through the open boundaries, because
viscosity, subscales, wall and inlet damping only take energy away. Without the
damping of the entering fluid the left side exceeds W.
The check runs the solver as it is, so it also sees an error that a benchmark
with a copy of the formulation would miss. The solver must run
on one process and write the velocity in every step:

  Atrium -atrium_output_every 1 ...       solver_energy.py DIR
  LeftAtrium2D -la2d_output_every 1 ...   solver_energy.py DIR --pressures pPV pMV

The norm uses the values at the vertices, so it is exact for P1 only: with P2 it
misses the energy of the other nodes.
"""

import argparse
import csv
import glob
import os
import sys

import h5py
import numpy as np


def cell_volumes(points, cells):
    """Measure of each simplex."""
    edges = points[cells[:, 1:]] - points[cells[:, :1]]
    dimension = cells.shape[1] - 1
    return np.abs(np.linalg.det(edges[:, :, :dimension])) / np.prod(
        np.arange(1, dimension + 1))


def squared_norm(volumes, cells, u):
    """Integral of |u|^2 for a field of degree one on each cell."""
    nodes = cells.shape[1]
    values = u[cells]
    total = (values**2).sum(axis=(1, 2)) + (values.sum(axis=1)**2).sum(axis=1)
    return float(volumes @ total) / (nodes * (nodes + 1))


def boundary(points, cells):
    """Boundary facets, and their normals scaled by the measure."""
    dimension = cells.shape[1] - 1
    keep = [[j for j in range(dimension + 1) if j != i] for i in range(dimension + 1)]
    facets = np.concatenate([cells[:, k] for k in keep])
    opposite = np.concatenate([cells[:, i] for i in range(dimension + 1)])
    _, first, count = np.unique(np.sort(facets, axis=1), axis=0,
                                return_index=True, return_counts=True)
    first = first[count == 1]
    facets, opposite = facets[first], opposite[first]
    origin = points[facets[:, 0]]
    edge = points[facets[:, 1]] - origin
    if dimension == 2:
        normals = np.stack([edge[:, 1], -edge[:, 0]], axis=1)
    else:
        normals = np.cross(edge, points[facets[:, 2]] - origin) / 2
    inward = ((points[opposite] - origin)[:, :dimension] * normals).sum(axis=1) > 0
    normals[inward] *= -1
    return facets, normals


def leaving_energy(facets, normals, u_old, u):
    """Integral of max(u_old.n, 0) |u|^2 on the boundary, by a rule of degree four."""
    dimension = normals.shape[1]
    if dimension == 2:
        a = np.sqrt(0.6) / 2
        rule = [((0.5 - a, 0.5 + a), 5 / 18), ((0.5, 0.5), 8 / 18),
                ((0.5 + a, 0.5 - a), 5 / 18)]
    else:
        rule = []
        for a, weight in ((0.445948490915965, 0.223381589678011),
                          (0.091576213509771, 0.109951743655322)):
            b = 1 - 2 * a
            rule += [((a, a, b), weight), ((a, b, a), weight), ((b, a, a), weight)]
    total = 0.0
    for shape, weight in rule:
        old = np.einsum("j,ijk->ik", np.array(shape), u_old[facets])[:, :dimension]
        new = np.einsum("j,ijk->ik", np.array(shape), u[facets])
        speed = np.maximum((old * normals).sum(axis=1), 0)
        total += weight * float(speed @ (new**2).sum(axis=1))
    return total


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", help="where the solver wrote its output")
    parser.add_argument("--density", type=float, default=1060.0)
    parser.add_argument("--pressures", nargs=2, default=["pIn", "pv"],
                        metavar=("INLET", "OUTLET"), help="columns of the csv")
    parser.add_argument("--tolerance", type=float, default=1e-3,
                        help="allowed excess, relative to the work")
    args = parser.parse_args()

    def only(pattern):
        found = sorted(glob.glob(os.path.join(args.directory, pattern)))
        if not found:
            sys.exit(f"no file {pattern} in {args.directory}")
        return found

    if glob.glob(os.path.join(args.directory, "*.r1.mesh.h5")):
        sys.exit("the output has several parts: run the solver on one process")
    with h5py.File(only("*.r0.mesh.h5")[0]) as mesh:
        points = mesh["Mesh/Geometry/Vertices"][:]
        topology = mesh["Mesh/XDMF/Topology"][:]
        dimension = int(mesh["Mesh/Meta/Dimension"][0]) if "Mesh/Meta/Dimension" in mesh \
            else points.shape[1]
    # XDMF writes the type of each cell before its vertices.
    cells = topology.reshape(-1, dimension + 2)[:, 1:].astype(int)
    volumes = cell_volumes(points, cells)
    facets, normals = boundary(points, cells)

    with open(only("*.csv")[0]) as table:
        rows = list(csv.DictReader(table))
    fields = only("*.velocity.r0.*.h5")
    # The first field is the initial state when there is one more than rows.
    fields = fields[len(fields) - len(rows):]
    if len(fields) != len(rows):
        sys.exit(f"{len(rows)} steps but {len(fields)} velocities: write every step")

    inlet, outlet = args.pressures
    work, left, time = 0.0, 0.0, 0.0
    u_old = np.zeros_like(points)
    # The balance of each step: the energy used and the work received.
    used, received = [], []
    print(f"{'t':>10} {'kinetic':>12} {'left':>12} {'work':>12} {'used/work':>10}")
    for row, field in zip(rows, fields):
        dt = float(row["t"]) - time
        time += dt
        work -= dt * (float(row[inlet]) * float(row["qIn"]) +
                      float(row[outlet]) * float(row["qOut"]))
        with h5py.File(field) as data:
            u = data["GridFunction/Values/Data"][:]
        kinetic = 0.5 * args.density * squared_norm(volumes, cells, u)
        left += dt * 0.5 * args.density * leaving_energy(
            facets, normals, u_old[:, :u.shape[1]], u)
        u_old = u
        used.append(kinetic + left)
        received.append(work)
        ratio = f"{used[-1] / work:10.4f}" if work > 0 else f"{'-':>10}"
        print(f"{time:10.5g} {kinetic:12.5e} {left:12.5e} {work:12.5e} {ratio}")
    used, received = np.array(used), np.array(received)
    positive = received > 0
    if positive.any():
        worst = (used[positive] / received[positive]).max()
        print(f"energy used, at most: {worst:.4f} of the work")
    # A ratio says nothing when the work is zero or negative, and a comparison
    # with a value that is not a number is false: the law is the difference.
    if not (used - received <= args.tolerance * np.abs(received).max()).all():
        print("GAINS ENERGY")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
