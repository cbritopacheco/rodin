#!/usr/bin/env python3
"""Energy balance of a whole flow solver, computed from its own output.

A stabilized step that starts from rest can only use the energy that the
pressures give to it. With the outward flows q_in and q_out of the csv,

  rho/2 ||u^n||^2 + sum_k dt_k F^k
    <=  W^n = - sum_k dt_k (p_in^k q_in^k + p_out^k q_out^k),
  F^k = rho/2 int_Gamma max(u^{k-1}.n, 0) |u^k|^2,

where F is the kinetic energy that leaves through the open boundaries, because
viscosity, subscales, wall and inlet damping only take energy away. Without the
damping of the entering fluid the left side exceeds W. The fluid can give work
back, and W may then fall or be negative, so the difference between both sides is
printed relative to the largest |W| so far, plus one: it is their quotient while
W grows.

This is a necessary condition only. What the solver dissipates between both sides
hides a smaller gain: the outlet impedances of Atrium hid one of 5 % of the work.
The check runs the solver as it is, so it also sees an error that a benchmark
with a copy of the formulation would miss. The solver must run on one process
and write the velocity in every step:

  Atrium -atrium_output_every 1 ...       solver_energy.py DIR
  LeftAtrium2D -la2d_output_every 1 ...   solver_energy.py DIR --pressures pPV pMV

The norm uses the values at the vertices, so it is exact for P1 only: with P2 it
misses the energy of the other nodes and says little.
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


def main(arguments=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", help="where the solver wrote its output")
    parser.add_argument("--density", type=float, default=1060.0)
    parser.add_argument("--pressures", nargs=2, default=["pIn", "pv"],
                        metavar=("INLET", "OUTLET"), help="columns of the csv")
    parser.add_argument("--tolerance", type=float, default=1e-3,
                        help="allowed excess, relative to the largest work so far")
    args = parser.parse_args(arguments)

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
    # The first field is the initial state when there is one more than rows. Any
    # other number means steps without output, or fields of an earlier run.
    if len(fields) - len(rows) not in (0, 1):
        sys.exit(f"{len(rows)} steps but {len(fields)} velocities: "
                 "write every step, in an empty directory")
    fields = fields[len(fields) - len(rows):]

    inlet, outlet = args.pressures
    work, scale, left, time = 0.0, 0.0, 0.0, 0.0
    u_old = np.zeros_like(points)
    ratios = []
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
        scale = max(scale, abs(work))
        excess = kinetic + left - work
        if np.isnan(excess):
            ratios.append(excess)
        elif excess == 0:  # also a fluid at rest that has received no work
            ratios.append(1.0)
        else:
            ratios.append(1 + excess / scale if scale > 0 else np.inf)
        print(f"{time:10.5g} {kinetic:12.5e} {left:12.5e} {work:12.5e} {ratios[-1]:10.4f}")
    worst = np.max(ratios)  # it keeps a value that is not a number
    print(f"energy used, at most: {worst:.4f} of the work")
    if np.isnan(worst):
        print("NOT A NUMBER")
        return 1
    if worst >= 1 + args.tolerance:
        print("GAINS ENERGY")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
