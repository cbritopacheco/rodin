#!/usr/bin/env python3
"""Energy balance of the viscoelastic lesion solvers, from their own output.

The inlet velocity is imposed, so the energy enters through the inlet instead of
through two pressures, and the fluid stores a part of it. With the kinetic and the
elastic energy per volume

  k = rho/2 |u|^2,   w = eta_p/(2 lambda) tr(c - log c - I),   c = exp(psi),

and the outward normal n, a step that creates no energy fulfils

  E^n + sum_k dt_k D^k  <=  W^n,        E = int k + w,
  D = int 2 eta_s |eps(u)|^2 + eta_p f/(2 lambda^2) tr(c + c^-1 - 2 I),
  W = sum_k dt_k int_Gamma (-p n + sigma n).u - (k a + w u).n,

with f the factor of Phan-Thien and Tanner and a = u^{k-1} the convecting velocity.
BDF2 takes a = 2 u^{k-1} - u^{k-2}, and what it dissipates is the change of

  k = rho/4 (|u^n|^2 + |2 u^n - u^{n-1}|^2),   (3 w^n - w^{n-1})/2,

exact for the kinetic energy and up to dt^2 for the elastic one. At the outlet the
solver imposes the traction -p_out n of the whole stress, and what enters there
brings no kinetic energy. The rest, W - E - sum dt D, is what the time step and the
stabilization take: it must not become negative. It is a sharper check than E < W,
which most of the dissipation of a stenosis would hide.

The lagged projections and the subscales keep a part of what a step takes and give
it back in the next one. This energy is not in the output, so one step alone can
have a negative rest without creating energy; the sum cannot.

The work at the inlet uses the pressure and the stress of the nodes there, not the
reaction of the discrete system, so the balance closes with an error of the order
of the mesh size. Compare two meshes before blaming a solver for a small excess.

The solver must write every step, on one process:

  ArterialLesion2D_viscous_logarithmic_implicit -al_output_every 1 ...
      lesion_energy.py DIR --lambda L
  ArterialLesionAxi_viscous_logarithmic_implicit -al_output_every 1 ...
      lesion_energy.py DIR --axisymmetric --lambda L

It reads the 3D lesion solver too. lambda is printed by the solver when it starts;
lambda0 = lambda is assumed.
"""

import argparse
import csv
import glob
import os
import sys

import h5py
import numpy as np

from solver_energy import boundary, cell_volumes

# Points and weights of a rule of degree five on the triangle, three on the
# tetrahedron, and five on the segment, in barycentric coordinates.
A, B = (6 - np.sqrt(15)) / 21, (6 + np.sqrt(15)) / 21
WA, WB = (155 - np.sqrt(15)) / 1200, (155 + np.sqrt(15)) / 1200
TRIANGLE = (np.array([[1 / 3, 1 / 3, 1 / 3], [1 - 2 * A, A, A], [A, 1 - 2 * A, A],
                      [A, A, 1 - 2 * A], [1 - 2 * B, B, B], [B, 1 - 2 * B, B],
                      [B, B, 1 - 2 * B]]),
            np.array([9 / 40, WA, WA, WA, WB, WB, WB]))
C = (5 - np.sqrt(5)) / 20
TETRAHEDRON = (np.full((4, 4), C) + (1 - 4 * C) * np.eye(4), np.full(4, 1 / 4))
G = np.sqrt(0.15)
SEGMENT = (np.array([[0.5 + G, 0.5 - G], [0.5, 0.5], [0.5 - G, 0.5 + G]]),
           np.array([5 / 18, 8 / 18, 5 / 18]))


def tensor(fields, axisymmetric):
    """The log-conformation at the nodes, 3 x 3."""
    if "logConformation" in fields:
        xx, xy, yy = fields["logConformation"][:, :3].T
        tt = fields["logConformationTheta"].reshape(-1) if axisymmetric else 0 * xx
        zero = 0 * xx
        entries = [[xx, xy, zero], [xy, yy, zero], [zero, zero, tt]]
    else:
        xx, yy, zz = fields["logConformationDiag"].T
        xy, xz, yz = fields["logConformationOff"].T
        entries = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    return np.moveaxis(np.array(entries), 2, 0)


class Elasticity:
    """Stored energy, dissipation and stress of the conformation exp(psi)."""

    def __init__(self, viscosity, relaxation, epsilon):
        self.modulus = viscosity / relaxation
        self.relaxation = relaxation
        self.epsilon = epsilon

    def __call__(self, psi):
        values, vectors = np.linalg.eigh(psi)
        c = np.exp(values)
        stored = 0.5 * self.modulus * (c - values - 1).sum(axis=-1)
        factor = 1 + self.epsilon * (c - 1).sum(axis=-1)
        lost = 0.5 * self.modulus / self.relaxation * factor * (c + 1 / c - 2).sum(axis=-1)
        stress = self.modulus * np.einsum("...ij,...j,...kj->...ik", vectors, c - 1, vectors)
        return stored, lost, stress


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", help="where the solver wrote its output")
    parser.add_argument("--axisymmetric", action="store_true",
                        help="coordinates (z, r), integrals over the whole turn")
    parser.add_argument("--time-order", type=int, choices=(1, 2), default=1,
                        help="that of the solver: 2 is BDF2")
    parser.add_argument("--density", type=float, default=1060.0)
    parser.add_argument("--solvent", type=float, default=3.19e-3, help="eta_s")
    parser.add_argument("--polymer", type=float, default=4.0e-4, help="eta_p")
    parser.add_argument("--lambda", dest="relaxation", type=float, required=True)
    parser.add_argument("--epsilon", type=float, default=0.1, help="of Phan-Thien and Tanner")
    parser.add_argument("--outlet-pressure", type=float, default=0.0)
    parser.add_argument("--tolerance", type=float, default=1e-3,
                        help="allowed excess, relative to the largest work")
    args = parser.parse_args()

    def only(pattern):
        found = sorted(glob.glob(os.path.join(args.directory, pattern)))
        if not found:
            sys.exit(f"no file {pattern} in {args.directory}")
        return found

    with h5py.File(only("*.r0.mesh.h5")[0]) as mesh:
        points = mesh["Mesh/Geometry/Vertices"][:]
        topology = mesh["Mesh/XDMF/Topology"][:]
        dimension = int(mesh["Mesh/Meta/Dimension"][0]) if "Mesh/Meta/Dimension" in mesh \
            else points.shape[1]
    cells = topology.reshape(-1, dimension + 2)[:, 1:].astype(int)
    points = points[:, :dimension]
    volumes = cell_volumes(points, cells)
    facets, normals = boundary(points, cells)
    # Only the ends of the vessel have a normal velocity. The first coordinate is
    # the axis.
    middle = points[facets][:, :, 0].mean(axis=1)
    low, high = points[:, 0].min(), points[:, 0].max()
    span = 1e-6 * (high - low)
    ends = {"inlet": np.abs(middle - low) < span, "outlet": np.abs(middle - high) < span}
    edges = points[cells[:, 1:]] - points[cells[:, :1]]
    inverse = np.linalg.inv(edges)
    gradients = np.concatenate([-inverse.sum(axis=2, keepdims=True), inverse], axis=2)

    shape, weight = TRIANGLE if dimension == 2 else TETRAHEDRON
    side, side_weight = SEGMENT if dimension == 2 else TRIANGLE
    measure = volumes[:, None] * weight
    radius = np.einsum("qj,ij->iq", shape, points[cells][:, :, 1])
    if args.axisymmetric:
        measure = measure * 2 * np.pi * radius
    elasticity = Elasticity(args.polymer, args.relaxation, args.epsilon)

    with open(only("*.csv")[0]) as table:
        times = [float(row["t"]) for row in csv.DictReader(table)]
    names = ["velocity", "pressure"]
    names += ["logConformationDiag", "logConformationOff"] if dimension == 3 \
        else ["logConformation"] + ["logConformationTheta"] * args.axisymmetric
    files = {}
    for name in names:
        files[name] = only(f"*.{name}.r0.*.h5")
        # One more than the steps: the first one is the initial state.
        if len(files[name]) - len(times) not in (0, 1):
            sys.exit(f"{len(times)} steps but {len(files[name])} files of {name}: "
                     "write every step, in an empty directory")
        files[name] = files[name][-len(times):]

    def at(values, points_of, rule):
        return np.einsum("qj,ij...->iq...", rule, values[points_of])

    time, work, lost = 0.0, 0.0, 0.0
    # From rest: x^{-1} = x^0 = 0, as the solvers start BDF2.
    u_old = u_older = np.zeros_like(points)
    elastic_old = 0.0
    history = []
    print(f"{'t':>10} {'kinetic':>11} {'elastic':>11} {'dissipated':>11} {'work':>11} "
          f"{'rest':>11} {'rest of step':>12}")
    for step, now in enumerate(times):
        dt, time = now - time, now
        fields = {}
        for name in names:
            with h5py.File(files[name][step]) as data:
                fields[name] = data["GridFunction/Values/Data"][:]
        u = fields["velocity"][:, :dimension]
        p = fields["pressure"].reshape(-1)
        psi = tensor(fields, args.axisymmetric)

        speed = at(u, cells, shape)
        squares = (speed**2).sum(axis=2)
        if args.time_order == 2:
            squares = 0.5 * (squares + (at(2 * u - u_old, cells, shape)**2).sum(axis=2))
        kinetic = 0.5 * args.density * float((measure * squares).sum())
        stored, relaxed, _ = elasticity(at(psi, cells, shape))
        elastic_new = float((measure * stored).sum())
        elastic = elastic_new if args.time_order == 1 else 1.5 * elastic_new - 0.5 * elastic_old
        # grad u per cell, u_i,j; the hoop strain of the axisymmetric flow is u_r/r.
        gradient = np.einsum("ijk,ikc->icj", gradients, u[cells])
        strain = 0.5 * (gradient + np.swapaxes(gradient, 1, 2))
        squared = np.repeat((strain**2).sum(axis=(1, 2))[:, None], len(weight), axis=1)
        if args.axisymmetric:
            squared = squared + (speed[:, :, 1] / radius)**2
        lost += dt * float((measure * (2 * args.solvent * squared + relaxed)).sum())

        convecting = u_old if args.time_order == 1 else 2 * u_old - u_older
        for name, keep in ends.items():
            nodes, normal = facets[keep], normals[keep]
            area = side_weight[None, :] * np.ones((len(nodes), 1))
            if args.axisymmetric:
                area = area * 2 * np.pi * at(points[:, 1], nodes, side)
            new, old = at(u, nodes, side), at(convecting, nodes, side)
            # The normals hold the measure of the facet.
            outward = np.einsum("iqk,ik->iq", new, normal)
            carried = np.einsum("iqk,ik->iq", old, normal)
            energy, _, stress = elasticity(at(psi, nodes, side))
            k = 0.5 * args.density * (new**2).sum(axis=2)
            if name == "inlet":
                traction = np.einsum("iqab,ib,iqa->iq", stress[:, :, :dimension, :dimension],
                                     normal, new)
                power = (traction - at(p, nodes, side) * outward - k * carried -
                         energy * outward)
            else:
                power = (-args.outlet_pressure * outward - k * np.maximum(carried, 0) -
                         energy * outward)
            work += dt * float((area * power).sum())
        u_old, u_older, elastic_old = u, u_old, elastic_new

        rest = work - kinetic - elastic - lost
        previous = history[-1][1] if history else 0.0
        history.append((work, rest, rest - previous))
        print(f"{time:10.5g} {kinetic:11.4e} {elastic:11.4e} {lost:11.4e} {work:11.4e} "
              f"{rest:11.4e} {rest - previous:12.4e}")

    history = np.array(history)
    # A value that is not a number stays in these extremes, and fails.
    scale = np.max(np.abs(history[:, 0]))
    excess = -np.min(history[:, 1]) / scale
    print(f"energy created, at most: {excess:.2e} of the work, "
          f"{max(-np.min(history[:, 2]) / scale, 0.0):.2e} in one step; "
          f"taken by the scheme at the end: {history[-1, 1] / history[-1, 0]:.4f}")
    if np.isnan(excess):
        print("NOT A NUMBER")
        return 1
    if excess >= args.tolerance:
        print("GAINS ENERGY")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
