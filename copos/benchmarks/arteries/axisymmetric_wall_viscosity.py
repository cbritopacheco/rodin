#!/usr/bin/env python3
"""Compares the wall shear stress of the axisymmetric solver with eta(g) g.

  axisymmetric_wall_viscosity.py PROGRAM DIRECTORY [--extrapolated]
                                 [option of the program ...]

The solver runs a pulsatile Carreau-Yasuda flow in a straight pipe, with BDF2. The
stress of the wall that it writes must be the viscosity of the velocity u^{n+1} of the
step times its shear rate g, in every step after the first one. The solver projects the
gradient onto the nodes, and here g is the one of the cells next to the wall: the two
differ by the mesh. The flow is slow, so that the viscosity changes much in a step. The
control takes the viscosity of 2 u^{n+1} - u^n, the velocity that advects the next
step.

The outlet has a pressure of 10 kPa. A constant pressure must not move the fluid. If the
quadrature of its traction is not exact, the fluid moves and the solver stops.
"""

import argparse
import os
import sys

import numpy as np

import pipe

TOLERANCE = 0.1  # of the stress; the mesh gives half of it


def get_viscosity(shear):
    """The Carreau-Yasuda law of the solver, with its default values."""
    zero, infinite, time, n, a = 0.056, 0.00345, 1.902, 0.22, 1.25
    return infinite + (zero - infinite) * (1 + (time * shear) ** a) ** ((n - 1) / a)


def get_shear_rate(velocity, points, cells):
    """sqrt(2 eps:eps) of an axisymmetric velocity, at the centre of each cell."""
    corners = points[cells]
    edges = corners[:, 1:] - corners[:, :1]
    differences = velocity[cells[:, 1:]] - velocity[cells[:, :1]]
    gradient = np.linalg.solve(edges, differences)  # d_i u_j
    hoop = velocity[cells][:, :, 1].mean(1) / corners[:, :, 1].mean(1)
    strain = 0.5 * (gradient + gradient.transpose(0, 2, 1))
    return np.sqrt(2 * ((strain**2).sum(axis=(1, 2)) + hoop**2))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--extrapolated", action="store_true",
                        help="compare with the viscosity of 2 u^{n+1} - u^n")
    args, options = parser.parse_known_args()
    directory = os.path.join(args.directory, "run")
    pipe.run(args.program, directory, [
        "-al_fluid", "cy", "-al_time_order", "2", "-al_re", "20", "-al_wo", "2",
        "-al_amplitude", "0.9", "-al_cycles", "1", "-al_steps_per_cycle", "10",
        "-al_outlet_pressure", "10000", *options])
    points, cells = pipe.read_mesh(directory)

    # The cells with an edge on the wall, away from the two ends.
    z, r = points[:, 0] / points[:, 0].max(), points[:, 1]
    on_wall = (r > r.max() * (1 - 1e-9)) & (z > 0.3) & (z < 0.9)
    cells = cells[on_wall[cells].sum(axis=1) == 2]
    stress = pipe.read_field(directory, "shearStress")[:, on_wall]
    stress = np.linalg.norm(stress, axis=2).mean(axis=1)
    velocity = pipe.read_field(directory, "velocity")

    errors = []
    for step in range(1, len(velocity)):
        shear = get_shear_rate(velocity[step], points, cells)
        advecting = shear if not args.extrapolated else get_shear_rate(
            2 * velocity[step] - velocity[step - 1], points, cells)
        ratio = stress[step] / (get_viscosity(advecting) * shear).mean()
        errors.append(abs(ratio - 1))
        print(f"step {step + 1}: stress of the solver over eta(g) g = {ratio:.4f}")
    if not (errors and np.max(errors) <= TOLERANCE):  # not a number fails
        print(f"THE VISCOSITY OF THE WALL IS WRONG: the limit is {TOLERANCE}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
