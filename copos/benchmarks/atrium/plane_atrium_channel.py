#!/usr/bin/env python3
"""Compares the stress of a plane atrium solver with that of a developed channel.

  plane_atrium_channel.py PROGRAM DIRECTORY [--drop PA] [--epsilon E] [--time-step S]
                          [--tolerance T] [--exact-lambda S] [option of the program ...]

The domain is the channel of plane_atrium_energy.py, 2 mm wide, under a constant
pressure drop. A positive drop makes the fluid enter through the veins and leave
through the mitral orifice, and a negative one reverses it. The conformation of the
fluid that enters is the identity, and the flow is developed a few widths later. One
width before the outlet the stress must be the exact one of the sPTT fluid
(Oldroyd-B with epsilon = 0) in steady shear,

  sigma_xy = eta_p g / f,  sigma_xx = 2 lambda eta_p g^2 / f^2,
  f^3 - f^2 = 2 epsilon lambda^2 g^2,

with the shear rate g that balances the pressure gradient of the solution. The
error is relative to the stress of the wall. It must fall on the finer mesh, and be
under the tolerance there. The control compares with another relaxation time.
The outlet takes the traction -p n, which bends the last streamlines, and the exact
solution does not hold there. No fluid enters through it, so the conformation has no
condition and the stress must stay close to that of the developed flow.
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys

import h5py
import numpy as np

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "energy"))
import plane_atrium_energy  # noqa: E402

WIDTH = 2e-3  # m
SOLVENT, POLYMER = 3.19e-3, 4e-4  # Pa s, of the solvers
OUTLET_LIMIT = 1.5  # stress of the outlet over that of the wall; the corners raise it


def get_shear_flow(shear, relaxation, epsilon):
    """The factor f of the sPTT fluid and its stresses for a positive shear rate."""
    source = 2 * epsilon * (relaxation * shear) ** 2
    factor = 1 + np.cbrt(source)
    for _ in range(50):
        factor -= (factor**3 - factor**2 - source) / (3 * factor**2 - 2 * factor)
    return (2 * relaxation * POLYMER * (shear / factor) ** 2, POLYMER * shear / factor)


def get_exact_stress(y, gradient, relaxation, epsilon):
    """The stresses xx and xy at the height y over the axis, for dp/dx = gradient."""
    low, high = np.zeros_like(y), np.abs(gradient * y) / SOLVENT
    for _ in range(60):
        shear = 0.5 * (low + high)
        total = SOLVENT * shear + get_shear_flow(shear, relaxation, epsilon)[1]
        below = total < np.abs(gradient * y)
        low, high = np.where(below, shear, low), np.where(below, high, shear)
    normal, tangential = get_shear_flow(low, relaxation, epsilon)
    return normal, np.sign(gradient * y) * tangential


def get_errors(directory, drop, relaxation, epsilon):
    """Error of the stress before the outlet, and its largest value at the outlet."""
    def read(field):
        name = sorted(glob.glob(os.path.join(directory, f"*.{field}.r0.*.h5")))[-1]
        with h5py.File(name) as file:
            return file["GridFunction/Values/Data"][:]

    with h5py.File(glob.glob(os.path.join(directory, "*.r0.mesh.h5"))[0]) as file:
        nodes = file["Mesh/Geometry/Vertices"][:]
    # The channel goes from -2 to 6 widths, and the outlet is that of the flow.
    outlet = 6 if drop > 0 else -2
    distance, y = np.abs(nodes[:, 0] / WIDTH - outlet), nodes[:, 1]
    developed = (distance > 1 - 1e-9) & (distance < 2 + 1e-9)
    gradient = np.polyfit(nodes[developed, 0], read("pressure").ravel()[developed], 1)[0]
    exact = get_exact_stress(y[developed], gradient, relaxation, epsilon)
    stress = read("elasticStress").reshape(-1, 3)
    error = np.max([np.abs(stress[developed, c] - exact[c]).max() / np.abs(exact[c]).max()
                    for c in range(2)])
    return error, np.abs(stress[distance < 1, 0]).max() / exact[0].max()


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--drop", type=float, default=2.4, help="Pa")
    parser.add_argument("--lambda", type=float, default=0.06, dest="relaxation", help="s")
    parser.add_argument("--exact-lambda", type=float, help="s, of the exact solution")
    parser.add_argument("--epsilon", type=float, default=0.1)
    parser.add_argument("--time-step", type=float, default=0.04, help="s")
    parser.add_argument("--tolerance", type=float, default=0.1)
    args, options = parser.parse_known_args()
    program = os.path.abspath(args.program)
    errors = []
    for refine in (1, 2):
        directory = os.path.join(args.directory, f"mesh{refine}")
        shutil.rmtree(directory, ignore_errors=True)
        os.makedirs(directory)
        plane_atrium_energy.write_mesh(
            os.path.join(directory, "channel.mesh"), 16 * refine, 8 * refine)
        for name, pressure in (("inlet.dat", args.drop), ("outlet.dat", 0.0)):
            with open(os.path.join(directory, name), "w", encoding="ascii") as wave:
                wave.write(f"0 {pressure}\n{plane_atrium_energy.PERIOD} {pressure}\n")
        log = os.path.join(directory, "run.log")
        with open(log, "w", encoding="utf-8") as output:
            code = subprocess.run(
                [program, "-la2d_mesh", "channel.mesh", "-la2d_mesh_scale", str(WIDTH),
                 "-la2d_pv", "inlet.dat", "-la2d_mv", "outlet.dat",
                 "-la2d_dt", str(args.time_step), "-la2d_flow_cycles", "1",
                 "-la2d_species_cycles", "0", "-la2d_output_every", "0",
                 "-la2d_inlet_impedance", "0", "-la2d_lambda", str(args.relaxation),
                 *options],
                cwd=directory, stdin=subprocess.DEVNULL, stdout=output,
                stderr=subprocess.STDOUT, check=False).returncode
        if code != 0:
            sys.exit(f"the solver stopped with code {code}: see {log}")
        error, outlet = get_errors(directory, args.drop,
                                   args.exact_lambda or args.relaxation, args.epsilon)
        errors.append(error)
        print(f"{16 * refine} x {8 * refine} cells: error of the stress {error:.4f}, "
              f"stress of the outlet over that of the wall {outlet:.3f}")
    # Not a number fails.
    if not (errors[1] <= errors[0] and errors[1] <= args.tolerance
            and outlet <= OUTLET_LIMIT):
        print(f"THE STRESS IS WRONG: the limits are {args.tolerance} and {OUTLET_LIMIT}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
