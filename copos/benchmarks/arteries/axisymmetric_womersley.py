#!/usr/bin/env python3
"""Compares the axisymmetric solver with the exact pulsatile flow of a pipe.

  axisymmetric_womersley.py PROGRAM DIRECTORY [--deborah DE] [--exact-deborah DE]
                            [option of the program ...]

The flow rate is 1 + A sin(omega t), and the exact velocity is the parabola of
Poiseuille and one mode of Womersley. The run starts from rest, and the error is that of
all the steps of the second cycle, in the norm of the nodal values. With BDF2 half the
time step divides it by more than two. It is not four, because the projections of the
last step leave an error of first order that vanishes with the mesh.

The fluid is Newtonian. Its control runs with BDF1 (option -al_time_order 1), whose last
error is more than twice as large.

With --deborah it is an Oldroyd-B fluid with half of its viscosity in the polymer, and DE
is its relaxation time over the period. The mode has then the complex viscosity of the
fluid. This run is slower, so its mesh is coarser. Its control compares it with another
exact solution, the Newtonian one: --exact-deborah 0.
"""

import argparse
import os
import sys

import numpy as np

import pipe

REYNOLDS, WOMERSLEY, AMPLITUDE = 20.0, 6.0, 0.9
DIAMETER, DENSITY, VISCOSITY = 4e-3, 1060.0, 3.45e-3
STEPS = 8  # of a cycle, in the first run
SMALLEST_RATIO = 2.0


def bessel(order, z):
    """J_n(z) of a complex argument, by its power series."""
    term = (z / 2) ** order  # the orders are 0 and 1, so 1/n! is 1
    total = term
    for k in range(1, 60):
        term = -term * (z / 2) ** 2 / (k * (k + order))
        total = total + term
    return total


def get_velocity(r, phase, deborah):
    """The exact axial velocity at a radius over R and at the phase omega t."""
    viscosity = 0.5 + 0.5 / (1 + 2j * np.pi * deborah)  # over that of a steady flow
    k = WOMERSLEY * np.sqrt(-1j / viscosity)
    mode = (1 - bessel(0, k * r) / bessel(0, k)) / (
        1 - 2 * bessel(1, k) / (k * bessel(0, k)))
    mean = REYNOLDS * VISCOSITY / (DENSITY * DIAMETER)
    return mean * (2 * (1 - r**2) + AMPLITUDE * np.imag(mode * np.exp(1j * phase)))


def get_error(directory, steps, exact_velocity, end=0.0):
    """The relative error of the second cycle, with a number of steps in a cycle.

    It leaves out the nodes nearer than a fraction of the length to the inlet or outlet.
    """
    z, r = pipe.read_mesh(directory)[0][:, :2].T
    inner = np.abs(z / z.max() - 0.5) <= 0.5 - end
    r = r[inner]
    velocity = pipe.read_field(directory, "velocity")[steps:, inner, 0]
    exact = np.array([exact_velocity(r / r.max(), 2 * np.pi * (i + 1) / steps)
                      for i in range(steps)])
    return np.linalg.norm(velocity - exact) / np.linalg.norm(exact)


def compare(args, options, vessel):
    """Runs a program with two time steps and compares it with the exact flow.

    vessel holds the profile get_velocity(r, phase, deborah), the options of the program,
    the cells along and across the vessel, whether it is a channel, the fraction of the
    length left out at each end, and the largest error with the shorter step.
    """
    get_exact, fluid, cells_z, cells_r, is_channel, end, largest_error = vessel
    exact = args.deborah if args.exact_deborah is None else args.exact_deborah
    errors = []
    for steps in (STEPS, 2 * STEPS):
        directory = os.path.join(args.directory, f"run{steps}")
        pipe.run(args.program, directory, [
            *fluid, "-al_time_order", "2", "-al_diameter", str(DIAMETER),
            "-al_rho", str(DENSITY), "-al_re", str(REYNOLDS), "-al_wo", str(WOMERSLEY),
            "-al_amplitude", str(AMPLITUDE), "-al_ramp_cycles", "0", "-al_cycles", "2",
            "-al_steps_per_cycle", str(steps), *options], cells_z, cells_r, is_channel)
        errors.append(get_error(
            directory, steps, lambda r, phase: get_exact(r, phase, exact), end))
        print(f"{steps} steps per cycle: error of the velocity {errors[-1]:.4f}")
    ratio = errors[0] / errors[1]
    print(f"half the time step divides the error by {ratio:.2f}")
    if not (ratio > SMALLEST_RATIO and errors[1] < largest_error):
        print(f"THE FLOW IS WRONG: the ratio must be above {SMALLEST_RATIO} and the last "
              f"error below {largest_error}")
        return 1
    return 0


def get_oldroyd_fluid(deborah):
    """The options of an Oldroyd-B fluid with half of its viscosity in the polymer."""
    half = str(VISCOSITY / 2)
    return ["-al_ptt_epsilon", "0", "-al_eta_s", half, "-al_eta_p", half,
            "-al_de", str(deborah)]


def read_arguments(description, deborah):
    """The arguments of the script and the options for the program."""
    parser = argparse.ArgumentParser(
        description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("--deborah", type=float, default=deborah)
    parser.add_argument("--exact-deborah", type=float, help="of the exact solution")
    return parser.parse_known_args()


def main():
    args, options = read_arguments(__doc__, 0.0)
    if args.deborah > 0:
        fluid = ["-al_fluid", "sptt", *get_oldroyd_fluid(args.deborah)]
        cells_z, cells_r, largest_error = 9, 8, 0.06
    else:
        fluid = ["-al_fluid", "cy", "-al_cy_eta_zero", str(VISCOSITY),
                 "-al_cy_eta_inf", str(VISCOSITY)]
        cells_z, cells_r, largest_error = 36, 32, 0.01
    return compare(
        args, options, (get_velocity, fluid, cells_z, cells_r, False, 0.0, largest_error))


if __name__ == "__main__":
    sys.exit(main())
