#!/usr/bin/env python3
"""Compares the plane solver of the arteries with the exact pulsatile flow of a channel.

  plane_womersley.py PROGRAM DIRECTORY [--deborah DE] [--exact-deborah DE]
                     [option of the program ...]

It is the test of axisymmetric_womersley.py in a channel, for an Oldroyd-B fluid with half
of its viscosity in the polymer and a relaxation time of DE periods. In a developed flow
the upper-convected terms leave the shear stress on the linear equation of Maxwell, so a
mode of the flow rate is that of a Newtonian fluid with the complex viscosity
eta_s + eta_p/(1 + i omega lambda). The program runs with BDF2, unless an option asks for
another order.
"""

import sys

import numpy as np

import axisymmetric_womersley as womersley


def get_velocity(y, phase, deborah):
    """The exact axial velocity at a height over D/2 and at the phase omega t."""
    viscosity = 0.5 + 0.5 / (1 + 2j * np.pi * deborah)  # over that of a steady flow
    k = womersley.WOMERSLEY * np.sqrt(1j / viscosity)
    mode = (1 - np.cosh(k * y) / np.cosh(k)) / (1 - np.tanh(k) / k)
    mean = womersley.REYNOLDS * womersley.VISCOSITY / (
        womersley.DENSITY * womersley.DIAMETER)
    return mean * (1.5 * (1 - y**2)
                   + womersley.AMPLITUDE * np.imag(mode * np.exp(1j * phase)))


def main():
    args, options = womersley.read_arguments(__doc__, 0.3)
    return womersley.compare(args, options, (
        get_velocity, womersley.get_oldroyd_fluid(args.deborah), 9, 16, True, 0.2, 0.05))


if __name__ == "__main__":
    sys.exit(main())
