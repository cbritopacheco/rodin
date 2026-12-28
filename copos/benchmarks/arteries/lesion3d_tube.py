#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Compares ArterialLesion3D with the exact flows of an Oldroyd-B fluid in a round tube.

  lesion3d_tube.py PROGRAM DIRECTORY CASE [--weissenberg WI] [--rings N ...]
                   [--steps N ...] [--cycles N] [--length L] [--processes N]
                   [option of the program ...]

The polymer has half of the viscosity, and WI = lambda U/D with the mean velocity U: the
Weissenberg number of the wall, lambda times its mean shear rate, is 8 WI. Cases:

- steady: from rest to Poiseuille, with a constant flow rate and a Reynolds number of
  0.8 WI. At the shear rate g the polymer has the shear stress eta_p g and the normal
  stress 2 eta_p lambda g^2. The run lasts forty relaxation times, half of them to open
  the inlet, in steps of two, and its last step is compared.
- pulsatile: the flow rate is 1 + sin(omega t)/2, with a Womersley number of 3, a Reynolds
  number of 19 and a relaxation time of 0.3 WI periods. The velocity is that of Womersley
  with the complex viscosity eta_s + eta_p/(1 + i omega lambda), and the square of the
  shear rate drives the normal stress. The run starts from the exact flow at t = 0, so it
  does not wait for the periodic one. It starts without pressure, and the comparison
  leaves out the half cycle that this error takes to fade.

The exact solution is that of womersley_ob.py, and compare_womersley.py integrates the
differences over the cells. The inlet has the exact velocity and the exact conformation.
The outlet does not: the program imposes there the traction -p n of the whole stress,
which that flow does not have. The comparison takes only the tube between 1/2 and 3/2
diameters, one diameter away from the outlet.

Every error is over the norm of the exact quantity in that part of the tube and in the
times compared. Each run has a number of rings of cells in the section and of steps in a
cycle, and the order between two runs is in the size of the cells or, with the same mesh,
in the time step. In the second case the script also prints the difference between
consecutive runs, which has no error of the mesh; its order is that of the scheme in time.

Without --rings and --steps the runs are those of the case and the errors have limits. The
controls compare the last run with the flow of another fluid: one with a relaxation time
50 % larger, and the Newtonian one of the same viscosity. Each one must be over the limit
of its quantity.
"""

import argparse
import dataclasses
import os
import sys

import numpy as np

import pipe

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path += [os.path.join(HERE, "..", "atrium"),
             os.path.join(HERE, "..", "..", "solvers", "arteries", "cpu",
                          "ArterialLesion3D_viscous_logarithmic_implicit", "verification")]
import compare_womersley  # noqa: E402
import device_tube  # noqa: E402
from womersley_ob import WomersleyOB  # noqa: E402

DIAMETER, DENSITY, VISCOSITY = 4e-3, 1060.0, 3.59e-3
LENGTH, PART = 2.5, (0.5, 1.5)  # of the tube and of the comparison, in diameters
INLET, WALL, OUTLET = 1, 3, 2
QUANTITIES = ("velocity", "shear stress", "normal stress", "pressure drop")


@dataclasses.dataclass
class Case:
    """A flow, and what to demand from it without options."""
    amplitude: float  # of the flow rate
    deborah: float    # relaxation time over the period, for WI = 1
    womersley: float
    cycles: int
    first: float      # cycles left out of the comparison
    options: list
    runs: list        # rings and steps per cycle
    limits: dict      # largest error of the last run, and smallest order
    controls: dict    # relaxation time over that of the fluid, and the quantity


# The program halves the step after a slow Newton iteration too. Here it must not: the
# order needs steps of one size, and only a step that fails may change it.
NEVER = "100"
NEWTONIAN = 1e-9  # with no relaxation time the polymer adds its viscosity to the solvent
CASES = {
    "steady": Case(
        0.0, 0.05, 0.25, 2, 1.95, ["-al_ramp_cycles", "1", "-al_time_order", "1"],
        [(2, 10), (3, 10)],
        {"velocity": (0.08, 1.4), "shear stress": (0.08, 1.4),
         "normal stress": (0.09, 1.0), "pressure drop": (0.04, 1.0)},
        {"relaxation time 50 % larger": (1.5, "normal stress"),
         "Newtonian fluid": (NEWTONIAN, "normal stress")}),
    "pulsatile": Case(
        0.5, 0.3, 3.0, 1, 0.5,
        ["-al_ramp_cycles", "0", "-al_start_developed", "1", "-al_time_order", "2"],
        [(2, 16), (3, 16)],
        {"velocity": (0.12, 1.4), "shear stress": (0.10, 1.4),
         "normal stress": (0.06, 1.0), "pressure drop": (0.04, 0.5)},
        {"relaxation time 50 % larger": (1.5, "normal stress"),
         "Newtonian fluid": (NEWTONIAN, "shear stress")}),
}


def write_tube(path, rings, length):
    """The tube of device_tube.py, with its axis along x."""
    vertices, cells, faces = device_tube.make_tube(
        rings, 0.5, length, (INLET, WALL, OUTLET))
    device_tube.test_flow.write_mesh(
        path, vertices[:, [2, 0, 1]].tolist(), cells.tolist(), faces)


class Run:
    """The output of a run in the part of the tube that is compared."""

    def __init__(self, args, case, rings, steps, options):
        self.rings, self.steps, self.case = rings, steps, case
        self.directory = os.path.abspath(
            os.path.join(args.directory, f"rings{rings}_steps{steps}"))
        # A steady flow has no period: its cycle is a number of relaxation times. The
        # others have the same flow rate and the same period at any WI.
        deborah = case.deborah * (args.weissenberg if case.amplitude else 1.0)
        passed = args.weissenberg / deborah  # diameters that the fluid moves in a cycle
        reynolds = passed * 4 * case.womersley**2 / (2 * np.pi)
        cycles = args.cycles or case.cycles
        self.first = cycles - case.cycles + case.first
        half = str(VISCOSITY / 2)
        launcher = ["mpiexec", "-n", str(args.processes)] if args.processes > 1 else []

        def write(path):
            write_tube(path, rings, args.length)

        pipe.run_on(args.program, self.directory, write, [
            "-al_xdmf", "case", "-al_csv", "case.csv", "-al_output_every", "1",
            "-al_ptt_epsilon", "0", "-al_eta_s", half, "-al_eta_p", half,
            "-al_diameter", str(DIAMETER), "-al_rho", str(DENSITY),
            "-al_re", repr(reynolds), "-al_wo", str(case.womersley),
            "-al_amplitude", str(case.amplitude), "-al_de", repr(deborah),
            "-al_inlet_pulsatile_conformation", "1", "-al_residence_time", "0",
            "-al_cycles", str(cycles), "-al_steps_per_cycle", str(steps),
            "-al_conformation_its", "12", "-al_psi_order", "2",
            "-al_newton_hard", NEVER, *case.options, *options],
            launcher)
        # The scales that were asked for, not those that the program says it has: a
        # program that reads its options wrong must not move the exact flow with it.
        self.velocity = reynolds * VISCOSITY / (DENSITY * DIAMETER)
        self.omega = 4 * case.womersley**2 * VISCOSITY / (DENSITY * DIAMETER**2)
        self.period = 2 * np.pi / self.omega
        self.relaxation = deborah * self.period
        self.meshes = [
            compare_womersley.RankMesh(self.directory, rank, DIAMETER, *PART)
            for rank in compare_womersley.ranks(self.directory)]
        times = compare_womersley.output_times(self.directory)
        # The output has the times with six digits: a quarter of a step is far from them.
        first = (self.first + 0.25 / steps) * self.period
        self.times = [(step, time) for step, time in times if time > first]
        self.rejected = sum(time > 0 for _, time in times) != cycles * steps

    def get_exact(self, stretch=1.0):
        """The exact flow of a fluid with a relaxation time so many times larger."""
        return WomersleyOB(
            DIAMETER / 2, DENSITY, VISCOSITY / 2, VISCOSITY / 2,
            stretch * self.relaxation, self.omega, self.velocity, self.case.amplitude)

    def get_fields(self, step):
        """The fields of the run at the points of the quadrature.

        They are the velocity, the shear stress of the plane of the axis and the normal
        stress of the polymer, and the pressure drop per unit length.
        """
        parts, points, pressure = [], [], []
        for rank, mesh in enumerate(self.meshes):
            velocity, stress = compare_womersley.fields(self.directory, rank, step, False)
            stress = mesh.interp(stress)
            shear = np.sum(stress[:, 0, 1:] * mesh.Y[:, 1:], 1) / mesh.r
            parts.append((mesh.interp(velocity), shear, stress[:, 0, 0]))
            nodes = np.unique(mesh.cells)
            points.append(mesh.X[nodes])
            nodal = compare_womersley.read(self.directory, "pressure", rank, step)
            pressure.append(nodal.reshape(-1)[nodes])
        # A vertex between two processes is in the output of both.
        points, kept = np.unique(np.concatenate(points), axis=0, return_index=True)
        slope = np.polyfit(points[:, 0], np.concatenate(pressure)[kept], 1)[0]
        return (*(np.concatenate(field) for field in zip(*parts)), -slope)

    def get_exact_fields(self, flow, time):
        """The same of an exact flow."""
        r = np.minimum(np.concatenate([mesh.r for mesh in self.meshes]), flow.R)
        velocity = np.zeros((len(r), 3))
        velocity[:, 0] = flow.u(r, time)
        return (velocity, flow.sigma_xr(r, time), flow.sigma_xx(r, time),
                flow.pressure_gradient(time))

    def get_distances(self, others, sizes):
        """The distance of each quantity to others(step, time) over the norm of sizes."""
        volume = np.concatenate([mesh.dV for mesh in self.meshes])

        def square(field):
            if np.ndim(field) == 0:
                return field**2
            return np.sum(volume * np.sum(field.reshape(len(volume), -1)**2, 1))

        error, size = np.zeros(4), np.zeros(4)
        for step, time in self.times:
            other = others(step, time)
            error += [square(a - b) for a, b in zip(self.get_fields(step), other)]
            size += [square(a) for a in sizes(step, time)]
        return dict(zip(QUANTITIES, np.sqrt(error / size)))

    def get_errors(self, stretch=1.0):
        """The errors, or the distances to the flow of another relaxation time."""
        exact, other = self.get_exact(), self.get_exact(stretch)
        return self.get_distances(
            lambda _, time: self.get_exact_fields(other, time),
            lambda _, time: self.get_exact_fields(exact, time))

    def get_change(self, finer):
        """The difference with a run on the same mesh and with a shorter step."""
        exact = self.get_exact()

        def read(_, time):
            step = min(finer.times, key=lambda other: abs(other[1] - time))[0]
            return finer.get_fields(step)

        return self.get_distances(read, lambda _, time: self.get_exact_fields(exact, time))


def print_row(name, values, last=None, ratio=1.0):
    """The value of each quantity and, after a last run, its order."""
    cells = []
    for quantity in QUANTITIES:
        order = np.log(last[quantity] / values[quantity]) / np.log(ratio) if last else None
        cells.append(f"{values[quantity]:8.4f} ({order:5.2f})" if last else
                     f"{values[quantity]:8.4f}" + 8 * " ")
    print(f"{name:26}" + "".join(cells), flush=True)


def get_ratio(coarse, fine):
    """The ratio of the sizes of the cells, or of the time steps on the same mesh."""
    if fine.rings != coarse.rings:
        return fine.rings / coarse.rings
    return fine.steps / coarse.steps


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--weissenberg", type=float, default=1.0)
    parser.add_argument("--rings", type=int, nargs="+")
    parser.add_argument("--steps", type=int, nargs="+")
    parser.add_argument("--cycles", type=int, help="the last ones are compared")
    parser.add_argument("--length", type=float, default=LENGTH, help="in diameters")
    parser.add_argument("--processes", type=int, default=1)
    args, options = parser.parse_known_args()
    case = CASES[args.case]
    is_study = bool(args.rings or args.steps)
    rings = args.rings or [case.runs[-1][0]]
    steps = args.steps or [case.runs[-1][1]]
    size = max(len(rings), len(steps))
    if not {len(rings), len(steps)} <= {1, size}:
        parser.error("--rings and --steps take one value or as many as the other")
    runs = case.runs if not is_study else list(
        zip(rings * (size // len(rings)), steps * (size // len(steps))))

    print(" " * 26 + "".join(f"{name:16}" for name in QUANTITIES))
    done, errors, last_change = [], [], None
    for of_section, of_cycle in runs:
        run = Run(args, case, of_section, of_cycle, options)
        done.append(run)
        if run.rejected:
            print("Newton failed in some step of the next run: its steps are not equal")
        errors.append(run.get_errors())
        name = f"{of_section} rings, {of_cycle} steps"
        if len(done) == 1:
            print_row(name, errors[-1])
            continue
        ratio = get_ratio(*done[-2:])
        print_row(name, errors[-1], errors[-2], ratio)
        if done[-2].rings != run.rings:
            last_change = None
            continue
        change = done[-2].get_change(run)
        print_row("  change", change, last_change, ratio)
        last_change = change

    failures = 0
    if not is_study:
        for name, (largest, smallest) in case.limits.items():
            order = np.log(errors[-2][name] / errors[-1][name]) / np.log(ratio)
            passes = errors[-1][name] <= largest and order >= smallest
            failures += not passes
            print(f"{'ok  ' if passes else 'FAIL'} {name}: error below {largest:g} and "
                  f"order above {smallest:g}")
    for name, (stretch, quantity) in case.controls.items():
        error, limit = done[-1].get_errors(stretch)[quantity], case.limits[quantity][0]
        failures += not error > limit
        print(f"{'ok  ' if error > limit else 'FAIL'} control, {name}: error of the "
              f"{quantity} {error:.4f}, above {limit:g}")
    return failures


if __name__ == "__main__":
    sys.exit(main())
