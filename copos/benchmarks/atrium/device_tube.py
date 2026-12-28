#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Compares a device flow program of the atrium with the exact flows of a round tube.

  device_tube.py PROGRAM DIRECTORY CASE [--rings N N] [key=value ...]

The veins are one end of the tube and the mitral plane the other, with a prescribed
pressure at both. The flow is parallel, and the exact axial velocity w(r, t) solves

  rho dw/dt = G + (1/r) d(r tau)/dr,   w(R) = 0,

with G the pressure drop per unit length and tau the shear stress of the fluid. Cases:

- newtonian: steady, w = G (R^2 - r^2)/(4 mu).
- carreau_yasuda: steady. The shear rate g of a radius solves eta(g) g = G r/2, by
  bisection, and w is its integral from the wall.
- owens: the same for the blood VE, whose steady viscosity is that of CY. The polymer
  has the stress of Hookean dumbbells with the relaxation time lambda(g) =
  (eta(g) - eta_plasma)/G_e, where G_e is the elastic modulus: tau_rz =
  -(eta - eta_plasma) g and tau_zz = 2 (eta - eta_plasma) lambda g^2. TVE has the same
  steady flow: --rings 5 10 fluid=TVE n_init=3 steps=50 period=7.5.
- oldroyd: the same with eta0 = eta_inf. The relaxation time is then the constant
  lambda_h, and the fluid is that of Oldroyd-B. One hundredth of its viscosity is in the
  solvent, so it is close to a Maxwell fluid. The Weissenberg number of the wall is 1.
- womersley, womersley_bdf2: a Newtonian fluid from rest with G = A sin(2 pi t/T), for
  one period, with a program of first and of second order in time. The velocity is a
  series of J_0(j_k r/R), with j_k the zeros of J_0, and each term solves its equation
  exactly for a G that is linear in each step. After the start-up it is the solution of
  J. R. Womersley, J. Physiol. 127, 553-563 (1955).
- oldroyd_womersley: the same for an Oldroyd-B fluid with a tenth of its viscosity in the
  solvent. Each term is a system for the velocity and the stress of the polymer. After
  the start-up it is the solution of Womersley with the complex viscosity
  eta_s + eta_p/(1 + i w lambda).

The errors are those of the vertices in the central half of the tube, in the norm of the
nodal values over that of the exact solution; the stresses leave out the wall, whose mean
shear is apart. The ends have another condition: p + rho w^2/2 - tau_zz is uniform over the
section and the shear stress of the polymer is zero, so the flow is not parallel there. The
steady cases have a small density, which removes the effect of the inertia: their exact
solution does not depend on it. That of the polymer remains in the elastic fluids. Their G
is thus the slope of the pressure of the program in the central half, and the imposed one
in the others. In oldroyd the first one is 1.4 % larger with five rings, and 0.5 % in a tube
twice as long.

The wall shear stress of these three steady cases is that of wall_shear=balance, the
momentum of the cells at the wall. With wall_shear=gradient, the default of the program, it
is low by about h/(2 R), 11 % with five rings, and the test fails. AtriumThrombosis has the
same option; it averages the stress when it records its last cycle: cycle_out=<file>
species=0 replay_every=1. With wall=membrane order=1 and a stiff wall_support its mesh moves too.

The mesh has rings of triangles in the section, and its inner vertices are moved at random
by up to a fifth of a cell. Without that they are in rows along the flow, and the error of
the velocity of Poiseuille at them is less than half.

The second mesh has more rings and the pulsatile cases have a time step that falls with
the size of the cells. Each error must be below its limit on the second mesh and fall with
an order above the limit. The controls compare the same runs with the exact flow of
another fluid, which must be over the limit of the error.
"""

import argparse
import dataclasses
import glob
import os
import shutil
import sys
import typing

import h5py
import numpy as np

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                             "solvers", "atrium", "gpu"))
import test_flow  # noqa: E402

MILLIMETRE = 1e-3
RADIUS, LENGTH = 2.5, 20.0  # mm
MOVED = 0.2  # largest random displacement of a vertex over the size of a cell
RINGS = (3, 5)
VISCOSITY = 0.0049  # Pa s
DENSITY = 1060.0    # kg/m^3, of the pulsatile cases
STEADY_DENSITY = 1.0
# The option blood=legacy: Carreau-Yasuda and the constants of Owens.
ETA_0, CY_TIME, CY_INDEX, CY_POWER = 0.0720, 6.1529, 0.2081, 1.4173
ETA_PLASMA, LAMBDA_H = 1.2e-3, 0.005
MODES = 60  # terms of the series


# --- Exact solutions ----------------------------------------------------------------------

@dataclasses.dataclass
class Fluid:
    """Viscosity of Carreau-Yasuda, and for an elastic fluid its solvent and modulus."""
    eta_0: float = VISCOSITY
    eta_inf: float = VISCOSITY
    index: float = CY_INDEX
    solvent: float = 0.0
    modulus: float = 0.0

    def get_viscosity(self, shear):
        """The steady viscosity at a shear rate."""
        return self.eta_inf + (self.eta_0 - self.eta_inf) * (
            1 + (CY_TIME * shear)**CY_POWER)**((self.index - 1) / CY_POWER)

    def get_polymer_stress(self, shear):
        """The shear and the axial normal stress of the polymer, for a positive rate."""
        stress = (self.get_viscosity(shear) - self.solvent) * shear
        return stress, 2 * stress**2 / self.modulus


def oldroyd(solvent, relaxation):
    """The Oldroyd-B fluid with a fraction of the viscosity in the solvent."""
    return Fluid(solvent=solvent * VISCOSITY,
                 modulus=(1 - solvent) * VISCOSITY / relaxation)


def get_steady_flow(fluid, gradient, r, radius):
    """The velocity and the shear rate at the radii r."""
    grid = np.linspace(0, radius, 2001)
    stress = gradient * grid / 2
    low, high = np.zeros_like(grid), stress / fluid.eta_inf
    for _ in range(60):
        middle = 0.5 * (low + high)
        below = fluid.get_viscosity(middle) * middle < stress
        low, high = np.where(below, middle, low), np.where(below, high, middle)
    pieces = 0.5 * (low[1:] + low[:-1]) * np.diff(grid)
    speed = np.append(np.cumsum(pieces[::-1])[::-1], 0)
    return np.interp(r, grid, speed), np.interp(r, grid, low)


def get_bessel(order, x):
    """J_n of a real argument, by its integral over an angle."""
    angle = 2 * np.pi * np.arange(512) / 512
    return np.mean(np.cos(order * angle - np.sin(angle) * np.asarray(x)[..., None]), -1)


def get_transient_flow(fluid, gradient, step, r, radius):
    """The velocity from rest at the end of every step (rows) and at the radii r.

    gradient has the values at the ends of the steps, and first the initial one.
    """
    if fluid.modulus > 0:
        solvent, polymer = fluid.solvent, fluid.eta_0 - fluid.solvent
        relaxation = polymer / fluid.modulus
    else:
        solvent, polymer, relaxation = fluid.eta_0, 0.0, 1.0
    zeros = np.pi * (np.arange(1, MODES + 1) - 0.25)
    for _ in range(8):
        zeros += get_bessel(0, zeros) / get_bessel(1, zeros)
    # The velocity and the force of the polymer in each term: y' = M y + b G.
    decay = (zeros / radius)**2
    matrix = np.empty((MODES, 2, 2))
    matrix[:, 0, 0], matrix[:, 0, 1] = -solvent * decay / DENSITY, -1 / DENSITY
    matrix[:, 1, 0], matrix[:, 1, 1] = polymer * decay / relaxation, -1 / relaxation
    source = np.zeros((MODES, 2, 1))
    source[:, 0, 0] = 2 / (zeros * get_bessel(1, zeros)) / DENSITY
    values, vectors = np.linalg.eig(matrix)
    advance = np.real(vectors * np.exp(values * step)[:, None, :] @ np.linalg.inv(vectors))
    # For G linear in time a particular solution is -(M^-1 b) G - (M^-2 b) G'.
    first = np.linalg.solve(matrix, source)
    second = np.linalg.solve(matrix, first)
    state, states = np.zeros((MODES, 2, 1)), []
    for old, new in zip(gradient[:-1], gradient[1:]):
        slope = second * (new - old) / step
        state = advance @ (state + first * old + slope) - first * new - slope
        states.append(state[:, 0, 0])
    grid = np.linspace(0, 1, 401)
    shapes = get_bessel(0, np.outer(zeros, grid))
    return np.array(states) @ np.array([np.interp(r / radius, grid, x) for x in shapes])


# --- Tube and runs ------------------------------------------------------------------------

def make_tube(rings, radius, length, labels):
    """The mesh of a tube along z. The cells are twice as long as they are wide.

    The labels are those of the face z = 0, of the wall and of the face z = length. It
    gives the vertices, the cells and the faces of test_flow.write_mesh.
    """
    first, side_wall, last = labels
    layers = round(length / radius * rings / 2)

    def number(ring, k):
        """Vertex k of a ring of 6 ring vertices; the ring 0 is the centre."""
        return 1 + 3 * ring * (ring - 1) + k % (6 * ring) if ring else 0

    section = [(0.0, 0.0)] + [
        (radius * ring / rings * np.cos(np.pi * k / (3 * ring)),
         radius * ring / rings * np.sin(np.pi * k / (3 * ring)))
        for ring in range(1, rings + 1) for k in range(6 * ring)]
    triangles = []
    for ring in range(1, rings + 1):
        for side in range(6):
            for k in range(ring):
                inner, outer = side * (ring - 1) + k, side * ring + k
                triangles.append(
                    (number(ring - 1, inner), number(ring, outer), number(ring, outer + 1)))
                if k < ring - 1:
                    triangles.append((number(ring - 1, inner), number(ring, outer + 1),
                                      number(ring - 1, inner + 1)))
    edges = [(number(rings, k), number(rings, k + 1)) for k in range(6 * rings)]

    size, wall = len(section), number(rings, 0)
    vertices = np.array([(x, y, length * layer / layers)
                         for layer in range(layers + 1) for x, y in section])
    move = np.random.default_rng(1).uniform(-1, 1, vertices.shape) * MOVED * radius / rings
    move[np.arange(len(vertices)) % size >= wall] = 0
    move[:size, 2] = move[-size:, 2] = 0
    vertices += move

    cells, faces = [], []
    for layer in range(layers):
        bottom = 1 + layer * size
        for triangle in triangles:
            a, b, c = (bottom + v for v in sorted(triangle))
            cells += [(a, b, c, c + size), (a, b, b + size, c + size),
                      (a, a + size, b + size, c + size)]
        for edge in edges:
            a, b = (bottom + v for v in sorted(edge))
            faces += [(a, b, b + size, side_wall),
                      (a, a + size, b + size, side_wall)]
    for bottom, label in ((1, first), (1 + layers * size, last)):
        faces += [(*(bottom + v for v in triangle), label) for triangle in triangles]
    cells = np.array(cells)
    corners = vertices[cells - 1]
    inverted = np.linalg.det(corners[:, 1:] - corners[:, :1]) < 0
    cells[inverted] = cells[inverted][:, [0, 2, 1, 3]]
    return vertices, cells, faces


def write_tube(path, rings):
    """Writes the mesh of the tube for a program of the atrium."""
    vertices, cells, faces = make_tube(
        rings, RADIUS, LENGTH, (test_flow.VEIN, test_flow.WALL, test_flow.MITRAL))
    test_flow.write_mesh(path, vertices.tolist(), cells.tolist(), faces)


class Run:
    """The output of a run: its table, and its fields at the central vertices."""

    def __init__(self, program, directory, rings, options):
        shutil.rmtree(directory, ignore_errors=True)
        os.makedirs(directory)
        self.directory = directory
        write_tube(os.path.join(directory, "tube.mesh"), rings)
        _, table = test_flow.execute(program, directory, [
            "tube.mesh", "output=run", "solver=schur", "lv=0", "ramp=0", "z_in=0",
            *(f"{key}={value}" for key, value in options.items())], "run")
        self.table = {name: np.array(column) for name, column in table.items()}
        with h5py.File(os.path.join(directory, "run.mesh.h5")) as file:
            x = file["Mesh/Geometry/Vertices"][:]
        r = np.hypot(x[:, 0], x[:, 1])
        self.radius, length = r.max(), x[:, 2].max()
        self.centre = np.abs(x[:, 2] / length - 0.5) < 0.25
        self.r, self.z = r[self.centre], x[self.centre, 2]
        self.normal = x[self.centre, :2] / np.maximum(self.r, 1e-300)[:, None]
        self.wall = self.r > self.radius * (1 - 1e-6)
        self.imposed = self.table["pVenous"] / length

    def read(self, field):
        """A field at the central vertices after every step written; empty without it."""
        steps = []
        names = os.path.join(self.directory, f"run.{field}.0*.h5")
        for name in sorted(glob.glob(names))[1:]:  # the first one is the initial state
            with h5py.File(name) as file:
                data = file["GridFunction/Values/Data"][:]
            steps.append(data.reshape(len(self.centre), -1)[self.centre])
        return np.array(steps)

    def get_gradient(self, fluid):
        """The pressure drop per unit length of every step written."""
        if fluid.modulus > 0:
            return -np.polyfit(self.z, self.read("pressure")[..., 0].T, 1)[0]
        return self.imposed


# --- Cases --------------------------------------------------------------------------------

def get_distance(value, exact):
    """The norm of the difference over that of the exact solution."""
    return np.linalg.norm(value - exact) / np.linalg.norm(exact)


def compare_steady(run, fluid):
    """The error of each quantity in the last step."""
    gradient = run.get_gradient(fluid)[-1]
    speed, shear = get_steady_flow(fluid, gradient, run.r, run.radius)
    errors = {"velocity": get_distance(run.read("velocity")[-1, :, 2], speed)}
    wall = run.read("wall.tawss")  # AtriumRheology
    if not len(wall):
        wall = run.read("tawss")  # AtriumThrombosis with cycle_out; AtriumFlow has none
    if len(wall):
        exact = gradient * run.radius / 2
        errors["wall shear"] = abs(wall[-1, run.wall, 0].mean() / exact - 1)
    if fluid.modulus > 0:
        inner = ~run.wall
        shear_stress, normal_stress = fluid.get_polymer_stress(shear[inner])
        diagonal = run.read("polymer_stress_diagonal")[-1, inner]
        off_diagonal = run.read("polymer_stress_off_diagonal")[-1, inner]  # xy, xz, yz
        radial = np.sum(off_diagonal[:, 1:] * run.normal[inner], 1)
        errors["stress rz"] = get_distance(radial, -shear_stress)
        errors["stress zz"] = get_distance(diagonal[:, 2], normal_stress)
    else:
        middle = run.radius * (np.arange(2000) + 0.5) / 2000
        profile = get_steady_flow(fluid, gradient, middle, run.radius)[0]
        flow = 2 * np.pi * np.sum(middle * profile) * run.radius / 2000
        errors["flow rate"] = abs(run.table["qIn"][-1] / flow - 1)
    return errors


def compare_transient(run, fluid):
    """The error of the velocity over all the steps."""
    speed = get_transient_flow(fluid, np.append(0, run.get_gradient(fluid)),
                               run.table["t"][0], run.r, run.radius)
    return {"velocity": get_distance(run.read("velocity")[..., 2], speed)}


@dataclasses.dataclass
class Case:
    """A flow: the options of the program, the exact solution and what to demand."""
    options: dict  # of the program; without steps they grow with the rings
    fluid: Fluid
    limits: dict    # largest error of a quantity on the second mesh, and smallest order
    controls: dict  # another fluid, and the quantity that must be over its limit
    steps_per_ring: int = 0
    compare: typing.Callable = compare_steady


def steady(gradient, period, steps, **options):
    """Options of two cycles under a constant pressure drop in Pa/m."""
    return {"p_in": gradient * LENGTH * MILLIMETRE, "p_in_amplitude": 0,
            "rho": STEADY_DENSITY, "cycles": 2, "period": period, "steps": steps,
            "output_every": 1000, **options}


def pulsatile(**options):
    """Options of one period of 1.5 s with an amplitude of 1 Pa/m."""
    return {"p_in": 0, "p_in_amplitude": LENGTH * MILLIMETRE, "rho": DENSITY,
            "cycles": 1, "period": 1.5, "output_every": 1, **options}


def elastic(fluid):
    """Options of an Oldroyd-B fluid."""
    return {"fluid": "VE", "eta0": VISCOSITY, "eta_inf": VISCOSITY,
            "eta_plasma": fluid.solvent,
            "lambda_h": (VISCOSITY - fluid.solvent) / fluid.modulus}


BLOOD = Fluid(eta_0=ETA_0)
VE = Fluid(eta_0=ETA_0, solvent=ETA_PLASMA, modulus=(VISCOSITY - ETA_PLASMA) / LAMBDA_H)
MAXWELL, OLDROYD = oldroyd(0.01, 0.1), oldroyd(0.1, 0.3)
THICKER = {"viscosity 10 % larger": (Fluid(1.1 * VISCOSITY, 1.1 * VISCOSITY), "velocity")}

CASES = {
    "newtonian": Case(
        steady(1, 10, 5), Fluid(),
        {"velocity": (5e-3, 1.4), "flow rate": (0.02, 1.5), "wall shear": (0.12, 0.8)},
        THICKER),
    "carreau_yasuda": Case(
        steady(100, 5, 10, fluid="CY", wall_shear="balance"), BLOOD,
        {"velocity": (0.015, 1.5), "flow rate": (0.01, 1.5), "wall shear": (0.01, 1.5)},
        {"Newtonian fluid": (Fluid(), "velocity"),
         "exponent 10 % larger": (Fluid(eta_0=ETA_0, index=1.1 * CY_INDEX), "velocity")}),
    "owens": Case(
        steady(100, 1.5, 15, fluid="VE", wall_shear="balance"), VE,
        {"velocity": (0.02, 1.5), "wall shear": (0.01, 1.5), "stress rz": (0.06, 0.8),
         "stress zz": (0.12, 0.8)},
        {"relaxation time 50 % larger": (
            dataclasses.replace(VE, modulus=VE.modulus / 1.5), "stress zz")}),
    "oldroyd": Case(
        steady(39.2, 0.6, 30, wall_shear="balance", **elastic(MAXWELL)), MAXWELL,
        {"velocity": (0.01, 1.0), "wall shear": (0.01, 1.5), "stress rz": (0.05, 0.8),
         "stress zz": (0.08, 0.8)},
        {"relaxation time 50 % larger": (oldroyd(0.01, 0.15), "stress zz")}),
    "womersley": Case(
        pulsatile(), Fluid(), {"velocity": (0.06, 0.8)},
        {"viscosity 50 % larger": (Fluid(1.5 * VISCOSITY, 1.5 * VISCOSITY), "velocity")},
        7, compare_transient),
    "womersley_bdf2": Case(
        pulsatile(fluid="N"), Fluid(), {"velocity": (0.01, 1.4)}, THICKER,
        7, compare_transient),
    "oldroyd_womersley": Case(
        pulsatile(**elastic(OLDROYD)), OLDROYD, {"velocity": (0.12, 0.8)},
        {"Newtonian fluid": (Fluid(), "velocity"),
         "relaxation time 50 % larger": (oldroyd(0.1, 0.45), "velocity")},
        14, compare_transient)}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--rings", type=int, nargs=2, default=RINGS)
    args, extra = parser.parse_known_args()
    case = CASES[args.case]
    errors = []
    for rings in args.rings:
        options = {"steps": rings * case.steps_per_ring, **case.options,
                   **dict(option.split("=", 1) for option in extra)}
        run = Run(args.program, os.path.join(args.directory, f"rings{rings}"), rings,
                  options)
        errors.append(case.compare(run, case.fluid))

    failures = 0
    for name, (coarse, fine) in ((name, [e[name] for e in errors]) for name in errors[0]):
        largest, smallest = case.limits[name]
        order = np.log(coarse / fine) / np.log(args.rings[1] / args.rings[0])
        passes = fine <= largest and order >= smallest  # not a number fails
        failures += not passes
        print(f"{'ok  ' if passes else 'FAIL'} {name}: errors {coarse:.4f} and {fine:.4f}, "
              f"limit {largest:g}; order {order:.2f}, limit {smallest:g}")
    for name, (fluid, quantity) in case.controls.items():
        error, limit = case.compare(run, fluid)[quantity], case.limits[quantity][0]
        failures += not error > limit
        print(f"{'ok  ' if error > limit else 'FAIL'} control, {name}: error of the "
              f"{quantity} {error:.4f}, above {limit:g}")
    return failures


if __name__ == "__main__":
    sys.exit(main())
