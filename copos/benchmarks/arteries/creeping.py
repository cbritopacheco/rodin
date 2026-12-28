"""Runs the plane solver of the arteries with a creeping flow of an Oldroyd-B fluid.

The channel has a width D = 1, and so are the density and the viscosity eta_s + eta_p.
The mean velocity U is then the Reynolds number, which is small. Times are in D/U. The
polymer enters relaxed, and the flow grows from rest in half a cycle.
"""

import os

import numpy as np

import pipe

REYNOLDS = 0.01
INLET, OUTLET, WALL, LESION = 1, 2, 3, 5  # labels of the solver


def write_mesh(name, vertices, cells, get_label):
    """Splits quadrilaterals, with diagonals that alternate.

    Each row of `cells` has four vertices and the parity of the cell. `get_label` gives
    the label of an edge of the boundary from its centre. The vertices that no cell uses
    are left out.
    """
    used, corners = np.unique(cells[:, :4], return_inverse=True)
    vertices, corners = vertices[used], corners.reshape(-1, 4)
    a, b, c, d = corners.T
    odd = cells[:, 4] % 2 == 1
    triangles = np.concatenate([
        np.where(odd, (a, b, d), (a, b, c)).T, np.where(odd, (b, c, d), (a, c, d)).T])

    edges = corners[:, [0, 1, 1, 2, 2, 3, 3, 0]].reshape(-1, 2)
    _, first, count = np.unique(
        np.sort(edges, axis=1), axis=0, return_index=True, return_counts=True)
    edges = edges[first[count == 1]]
    pipe.write_medit(
        name, [(*point, 0) for point in vertices.tolist()],
        [(*(edge + 1).tolist(), get_label(*vertices[edge].mean(axis=0)))
         for edge in edges],
        [(*triangle, 1) for triangle in (triangles + 1).tolist()])


def run(program, directory, mesh, solvent, relaxation, period, options):
    """Runs a fluid with a part of the viscosity in the solvent and a relaxation time.

    `mesh` has the arguments of write_mesh after the name. Returns the vertices, the
    triangles and the velocity, pressure and psi at the end of each cycle.
    """
    womersley = np.sqrt(0.5 * np.pi * REYNOLDS / period)
    pipe.run_on(program, directory, lambda name: write_mesh(name, *mesh), [
        "-al_diameter", "1", "-al_rho", "1", "-al_eta_s", repr(solvent),
        "-al_eta_p", repr(1 - solvent), "-al_ptt_epsilon", "0",
        "-al_re", repr(REYNOLDS), "-al_wo", repr(float(womersley)),
        "-al_wi", repr(relaxation), "-al_amplitude", "0", "-al_ramp_cycles", "0.5",
        "-al_output_every", "0", *options])
    points, triangles = pipe.read_mesh(directory)
    return (points[:, :2], triangles,
            *(pipe.read_field(directory, field)
              for field in ("velocity", "pressure", "logConformation")))


def count_stalled_steps(directory):
    """Steps whose Newton iterations clearly failed. The solver warns and goes on.

    It warns when the last increment is 100 times the tolerance or more.
    """
    with open(os.path.join(directory, "run.log"), encoding="utf-8") as log:
        return sum("iterations end with" in line for line in log)
