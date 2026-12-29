#!/usr/bin/env python3
"""Runs an explicit coronary FSI program on a tube and checks blood against wall.

  coronary_tube.py PROGRAM DIRECTORY {p2p1,p1p1} [--steps N] [--volume LIMIT]
                   [--gap LIMIT] [--start LIMIT] [--no-heart]
                   [option of the program ...]

The tube is the one of dev/fsi/coronary_tube.py. After some time steps

- the two meshes of the interface must stay together, at the ends too;
- the volume that the lumen gains must be the blood that enters. The two sides exchange
  data six times per step, because the Robin condition lets the blood slip through the
  wall until they agree. With more exchanges the limit of the error can be small;
- the pressure of the outlets must not jump up and down from one step to the next. The
  flow of the outlets is small, so their resistance is large;
- the heart touches the outer face at x > 0, y = 0. It must push the wall away while it
  fills with blood. --no-heart leaves this check out: where the ends of the tube are
  free, the flow moves the wall more than the heart does;
- with --start, the first time step must start from the equilibrium of the prestress. The
  blood is still at rest then, so the wall has the loads and the supports of the
  prestress, and the residual of its first solve is the one that the prestress left.
  The check compares it with the load of the first increment of the prestress.

A program that stops fails as well.
"""

import argparse
import csv
import glob
import os
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

TUBE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "../../../dev/fsi/coronary_tube.py")
MESHES = {"p2p1": ("FSIFluid.mesh", "FSISolid.mesh"),
          "p1p1": ("Stenosis80.mesh", "Prismatic80.mesh")}
JUMP = 0.5     # largest part of the changes of pressure that the next step undoes
APPROACH = 0   # largest motion of the wall towards the heart over that of the heart


def read(pattern, dataset):
    """Dataset of the only file with this name. A distributed one has the process in it."""
    name, = glob.glob(pattern)
    with h5py.File(name) as file:
        return file[dataset][()]


def get_fields(prefix, field):
    """Values of a field at the vertices, from the state at rest to the last step."""
    names = sorted(glob.glob(f"{prefix}.{field}.*.h5"))
    return np.array([read(name, "GridFunction/Values/Data") for name in names])


def get_twins(fluid, solid):
    """Pairs of vertices of the two meshes with the same position."""
    distance = np.linalg.norm(fluid[:, None] - solid[None], axis=2)
    pairs = np.argwhere(distance < 1e-9)
    return pairs[:, 0], pairs[:, 1]


def get_volume(vertices, cells):
    a, b, c, d = (vertices[cells[:, i]] for i in range(4))
    return np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))).sum() / 6


def get_start(log):
    """Residual of the wall at the start of the first time step over the one at the start
    of the prestress, which is the load of its first increment. The program must run with
    -snes_monitor."""
    first = re.compile(r"^\s*0 SNES Function norm (\S+)")
    load = start = None
    is_balanced = False
    with open(log, encoding="utf-8") as lines:
        for line in lines:
            is_balanced = is_balanced or "Wall in equilibrium" in line
            norm = first.match(line)
            if norm and load is None:
                load = float(norm.group(1))
            elif norm and is_balanced:
                start = float(norm.group(1))
                break
    if load is None or start is None:
        sys.exit(f"{log} does not have the residuals of the prestress and of a time step")
    return start / load


def check(directory, steps, volume_limit, gap_limit, has_heart, start_limit=None):
    """Prints the checks and returns the number of them that fail. The error of the volume
    is over the blood that enters and leaves, in norms."""
    table_name, = glob.glob(os.path.join(directory, "*.csv"))
    prefix = table_name[:-4]
    with open(table_name, encoding="utf-8") as table:
        rows = list(csv.DictReader(table))
    if len(rows) != steps:
        sys.exit(f"the program made {len(rows)} steps of {steps}")
    column = {name: np.array([float(row[name]) for row in rows]) for name in rows[0]}

    fluid = read(prefix + "fluid*.mesh.h5", "Mesh/Geometry/Vertices")
    solid = read(prefix + "solid*.mesh.h5", "Mesh/Geometry/Vertices")
    lumen = get_fields(prefix + "fluid", "ALEDisp")[-steps:]
    wall = get_fields(prefix + "solid", "Displacement")[-steps:]
    i, j = get_twins(fluid, solid)
    gap = np.linalg.norm(lumen[:, i] - wall[:, j], axis=2).max() / np.abs(wall).max()

    # XDMF writes the type of the cell before its four vertices.
    cells = read(prefix + "fluid*.mesh.h5", "Mesh/XDMF/Topology").reshape(-1, 5)[:, 1:]
    volume = np.array([get_volume(fluid + d, cells) for d in lumen])
    gain = np.diff(volume) / np.diff(column["t"])
    leaving = (column["q_in"] + column["q_out_total"])[1:]
    moved = np.abs(column["q_in"]) + np.abs(column["q_out_total"])
    error = np.linalg.norm(gain + leaving) / np.linalg.norm(moved[1:])

    # A pressure that goes up and down changes sign at each step. p_out is the one of the
    # outlet and p_c the one of the small vessels after it.
    pressure = np.array([column[name] for name in column
                         if name.startswith(("p_out_", "p_c_"))])
    change = np.diff(pressure, axis=1)
    back = -(change[:, 1:] * change[:, :-1]).sum(axis=1) / (change**2).sum(axis=1)

    # The faces of the contact are around this vertex.
    touched = np.array([solid[:, 0].max(), 0, solid[:, 2].mean()])
    contact = np.linalg.norm(solid - touched, axis=1).argmin()
    approach = (wall[-1] - wall[0])[contact, 0] / (column["lv_y"][-1] - column["lv_y"][0])

    checks = [("distance between the meshes over the displacement", gap, gap_limit),
              ("error of the volume over the flow", error, volume_limit),
              ("part of the pressure changes that the next step undoes", back.max(), JUMP)]
    if has_heart:
        checks.append(("approach of the wall to the heart over the motion of the heart",
                       approach, APPROACH))
    if start_limit is not None:
        checks.append(("residual of the wall at the start over the first load",
                       get_start(os.path.join(directory, "run.log")), start_limit))
    failures = 0
    for name, value, limit in checks:
        passes = value <= limit  # not a number fails
        failures += not passes
        print(f"{'ok  ' if passes else 'FAIL'} {name}: {value:.2e}, limit {limit:.0e}")
    return failures


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    parser.add_argument("variant", choices=MESHES)
    parser.add_argument("--steps", type=int, default=6)
    parser.add_argument("--volume", type=float, default=0.2,
                        help="largest error of the volume over the flow")
    parser.add_argument("--gap", type=float, default=1e-9,
                        help="largest distance between the meshes over the displacement")
    parser.add_argument("--start", type=float,
                        help="largest residual of the wall at the start of the first "
                             "step over the first load of the prestress")
    parser.add_argument("--no-heart", action="store_true",
                        help="does not check the contact with the heart")
    args, options = parser.parse_known_args()
    if args.start is not None:
        options.append("-snes_monitor")
    directory = os.path.join(os.path.abspath(args.directory), "run")
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    subprocess.run([sys.executable, TUBE, directory, args.variant],
                   stdout=subprocess.DEVNULL, check=True)
    fluid, solid = MESHES[args.variant]
    log = os.path.join(directory, "run.log")
    with open(log, "w", encoding="utf-8") as output:
        code = subprocess.run(
            [os.path.abspath(args.program), "-coronary_fluid_mesh", fluid,
             "-coronary_solid_mesh", solid, "-coronary_results_dir", ".",
             "-coronary_output_every", "1", "-coronary_nsteps", str(args.steps),
             "-coronary_prestress_steps", "20", "-coronary_coupling_iterations", "6",
             "-coronary_lca_flow", "1e-7", *options],
            cwd=directory, stdin=subprocess.DEVNULL, stdout=output,
            stderr=subprocess.STDOUT, check=False).returncode
    if code != 0:
        with open(log, encoding="utf-8") as output:
            print(*[line for line in output if "error" in line.lower()], sep="")
        sys.exit(f"the program stopped with code {code}: see {log}")
    return check(directory, args.steps, args.volume, args.gap, not args.no_heart,
                 args.start)


if __name__ == "__main__":
    sys.exit(main())
