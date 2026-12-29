#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Checks the region that a device program of the atrium reads from a file of vertices.

  device_region.py PROGRAM DIRECTORY [key=value ...]

The region of the wall indices (the appendage) is a sphere, region=x,y,z,r, or the vertices
that a file lists, region_file=<file>, one x y z a line in the coordinates of the mesh. The
program numbers the vertices again, so it finds them by their place. On the tube of
device_tube.py, with the flow of its case carreau_yasuda:

- the vertices of a sphere, given as a file, must give the row of indices of that sphere,
  digit by digit;
- control: half of those vertices must give a smaller area of the region;
- control: a file with a point that is no vertex of the mesh must stop the program.
"""

import argparse
import os
import shutil
import subprocess
import sys

import device_tube
import test_flow  # the path is that of device_tube

CENTRE = (0.0, 0.0, device_tube.LENGTH / 2)  # mm
RADIUS = 0.3 * device_tube.LENGTH  # of the sphere: wider than the tube
RINGS = device_tube.RINGS[0]


def read_vertices(path):
    """The vertices of a MEDIT mesh, as the text of their three coordinates."""
    with open(path, encoding="utf-8") as mesh:
        lines = mesh.read().split("\n")
    first = lines.index("Vertices") + 2
    return [line.split()[:3] for line in lines[first:first + int(lines[first - 1])]]


def is_inside(vertex):
    """Whether a vertex is in the sphere."""
    return sum((float(x) - c) ** 2 for x, c in zip(vertex, CENTRE)) < RADIUS ** 2


def write_region(path, vertices):
    """Writes a file of the key region_file."""
    with open(path, "w", encoding="utf-8") as region:
        region.write("# vertices of the region\n\n")
        region.writelines(" ".join(vertex) + "\n" for vertex in vertices)


def get_arguments(name, options, region):
    """The command line of a run that records its cycle and writes its indices."""
    return ["tube.mesh", f"output={name}", "solver=schur", "lv=0", "ramp=0", "z_in=0",
            "species=0", f"cycle_out={name}.cycle", "replay_every=1", region,
            *(f"{key}={value}" for key, value in options.items())]


def get_indices(program, directory, name, options, region):
    """The row of <name>_indices.csv of a run, as text, and its columns."""
    test_flow.execute(program, directory, get_arguments(name, options, region), name)
    with open(os.path.join(directory, name + "_indices.csv"), encoding="utf-8") as table:
        header, row = table.read().split("\n")[:2]
    return row, dict(zip(header.split(","), map(float, row.split(","))))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("program")
    parser.add_argument("directory")
    args, extra = parser.parse_known_args()
    case = device_tube.CASES["carreau_yasuda"]
    options = {"steps": RINGS * case.steps_per_ring, **case.options,
               **dict(option.split("=", 1) for option in extra)}
    shutil.rmtree(args.directory, ignore_errors=True)
    os.makedirs(args.directory)
    device_tube.write_tube(os.path.join(args.directory, "tube.mesh"), RINGS)
    vertices = read_vertices(os.path.join(args.directory, "tube.mesh"))
    inside = [vertex for vertex in vertices if is_inside(vertex)]
    half = [vertex for vertex in inside if float(vertex[2]) > CENTRE[2]]
    write_region(os.path.join(args.directory, "sphere.xyz"), inside)
    write_region(os.path.join(args.directory, "half.xyz"), half)
    write_region(os.path.join(args.directory, "other.xyz"), [*half, ["1e3", "0", "0"]])

    sphere = "region=" + ",".join(map(str, (*CENTRE, RADIUS)))
    by_sphere, columns = get_indices(args.program, args.directory, "sphere", options, sphere)
    by_file, _ = get_indices(
        args.program, args.directory, "file", options, "region_file=sphere.xyz")
    _, of_half = get_indices(
        args.program, args.directory, "half", options, "region_file=half.xyz")
    other = subprocess.run(
        [os.path.abspath(args.program),
         *get_arguments("other", options, "region_file=other.xyz")],
        cwd=args.directory, stdin=subprocess.DEVNULL, capture_output=True, text=True,
        check=False)

    failures = 0
    area, smaller = columns["areaRegion"], of_half["areaRegion"]
    checks = (
        (0 < area < columns["areaWall"],
         f"the sphere holds part of the wall: {area:.4g} of {columns['areaWall']:.4g} m^2"),
        (by_file == by_sphere,
         f"the {len(inside)} vertices of the sphere, as a file, give its row of indices"),
        (0 < smaller < area,
         f"control, half of the vertices: area of the region {smaller:.4g} m^2, "
         f"below {area:.4g}"),
        (other.returncode != 0 and "region_file" in other.stdout + other.stderr,
         "control, a point that is no vertex of the mesh stops the program"))
    for passes, text in checks:
        failures += not passes
        print(f"{'ok  ' if passes else 'FAIL'} {text}")
    return failures


if __name__ == "__main__":
    sys.exit(main())
