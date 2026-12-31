#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Mesh the lumen of a surface of SimVascular for the aneurysm solvers.

  mesh_lumen_surface.py model.vtp --unit cm --inlet 4 --outlets 3 2 \\
    --neck X Y Z NX NY NZ --h 0.28 --out patient.mesh

The surface is the .vtp of a mesh or of a model of SimVascular, closed, whose
triangles carry the number of their face in ModelFaceID. (The .msh of SimVascular
has only the options of its mesher.) The output is a MEDIT mesh in millimetres,
the unit that the solvers read and turn into metres with -aneurysm_mesh_scale 1e-3,
with the labels

    1 inlet   2, 3 outlets   4 wall of the artery   5 wall of the sac

and OUT.json, the report of the same checks as those of make_aneurysm_mesh.py.
Without --inlet the largest opening is the inlet and the others are the outlets.

The sac is the part of the wall beyond the plane of --neck, a point and a normal
towards the dome in the unit of the input, that is connected to the dome.

Steps
-----
1. The caps are put exactly in their planes.
2. The wall is made smooth: each triangle becomes a cubic patch with the normals of
   its vertices (PN triangles, Vlachos et al. 2001), sampled on --subdivide parts of
   its edges. The vertices of the input do not move. Meshes of different sizes then
   approach the same smooth wall, and not the facets of the input.
3. The wall is cut along the plane of the neck, so that every mesh has the same neck.
4. Mmg remeshes the surface with edges of length --h; it keeps the rims and the neck.
5. Gmsh fills it with tetrahedra.

It needs numpy, scipy, vtk, mmgpy and gmsh (pip install them).
"""
import argparse
import json
import sys

import numpy as np

import make_aneurysm_mesh as base

# Factor from each unit to the millimetre.
UNITS = {"mm": 1.0, "cm": 10.0, "m": 1000.0}
# A vertex nearer to the plane of the neck than this part of the length of the edges
# is moved to it, so that the cut leaves no sliver.
SNAP = 0.3
# Distance allowed between the mesh and the smooth wall, over the length of the edges.
DEVIATION = 0.1
# Largest part of the wall that may fold when it is extruded by its thickness. The
# creases of a patient can be sharper than the wall is thick; the solvers make the wall
# thinner there, and say on how many vertices when they start.
FOLDED = 0.005


def read_surface(path, scale):
    """Vertices in millimetres, triangles and face numbers of a .vtp."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(path)
    reader.Update()
    clean = vtk.vtkCleanPolyData()
    clean.SetInputData(reader.GetOutput())
    clean.SetToleranceIsAbsolute(True)
    clean.SetAbsoluteTolerance(0.0)
    clean.Update()
    data = clean.GetOutput()
    faces = data.GetCellData().GetArray("ModelFaceID")
    if faces is None:
        raise base.MeshError(f"{path} has no ModelFaceID: it does not say where its "
                             "openings are")
    connectivity = vtk_to_numpy(data.GetPolys().GetConnectivityArray())
    if len(connectivity) != 3 * data.GetNumberOfPolys():
        raise base.MeshError(f"{path} must have only triangles")
    xyz = vtk_to_numpy(data.GetPoints().GetData()).astype(float) * scale
    tris = connectivity.reshape(-1, 3).astype(np.int64)
    vectors = base.area_vectors(xyz, tris)
    if np.einsum("ij,ij->", xyz[tris].mean(axis=1) - xyz.mean(axis=0), vectors) < 0:
        tris = tris[:, ::-1].copy()
    _, count = base.unique_edges(tris, len(xyz))
    if not (count == 2).all():
        raise base.MeshError(f"{path} is not a closed surface")
    return xyz, tris, vtk_to_numpy(faces).astype(int)


def get_openings(xyz, tris, faces, inlet, outlets):
    """Label of each face, wall included, and the plane of each opening.

    The wall is the only face that is not flat, or all of them.
    """
    planes = {}
    for face in np.unique(faces):
        vectors = base.area_vectors(xyz, tris[faces == face])
        area = np.linalg.norm(vectors, axis=1).sum()
        total = vectors.sum(axis=0)
        # A flat face has the area of its area vector.
        if np.linalg.norm(total) > 0.99 * area:
            centre = np.average(xyz[tris[faces == face]].mean(axis=1), axis=0,
                                weights=np.linalg.norm(vectors, axis=1))
            planes[int(face)] = (centre, total / np.linalg.norm(total), area)
    if inlet is None and outlets:
        raise base.MeshError("--outlets needs --inlet")
    if inlet is None:
        order = sorted(planes, key=lambda face: -planes[face][2])
        inlet, outlets = order[0], order[1:]
    elif not outlets:
        outlets = [face for face in planes if face != inlet]
    if sorted([inlet, *outlets]) != sorted(planes):
        raise base.MeshError(f"the flat faces are {sorted(planes)}, and the inlet and "
                             f"the outlets are {[inlet, *outlets]}")
    if len(outlets) != 2:
        raise base.MeshError(f"the solvers take two outlets, not {len(outlets)}")
    labels = {inlet: base.INLET, outlets[0]: base.OUTLET_A, outlets[1]: base.OUTLET_B}
    refs = np.array([labels.get(int(face), base.ARTERY_WALL) for face in faces])
    return refs, {labels[face]: plane[:2] for face, plane in planes.items()}


def flatten_caps(xyz, tris, refs, planes):
    """Put the vertices of each cap in its plane."""
    for label, (centre, axis) in planes.items():
        cap = np.unique(tris[refs == label])
        xyz[cap] -= np.outer((xyz[cap] - centre) @ axis, axis)


def subdivide(xyz, tris, refs, planes, parts):
    """Sample the cubic patches of the wall and the flat caps.

    The control points of an edge (i, j) are (2 x_i + x_j - ((x_j - x_i) . n_i) n_i) / 3
    and its mirror; those of a rim go back to the plane of the cap along the wall. The one
    of the middle is E + (E - V) / 2, with E the mean of the six others and V that of the
    vertices.
    """
    wall = refs == base.ARTERY_WALL
    normals = base.vertex_normals(xyz, tris[wall])
    count = len(xyz)
    rim = {}
    for label in planes:
        for edge in base.interface_edges(tris, refs == label, refs != label, count):
            rim[tuple(sorted(int(v) for v in edge))] = label

    def control(i, j, curved):
        """Control point of the edge (i, j) next to i."""
        point = (2 * xyz[i] + xyz[j]) / 3
        if curved:
            point -= ((xyz[j] - xyz[i]) @ normals[i]) * normals[i] / 3
            label = rim.get((min(i, j), max(i, j)))
            if label is not None:
                # Back to the plane of the cap, along the wall.
                centre, axis = planes[label]
                along = axis - (axis @ normals[i]) * normals[i]
                point -= ((point - centre) @ axis) / (along @ axis) * along
        return point

    points = [*xyz]
    known = {}
    out, labels = [], []
    lattice = [(a, b) for a in range(parts + 1) for b in range(parts + 1 - a)]
    for tri, ref in zip(tris.tolist(), refs.tolist()):
        curved = ref == base.ARTERY_WALL
        edges = {}
        for i, j in ((0, 1), (1, 2), (2, 0)):
            i, j = tri[i], tri[j]
            bent = curved or (min(i, j), max(i, j)) in rim
            edges[i, j] = control(i, j, bent)
            edges[j, i] = control(j, i, bent)
        corners = [xyz[v] for v in tri]
        mean = sum(edges.values()) / 6
        middle = mean + (mean - sum(corners) / 3) / 2
        local = {}
        for a, b in lattice:
            weight = (parts - a - b, a, b)
            inside = [k for k in range(3) if weight[k] > 0]
            if len(inside) == 1:
                local[a, b] = tri[inside[0]]
                continue
            key = tuple(sorted((tri[k], weight[k]) for k in inside))
            if key not in known or len(inside) == 3:
                w = [value / parts for value in weight]
                point = sum(w[k] ** 3 * corners[k] for k in range(3))
                for i in range(3):
                    for j in range(3):
                        if i != j:
                            point = point + 3 * w[i] ** 2 * w[j] * edges[tri[i], tri[j]]
                point = point + 6 * w[0] * w[1] * w[2] * middle
                index = len(points)
                points.append(point)
                if len(inside) == 3:
                    local[a, b] = index
                    continue
                known[key] = index
            local[a, b] = known[key]
        for a, b in lattice:
            if a + b < parts:
                out.append((local[a, b], local[a + 1, b], local[a, b + 1]))
                labels.append(ref)
            if a + b < parts - 1:
                out.append((local[a + 1, b], local[a + 1, b + 1], local[a, b + 1]))
                labels.append(ref)
    return np.array(points), np.array(out), np.array(labels)


def cut_neck(xyz, tris, refs, point, normal):
    """Split the wall along the plane of the neck and give the sac its label."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    height = (xyz - point) @ normal
    edges, _ = base.unique_edges(tris, len(xyz))
    above = (height[edges] > 0).all(axis=1)
    graph = coo_matrix((np.ones(above.sum()), edges[above].T), shape=(len(xyz),) * 2)
    part = connected_components(graph, directed=False)[1]
    # The plane may cut the arteries too: the sac is the part above it whose border is
    # the nearest to the point of the neck.
    border = edges[(height[edges[:, 0]] > 0) != (height[edges[:, 1]] > 0)]
    upper = np.where(height[border[:, 0]] > 0, border[:, 0], border[:, 1])
    if len(upper) == 0:
        raise base.MeshError("the plane of the neck does not cut the wall")
    parts = np.unique(part[upper])
    distance = [np.linalg.norm(xyz[np.unique(upper[part[upper] == k])].mean(axis=0) - point)
                for k in parts]
    sac = (part == parts[np.argmin(distance)]) & (height > 0)
    if sac[np.unique(tris[refs != base.ARTERY_WALL])].any():
        raise base.MeshError("the plane of the neck leaves an opening on the side of the "
                             "dome: move it towards the dome or turn it")

    # Vertices that are nearly on the plane go to it, along the wall.
    crossing = edges[sac[edges[:, 0]] != sac[edges[:, 1]]]
    size = np.linalg.norm(xyz[edges[:, 1]] - xyz[edges[:, 0]], axis=1).mean()
    normals = base.vertex_normals(xyz, tris[refs == base.ARTERY_WALL])
    on_plane = np.zeros(len(xyz), dtype=bool)
    for v in np.unique(crossing):
        along = normal - (normal @ normals[v]) * normals[v]
        # Where the wall is nearly along the plane the way to it is long.
        if abs(height[v]) < SNAP * size * np.linalg.norm(along):
            xyz[v] -= height[v] / (along @ normal) * along
            on_plane[v] = True
    sac &= ~on_plane
    points, new, cut = [*xyz], {}, []

    def middle(i, j):
        """Vertex where the edge (i, j) meets the plane."""
        key = (min(i, j), max(i, j))
        if key not in new:
            w = height[i] / (height[i] - height[j])
            new[key] = len(points)
            points.append(xyz[i] + w * (xyz[j] - xyz[i]))
        return new[key]

    height = (xyz - point) @ normal
    for tri, ref in zip(tris.tolist(), refs.tolist()):
        side = [0 if on_plane[v] else (1 if sac[v] else -1) for v in tri]
        if 1 not in side or -1 not in side:
            cut.append((*tri, base.SAC_WALL if 1 in side else ref))
            continue
        # One vertex is alone on its side; turn the triangle so that it is the first.
        first = next(k for k in range(3) if side[k] != 0
                     and side[k] not in (side[k - 1], side[k - 2]))
        if 0 in side:
            first = side.index(0)
        a, b, c = (tri[(first + k) % 3] for k in range(3))
        name = {1: base.SAC_WALL, -1: ref}
        if 0 in side:
            m = middle(b, c)
            cut += [(a, b, m, name[side[(first + 1) % 3]]),
                    (a, m, c, name[side[(first + 2) % 3]])]
            continue
        m, n = middle(a, b), middle(a, c)
        cut += [(a, m, n, name[side[first]]), (m, b, c, name[-side[first]]),
                (m, c, n, name[-side[first]])]
    cut = np.array(cut)
    return np.array(points), cut[:, :3], cut[:, 3]


def remesh_surface(xyz, tris, refs, h):
    """Triangles of edges h on the surface, with Mmg; the labels keep their borders."""
    import mmgpy

    mesh = mmgpy.MmgMeshS()
    mesh.set_mesh_size(vertices=len(xyz), triangles=len(tris), edges=0)
    mesh.set_vertices(xyz)
    mesh.set_triangles(tris.astype(np.int32), refs.astype(np.int64))
    mesh.remesh(hsiz=h, hausd=DEVIATION * h, verbose=-1)
    new_tris, new_refs = mesh.get_triangles_with_refs()
    new_tris = np.asarray(new_tris, dtype=np.int64).reshape(-1, 3)
    used, new_tris = np.unique(new_tris, return_inverse=True)
    points = np.asarray(mesh.get_vertices(), dtype=float).reshape(-1, 3)[used]
    return points, new_tris.reshape(-1, 3), np.asarray(new_refs).ravel().astype(int)


def fill(xyz, tris, h, seed):
    """Tetrahedra inside a closed surface, with Gmsh; the surface does not change."""
    import gmsh

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setNumber("Mesh.RandomSeed", seed)
        gmsh.model.addDiscreteEntity(2, 1)
        gmsh.model.mesh.addNodes(2, 1, np.arange(1, len(xyz) + 1), xyz.ravel())
        gmsh.model.mesh.addElementsByType(1, 2, [], (tris + 1).ravel())
        gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop([1])])
        gmsh.model.geo.synchronize()
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.option.setNumber("Mesh.MeshSizeMax", h)
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.option.setNumber("Mesh.OptimizeNetgen",
                              int("Netgen" in gmsh.option.getString("General.BuildOptions")))
        gmsh.model.mesh.generate(3)
        tags, points, _ = gmsh.model.mesh.getNodes()
        _, nodes = gmsh.model.mesh.getElementsByType(4)
    finally:
        gmsh.finalize()
    tets = np.asarray(nodes, dtype=np.int64).reshape(-1, 4)
    order = np.argsort(tags)
    points = points.reshape(-1, 3)[order]
    tets = np.searchsorted(tags[order], tets)
    negative = base.tet_volumes(points, tets) < 0
    tets[negative] = tets[negative][:, [1, 0, 2, 3]]
    return points, tets


def parse_arguments():
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("surface", help="closed .vtp with ModelFaceID")
    parser.add_argument("--unit", choices=sorted(UNITS), required=True,
                        help="unit of the coordinates of the surface (cm for cgs)")
    parser.add_argument("--inlet", type=int, help="face of the inlet")
    parser.add_argument("--outlets", type=int, nargs="+", default=[],
                        help="faces of the outlets 1 and 2")
    parser.add_argument("--neck", type=float, nargs=6, required=True,
                        metavar=("X", "Y", "Z", "NX", "NY", "NZ"),
                        help="point and normal, towards the dome, of the neck")
    parser.add_argument("--h", type=float, required=True, help="length of an edge (mm)")
    parser.add_argument("--subdivide", type=int, default=4,
                        help="parts of an edge of the input on the smooth wall")
    parser.add_argument("--out", required=True, help="MEDIT mesh to write")
    parser.add_argument("--seed", type=int, default=1, help="Mesh.RandomSeed of Gmsh")
    parser.add_argument("--wall-offset", type=float, default=0.6,
                        help="thickness of the test of the folds of the wall (mm)")
    parser.add_argument("--cap-tolerance", type=float, default=1e-9,
                        help="planarity of a cap, relative to its equivalent diameter")
    parser.add_argument("--min-quality", type=float, default=0.1,
                        help="smallest quality 3 r_in / r_circ of a tetrahedron")
    return parser.parse_args()


def main():
    """Mesh the surface and write it if it passes the checks."""
    args = parse_arguments()
    scale = UNITS[args.unit]
    xyz, tris, faces = read_surface(args.surface, scale)
    refs, planes = get_openings(xyz, tris, faces, args.inlet, args.outlets)
    flatten_caps(xyz, tris, refs, planes)
    smooth, fine, fine_refs = subdivide(xyz, tris, refs, planes, args.subdivide)
    point = np.array(args.neck[:3]) * scale
    normal = np.array(args.neck[3:]) / np.linalg.norm(args.neck[3:])
    smooth, fine, fine_refs = cut_neck(smooth, fine, fine_refs, point, normal)
    points, surface, labels = remesh_surface(smooth, fine, fine_refs, args.h)
    flatten_caps(points, surface, labels, planes)
    points, tets = fill(points, surface, args.h, args.seed)
    mesh = (points, tets, surface, labels)
    report, checks = base.analyse(*mesh, "bifurcation", args)
    del checks["wall_offset_without_folds"]
    folded = report["wall_offset"]["folded_triangles"]
    checks["few_folds_of_the_wall"] = folded <= FOLDED * len(surface)

    volume = np.einsum("ij,ij->", smooth[fine].mean(axis=1) - smooth.mean(axis=0),
                       base.area_vectors(smooth, fine)) / 3
    report.update(source=args.surface, unit=args.unit, h=args.h, neck_plane=args.neck,
                  smooth_volume=volume, checks=checks, passed=all(checks.values()))
    base.print_report(report, checks)
    print(f"volume over that of the smooth wall: {report['lumen_volume'] / volume:.6f}")
    if not report["passed"]:
        print("ERROR: the mesh fails the checks "
              + ", ".join(name for name, passed in checks.items() if not passed)
              + "; nothing was written", file=sys.stderr)
        return 1
    base.write_medit(args.out, *mesh)
    with open(args.out + ".json", "w", encoding="utf-8") as out:
        json.dump(report, out, indent=2, default=float)
        out.write("\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except base.MeshError as error:
        sys.exit(f"ERROR: {error}")
