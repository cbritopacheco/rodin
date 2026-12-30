#!/usr/bin/env python3
#          Copyright Oscar RUZ NUNES 2026.
# Distributed under the Boost Software License, Version 1.0.
#       (See accompanying file LICENSE or copy at
#          https://www.boost.org/LICENSE_1_0.txt)
"""Generate and verify the lumen meshes of the aneurysm solvers, in MEDIT text format.

  make_aneurysm_mesh.py --out bif.mesh [--h 0.5] [--h-sac 0.3] [--fillet 1.2] ...
  make_aneurysm_mesh.py --shape tube --out tube.mesh --h 0.8 [--D 4] [--length 50]
  make_aneurysm_mesh.py --check bif.mesh [--shape bifurcation] [--json report.json]

The first two forms build a geometry with the OpenCASCADE kernel of Gmsh, mesh the
lumen with tetrahedra and write OUT together with the report OUT.json. The third
form reads a mesh that carries the same labels, a patient mesh for instance, and
runs the same verification with numpy alone. Lengths are in millimetres. The file
has one reference per boundary triangle and the reference 1 on every tetrahedron.

    1 inlet   2, 3 outlets   4 wall of the artery   5 wall of the sac

The tube has its inlet at z = 0, its only outlet (2) at z = L and no sac.

Geometry of the bifurcation
---------------------------
The trunk is a solid of revolution about the z axis. The parent artery, of radius
R = D/2, enters through the cap z = -Lp and continues beyond the origin as a blind
stump that carries the sac. Two daughter branches of radius Rd = Dd/2 and length Ld
leave the origin in the plane y = 0, along (+-sin a, 0, cos a). The branch towards
+x ends in the outlet 2 and the other one in the outlet 3. Each branch meets the
trunk along a closed crease, which OpenCASCADE rounds with the radius --fillet.
The crease reaches its highest point at

    z_e = (Rd + R cos a) / sin a,

where the walls enclose the angle a, so a fillet of radius f covers the trunk up to
z_e + f / tan(a/2). The neck plane is placed above that fillet,

    z_neck = z_e + f / tan(a/2) + 0.25 f + l_s.

The length l_s is zero when the neck is as wide as the parent (--neck = D).
Otherwise the profile of the trunk passes from R to r_n = neck/2 over l_s, just
below the neck plane, along two tangent arcs of radius f that turn by the angle
phi each, with

    cos phi = 1 - |r_n - R| / (2 f),    l_s = 2 f sin phi.

At the neck plane the lumen is the circle of diameter --neck. Beyond it the profile
follows an arc of radius f, which is the fillet between neck and dome, and then
the sphere of radius Rs = Ds/2. The arc leaves the neck plane parallel to the axis
and is tangent to the sphere, which fixes the centre of the sac at

    z_c = z_neck + sqrt((Rs + f)^2 - (r_n + f)^2).

The default dimensions give z_e = 3.2316, z_neck = 5.8368 and z_c = 9.2791 mm.

The wall of the sac is the set of wall triangles that lie beyond the neck plane
and are connected to the dome. It consists of the fillet between neck and dome and
of the dome, and its boundary is the circle of the neck. The profile always uses
the requested fillet radius. When OpenCASCADE cannot round the creases of the
branches with it, the script retries with 0.9, 0.8, ... 0.5 of the radius, reports
the radius that it used, and fails when none works. With the default diameters the
fillet of a branch at 20 degrees from the axis is a long sliver, and its mesh fails
the checks below.

The boundary triangles have edges of length --h, or --h-sac within a ball around
the sac. Gmsh inserts the interior vertices until the circumradius of a
tetrahedron is about the target, so the interior edges are longer, about 1.3 h on
average. The report gives the shortest, the mean and the longest edge. The mesh
depends only on the options, among them --seed.

Verification
------------
The mesh is written only if every check passes, and --check exits with the status
1 otherwise. The checks are the positive volume of every tetrahedron in the MEDIT
order of its vertices, the identity between the boundary triangles and the
boundary faces of the tetrahedra, the outward orientation of every triangle, a
closed manifold boundary, the presence of exactly the labels of the shape, the
planarity of every cap, the absence of wall vertices inside a cap, a quality
3 r_in / r_circ of every tetrahedron above --min-quality, and the offset test of
the wall. That test moves every wall vertex outward by --wall-offset along
its angle-weighted normal, as the extrusion of a shell does, and counts the wall
triangles whose copy is reversed or whose prism has a corner with a non-positive
Jacobian. A generated mesh must also have circular rims, the neck loop in the neck
plane and a boundary with the topology of a sphere. Gmsh sometimes leaves a flat
tetrahedron between two boundary triangles, which fails the quality check; another
--seed or a slightly different --h removes it.
"""
import argparse
import json
import math
import sys

import numpy as np

INLET, OUTLET_A, OUTLET_B, ARTERY_WALL, SAC_WALL = 1, 2, 3, 4, 5
LABELS = {
    "inlet": INLET,
    "outlet_a": OUTLET_A,
    "outlet_b": OUTLET_B,
    "artery_wall": ARTERY_WALL,
    "sac_wall": SAC_WALL,
}
EXPECTED_LABELS = {
    "bifurcation": (INLET, OUTLET_A, OUTLET_B, ARTERY_WALL, SAC_WALL),
    "tube": (INLET, OUTLET_A, ARTERY_WALL),
}
# Reference of the tetrahedra of the lumen.
LUMEN = 1

# Radii tried for the fillet of the branch creases, as fractions of --fillet.
FILLET_FRACTIONS = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5)
# Gap, in fillet radii, left between the fillet of a branch crease and the next
# feature of the model. OpenCASCADE fails when a fillet runs over the boundary of
# a face, and a quarter of the radius keeps the two apart; it is a heuristic.
FILLET_CLEARANCE = 0.25
# Width of the layer in which the mesh size passes from --h-sac to --h, in units
# of the larger of the two. It is a heuristic that keeps the grading smooth.
SIZE_TRANSITION = 4.0
# Relative tolerance on the rim radii, on the level of the neck loop of a
# generated mesh, and between the two computations of the lumen volume.
GEOMETRY_TOLERANCE = 1e-9
# Local vertices of the four faces of a tetrahedron (a, b, c, d) with
# det(b - a, c - a, d - a) > 0, each with its normal out of the tetrahedron.
TET_FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
# Local vertices of the six edges of a tetrahedron. The edge k and the edge 5 - k
# are opposite.
TET_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])


class MeshError(RuntimeError):
    """A mesh or a set of parameters that the script cannot use."""


# ----------------------------------------------------------------------------
# Geometry
# ----------------------------------------------------------------------------

def bifurcation_layout(args):
    """Return the derived dimensions of the bifurcation, after checking them.

    The formulas are those of the module documentation. The result also holds the
    nominal openings, as label -> (centre, outward axis, diameter), and the exact
    area and volume of the sac of the CAD model.
    """
    R, Rd, Rs, rn = args.D / 2, args.Dd / 2, args.Ds / 2, args.neck / 2
    f, a = args.fillet, math.radians(args.angle)
    if min(args.D, args.Dd, args.Ds, args.neck, args.Lp, args.Ld, f) <= 0:
        raise MeshError("the diameters, the lengths and the fillet must be positive")
    if not 0 < args.angle <= 90:
        raise MeshError("--angle must lie in (0, 90] degrees")
    if Rd >= R:
        raise MeshError("the branches must be narrower than the parent (--Dd < --D)")
    if rn >= Rs:
        raise MeshError("the sac must be wider than its neck (--Ds > --neck)")
    step = abs(rn - R)
    if step > 2 * f:
        raise MeshError("--neck and --D may differ by at most four fillet radii")

    # Highest and lowest points of a branch crease on the trunk, and the lengths
    # that its fillet covers on the trunk beyond them.
    z_top = (Rd + R * math.cos(a)) / math.sin(a)
    z_bottom = (-Rd + R * math.cos(a)) / math.sin(a)
    reach_top = f / math.tan(a / 2)
    reach_bottom = f * math.tan(a / 2)
    clearance = FILLET_CLEARANCE * f

    phi = math.acos(1 - step / (2 * f))
    z_taper = z_top + reach_top + clearance
    z_neck = z_taper + 2 * f * math.sin(phi)
    z_c = z_neck + math.sqrt((Rs + f) ** 2 - (rn + f) ** 2)
    # Circle where the fillet of the neck becomes tangent to the dome.
    t = Rs / (Rs + f)
    tangent = (t * (rn + f), z_c - t * (z_c - z_neck))

    if args.Lp < reach_bottom + clearance - z_bottom:
        raise MeshError("--Lp is too short for the fillet of the branches")
    if args.Ld < R * math.sin(a) + z_top * math.cos(a) + reach_top + clearance:
        raise MeshError("--Ld is too short for the fillet of the branches")
    # Distance from the dome to the lumen of a branch.
    gap = z_c * math.sin(a) - Rd - Rs
    if gap <= 0:
        raise MeshError("the dome meets the branches; reduce --Ds or widen --angle")

    # Exact area and volume of the sac, from the arc and the sphere of the profile.
    s = tangent[1] - z_neck
    theta = math.asin(s / f)
    c = rn + f
    area = 2 * math.pi * (f * (c * theta - f * math.sin(theta))
                          + Rs * (z_c + Rs - tangent[1]))
    volume = math.pi * (
        c * c * s - c * (s * math.sqrt(f * f - s * s) + f * f * theta)
        + f * f * s - s ** 3 / 3
        + Rs * Rs * (z_c + Rs - tangent[1]) + (tangent[1] - z_c) ** 3 / 3 - Rs ** 3 / 3)

    directions = {OUTLET_A: np.array([math.sin(a), 0.0, math.cos(a)]),
                  OUTLET_B: np.array([-math.sin(a), 0.0, math.cos(a)])}
    openings = {INLET: (np.array([0.0, 0.0, -args.Lp]), np.array([0.0, 0.0, -1.0]),
                        args.D)}
    for label, direction in directions.items():
        openings[label] = (args.Ld * direction, direction, args.Dd)
    return dict(R=R, Rd=Rd, Rs=Rs, rn=rn, f=f, phi=phi, z_crease_top=z_top,
                z_taper=z_taper, z_neck=z_neck, z_c=z_c, tangent=tangent,
                dome_branch_gap=gap, sac_area_exact=area, sac_volume_exact=volume,
                openings=openings)


def add_trunk(occ, args, lay):
    """Add the trunk of the bifurcation, a solid of revolution, and return its tag.

    The profile lies in the half plane x = 0, y >= 0, so that the seam of the
    revolution stays away from the branches, which leave in the plane y = 0.
    """
    def point(r, z):
        return occ.addPoint(0.0, r, z)

    R, rn, f = lay["R"], lay["rn"], lay["f"]
    z_taper, z_neck, z_c = lay["z_taper"], lay["z_neck"], lay["z_c"]
    foot = point(0.0, -args.Lp)
    last = point(R, -args.Lp)
    curves = [occ.addLine(foot, last)]
    centres = []

    def line_to(r, z):
        nonlocal last
        end = point(r, z)
        curves.append(occ.addLine(last, end))
        last = end

    def arc_to(centre, r, z):
        nonlocal last
        end = point(r, z)
        centres.append(point(*centre))
        curves.append(occ.addCircleArc(last, centres[-1], end))
        last = end

    line_to(R, z_taper)
    if rn != R:
        sign = math.copysign(1.0, rn - R)
        bulge = f * (1 - math.cos(lay["phi"]))
        arc_to((R + sign * f, z_taper), R + sign * bulge, (z_taper + z_neck) / 2)
        arc_to((rn - sign * f, z_neck), rn, z_neck)
    arc_to((rn + f, z_neck), *lay["tangent"])
    arc_to((0.0, z_c), 0.0, z_c + lay["Rs"])
    curves.append(occ.addLine(last, foot))

    face = occ.addPlaneSurface([occ.addCurveLoop(curves)])
    solid = [tag for dim, tag in occ.revolve([(2, face)], 0, 0, 0, 0, 0, 1, 2 * math.pi)
             if dim == 3]
    occ.remove([(2, face)], recursive=True)
    occ.remove([(0, tag) for tag in centres])
    return solid[0]


def build_bifurcation(gmsh, args, lay, fillet):
    """Build the lumen of the bifurcation; the branch creases get the radius fillet."""
    occ = gmsh.model.occ
    trunk = add_trunk(occ, args, lay)
    branches = []
    for label in (OUTLET_A, OUTLET_B):
        end = lay["openings"][label][0]
        branches.append((3, occ.addCylinder(0, 0, 0, end[0], end[1], end[2], lay["Rd"])))
    lumen, _ = occ.fuse([(3, trunk)], branches)
    occ.synchronize()
    # The fusion creates one closed spline per branch, its crease on the trunk;
    # every other curve of the model is a line or a circle.
    creases = [tag for _, tag in gmsh.model.getEntities(1)
               if gmsh.model.getType(1, tag) == "BSpline"]
    if len(lumen) != 1 or len(creases) != len(branches):
        raise MeshError("unexpected topology after the fusion of the branches")
    occ.fillet([lumen[0][1]], creases, [fillet])
    occ.synchronize()


def build_rounded_bifurcation(gmsh, args, lay):
    """Build the bifurcation with the first fillet radius that OpenCASCADE accepts.

    Returns the radius used for the branch creases.
    """
    for fraction in FILLET_FRACTIONS:
        radius = fraction * args.fillet
        gmsh.model.add("bifurcation")
        try:
            build_bifurcation(gmsh, args, lay, radius)
        except MeshError:
            raise
        except Exception as error:
            # Gmsh reports the failures of OpenCASCADE with the base class.
            print(f"fillet of radius {radius:g} mm failed ({error})", file=sys.stderr)
            gmsh.model.remove()
            continue
        if radius != args.fillet:
            print(f"WARNING: branch creases rounded with {radius:g} mm instead of "
                  f"{args.fillet:g} mm", file=sys.stderr)
        return radius
    raise MeshError("OpenCASCADE could not round the branch creases with any of the "
                    "radii tried; change --fillet or --angle")


def set_mesh_size(gmsh, args, lay):
    """Prescribe the edge length --h, and --h-sac in a ball around the sac."""
    h_sac = args.h if args.h_sac is None else args.h_sac
    if lay is None or h_sac == args.h:
        gmsh.option.setNumber("Mesh.MeshSizeMin", args.h)
        gmsh.option.setNumber("Mesh.MeshSizeMax", args.h)
        return
    # The radius of the ball is the distance from the centre of the sac to the
    # circle of the neck, so that the ball holds the whole wall of the sac.
    field = gmsh.model.mesh.field
    ball = field.add("Ball")
    field.setNumber(ball, "ZCenter", lay["z_c"])
    field.setNumber(ball, "Radius", math.hypot(lay["rn"], lay["z_c"] - lay["z_neck"]))
    field.setNumber(ball, "Thickness", SIZE_TRANSITION * max(args.h, h_sac))
    field.setNumber(ball, "VIn", h_sac)
    field.setNumber(ball, "VOut", args.h)
    field.setAsBackgroundMesh(ball)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)


def generate(args, lay):
    """Mesh the lumen with Gmsh; lay is the layout of the bifurcation or None.

    Returns the vertices, the tetrahedra and a record of the generation.
    """
    import gmsh

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setNumber("Mesh.RandomSeed", args.seed)
        # Keep the circle of the neck as a curve of the model when the faces on
        # both sides of it lie on the same torus, so that the mesh follows it.
        gmsh.option.setNumber("Geometry.OCCUnionUnify", 0)
        fillet = None
        if lay is None:
            gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, args.length, args.D / 2)
            gmsh.model.occ.synchronize()
        else:
            fillet = build_rounded_bifurcation(gmsh, args, lay)
        set_mesh_size(gmsh, args, lay)
        gmsh.option.setNumber("Mesh.Algorithm", 6)      # frontal Delaunay surfaces
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)    # Delaunay tetrahedra
        gmsh.option.setNumber("Mesh.Optimize", 1)
        netgen = "Netgen" in gmsh.option.getString("General.BuildOptions")
        gmsh.option.setNumber("Mesh.OptimizeNetgen", int(netgen))
        gmsh.model.mesh.generate(3)

        tags, xyz, _ = gmsh.model.mesh.getNodes()
        _, tet_nodes = gmsh.model.mesh.getElementsByType(4)
        version = gmsh.__version__
    finally:
        gmsh.finalize()

    # Keep the nodes of the tetrahedra, numbered in the order of their Gmsh tags.
    tets = np.asarray(tet_nodes, dtype=np.int64).reshape(-1, 4)
    used = np.unique(tets)
    order = np.argsort(tags)
    position = order[np.searchsorted(tags[order], used)]
    xyz = xyz.reshape(-1, 3)[position]
    tets = np.searchsorted(used, tets)
    return xyz, tets, dict(gmsh=version, netgen_optimisation=netgen, fillet_used=fillet)


# ----------------------------------------------------------------------------
# Mesh algebra
# ----------------------------------------------------------------------------

def tet_volumes(xyz, tets):
    """Signed volumes det(b - a, c - a, d - a) / 6 of the tetrahedra."""
    a, b, c, d = (xyz[tets[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a) / 6


def area_vectors(xyz, tris):
    """Area times unit normal of each triangle, (b - a) x (c - a) / 2."""
    a, b, c = (xyz[tris[:, k]] for k in range(3))
    return np.cross(b - a, c - a) / 2


def face_keys(faces, n):
    """One integer per face or edge that does not depend on the vertex order."""
    if n ** faces.shape[1] >= 2 ** 63:
        raise MeshError("the mesh has too many vertices for the 64-bit keys of its faces")
    key = np.zeros(len(faces), dtype=np.int64)
    for column in np.sort(faces, axis=1).T:
        key = key * n + column
    return key


def boundary_faces(xyz, tets):
    """Faces that belong to one tetrahedron only, with their normals outward.

    The orientation is that of TET_FACES, reversed for the tetrahedra of
    negative volume.
    """
    faces = tets[:, TET_FACES].reshape(-1, 3)
    negative = np.repeat(tet_volumes(xyz, tets) < 0, 4)
    faces[negative] = faces[negative][:, ::-1]
    _, index, count = np.unique(face_keys(faces, len(xyz)), return_index=True,
                                return_counts=True)
    return faces[np.sort(index[count == 1])]


def tet_measures(xyz, tets):
    """Quality 3 r_in / r_circ, smallest dihedral angle and edge lengths per tet."""
    volume = np.abs(tet_volumes(xyz, tets))
    normals = np.stack([2 * area_vectors(xyz, tets[:, face]) for face in TET_FACES],
                       axis=1)
    face_area = np.linalg.norm(normals, axis=2) / 2
    inradius = 3 * volume / face_area.sum(axis=1)
    edges = np.linalg.norm(xyz[tets[:, TET_EDGES[:, 0]]] - xyz[tets[:, TET_EDGES[:, 1]]],
                           axis=2)
    # With p, q, r the products of the lengths of opposite edges, the circumradius
    # is sqrt((p + q + r)(p + q - r)(p - q + r)(-p + q + r)) / (24 V).
    p, q, r = (edges[:, k] * edges[:, 5 - k] for k in range(3))
    product = (p + q + r) * (p + q - r) * (p - q + r) * (-p + q + r)
    circumradius = np.sqrt(np.maximum(product, 0.0)) / (24 * volume)
    # The dihedral angle between two faces is pi minus the angle of their outward
    # normals.
    unit = normals / (2 * face_area[:, :, None])
    i, j = np.triu_indices(4, 1)
    cosine = -np.einsum("tki,tki->tk", unit[:, i], unit[:, j])
    dihedral = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    return 3 * inradius / circumradius, dihedral.min(axis=1), edges


def unique_edges(tris, n):
    """Edges of a set of triangles, as sorted vertex pairs, with their multiplicity."""
    edges = np.sort(tris[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, index, count = np.unique(face_keys(edges, n), return_index=True,
                                return_counts=True)
    return edges[index], count


def interface_edges(tris, first, second, n):
    """Edges shared by a triangle of the mask first and one of the mask second."""
    def keyed(mask):
        edges = np.sort(tris[mask][:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
        return edges, face_keys(edges, n)

    edges, keys = keyed(first)
    return edges[np.isin(keys, keyed(second)[1])]


def ordered_loop(edges):
    """Vertices of a single closed loop in the order of the walk, or None."""
    neighbours = {}
    for i, j in edges.tolist():
        neighbours.setdefault(i, []).append(j)
        neighbours.setdefault(j, []).append(i)
    if not neighbours or any(len(v) != 2 for v in neighbours.values()):
        return None
    start = int(edges[0, 0])
    loop, previous, current = [start], None, start
    while True:
        a, b = neighbours[current]
        following = b if a == previous else a
        if following == start:
            break
        loop.append(following)
        previous, current = current, following
    return np.array(loop) if len(loop) == len(neighbours) else None


def vertex_normals(xyz, tris):
    """Angle-weighted unit normals at the vertices of a set of triangles."""
    unit = area_vectors(xyz, tris)
    unit /= np.linalg.norm(unit, axis=1)[:, None]
    normals = np.zeros_like(xyz)
    for k in range(3):
        u = xyz[tris[:, (k + 1) % 3]] - xyz[tris[:, k]]
        v = xyz[tris[:, (k + 2) % 3]] - xyz[tris[:, k]]
        cosine = np.einsum("ij,ij->i", u, v) / (np.linalg.norm(u, axis=1)
                                                * np.linalg.norm(v, axis=1))
        np.add.at(normals, tris[:, k], np.arccos(np.clip(cosine, -1, 1))[:, None] * unit)
    length = np.linalg.norm(normals, axis=1)
    length[length == 0] = 1.0
    return normals / length[:, None]


# ----------------------------------------------------------------------------
# Labels
# ----------------------------------------------------------------------------

def label_boundary(xyz, tris, openings, neck=None):
    """Label the boundary triangles of a generated mesh.

    A triangle with its three vertices in the plane of an opening and within its
    radius belongs to that opening. The other triangles are wall. With
    neck = (point, unit normal, apex), the wall of the sac is the set of wall
    triangles whose centroids lie beyond the plane through the point and which are
    connected, across edges, to the one nearest to the apex of the dome.
    """
    refs = np.full(len(tris), ARTERY_WALL)
    for label, (centre, axis, diameter) in openings.items():
        offset = xyz - centre
        height = offset @ axis
        radius = np.linalg.norm(offset - height[:, None] * axis, axis=1)
        on_cap = ((np.abs(height) <= GEOMETRY_TOLERANCE * diameter)
                  & (radius <= (0.5 + GEOMETRY_TOLERANCE) * diameter))
        refs[on_cap[tris].all(axis=1)] = label
    if neck is None:
        return refs

    point, normal, apex = neck
    centroids = xyz[tris].mean(axis=1)
    beyond = np.flatnonzero((refs == ARTERY_WALL) & ((centroids - point) @ normal > 0))
    # Flood the triangles beyond the plane from the apex of the dome, across edges.
    by_edge = {}
    for local, tri in enumerate(tris[beyond].tolist()):
        for k in range(3):
            by_edge.setdefault(frozenset((tri[k], tri[(k + 1) % 3])), []).append(local)
    seed = int(np.argmin(np.linalg.norm(centroids[beyond] - apex, axis=1)))
    sac, front = {seed}, [seed]
    while front:
        tri = tris[beyond[front.pop()]].tolist()
        for k in range(3):
            for other in by_edge[frozenset((tri[k], tri[(k + 1) % 3]))]:
                if other not in sac:
                    sac.add(other)
                    front.append(other)
    refs[beyond[sorted(sac)]] = SAC_WALL
    return refs


# ----------------------------------------------------------------------------
# Verification and report
# ----------------------------------------------------------------------------

def opening_report(xyz, tris, refs, label):
    """Centre, outward axis, area, planarity and rim of the cap with a label."""
    cap = tris[refs == label]
    vectors = area_vectors(xyz, cap)
    areas = np.linalg.norm(vectors, axis=1)
    area = areas.sum()
    centre = (areas[:, None] * xyz[cap].mean(axis=1)).sum(axis=0) / area
    axis = vectors.sum(axis=0)
    axis /= np.linalg.norm(axis)
    diameter = math.sqrt(4 * area / math.pi)
    vertices = np.unique(cap)
    planarity = np.abs((xyz[vertices] - centre) @ axis).max() / diameter
    rim = np.unique(interface_edges(tris, refs == label, refs != label, len(xyz)))
    offset = xyz[rim] - centre
    radius = np.linalg.norm(offset - np.outer(offset @ axis, axis), axis=1)
    return dict(centre=centre.tolist(), axis=axis.tolist(), area=area,
                equivalent_diameter=diameter, planarity=planarity,
                rim_vertices=len(rim), rim_radius_min=radius.min(),
                rim_radius_max=radius.max()), vertices


def neck_report(xyz, tris, refs):
    """Plane of the neck loop and the sac beyond it, or None without a single loop.

    The loop is the set of edges between the wall of the artery and that of the
    sac. Its plane passes through the centroid c0 of the loop, weighted by the
    lengths of the edges, with the normal of the area vector of the loop, turned
    towards the sac. The volume of the sac is that of the surface closed by the
    fan of triangles from c0 to the loop, V = (1/3) sum (x_c - c0) . n A.
    """
    sac = tris[refs == SAC_WALL]
    loop = ordered_loop(interface_edges(tris, refs == SAC_WALL, refs == ARTERY_WALL,
                                        len(xyz)))
    if loop is None:
        return None
    start, end = xyz[loop], xyz[np.roll(loop, -1)]
    length = np.linalg.norm(end - start, axis=1)
    c0 = (length[:, None] * (start + end) / 2).sum(axis=0) / length.sum()
    area_vector = np.cross(start - c0, end - c0).sum(axis=0) / 2
    vectors = area_vectors(xyz, sac)
    if area_vector @ vectors.sum(axis=0) < 0:
        area_vector = -area_vector
    area = np.linalg.norm(area_vector)
    normal = area_vector / area
    diameter = math.sqrt(4 * area / math.pi)
    volume = np.einsum("ij,ij->", xyz[sac].mean(axis=1) - c0, vectors) / 3
    return dict(centre=c0.tolist(), normal=normal.tolist(), area=area,
                equivalent_diameter=diameter, loop_vertices=len(loop),
                planarity=np.abs((start - c0) @ normal).max() / diameter,
                sac_area=np.linalg.norm(vectors, axis=1).sum(), sac_volume=volume)


def offset_report(xyz, wall, distance):
    """Outward offset of the wall along its vertex normals, as a shell extrudes it.

    Counts the wall triangles whose offset copy is reversed or whose prism, the
    triangle with its copy, has a non-positive Jacobian at one of its six corners.
    The radius of concave curvature is the smallest -1 / k over the wall edges,
    with the normal curvature k = (n_j - n_i) . (x_j - x_i) / |x_j - x_i|^2 of an
    edge, negative where the outward normals converge. It is None without such
    an edge.
    """
    normals = vertex_normals(xyz, wall)
    moved = xyz + distance * normals
    below = [xyz[wall[:, k]] for k in range(3)]
    above = [moved[wall[:, k]] for k in range(3)]
    base = np.cross(below[1] - below[0], below[2] - below[0])
    top = np.cross(above[1] - above[0], above[2] - above[0])
    folded = np.einsum("ij,ij->i", base, top) <= 0
    for k in range(3):
        rise = above[k] - below[k]
        folded |= np.einsum("ij,ij->i", base, rise) <= 0
        folded |= np.einsum("ij,ij->i", top, rise) <= 0

    edges, _ = unique_edges(wall, len(xyz))
    chord = xyz[edges[:, 1]] - xyz[edges[:, 0]]
    curvature = (np.einsum("ij,ij->i", normals[edges[:, 1]] - normals[edges[:, 0]], chord)
                 / np.einsum("ij,ij->i", chord, chord))
    radius = -1 / curvature.min() if curvature.min() < 0 else None
    return dict(distance=distance, folded_triangles=int(folded.sum()),
                min_concave_curvature_radius=radius)


def boundary_checks(xyz, tets, tris):
    """Compare the triangles with the boundary faces of the tetrahedra.

    Returns the checks of the boundary and its Euler characteristic.
    """
    n = len(xyz)
    faces = boundary_faces(xyz, tets)
    face_key = face_keys(faces, n)
    order = np.argsort(face_key)
    tri_key = face_keys(tris, n)
    slot = np.minimum(np.searchsorted(face_key[order], tri_key), len(faces) - 1)
    matched = face_key[order][slot] == tri_key
    outward = np.einsum("ij,ij->i", area_vectors(xyz, tris),
                        area_vectors(xyz, faces[order][slot])) > 0
    # In a closed and consistently oriented surface every edge belongs to two
    # triangles, which run along it in opposite directions.
    edges, count = unique_edges(tris, n)
    directed = tris[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    checks = dict(
        triangles_are_the_boundary_faces=bool(
            matched.all() and len(tris) == len(faces)
            and len(np.unique(tri_key)) == len(tris)),
        outward_triangles=bool((outward & matched).all()),
        closed_manifold_boundary=bool(
            (count == 2).all()
            and len(np.unique(directed[:, 0] * n + directed[:, 1])) == len(directed)))
    return checks, len(np.unique(tris)) - len(edges) + len(tris)


def cap_checks(xyz, tris, refs, tolerance):
    """Report the openings; check their planarity and that the wall avoids them.

    A cap is planar when its vertices lie within tolerance times its equivalent
    diameter of its plane. A wall vertex must not lie in the disc of a cap unless
    it is on its rim.
    """
    is_wall = np.isin(refs, (ARTERY_WALL, SAC_WALL))
    wall_vertices = np.unique(tris[is_wall])
    openings, planar, clear = {}, True, True
    for label in np.unique(refs[~is_wall]).tolist():
        opening, cap_vertices = opening_report(xyz, tris, refs, label)
        openings[str(label)] = opening
        planar &= bool(opening["planarity"] <= tolerance)
        others = np.setdiff1d(wall_vertices, cap_vertices)
        offset = xyz[others] - np.array(opening["centre"])
        axis = np.array(opening["axis"])
        height = offset @ axis
        radius = np.linalg.norm(offset - height[:, None] * axis, axis=1)
        inside = ((np.abs(height) <= tolerance * opening["equivalent_diameter"])
                  & (radius < opening["rim_radius_max"]))
        clear &= not inside.any()
    return openings, dict(planar_caps=planar, no_wall_vertex_inside_a_cap=clear)


def analyse(xyz, tets, tris, refs, shape, args, nominal=None):
    """Verify a labelled mesh; return its report and the dictionary of the checks.

    With nominal, the dimensions of a generated geometry, the report compares the
    mesh with the exact values and the checks include those of a generated mesh.
    """
    volumes = tet_volumes(xyz, tets)
    checks = dict(positive_tetrahedra=bool((volumes > 0).all()),
                  all_vertices_in_tetrahedra=len(np.unique(tets)) == len(xyz))
    boundary, euler = boundary_checks(xyz, tets, tris)
    checks.update(boundary)
    present = sorted(int(label) for label in np.unique(refs))
    checks["expected_labels"] = present == sorted(EXPECTED_LABELS[shape])

    # The divergence theorem gives the volume of the lumen from its boundary.
    vectors = area_vectors(xyz, tris)
    areas = np.linalg.norm(vectors, axis=1)
    lumen = volumes.sum()
    divergence = np.einsum("ij,ij->", xyz[tris].mean(axis=1), vectors) / 3
    checks["volume_matches_boundary_flux"] = bool(
        abs(divergence - lumen) <= GEOMETRY_TOLERANCE * abs(lumen))

    quality, dihedral, lengths = tet_measures(xyz, tets)
    mesh_edges = np.unique(np.sort(tets[:, TET_EDGES].reshape(-1, 2), axis=1), axis=0)
    mean_edge = np.linalg.norm(xyz[mesh_edges[:, 1]] - xyz[mesh_edges[:, 0]],
                               axis=1).mean()
    checks["tetrahedron_quality"] = bool(quality.min() >= args.min_quality)
    openings, caps = cap_checks(xyz, tris, refs, args.cap_tolerance)
    checks.update(caps)
    report = dict(
        units="mm", shape=shape, labels=LABELS,
        counts=dict(vertices=len(xyz), tetrahedra=len(tets), triangles=len(tris),
                    triangles_per_label={str(label): int((refs == label).sum())
                                         for label in present}),
        area_per_label={str(label): areas[refs == label].sum() for label in present},
        lumen_volume=lumen, lumen_volume_from_boundary=divergence,
        boundary_euler_characteristic=euler,
        quality=dict(min=quality.min(), mean=quality.mean(),
                     min_dihedral_angle_deg=dihedral.min(),
                     shortest_edge=lengths.min(), longest_edge=lengths.max(),
                     mean_edge=mean_edge),
        openings=openings)

    neck = None
    if SAC_WALL in present and ARTERY_WALL in present:
        neck = neck_report(xyz, tris, refs)
        checks["single_neck_loop"] = neck is not None
        if neck is not None:
            report["neck"] = neck
    is_wall = np.isin(refs, (ARTERY_WALL, SAC_WALL))
    if is_wall.any():
        report["wall_offset"] = offset_report(xyz, tris[is_wall], args.wall_offset)
        checks["wall_offset_without_folds"] = (
            report["wall_offset"]["folded_triangles"] == 0)

    if nominal is not None:
        checks.update(generated_checks(report, neck, euler, nominal))
        measured = dict(lumen_volume=lumen, wall_area=areas[is_wall].sum(),
                        inlet_area=areas[refs == INLET].sum())
        if neck is not None:
            measured.update(neck_area=neck["area"], sac_area=neck["sac_area"],
                            sac_volume=neck["sac_volume"])
        report["exact"] = {
            name: dict(mesh=measured[name], exact=exact,
                       relative_difference=measured[name] / exact - 1)
            for name, exact in nominal["exact"].items()}
    return report, checks


def generated_checks(report, neck, euler, nominal):
    """Checks of a generated mesh against the dimensions of its geometry."""
    circular = True
    for label, (centre, axis, diameter) in nominal["openings"].items():
        opening = report["openings"].get(str(label))
        if opening is None:
            continue
        tolerance = GEOMETRY_TOLERANCE * diameter
        circular &= (abs(opening["rim_radius_min"] - diameter / 2) <= tolerance
                     and abs(opening["rim_radius_max"] - diameter / 2) <= tolerance
                     and np.abs(np.array(opening["centre"]) - centre).max() <= tolerance
                     and np.abs(np.array(opening["axis"]) - axis).max()
                     <= GEOMETRY_TOLERANCE)
    checks = {"circular_rims": bool(circular), "boundary_is_a_sphere": euler == 2}
    if "neck" in nominal and neck is not None:
        checks["neck_loop_in_the_neck_plane"] = bool(
            abs(neck["centre"][2] - nominal["neck"][0][2])
            <= GEOMETRY_TOLERANCE * neck["equivalent_diameter"]
            and neck["planarity"] <= GEOMETRY_TOLERANCE)
    return checks


def print_report(report, checks):
    """Print a summary of the report and the result of every check."""
    counts, quality = report["counts"], report["quality"]
    print(f"shape {report['shape']}: {counts['vertices']} vertices, "
          f"{counts['tetrahedra']} tetrahedra, {counts['triangles']} triangles")
    print(f"lumen volume {report['lumen_volume']:.6f} mm^3")
    for label, area in report["area_per_label"].items():
        print(f"  label {label}: {counts['triangles_per_label'][label]:7d} triangles, "
              f"area {area:.6f} mm^2")
    print(f"quality 3 r_in / r_circ: min {quality['min']:.4f}, mean "
          f"{quality['mean']:.4f}; min dihedral angle "
          f"{quality['min_dihedral_angle_deg']:.2f} deg; edges from "
          f"{quality['shortest_edge']:.4f} to {quality['longest_edge']:.4f} mm, "
          f"mean {quality['mean_edge']:.4f} mm")
    for label, opening in report["openings"].items():
        print(f"  opening {label}: centre "
              + " ".join(f"{v:.6f}" for v in opening["centre"]) + ", axis "
              + " ".join(f"{v:.6f}" for v in opening["axis"])
              + f", area {opening['area']:.6f}, equivalent diameter "
              f"{opening['equivalent_diameter']:.6f}, planarity "
              f"{opening['planarity']:.1e}")
    if "neck" in report:
        neck = report["neck"]
        print("neck plane through " + " ".join(f"{v:.6f}" for v in neck["centre"])
              + ", normal " + " ".join(f"{v:.6f}" for v in neck["normal"])
              + f", equivalent diameter {neck['equivalent_diameter']:.6f}")
        print(f"sac: area {neck['sac_area']:.6f} mm^2, volume "
              f"{neck['sac_volume']:.6f} mm^3")
    if "wall_offset" in report:
        offset = report["wall_offset"]
        radius = offset["min_concave_curvature_radius"]
        print(f"offset of the wall by {offset['distance']:g} mm: "
              f"{offset['folded_triangles']} folded triangles; smallest radius of "
              "concave curvature "
              + ("none" if radius is None else f"{radius:.4f} mm"))
    for name, value in report.get("exact", {}).items():
        print(f"  {name}: mesh {value['mesh']:.6f}, exact {value['exact']:.6f}, "
              f"relative difference {value['relative_difference']:+.3e}")
    for name, passed in checks.items():
        print(f"  [{'ok' if passed else 'FAILED'}] {name}")


# ----------------------------------------------------------------------------
# MEDIT files
# ----------------------------------------------------------------------------

# Number of integers of an entry in the sections that the reader skips.
SKIPPED_SECTIONS = {"Edges": 3, "Corners": 1, "Ridges": 1, "RequiredVertices": 1,
                    "RequiredEdges": 1, "RequiredTriangles": 1}


def write_medit(path, xyz, tets, tris, refs):
    """Write a MEDIT text file; the indices in the arrays start at zero."""
    with open(path, "w") as out:
        out.write("MeshVersionFormatted 2\n\nDimension 3\n")
        out.write(f"\nVertices\n{len(xyz)}\n")
        np.savetxt(out, xyz, fmt="%.17g %.17g %.17g 0")
        out.write(f"\nTriangles\n{len(tris)}\n")
        np.savetxt(out, np.column_stack([tris + 1, refs]), fmt="%d")
        out.write(f"\nTetrahedra\n{len(tets)}\n")
        np.savetxt(out, np.column_stack([tets + 1, np.full(len(tets), LUMEN)]), fmt="%d")
        out.write("\nEnd\n")


def read_medit(path):
    """Read vertices, tetrahedra, triangles and their references from a MEDIT file."""
    with open(path) as source:
        tokens = [token for line in source for token in line.split("#")[0].split()]
    sections, position = {}, 0

    def block(width, dtype):
        nonlocal position
        count = int(tokens[position])
        position += 1
        values = np.array(tokens[position:position + count * width], dtype=dtype)
        position += count * width
        return values.reshape(count, width)

    while position < len(tokens):
        keyword = tokens[position]
        position += 1
        if keyword == "End":
            break
        if keyword == "MeshVersionFormatted":
            position += 1
        elif keyword == "Dimension":
            if tokens[position] != "3":
                raise MeshError(f"{path}: the mesh must have Dimension 3")
            position += 1
        elif keyword == "Vertices":
            sections[keyword] = block(4, float)
        elif keyword == "Triangles":
            sections[keyword] = block(4, np.int64)
        elif keyword == "Tetrahedra":
            sections[keyword] = block(5, np.int64)
        elif keyword in SKIPPED_SECTIONS:
            block(SKIPPED_SECTIONS[keyword], np.int64)
        else:
            raise MeshError(f"{path}: unsupported section {keyword}")
    missing = [key for key in ("Vertices", "Triangles", "Tetrahedra")
               if key not in sections]
    if missing:
        raise MeshError(f"{path}: missing section " + ", ".join(missing))
    xyz = sections["Vertices"][:, :3]
    tets = sections["Tetrahedra"][:, :4] - 1
    tris = sections["Triangles"][:, :3] - 1
    if min(tets.min(), tris.min()) < 0 or max(tets.max(), tris.max()) >= len(xyz):
        raise MeshError(f"{path}: an element refers to a vertex that does not exist")
    return xyz, tets, tris, sections["Triangles"][:, 3]


# ----------------------------------------------------------------------------
# Command line
# ----------------------------------------------------------------------------

def parse_arguments():
    """Parse the command line."""
    parser = argparse.ArgumentParser(
        description="Generate or verify a lumen mesh of the aneurysm solvers "
                    "(MEDIT text, millimetres).")
    parser.add_argument("--shape", choices=sorted(EXPECTED_LABELS), default="bifurcation")
    parser.add_argument("--out", help="MEDIT file to write; the report goes to OUT.json")
    parser.add_argument("--check", metavar="FILE",
                        help="verify this MEDIT file instead of generating a mesh")
    parser.add_argument("--json", help="path of the report, instead of OUT.json")
    parser.add_argument("--D", type=float, default=4.0, help="diameter of the parent")
    parser.add_argument("--Lp", type=float, default=20.0, help="length of the parent")
    parser.add_argument("--Dd", type=float, default=3.0, help="diameter of the branches")
    parser.add_argument("--Ld", type=float, default=16.0, help="length of the branches")
    parser.add_argument("--angle", type=float, default=55.0,
                        help="angle between a branch and the +z axis, in degrees")
    parser.add_argument("--Ds", type=float, default=7.0, help="diameter of the sac")
    parser.add_argument("--neck", type=float, default=4.0, help="diameter of the neck")
    parser.add_argument("--fillet", type=float, default=1.2,
                        help="radius of the fillets; keep it above the wall thickness")
    parser.add_argument("--length", type=float, default=50.0, help="length of the tube")
    parser.add_argument("--h", type=float, default=0.5, help="target edge length")
    parser.add_argument("--h-sac", type=float, help="target edge length on the sac")
    parser.add_argument("--seed", type=int, default=1, help="Mesh.RandomSeed of Gmsh")
    parser.add_argument("--wall-offset", type=float, default=0.6,
                        help="distance of the offset test of the wall")
    parser.add_argument("--cap-tolerance", type=float, default=1e-9,
                        help="planarity of a cap, relative to its equivalent diameter")
    parser.add_argument("--min-quality", type=float, default=0.1,
                        help="smallest quality 3 r_in / r_circ of a tetrahedron")
    args = parser.parse_args()
    if (args.out is None) == (args.check is None):
        parser.error("give either --out or --check")
    return args


def tube_nominal(args):
    """Nominal openings, exact measures and parameters of the tube."""
    if min(args.D, args.length) <= 0:
        raise MeshError("--D and --length must be positive")
    axis = np.array([0.0, 0.0, 1.0])
    nominal = dict(
        openings={INLET: (np.zeros(3), -axis, args.D),
                  OUTLET_A: (args.length * axis, axis, args.D)},
        exact=dict(lumen_volume=math.pi * args.D ** 2 * args.length / 4,
                   wall_area=math.pi * args.D * args.length,
                   inlet_area=math.pi * args.D ** 2 / 4))
    return nominal, dict(D=args.D, length=args.length), {}


def bifurcation_nominal(args, lay):
    """Nominal openings and neck, exact measures and parameters of the bifurcation."""
    axis = np.array([0.0, 0.0, 1.0])
    nominal = dict(
        openings=lay["openings"],
        neck=(lay["z_neck"] * axis, axis, (lay["z_c"] + lay["Rs"]) * axis),
        exact=dict(neck_area=math.pi * lay["rn"] ** 2, sac_area=lay["sac_area_exact"],
                   sac_volume=lay["sac_volume_exact"]))
    parameters = {key: getattr(args, key)
                  for key in ("D", "Lp", "Dd", "Ld", "angle", "Ds", "neck", "fillet")}
    geometry = dict(neck_plane_z=lay["z_neck"], sac_centre=[0.0, 0.0, lay["z_c"]],
                    crease_top_z=lay["z_crease_top"], taper_start_z=lay["z_taper"],
                    dome_branch_gap=lay["dome_branch_gap"])
    return nominal, parameters, geometry


def generate_and_analyse(args):
    """Generate, orient, label and verify a mesh; return it with report and checks."""
    if args.h <= 0 or (args.h_sac is not None and args.h_sac <= 0):
        raise MeshError("--h and --h-sac must be positive")
    if args.shape == "tube":
        lay = None
        nominal, parameters, geometry = tube_nominal(args)
    else:
        lay = bifurcation_layout(args)
        nominal, parameters, geometry = bifurcation_nominal(args, lay)
    parameters.update(h=args.h, h_sac=args.h_sac, seed=args.seed)

    xyz, tets, generation = generate(args, lay)
    # Give every tetrahedron a positive volume in the order of its vertices.
    negative = tet_volumes(xyz, tets) < 0
    tets[negative] = tets[negative][:, [1, 0, 2, 3]]
    tris = boundary_faces(xyz, tets)
    refs = label_boundary(xyz, tris, nominal["openings"], nominal.get("neck"))
    report, checks = analyse(xyz, tets, tris, refs, args.shape, args, nominal)
    report.update(file=args.out, parameters=parameters, geometry=geometry,
                  generation=generation)
    return (xyz, tets, tris, refs), report, checks


def main():
    """Generate a mesh and write it if it passes the checks, or check a file."""
    args = parse_arguments()
    if args.check is not None:
        report, checks = analyse(*read_medit(args.check), args.shape, args)
        report["file"] = args.check
        json_path = args.json
    else:
        mesh, report, checks = generate_and_analyse(args)
        json_path = args.out + ".json" if args.json is None else args.json
    report["checks"] = checks
    report["passed"] = all(checks.values())
    print_report(report, checks)
    if not report["passed"]:
        failed = ", ".join(name for name, passed in checks.items() if not passed)
        print(f"ERROR: the mesh fails the checks {failed}"
              + ("" if args.check is not None else "; nothing was written"),
              file=sys.stderr)
        return 1
    if args.check is None:
        write_medit(args.out, *mesh)
        print(f"wrote {args.out}")
    if json_path is not None:
        with open(json_path, "w") as out:
            json.dump(report, out, indent=2, default=float)
            out.write("\n")
        print(f"wrote {json_path}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except MeshError as error:
        sys.exit(f"ERROR: {error}")
