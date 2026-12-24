#!/usr/bin/env python3
"""Write a conforming synthetic coronary (lumen and wall) in MEDIT format.

The meshes shipped with the coronary examples need Git LFS. This tube carries the
same attributes, so every coronary FSI driver runs on it:

  python3 dev/fsi/coronary_tube.py OUT p2p1    FSIFluid.mesh, FSISolid.mesh
  python3 dev/fsi/coronary_tube.py OUT p1p1    Stenosis80.mesh, Prismatic80.mesh
  python3 dev/fsi/coronary_tube.py OUT merged  MergedFSI.mesh

OUT is usually <run>/resources/examples/Heart/CoronaryArtery, and the drivers run
from <run>/bin. Lengths are in millimetres.
"""
import argparse
import math

parser = argparse.ArgumentParser(description=__doc__,
    formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("out")
parser.add_argument("variant", choices=("p2p1", "p1p1", "merged"))
parser.add_argument("divisions", nargs="*", type=int, default=[2, 8, 6, 1],
    help="lumen radial, circumferential, axial and wall radial cells")
arguments = parser.parse_args()
out, var = arguments.out, arguments.variant
nr, nt, nz, nw = arguments.divisions
R, T, L = 1.5, 0.5, 12.0
FL = dict(fsi=2, inlet=4, out=[7, 8, 9, 10, 14, 15])
SO = {
    "p2p1": dict(fsi=2, inlet=17, out=[18, 19, 20, 21, 22, 31], outer=3, contact=110),
    "p1p1": dict(fsi=1, inlet=150, out=[151, 152, 153, 154, 155, 156], outer=2,
        contact=101),
    "merged": dict(fsi=2, inlet=17, out=[17] * 6, outer=3, contact=3),
}[var]


def tri_disk():
    P=[(0.,0.)];tr=[];ring=[[0]]
    for r in range(1,nr+1):
        ring.append(list(range(len(P),len(P)+nt)));P+=[(r/nr*R,2*math.pi*t/nt) for t in range(nt)]
    for t in range(nt): tr.append((0,ring[1][t],ring[1][(t+1)%nt]))
    for r in range(1,nr):
        a,b=ring[r],ring[r+1]
        for t in range(nt):
            u=(t+1)%nt; tr+=[(a[t],b[t],b[u]),(a[t],b[u],a[u])]
    return P,tr
def tri_ann():
    P=[];tr=[]
    for w in range(nw+1): P+=[(R+T*w/nw,2*math.pi*t/nt) for t in range(nt)]
    for w in range(nw):
        for t in range(nt):
            u=(t+1)%nt;a,b,c,d=w*nt+t,w*nt+u,(w+1)*nt+t,(w+1)*nt+u; tr+=[(a,c,d),(a,d,b)]
    return P,tr
def build(P,tr,att,solid):
    N=len(P);V=[];K=[]
    for k in range(nz+1):
        for r,th in P:
            V.append((r*math.cos(th),r*math.sin(th),L*k/nz));K.append((k,round(th,9),round(r,12)))
    tets=[]
    def quad(a,b,c,d): # returns True when diagonal is a-c
        return min((K[a],0),(K[c],0))<min((K[b],0),(K[d],0))
    for k in range(nz):
        for t in tr:
            v=[i+k*N for i in t]+[i+(k+1)*N for i in t]
            m=min(range(6),key=lambda i:K[v[i]])
            rot={0:[0,1,2,3,4,5],1:[1,2,0,4,5,3],2:[2,0,1,5,3,4],3:[3,5,4,0,2,1],4:[4,3,5,1,0,2],5:[5,4,3,2,1,0]}[m]
            p=[v[i] for i in rot]
            if min(K[p[1]],K[p[5]])<min(K[p[2]],K[p[4]]): q=[(0,1,2,5),(0,1,5,4),(0,4,5,3)]
            else: q=[(0,1,2,4),(0,4,2,5),(0,4,5,3)]
            for a in q:
                x=[p[i] for i in a]
                A=[V[i] for i in x];e=[[A[j][c]-A[0][c] for c in range(3)] for j in (1,2,3)]
                det=(e[0][0]*(e[1][1]*e[2][2]-e[1][2]*e[2][1])-e[0][1]*(e[1][0]*e[2][2]-e[1][2]*e[2][0])+e[0][2]*(e[1][0]*e[2][1]-e[1][1]*e[2][0]))
                assert abs(det)>1e-9
                if det<0:x[0],x[1]=x[1],x[0]
                tets.append(x)
    cnt={}
    for x in tets:
        for f in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)):
            fs=tuple(x[i] for i in f);s=tuple(sorted(fs));cnt.setdefault(s,[]).append(fs)
    assert max(len(v) for v in cnt.values())==2
    F=[]
    for s,v in cnt.items():
        if len(v)!=1: continue
        zs=[V[i][2] for i in s];rs=[math.hypot(*V[i][:2]) for i in s]
        cx=sum(V[i][0] for i in s)/3;cy=sum(V[i][1] for i in s)/3
        if max(zs)<1e-9:a=att['inlet']
        elif min(zs)>L-1e-9:a=att['out'][int((math.atan2(cy,cx)%(2*math.pi))/(math.pi/3))%6]
        elif solid and min(rs)>R+T-1e-9:
            zc=sum(zs)/3;a=att['contact'] if (cx>0.8*(R+T) and abs(zc-L/2)<L/nz) else att['outer']
        else:a=att['fsi']
        F.append((*v[0],a))
    return V,tets,F
def write(fn,V,T4,F,ref):
    with open(fn,'w') as f:
        f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n"%len(V))
        for v in V:f.write("%.16e %.16e %.16e 0\n"%v)
        f.write("Tetrahedra\n%d\n"%len(T4))
        for t in T4:f.write("%d %d %d %d %d\n"%(*[i+1 for i in t],ref))
        f.write("Triangles\n%d\n"%len(F))
        for t in F:f.write("%d %d %d %d\n"%(t[0]+1,t[1]+1,t[2]+1,t[3]))
        f.write("End\n")


def write(name, V, cells, faces):
    with open(f"{out}/{name}.mesh", "w", encoding="ascii") as f:
        f.write("MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n" % len(V))
        for v in V:
            f.write("%.16e %.16e %.16e 0\n" % v)
        f.write("Tetrahedra\n%d\n" % len(cells))
        for t, a in cells:
            f.write("%d %d %d %d %d\n" % (*[i + 1 for i in t], a))
        f.write("Triangles\n%d\n" % len(faces))
        for t, a in faces:
            f.write("%d %d %d %d\n" % (*[i + 1 for i in t], a))
        f.write("End\n")
    print(name, len(V), "vertices", len(cells), "cells", len(faces), "faces")


parts = [(build(*tri_disk(), FL, False), 1), (build(*tri_ann(), SO, True), 2)]
if var != "merged":
    names = ("FSIFluid", "FSISolid") if var == "p2p1" else ("Stenosis80", "Prismatic80")
    for name, ((V, cells, F), ref) in zip(names, parts):
        write(name, V, [(t, ref) for t in cells], [(f[:3], f[3]) for f in F])
else:
    index, V, cells, faces = {}, [], [], {}

    def merge(v):
        key = tuple(round(x, 9) for x in v)
        if key not in index:
            index[key] = len(V)
            V.append(v)
        return index[key]

    for (W, C, F), ref in parts:
        cells += [([merge(W[i]) for i in t], ref) for t in C]
        for f in F:
            t = [merge(W[i]) for i in f[:3]]
            faces.setdefault(tuple(sorted(t)), (t, f[3]))
    write("MergedFSI", V, cells, faces.values())
