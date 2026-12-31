# Prism boundary layer on a spherical wall patch (double curvature, prism axes along the wall normal).
# Level k halves every length: n*2^k wall cells per direction, nl*2^k layers, h1/2^k, q^(1/2^k).
# 2d: cylindrical wall (axis z), quadrangles in the plane, one layer of hexahedra (z faces untagged).
# 2dtri: same with each quadrangle cut along a random diagonal (prisms); tet: each 3d prism cut in 3 conforming tetrahedra
# usage: python3 mesh_bl.py <level> <out.msh> [2d|2dtri|tet]   (prints R and the layer thickness)
import sys
import numpy as np
import gmsh

lev, out = int(sys.argv[1]), sys.argv[2]
mode = sys.argv[3] if len(sys.argv) > 3 else ""
two_d = mode in ("2d", "2dtri")
R, n, nl, h1, q = 0.05, 8*2**lev, 10*2**lev, 2.0e-5/2**lev, 1.4**(1.0/2**lev)
th = np.linspace(0.6, 1.0, n + 1)
ph = np.linspace(-0.2, 0.2, n + 1)
T, P = np.meshgrid(th, ph, indexing="ij")
rng = np.random.default_rng(1)
j = 0.25*(th[1] - th[0])
T[1:-1, 1:-1] += rng.uniform(-j, j, (n - 1, n - 1))
P[1:-1, 1:-1] += rng.uniform(-j, j, (n - 1, n - 1))
r = R + np.concatenate(([0.0], np.cumsum(h1*q**np.arange(nl))))


def write(nodes, elems):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("bl")
    for dim, tag in ((3, 1), (2, 1), (2, 2)):
        gmsh.model.addDiscreteEntity(dim, tag)
    gmsh.model.mesh.addNodes(3, 1, list(range(1, len(nodes) + 1)), nodes.flatten().tolist())
    ne = 1
    for dim, tag, typ, conn, nn in elems:
        m = len(conn)//nn
        gmsh.model.mesh.addElements(dim, tag, [typ], [list(range(ne, ne + m))], [conn])
        ne += m
    gmsh.model.addPhysicalGroup(3, [1], name="fluid")
    gmsh.model.addPhysicalGroup(2, [1], name="wall_surf")
    gmsh.model.addPhysicalGroup(2, [2], name="side_surf")
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(out)
    gmsh.finalize()
    print(R, r[-1] - R)

if two_d:
    dz = 0.25*(th[1] - th[0])*R
    a = th.copy()
    a[1:-1] += rng.uniform(-j, j, n - 1)
    def mid(i, l, z):
        return 1 + z*(n + 1)*(nl + 1) + l*(n + 1) + i
    nodes = np.array([[r[l]*np.cos(a[i]), r[l]*np.sin(a[i]), z*dz]
                      for z in range(2) for l in range(nl + 1) for i in range(n + 1)])
    hexa, pri, wall, side = [], [], [], []
    for l in range(nl):
        for i in range(n):
            q4 = [mid(i, l, 0), mid(i, l + 1, 0), mid(i + 1, l + 1, 0), mid(i + 1, l, 0)]   # counterclockwise seen from +z
            hexa += q4 + [v + (n + 1)*(nl + 1) for v in q4]
            for t3 in ([q4[0], q4[1], q4[2]], [q4[0], q4[2], q4[3]]) if rng.random() < 0.5 else ([q4[0], q4[1], q4[3]], [q4[1], q4[2], q4[3]]):
                pri += t3 + [v + (n + 1)*(nl + 1) for v in t3]
    for i in range(n):
        wall += [mid(i, 0, 0), mid(i + 1, 0, 0), mid(i + 1, 0, 1), mid(i, 0, 1)]
        side += [mid(i, nl, 0), mid(i + 1, nl, 0), mid(i + 1, nl, 1), mid(i, nl, 1)]
    for l in range(nl):
        for i in (0, n):
            side += [mid(i, l, 0), mid(i, l + 1, 0), mid(i, l + 1, 1), mid(i, l, 1)]
    vol = (3, 1, 6, pri, 6) if mode == "2dtri" else (3, 1, 5, hexa, 8)
    write(nodes, (vol, (2, 1, 3, wall, 4), (2, 2, 3, side, 4)))
    sys.exit(0)

def nid(i, k, l):
    return 1 + l*(n + 1)**2 + i*(n + 1) + k

xyz = []
for l in range(nl + 1):
    for i in range(n + 1):
        for k in range(n + 1):
            t, p = T[i, k], P[i, k]
            xyz += [r[l]*np.sin(t)*np.cos(p), r[l]*np.sin(t)*np.sin(p), r[l]*np.cos(t)]
xyz = np.array(xyz).reshape(-1, 3)

# wall triangles, random diagonal, normal pointing away from the wall
tris = []
for i in range(n):
    for k in range(n):
        a, b, c, d = (i, k), (i + 1, k), (i + 1, k + 1), (i, k + 1)
        for tr in ([a, b, c], [a, c, d]) if rng.random() < 0.5 else ([a, b, d], [b, c, d]):
            ids = [nid(*v, 0) for v in tr]
            x = xyz[np.array(ids) - 1]
            if np.dot(np.cross(x[1] - x[0], x[2] - x[0]), x[0]) < 0.0:
                tr = [tr[0], tr[2], tr[1]]
            tris.append(tr)

prisms, wall, outer, side = [], [], [], []
for tr in tris:
    wall += [nid(*tr[0], 0), nid(*tr[2], 0), nid(*tr[1], 0)]
    outer += [nid(*v, nl) for v in tr]
    for l in range(nl):
        prisms += [nid(*v, l) for v in tr] + [nid(*v, l + 1) for v in tr]
edges = [((i, 0), (i + 1, 0)) for i in range(n)] + [((i, n), (i + 1, n)) for i in range(n)] \
    + [((0, k), (0, k + 1)) for k in range(n)] + [((n, k), (n, k + 1)) for k in range(n)]
for a, b in edges:
    for l in range(nl):
        side += [nid(*a, l), nid(*b, l), nid(*b, l + 1), nid(*a, l + 1)]

if mode == "tet":
    # quad face diagonals from the lower-index wall vertex at layer l to the other at layer l+1: conforming
    tets, side = [], []
    for tr in tris:
        a, b, c = sorted(tr, key=lambda v: v[0]*(n + 1) + v[1])
        for l in range(nl):
            for t4 in ([(a, l), (b, l), (c, l), (c, l + 1)], [(a, l), (b, l), (b, l + 1), (c, l + 1)],
                       [(a, l), (a, l + 1), (b, l + 1), (c, l + 1)]):
                ids = [nid(*v, k) for v, k in t4]
                x = xyz[np.array(ids) - 1]
                if np.dot(np.cross(x[1] - x[0], x[2] - x[0]), x[3] - x[0]) < 0.0:
                    ids = [ids[0], ids[2], ids[1], ids[3]]
                tets += ids
    for p, q in edges:
        p, q = sorted((p, q), key=lambda v: v[0]*(n + 1) + v[1])
        for l in range(nl):
            side += [nid(*p, l), nid(*q, l), nid(*q, l + 1)] + [nid(*p, l), nid(*q, l + 1), nid(*p, l + 1)]
    write(xyz, ((3, 1, 4, tets, 4), (2, 1, 2, wall, 3), (2, 2, 2, outer, 3), (2, 2, 2, side, 3)))
    sys.exit(0)
write(xyz, ((3, 1, 6, prisms, 6), (2, 1, 2, wall, 3), (2, 2, 2, outer, 3), (2, 2, 3, side, 4)))
