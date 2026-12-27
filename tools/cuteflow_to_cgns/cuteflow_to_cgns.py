#!/usr/bin/env python3
"""CuteFlow mesh (.txt or .cgns) -> subfv 2D CGNS.

Output: cell_dim=2, phys_dim=3, CoordinateZ = bathymetry, one TRI_3 section,
one BAR_2 section per boundary family with an ElementRange BC_t (EdgeCenter)
named after its family (wall, inflow[_k], outflow[_k]), Manning as FlowSolution.

CuteFlow gives boundaries as node lists; an exterior edge is typed with
CuteFlow's own rules (maillage.cuf boundary_kind, main.cuf):
  both nodes inflow > both outflow > both wall, then wall+inflow/outflow -> wall,
  then any remaining exterior edge -> wall. Every category is counted.

usage: cuteflow_to_cgns.py in.txt|in.cgns out.cgns
"""
import sys, ctypes, os
import numpy as np

# ---------------------------------------------------------------- reading
def read_txt(fn):
    from itertools import islice
    f = open(fn, encoding="latin-1")
    def block(n, dtype):
        a = np.fromstring("".join(islice(f, n)), dtype=np.float64, sep=" ")
        return a.reshape(n, -1).astype(dtype)
    f.readline()                                    # Table coordonee
    nn = int(f.readline().split()[0])
    a = block(nn, np.float64)
    xyz, man_n = a[:, 1:4], a[:, 4]
    assert np.all(a[:, 0] == np.arange(1, nn + 1)), "node ids not 1..n"
    f.readline()                                    # Table connectivite
    ne = int(f.readline().split()[0])
    a = block(ne, np.float64)
    # element labels are not used by CuteFlow (archi.txt has gaps): only reported
    if not np.all(a[:, 0] == np.arange(1, ne + 1)):
        print("  note: element labels are not 1..n (max %d, unique %d) - ignored, as in CuteFlow"
              % (a[:, 0].max(), len(np.unique(a[:, 0]))))
    tri, man_e = a[:, 1:4].astype(np.int64), a[:, 4]
    lists = {}
    for kind in ("inflow", "outflow", "wall"):
        f.readline()                                # Noeuds entree / Sortie / Mur
        hdr = f.readline().split()
        n = int(hdr[0])
        if n == 0:
            lists[kind] = (np.zeros(0, np.int64), np.zeros(0, np.int64))
            continue
        b = block(n, np.int64)
        num = b[:, 1] if b.shape[1] > 1 else np.ones(n, np.int64)
        lists[kind] = (b[:, 0], num)
    return xyz, tri, lists, man_n, man_e


def read_cgns(fn):
    import h5py
    h = h5py.File(fn, "r")
    base = [k for k in h if isinstance(h[k], h5py.Group) and h[k].attrs.get("label") == b"CGNSBase_t"][0]
    zn = [k for k in h[base] if h[base][k].attrs.get("label") == b"Zone_t"]
    assert len(zn) == 1, "one zone expected"
    Z = h[base][zn[0]]
    g = Z["GridCoordinates"]
    xyz = np.stack([g["Coordinate" + c][" data"][()] for c in "XYZ"], axis=1)
    secs = [k for k in Z if Z[k].attrs.get("label") == b"Elements_t"]
    assert len(secs) == 1 and Z[secs[0]][" data"][0] == 5, "one TRI_3 section expected"
    tri = Z[secs[0]]["ElementConnectivity"][" data"][()].astype(np.int64).reshape(-1, 3)
    lists = {k: ([], []) for k in ("inflow", "outflow", "wall")}
    if "ZoneBC" in Z:
        for name in Z["ZoneBC"]:
            bc = Z["ZoneBC"][name]
            btype = bytes(bc[" data"][()]).decode()
            pts = bc["PointList"][" data"][()].ravel().astype(np.int64)
            kind = {"BCInflow": "inflow", "BCOutflow": "outflow", "BCWall": "wall"}[btype]
            k = int(name.split()[-1]) + 1 if name.split()[-1].isdigit() else 1  # "Inflow nodes i", i from 0
            lists[kind][0].append(pts)
            lists[kind][1].append(np.full(len(pts), k, np.int64))
    lists = {k: (np.concatenate(v[0]) if v[0] else np.zeros(0, np.int64),
                 np.concatenate(v[1]) if v[1] else np.zeros(0, np.int64)) for k, v in lists.items()}
    return xyz, tri, lists, None, None

# ---------------------------------------------------------------- boundary edges
def classify(tri, nn, lists):
    e = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    key = np.sort(e, axis=1)
    _, inv, cnt = np.unique(key[:, 0] * (nn + 1) + key[:, 1], return_inverse=True, return_counts=True)
    if cnt.max() > 2:
        sys.exit("non-manifold mesh: an edge has more than two triangles")
    bnd = e[cnt[inv] == 1]                       # exterior edges, oriented as in their triangle
    inl = {}
    for kind, (nodes, num) in lists.items():
        flag = np.zeros(nn + 1, bool); flag[nodes] = True
        nb = np.zeros(nn + 1, np.int64); nb[nodes] = num
        inl[kind] = (flag[bnd[:, 0]] & flag[bnd[:, 1]], flag[bnd[:, 0]] | flag[bnd[:, 1]], nb)
    tag = np.full(len(bnd), "", dtype=object)
    stats = {}
    free = np.ones(len(bnd), bool)
    for kind in ("inflow", "outflow", "wall"):
        both, _, nb = inl[kind]
        sel = free & both
        if kind == "wall":
            tag[sel] = "wall"
        else:
            n1, n2 = nb[bnd[:, 0]], nb[bnd[:, 1]]
            # CuteFlow takes the number of the node listed first; report disagreements
            stats[kind + " edges whose 2 nodes carry different numbers"] = int(np.sum(sel & (n1 != n2)))
            nmax = max(int(nb.max()), 1)
            for k in range(1, nmax + 1):
                tag[sel & (np.minimum(n1, n2) == k)] = kind if nmax == 1 else "%s_%d" % (kind, k)
        stats["both nodes " + kind] = int(sel.sum())
        free &= ~sel
    anyw = inl["wall"][1]
    mixed = free & anyw & (inl["inflow"][1] | inl["outflow"][1])
    tag[mixed] = "wall"; stats["wall + inflow/outflow node -> wall"] = int(mixed.sum()); free &= ~mixed
    stats["undefined -> wall"] = int(free.sum()); tag[free] = "wall"
    return bnd, tag, stats

# ---------------------------------------------------------------- CGNS writing (C library)
def write_cgns(fn, xyz, tri, bnd, tag, man_n, man_e):
    lib = ctypes.CDLL(os.path.join(os.environ.get("CGNS_ROOT", os.path.expanduser("~/opt/cgns")), "lib", "libcgns.so"))
    I, P, S = ctypes.c_int, ctypes.POINTER, ctypes.c_char_p
    def ck(r, what):
        if r != 0:
            lib.cg_get_error.restype = S
            sys.exit("CGNS error in %s: %s" % (what, lib.cg_get_error().decode()))
    i64 = lambda a: np.ascontiguousarray(a, dtype=np.int64)
    ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    fnum, B, Zn, Sx = I(), I(), I(), I()
    ck(lib.cg_open(fn.encode(), I(1), ctypes.byref(fnum)), "cg_open")       # CG_MODE_WRITE
    ck(lib.cg_base_write(fnum, b"Base", I(2), I(3), ctypes.byref(B)), "cg_base_write")
    nn, ne = len(xyz), len(tri)
    size = i64([nn, ne, 0])
    ck(lib.cg_zone_write(fnum, B, b"Zone", ptr(size), I(3), ctypes.byref(Zn)), "cg_zone_write")  # Unstructured
    for c, name in enumerate((b"CoordinateX", b"CoordinateY", b"CoordinateZ")):
        col = np.ascontiguousarray(xyz[:, c], dtype=np.float64)
        ck(lib.cg_coord_write(fnum, B, Zn, I(4), name, ptr(col), ctypes.byref(Sx)), "cg_coord_write")
    conn = i64(tri.ravel())
    ck(lib.cg_section_write(fnum, B, Zn, b"cells", I(5), ctypes.c_int64(1), ctypes.c_int64(ne),
                            I(0), ptr(conn), ctypes.byref(Sx)), "cg_section_write TRI_3")
    start = ne + 1
    lens = {}
    names = sorted(set(tag), key=lambda s: (s != "wall", s))
    for name in names:
        sel = (tag == name)
        conn = i64(bnd[sel].ravel())
        n = int(sel.sum())
        ck(lib.cg_section_write(fnum, B, Zn, name.encode(), I(3), ctypes.c_int64(start),
                                ctypes.c_int64(start + n - 1), I(0), ptr(conn), ctypes.byref(Sx)), "BAR_2")
        rng = i64([start, start + n - 1])
        bct = 20 if name == "wall" else (9 if name.startswith("inflow") else 13)
        BC, F, FB = I(), I(), I()
        # as gmsh: BC_t FamilySpecified, the physical type is carried by the family
        ck(lib.cg_boco_write(fnum, B, Zn, name.encode(), I(25), I(4), ctypes.c_int64(2), ptr(rng),
                             ctypes.byref(BC)), "cg_boco_write")                 # PointRange of BAR_2 ids
        ck(lib.cg_boco_gridlocation_write(fnum, B, Zn, BC, I(8)), "gridlocation")  # EdgeCenter
        ck(lib.cg_family_write(fnum, B, name.encode(), ctypes.byref(F)), "cg_family_write")
        ck(lib.cg_fambc_write(fnum, B, F, b"FamBC", I(bct), ctypes.byref(FB)), "cg_fambc_write")
        ck(lib.cg_goto(fnum, B, b"Zone_t", I(1), b"ZoneBC_t", I(1), b"BC_t", BC, b"end"), "cg_goto")
        ck(lib.cg_famname_write(name.encode()), "cg_famname_write")
        d = xyz[bnd[sel, 1] - 1, :2] - xyz[bnd[sel, 0] - 1, :2]
        lens[name] = (n, float(np.sum(np.hypot(d[:, 0], d[:, 1]))))
        start += n
    for loc, sname, arr in ((3, b"CellData", man_e), (2, b"VertexData", man_n)):
        if arr is None:
            continue
        sol, fld = I(), I()
        a = np.ascontiguousarray(arr, dtype=np.float64)
        ck(lib.cg_sol_write(fnum, B, Zn, sname, I(loc), ctypes.byref(sol)), "cg_sol_write")
        ck(lib.cg_field_write(fnum, B, Zn, sol, I(4), b"Manning", ptr(a), ctypes.byref(fld)), "cg_field_write")
    ck(lib.cg_close(fnum), "cg_close")
    return lens


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    xyz, tri, lists, man_n, man_e = (read_cgns if src.endswith(".cgns") else read_txt)(src)
    nn = len(xyz)
    assert tri.min() >= 1 and tri.max() <= nn, "connectivity out of range"
    area = 0.5 * ((xyz[tri[:, 1] - 1, 0] - xyz[tri[:, 0] - 1, 0]) * (xyz[tri[:, 2] - 1, 1] - xyz[tri[:, 0] - 1, 1])
                  - (xyz[tri[:, 2] - 1, 0] - xyz[tri[:, 0] - 1, 0]) * (xyz[tri[:, 1] - 1, 1] - xyz[tri[:, 0] - 1, 1]))
    print("%s: %d nodes, %d triangles, z in [%.4f, %.4f]" % (os.path.basename(src), nn, len(tri),
          xyz[:, 2].min(), xyz[:, 2].max()))
    print("  orientation: %d counter-clockwise, %d clockwise, %d degenerate; total area %.10e"
          % ((area > 0).sum(), (area < 0).sum(), (area == 0).sum(), np.abs(area).sum()))
    for k, (nodes, num) in lists.items():
        print("  %-8s nodes: %d (numbers %s)" % (k, len(nodes), sorted(set(num.tolist())) if len(num) else "-"))
    bnd, tag, stats = classify(tri, nn, lists)
    print("  exterior edges: %d" % len(bnd))
    for k, v in stats.items():
        print("    %-55s %d" % (k, v))
    # node ids stay 1-based in CGNS
    lens = write_cgns(dst, xyz, tri, bnd, tag, man_n, man_e)
    for name, (n, l) in lens.items():
        print("  BC %-12s %8d edges, length %.10e" % (name, n, l))
    print("  Manning: %s" % ("cells + vertices" if man_e is not None else "absent (CuteFlow .cgns carries none)"))
    print("  -> " + dst)


if __name__ == "__main__":
    main()
