#!/usr/bin/env python3
"""vtk_read_check.py : 本物の VTK (pip install vtk) で場の出力 ofe_field.vtk を読んで確かめる。

  python3 vtk_read_check.py FILE.vtk ...   VTK の形状関数で節点のスカラーをセルの中心で微分し、ソルバーが別に
                                            書いた要素ベクトルと比べる (E = -grad phi、断面 2 次元は |B| = |grad Az|)。
                                            曲がった要素でも厳密に一致するはずで、節点の並び・セル型・値の対応の
                                            どれが違っても合わない。1 つでも外れたら終了コード 1
  python3 vtk_read_check.py --order        高次のセルの節点の並びの表 (vtk_order.txt) を VTK 自身に作らせて標準出力に書く

--order の表は「ファイルの l 番目の節点がどの格子位置か」。Lagrange の六面体は旧形式の 5.1 より前のヘッダで読むと VTK が
辺を並べ替えるので、GetParametricCoords だけでは決まらない。実際にファイル (ヘッダ 3.0) を書いて読ませ、並べ替えのあとの
位置で数える。1 行 = セル型 節点数 次数 位置... (位置は 3 桁 : 三角形・四面体・角柱は λ1 λ2 と λ3 / ζ、六面体は i j k)
"""
import os
import sys
import tempfile

import vtk

ORDERS = ([(24, 2)] + [(71, p) for p in range(3, 8)] + [(22, 2)] + [(69, p) for p in range(3, 8)]
          + [(25, 2), (29, 2)] + [(72, p) for p in range(3, 8)] + [(26, 2), (32, 2)] + [(73, p) for p in range(3, 8)])


def npoint(t, p):
    if t in (24, 71):
        return (p + 1) * (p + 2) * (p + 3) // 6
    if t in (22, 69):
        return (p + 1) * (p + 2) // 2
    if t in (25, 26):
        return {25: 20, 26: 15}[t]
    if t in (29, 72):
        return (p + 1) ** 3
    return (p + 1) * (p + 1) * (p + 2) // 2


def read(fn):
    r = vtk.vtkDataSetReader()
    r.SetFileName(fn)
    r.ReadAllScalarsOn()
    r.ReadAllVectorsOn()
    bad = []
    r.AddObserver("ErrorEvent", lambda o, e: bad.append(e))
    r.AddObserver("WarningEvent", lambda o, e: bad.append(e))
    r.Update()
    return r.GetOutput(), bad


def order():
    print("# made by vtk_read_check.py --order (VTK %s)" % vtk.vtkVersion().GetVTKVersion())
    d = tempfile.mkdtemp()
    fn = os.path.join(d, "one.vtk")
    for t, p in ORDERS:
        n = npoint(t, p)
        with open(fn, "w") as f:
            f.write("# vtk DataFile Version 3.0\none cell\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS %d double\n" % n)
            for i in range(n):
                f.write("%d 0 0\n" % i)
            f.write("CELLS 1 %d\n%d %s\nCELL_TYPES 1\n%d\n" % (n + 1, n, " ".join(map(str, range(n))), t))
        g, bad = read(fn)
        c = g.GetCell(0)
        q = c.GetParametricCoords()
        if bad or (c.GetCellType() != t) or (c.GetNumberOfPoints() != n):
            sys.exit("VTK did not read cell type %d" % t)
        at = [None] * n
        for i in range(n):
            x = [q[(3 * i) + k] * p for k in range(3)]
            if max(abs(v - round(v)) for v in x) > 1e-9:
                sys.exit("cell type %d : a node is off the lattice" % t)
            at[c.GetPointId(i)] = "".join("%d" % round(v) for v in x)
        print(t, n, p, " ".join(at))
    os.remove(fn)
    os.rmdir(d)


def check(fn):
    g, bad = read(fn)
    pd, cd = g.GetPointData(), g.GetCellData()
    pairs = []
    for i in range(pd.GetNumberOfArrays()):
        name = pd.GetArrayName(i)
        for a, b, sign in (("phi_", "E_", 1), ("Az_", "B_", 0)):
            if name.startswith(a) and cd.GetArray(b + name[len(a):]):
                pairs.append((pd.GetArray(name), cd.GetArray(b + name[len(a):]), sign))
    err = top = 0.0
    types = {}
    for e in range(g.GetNumberOfCells()):
        c = g.GetCell(e)
        types[c.GetCellType()] = types.get(c.GetCellType(), 0) + 1
        pc = [0.0, 0.0, 0.0]
        c.GetParametricCenter(pc)
        for u, v, sign in pairs:
            vals = [u.GetTuple1(c.GetPointId(i)) for i in range(c.GetNumberOfPoints())]
            d = [0.0, 0.0, 0.0]
            c.Derivatives(0, pc, vals, 1, d)
            w = v.GetTuple3(e)
            top = max(top, max(abs(x) for x in w))
            if sign:
                err = max(err, max(abs(d[k] + w[k]) for k in range(3)))
            else:
                err = max(err, abs(sum(x * x for x in d) ** 0.5 - sum(x * x for x in w) ** 0.5))
    # 断面 2 次元の Az は要素の中の変化が値そのものより 4 桁ほど小さく、10 桁で書いた値の差に 5e-6 の丸めが乗る (実測。
    # 17 桁で書くと 1e-11 で一致する)。3 次元の phi にはこの桁落ちが無い (実測 2e-8 以下)
    tol = 1e-6 if all(p[2] for p in pairs) else 5e-5
    ok = (not bad) and pairs and (top > 0) and (err <= tol * top)
    print("%s : %s (cell types %s, %d arrays, max diff %.1e)" % (
        os.path.basename(fn), "OK" if ok else "NG", " ".join("%dx%d" % (types[t], t) for t in sorted(types)),
        len(pairs), (err / top) if top > 0 else -1))
    return bool(ok)


if __name__ == "__main__":
    if sys.argv[1:] == ["--order"]:
        order()
    else:
        sys.exit(0 if (len(sys.argv) > 1) and all([check(f) for f in sys.argv[1:]]) else 1)
