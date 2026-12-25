# -*- coding: utf-8 -*-
"""lab10 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab10.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import Delaunay

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab10'


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def ref_idw(xs, ys, zs, qx, qy, p):
    """独立实现：向量化写法。"""
    xs = np.asarray(xs, float)
    ys = np.asarray(ys, float)
    zs = np.asarray(zs, float)
    d = np.hypot(xs - qx, ys - qy)
    w = 1.0 / np.power(d, p)
    return float(np.sum(w * zs) / np.sum(w))


def tri_set(tris):
    return set(tuple(sorted(int(v) for v in t)) for t in tris)


def hull_size(pts):
    d = Delaunay(np.asarray(pts, float))
    return len(d.convex_hull)


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_idw(m):
    rng = np.random.default_rng(31)
    xs = rng.random(40) * 100
    ys = rng.random(40) * 100
    zs = rng.random(40) * 50
    worst = 0.0
    for p in (1, 2, 4):
        for _ in range(20):
            qx = float(rng.random() * 100)
            qy = float(rng.random() * 100)
            got = float(m.idw(xs, ys, zs, qx, qy, p))
            ref = ref_idw(xs, ys, zs, qx, qy, p)
            worst = max(worst, abs(got - ref) / max(abs(ref), 1e-12))
    return worst <= 1e-9, 'p=1/2/4，各 20 个查询点，最大相对偏差 %.2e ≤ 1e-09' % worst


def item_bilinear(m):
    rng = np.random.default_rng(37)
    ny, nx = 9, 11
    x0, y0, dx = -30.0, 15.0, 2.5
    g = rng.random((ny, nx)) * 100
    fy = RegularGridInterpolator((y0 + dx * np.arange(ny), x0 + dx * np.arange(nx)), g)
    worst = 0.0
    for _ in range(40):
        qx = float(x0 + rng.random() * (nx - 1) * dx)
        qy = float(y0 + rng.random() * (ny - 1) * dx)
        got = float(m.bilinear(g, x0, y0, dx, qx, qy))
        ref = float(fy((qy, qx)))
        worst = max(worst, abs(got - ref))
    return worst <= 1e-9, 'x0=-30 dx=2.5 的非零原点网格，40 点最大偏差 %.2e ≤ 1e-09' % worst


def item_delaunay(m):
    rng = np.random.default_rng(0)
    pts = rng.random((60, 2)) * 100.0
    got = tri_set(m.delaunay(pts.tolist()))
    ref = tri_set([tuple(t) for t in Delaunay(pts).simplices])
    diff = len(got ^ ref)
    return diff == 0, 'n=60 随机点，三角形集合与 scipy Delaunay 差异 %d 个（%d vs %d，须 0）' % (
        diff, len(got), len(ref))


def item_euler(m):
    parts = []
    ok = True
    for n in (13, 40, 91):
        rng = np.random.default_rng(0)
        pts = rng.random((n, 2)) * 100.0
        tris = m.delaunay(pts.tolist())
        h = hull_size(pts)
        want = 2 * n - 2 - h
        ok = ok and len(tris) == want
        parts.append('n=%d 三角形 %d/%d（h=%d）' % (n, len(tris), want, h))
    return ok, 'TIN 欧拉关系 三角形数 = 2n-2-h：%s' % '，'.join(parts)


def item_shuffle(m):
    rng = np.random.default_rng(0)
    pts = rng.random((50, 2)) * 100.0
    base = tri_set(m.delaunay(pts.tolist()))
    ok = True
    for s in (1, 2, 3):
        perm = np.random.default_rng(s).permutation(len(pts))
        got = tri_set(m.delaunay(pts[perm].tolist()))
        orig = set(tuple(sorted((int(perm[a]), int(perm[b]), int(perm[c])))) for a, b, c in got)
        ok = ok and orig == base
    return ok, '输入顺序打乱 3 次，三角形集合%s' % ('不变' if ok else '变化')


def item_cocircular(m):
    pts = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
    tris = m.delaunay(pts)
    area = 0.0
    for t in tris:
        a, b, c = pts[t[0]], pts[t[1]], pts[t[2]]
        area += abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) * 0.5
    ok = len(tris) == 2 and abs(area - 100.0) < 1e-9
    return ok, '共圆 4 点（正方形）：三角形 %d 个（应 2），面积和 %.6f（应 100）' % (len(tris), area)


ITEMS = [
    ('IDW 与解析值', item_idw),
    ('双线性与 RegularGridInterpolator', item_bilinear),
    ('Delaunay 三角形集合（对 scipy）', item_delaunay),
    ('TIN 欧拉关系', item_euler),
    ('输入点顺序打乱', item_shuffle),
    ('共圆四点（退化）', item_cocircular),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--solution', action='store_true')
    args = ap.parse_args()
    name = 'solution' if args.solution else LAB
    tag = '教师版' if args.solution else '学生版'
    print('== %s 自测（%s %s.py）==' % (LAB, tag, name))
    t0 = time.perf_counter()
    try:
        mod = load_module(name)
        load_err = ''
    except Exception as exc:
        mod = None
        load_err = '%s: %s' % (type(exc).__name__, exc)
    npass = 0
    for i, (title, fn) in enumerate(ITEMS, 1):
        if mod is None:
            ok, detail = False, '模块导入失败 %s' % load_err
        else:
            try:
                ok, detail = fn(mod)
            except Exception as exc:
                ok, detail = False, '调用异常 %s: %s' % (type(exc).__name__, exc)
        npass += 1 if ok else 0
        print('[%s] %d %s %s' % ('PASS' if ok else 'FAIL', i, title, detail))
    dt = time.perf_counter() - t0
    print('耗时 %.2f s' % dt)
    total = len(ITEMS)
    print('结果：%d/%d 通过 —— %s' % (npass, total, '验收通过' if npass == total else '验收不通过'))
    return 0 if npass == total else 1


if __name__ == '__main__':
    sys.exit(main())
