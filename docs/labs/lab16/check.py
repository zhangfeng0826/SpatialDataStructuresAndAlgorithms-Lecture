# -*- coding: utf-8 -*-
"""lab16 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab16.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint, Point, Polygon
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab16'
TOL_CONVEX = 0.02     # 凸包面积相对误差
TOL_CONCAVE = 0.05    # 凹包面积相对误差
TOL_GRID = 0.05       # 格网面积相对误差
TOL_SENS = 0.5        # 灵敏度偏差（百分点/单位）
SIGMA = 3.0           # 蒙特卡洛容差（标准误倍数）


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def disc_points(r=100.0, n=400, seed=2, cx=0.0, cy=0.0):
    rng = np.random.default_rng(seed)
    rs = r * np.sqrt(rng.random(n))
    th = rng.random(n) * 2.0 * math.pi
    return np.column_stack([cx + rs * np.cos(th), cy + rs * np.sin(th)])


def crescent_points(seed=5, n=500):
    """月牙形区域：半径 120 的圆盘挖掉偏移 45 的半径 110 圆盘，拒绝采样。"""
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        x = rng.uniform(-120.0, 120.0)
        y = rng.uniform(-120.0, 120.0)
        if x * x + y * y > 120.0 ** 2:
            continue
        if (x - 45.0) ** 2 + y * y <= 110.0 ** 2:
            continue
        out.append((x, y))
    return np.array(out)


def tri_circum(a, b, c):
    area = abs((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) * 0.5
    if area <= 1e-15:
        return float('inf')
    la = math.hypot(b[0] - a[0], b[1] - a[1])
    lb = math.hypot(c[0] - b[0], c[1] - b[1])
    lc = math.hypot(a[0] - c[0], a[1] - c[1])
    return la * lb * lc / (4.0 * area)


def ref_concave_area(pts, alpha):
    """独立参考：scipy Delaunay + shapely 并集求 alpha 形状面积。"""
    tri = Delaunay(pts)
    rmax = 1.0 / alpha
    polys = []
    for s in tri.simplices:
        a, b, c = pts[s[0]], pts[s[1]], pts[s[2]]
        if tri_circum(a, b, c) <= rmax:
            polys.append(Polygon([a, b, c]))
    if not polys:
        return 0.0
    return float(unary_union(polys).area)


def nn_scale(pts):
    p = np.asarray(pts, dtype=float)
    d2 = ((p[:, None, :] - p[None, :, :]) ** 2).sum(axis=2)
    np.fill_diagonal(d2, np.inf)
    return float(np.median(np.sqrt(d2.min(axis=1))))


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_convex(m):
    parts = []
    ok = True
    for r, seed in ((100.0, 2), (60.0, 3)):
        pts = disc_points(r, 400, seed)
        got = float(m.isochrone(pts, method='convex'))
        ref = float(MultiPoint(pts).convex_hull.area)
        dev = abs(got - ref) / ref
        ok = ok and dev <= TOL_CONVEX
        parts.append('r=%g 实测 %.1f / shapely %.1f 偏差 %.2f%%' % (r, got, ref, 100 * dev))
    return ok, '凸包面积对 shapely convex_hull：%s，阈值 %.0f%%' % (
        '，'.join(parts), 100 * TOL_CONVEX)


def item_concave(m):
    pts = crescent_points(n=1500)
    nn = nn_scale(pts)
    alpha = 1.0 / (4.0 * nn)
    got = float(m.isochrone(pts, method='concave'))
    ref = ref_concave_area(pts, alpha)
    dev = abs(got - ref) / max(ref, 1e-12)
    return dev <= TOL_CONCAVE, '月牙形（1500 点）alpha 形状面积 %.1f / 参考 %.1f 偏差 %.2f%% ≤ %.0f%%（nn=%.3f m）' % (
        got, ref, 100 * dev, 100 * TOL_CONCAVE, nn)


def true_crescent_area():
    return float(Point(0.0, 0.0).buffer(120.0, quad_segs=128)
                 .difference(Point(45.0, 0.0).buffer(110.0, quad_segs=128)).area)


def item_concave_vs_convex(m):
    pts = crescent_points(n=1500)
    cv = float(m.isochrone(pts, method='convex'))
    cc = float(m.isochrone(pts, method='concave'))
    true = true_crescent_area()
    r_conv = cc / max(cv, 1e-12)
    r_true = cc / true
    ok = r_conv <= 0.60 and 0.80 <= r_true <= 1.05
    return ok, '月牙形：凹包 %.1f，真实区域 %.1f（凹包/真实 = %.3f，应在 0.80~1.05），凸包 %.1f（凹包/凸包 = %.3f ≤ 0.60）' % (
        cc, true, r_true, cv, r_conv)


def item_grid(m):
    r = 100.0
    pts = disc_points(r, 24000, seed=9)
    dx = r / 40.0
    got = float(m.isochrone(pts, method='grid', param=dx))
    ref = math.pi * r * r
    dev = abs(got - ref) / ref
    return dev <= TOL_GRID, '圆盘格网面积 %.1f / 解析 %.1f 偏差 %.2f%% ≤ %.0f%%（dx=%.2f，%d 点）' % (
        got, ref, 100 * dev, 100 * TOL_GRID, dx, len(pts))


def item_monte_carlo(m):
    r = 100.0
    n = 4000
    is_in = lambda x, y: x * x + y * y <= r * r
    p, se = m.monte_carlo(is_in, (-r, -r, r, r), n, 7)
    p0 = math.pi / 4.0
    se0 = math.sqrt(p * (1.0 - p) / n)
    se_dev = abs(se - se0)
    p_dev = abs(p - p0)
    p2, se2 = m.monte_carlo(is_in, (-r, -r, r, r), n, 7)
    det = abs(p2 - p) < 1e-15
    ok = p_dev <= SIGMA * se0 and se_dev <= 1e-12 and det
    return ok, '占比 %.4f / 解析 %.4f 偏差 %.4f ≤ 3σ=%.4f；标准误 %.6f（应为 √(p(1-p)/n)=%.6f）；重复调用一致 %s' % (
        p, p0, p_dev, SIGMA * se0, se, se0, det)


def item_sensitivity(m):
    parts = []
    ok = True
    for t, dt in ((60.0, 3.0), (90.0, 4.5)):
        got = float(m.sensitivity(lambda x: math.pi * x * x, t, dt))
        ref = 200.0 / t
        dev = abs(got - ref)
        ok = ok and dev <= TOL_SENS
        parts.append('t=%g 实测 %.4f / 解析 %.4f 偏差 %.4f' % (t, got, ref, dev))
    return ok, '圆面积灵敏度（百分点/单位）对解析 200/t：%s，阈值 %.1f pp' % (
        '，'.join(parts), TOL_SENS)


ITEMS = [
    ('凸包等时圈面积（对 shapely）', item_convex),
    ('凹包 alpha 形状面积（对参考）', item_concave),
    ('凹包 < 凸包（凹处被切掉）', item_concave_vs_convex),
    ('格网法面积（dx=r/40）', item_grid),
    ('蒙特卡洛占比与标准误', item_monte_carlo),
    ('灵敏度（百分点/单位）', item_sensitivity),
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
