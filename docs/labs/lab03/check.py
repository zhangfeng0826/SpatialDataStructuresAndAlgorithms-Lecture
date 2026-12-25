# -*- coding: utf-8 -*-
"""lab03 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab03.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np
from shapely.geometry import LineString, Point, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab03'
TOL_DIST = 1e-9
TOL_AREA = 1e-9
TOL_HV = 1e-6


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# 独立参考实现
# ---------------------------------------------------------------------------
def ref_haversine(lon1, lat1, lon2, lat2, R=6371008.8):
    """独立实现：用 atan2 形式，避免与 Haversine 的 asin 形式雷同。"""
    p1 = math.radians(lat1)
    p2 = math.radians(lat2)
    dl = math.radians(lon2 - lon1)
    a = (math.cos(p1) * math.sin(dl)) ** 2 + \
        (math.cos(p2) * math.sin(p1) - math.sin(p2) * math.cos(p1) * math.cos(dl)) ** 2
    b = math.sin(p2) * math.sin(p1) + math.cos(p2) * math.cos(p1) * math.cos(dl)
    return R * math.atan2(math.sqrt(a), b)


def ref_shoelace(ring):
    n = len(ring)
    return 0.5 * sum(ring[i][0] * ring[(i + 1) % n][1] - ring[(i + 1) % n][0] * ring[i][1]
                     for i in range(n))


def gen_cases(seed=11, n=24):
    rng = np.random.default_rng(seed)
    cases = []
    for _ in range(n):
        a = (float(rng.uniform(-10, 10)), float(rng.uniform(-10, 10)))
        b = (float(rng.uniform(-10, 10)), float(rng.uniform(-10, 10)))
        p = (float(rng.uniform(-10, 10)), float(rng.uniform(-10, 10)))
        cases.append((p, a, b))
    return cases


RINGS = [
    [(0.0, 0.0), (10.0, 0.0), (10.0, 5.0), (0.0, 5.0)],
    [(0.0, 0.0), (7.0, 1.0), (5.0, 6.0), (1.0, 4.0)],
    [(1.0, 1.0), (9.0, 2.0), (8.0, 7.0), (4.0, 9.0), (2.0, 5.5)],
]


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_psd(m):
    worst = 0.0
    for p, a, b in gen_cases():
        d = float(m.point_seg_dist(p, a, b))
        ref = Point(p).distance(LineString([a, b]))
        worst = max(worst, abs(d - ref))
    return worst <= TOL_DIST, '24 组随机用例，最大偏差 %.2e ≤ %.2e' % (worst, TOL_DIST)


def item_degenerate(m):
    worst = 0.0
    cases = [((3.0, 4.0), (0.0, 0.0)), ((-2.0, 5.0), (1.0, 1.0)), ((0.0, 0.0), (0.0, 0.0))]
    for p, a in cases:
        d = float(m.point_seg_dist(p, a, a))
        ref = Point(p).distance(LineString([a, a]))
        worst = max(worst, abs(d - ref))
    return worst <= TOL_DIST, '3 组退化线段（a==b），最大偏差 %.2e ≤ %.2e' % (worst, TOL_DIST)


def item_sand(m):
    worst = 0.0
    vals = []
    for ring in RINGS:
        a = float(m.shoelace(ring))
        ref = Polygon(ring).area
        vals.append(a)
        worst = max(worst, abs(a - ref) / max(ref, 1e-12))
    return worst <= TOL_AREA, '3 组环，面积 %s，相对误差 %.2e ≤ %.2e' % (
        ['%.2f' % v for v in vals], worst, TOL_AREA)


def item_centroid(m):
    worst = 0.0
    for ring in RINGS:
        c = m.centroid(ring)
        ref = Polygon(ring).centroid
        worst = max(worst, abs(c[0] - ref.x), abs(c[1] - ref.y))
    return worst <= TOL_DIST, '3 组环，最大偏差 %.2e ≤ %.2e' % (worst, TOL_DIST)


def item_haversine(m):
    pts = [(0.0, 0.0, 1.0, 0.0), (116.4, 39.9, 121.5, 31.2),
           (0.0, 0.0, 0.0, 1.0), (10.0, 45.0, 10.5, 45.5)]
    worst = 0.0
    for lon1, lat1, lon2, lat2 in pts:
        d = float(m.haversine(lon1, lat1, lon2, lat2))
        ref = ref_haversine(lon1, lat1, lon2, lat2)
        worst = max(worst, abs(d - ref) / ref)
    one_deg = float(m.haversine(0.0, 0.0, 1.0, 0.0))
    return worst <= TOL_HV, '4 组点对，赤道 1 度 = %.1f m，最大相对误差 %.2e ≤ %.2e' % (
        one_deg, worst, TOL_HV)


def item_dateline(m):
    d = float(m.haversine(179.9, 0.0, -179.9, 0.0))
    ref = ref_haversine(179.9, 0.0, -179.9, 0.0)
    err = abs(d - ref) / ref
    return err <= TOL_HV, '跨 180 度经线 179.9E-179.9W：%.1f m，相对误差 %.2e ≤ %.2e' % (
        d, err, TOL_HV)


def item_selfint(m):
    bow = [(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]
    a = float(m.shoelace(bow))
    ref = ref_shoelace(bow)
    err = abs(a - ref)
    return err <= 1e-9, '8 字形环代数面积 = %.2f（参考 %.2f，两块反向抵消），偏差 %.2e ≤ 1e-09' % (
        a, ref, err)


ITEMS = [
    ('点到线段距离（对 Shapely）', item_psd),
    ('退化线段 a==b', item_degenerate),
    ('鞋带公式面积（对 Shapely）', item_sand),
    ('面积加权质心（对 Shapely）', item_centroid),
    ('Haversine 大圆距离', item_haversine),
    ('跨 180 度经线', item_dateline),
    ('8 字形自相交面代数面积', item_selfint),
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
