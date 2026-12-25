# -*- coding: utf-8 -*-
"""lab08 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab08.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np
from shapely.geometry import Point, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab08'
TOL_AREA = 0.03          # 面积往返相对误差上限
TOL_PERI = 0.05          # 环长相对误差上限
TOL_PIX = 0.02           # 环上像元数相对误差上限

SQ = [(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)]
SQ_SHIFT = [(0.3, 0.3), (40.3, 0.3), (40.3, 40.3), (0.3, 40.3)]
RING45 = [(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0), (10.0, 20.0), (0.0, 20.0)]


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def circle(r, n=72):
    return [(r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n))
            for i in range(n)]


def ring_length(ring):
    tot = 0.0
    for i in range(len(ring) - 1):
        tot += math.hypot(ring[i + 1][0] - ring[i][0], ring[i + 1][1] - ring[i][1])
    return tot


def crossed_cells(poly, dx, x0, y0, nx, ny):
    """shapely 边界穿过的像元集合（按周长等距采样，步长 dx/20）。"""
    b = poly.exterior
    L = b.length
    n = max(400, int(L / (dx * 0.05)))
    cells = set()
    for i in range(n):
        pt = b.interpolate(L * i / n)
        ci = int(math.floor((pt.x - x0) / dx))
        cj = int(math.floor((pt.y - y0) / dx))
        if 0 <= ci < nx and 0 <= cj < ny:
            cells.add((ci, cj))
    return cells


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_area_roundtrip(m):
    worst = 0.0
    parts = []
    for dx in (1.0, 0.5, 0.1):
        mask, _x0, _y0 = m.rasterize(SQ, dx)
        a = float(np.count_nonzero(mask)) * dx * dx
        ref = Polygon(SQ).area
        err = abs(a - ref) / ref
        worst = max(worst, err)
        parts.append('dx=%g %.2f%%' % (dx, 100.0 * err))
    return worst <= TOL_AREA, '面积往返（式 E-1）%s，最大 %.4f ≤ %.2f' % (
        '，'.join(parts), worst, TOL_AREA)


def item_center_rule(m):
    """逐像元与 shapely contains 对拍，确认按格心判定。"""
    dx = 1.0
    ring = SQ_SHIFT
    mask, x0, y0 = m.rasterize(ring, dx)
    poly = Polygon(ring)
    ny, nx = mask.shape
    bad = 0
    for j in range(ny):
        for i in range(nx):
            c = Point(x0 + (i + 0.5) * dx, y0 + (j + 0.5) * dx)
            if bool(mask[j, i]) != bool(poly.contains(c)):
                bad += 1
    return bad == 0, '格心 %d 个，与 Shapely contains 不一致 %d 个（须 0）' % (ny * nx, bad)


def item_perimeter(m):
    worst = 0.0
    parts = []
    for name, ring, dx in (('40 方框', SQ_SHIFT, 1.0), ('40 方框', SQ_SHIFT, 0.5),
                           ('圆 R=20', circle(20.0), 1.0)):
        mask, _x, _y = m.rasterize(ring, dx)
        tr = m.trace_boundary(mask)
        peri = ring_length(tr) * dx
        ref = Polygon(ring).length
        err = abs(peri - ref) / ref
        worst = max(worst, err)
        parts.append('%s dx=%g %.2f%%' % (name, dx, 100.0 * err))
    return worst <= TOL_PERI, '环长（对 Shapely 边界）%s，最大 %.4f ≤ %.2f' % (
        '，'.join(parts), worst, TOL_PERI)


def item_pixel_count(m):
    dx = 0.5
    ring = SQ_SHIFT
    mask, x0, y0 = m.rasterize(ring, dx)
    tr = m.trace_boundary(mask)
    nring = max(0, len(tr) - 1)
    cells = crossed_cells(Polygon(ring), dx, x0, y0, mask.shape[1], mask.shape[0])
    err = abs(nring - len(cells)) / float(len(cells))
    return err <= TOL_PIX, '环上像元 %d，边界穿过像元 %d，相对差 %.4f ≤ %.2f' % (
        nring, len(cells), err, TOL_PIX)


def item_diag(m):
    mask, _x, _y = m.rasterize(RING45, 1.0)
    a = float(np.count_nonzero(mask))
    ref = Polygon(RING45).area
    tr = m.trace_boundary(mask)
    closed = len(tr) > 3 and abs(tr[0][0] - tr[-1][0]) < 1e-12 and abs(tr[0][1] - tr[-1][1]) < 1e-12
    err = abs(a - ref) / ref
    return closed and err <= TOL_AREA, '45 度凹凸面 dx=1：面积 %.1f/%.1f（%.2f%% ≤ 3%%），环%s（首尾%s）' % (
        a, ref, 100.0 * err, '闭合' if closed else '未闭合',
        '相同' if closed else '不同')


def item_hole(m):
    outer = [(0.0, 0.0), (30.0, 0.0), (30.0, 30.0), (0.0, 30.0)]
    hole = [(10.0, 10.0), (20.0, 10.0), (20.0, 20.0), (10.0, 20.0)]
    dx = 0.5
    mo, x0, y0 = m.rasterize(outer, dx)
    hp = Polygon(hole)
    ny, nx = mo.shape
    mh = np.zeros_like(mo)
    for j in range(ny):
        for i in range(nx):
            if hp.contains(Point(x0 + (i + 0.5) * dx, y0 + (j + 0.5) * dx)):
                mh[j, i] = True
    a = float(np.count_nonzero(mo & ~mh)) * dx * dx
    ref = Polygon(outer, [hole]).area
    err = abs(a - ref) / ref
    return err <= TOL_AREA, '含洞面（外环减内环）面积 %.2f/%.2f，相对误差 %.4f ≤ %.2f' % (
        a, ref, err, TOL_AREA)


ITEMS = [
    ('面积往返 dx=1/0.5/0.1', item_area_roundtrip),
    ('格心判定与 Shapely contains 对拍', item_center_rule),
    ('边界环长（对 Shapely 边界）', item_perimeter),
    ('环上像元数（对边界穿过像元）', item_pixel_count),
    ('45 度斜边面（环闭合）', item_diag),
    ('含洞面（外环减内环）', item_hole),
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
