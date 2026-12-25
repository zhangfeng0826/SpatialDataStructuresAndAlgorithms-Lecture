# -*- coding: utf-8 -*-
"""lab05 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab05.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np
from shapely.geometry import LineString, Point

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab05'
TOL_AREA = 0.03          # 缓冲区面积相对误差上限
TOL_EXTRA = 2            # D-P 允许多出的顶点数

PTS = [(0.0, 0.0), (80.0, 0.0), (80.0, 40.0)]
LINE = [(0.0, 0.0), (2.0, 0.1), (4.0, -0.1), (6.0, 5.0), (8.0, 6.0), (10.0, 6.1)]


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def gen_line(seed=5, n=80):
    """带噪声的折线，用于 D-P 测试。"""
    rng = np.random.default_rng(seed)
    pts = []
    for i in range(n):
        t = i / float(n - 1)
        x = 100.0 * t
        y = 30.0 * math.sin(3.0 * t) + float(rng.normal(0.0, 0.35))
        pts.append((x, y))
    return pts


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_area(m):
    worst = 0.0
    parts = []
    for r in (5.0, 20.0, 50.0):
        dx = r / 8.0
        mask, x0, y0 = m.buffer_mask(PTS, r, dx)
        a = float(np.count_nonzero(mask)) * dx * dx
        ref = LineString(PTS).buffer(r).area
        err = abs(a - ref) / ref
        worst = max(worst, err)
        parts.append('r=%g %.4f' % (r, err))
    return worst <= TOL_AREA, 'r=5/20/50（dx=r/8）相对误差 %s，最大 %.4f ≤ %.2f' % (
        '/'.join(parts), worst, TOL_AREA)


def item_centers(m):
    """逐格心与 Shapely contains 对拍，确认用的是格心而非格角。"""
    r, dx = 20.0, 2.5
    mask, x0, y0 = m.buffer_mask(PTS, r, dx)
    buf = LineString(PTS).buffer(r)
    ny, nx = mask.shape
    bad = 0
    total = 0
    for j in range(ny):
        for i in range(nx):
            px = x0 + (i + 0.5) * dx
            py = y0 + (j + 0.5) * dx
            total += 1
            if bool(mask[j, i]) != bool(buf.contains(Point(px, py))):
                bad += 1
    rate = bad / float(total)
    return rate <= 0.02, '格心 %d 个，与 Shapely contains 不一致 %d 个（%.2f%% ≤ 2%%）' % (
        total, bad, 100.0 * rate)


def _dp_check(m, pts, eps):
    simp = m.dp(pts, eps)
    line = LineString(simp)
    worst = 0.0
    for p in pts:
        worst = max(worst, line.distance(Point(p)))
    nref = len(LineString(pts).simplify(eps, preserve_topology=False).coords)
    return worst, len(simp), nref


def item_dev(m):
    worst = 0.0
    parts = []
    ok = True
    for eps in (0.5, 2.0, 5.0):
        pts = gen_line()
        dev, n, nref = _dp_check(m, pts, eps)
        worst = max(worst, dev - eps)
        ok = ok and dev <= eps + 1e-9
        parts.append('eps=%g 偏差 %.3f' % (eps, dev))
    return ok, '原始点距简化折线的最大偏差：%s（须 ≤ eps，超出量 %.2e ≤ 1e-09）' % (
        '，'.join(parts), max(0.0, worst))


def item_vertices(m):
    parts = []
    ok = True
    for eps in (0.5, 2.0, 5.0):
        pts = gen_line()
        dev, n, nref = _dp_check(m, pts, eps)
        ok = ok and n <= nref + TOL_EXTRA
        parts.append('eps=%g 顶点 %d/%d+2' % (eps, n, nref))
    return ok, '顶点数（实测/Shapely simplify 上限）：%s，允许 +%d' % ('，'.join(parts), TOL_EXTRA)


def item_closed(m):
    ring = [(0.0, 0.0), (10.0, 0.2), (20.0, 0.0), (20.0, 10.0), (10.0, 10.1),
            (0.0, 10.0), (0.0, 0.0)]
    s = m.dp(ring, 1.0)
    same = (abs(s[0][0] - s[-1][0]) < 1e-12) and (abs(s[0][1] - s[-1][1]) < 1e-12)
    detail = '闭合线 %d -> %d 点，首尾%s（须重合），首点 %s' % (
        len(ring), len(s), '重合' if same else '不重合', s[0])
    return same and len(s) >= 4 and len(s) < len(ring), detail


def item_degenerate(m):
    ok = True
    detail = []
    if len(m.dp([(0.0, 0.0)], 1.0)) != 1:
        ok = False
    if len(m.dp([(0.0, 0.0), (1.0, 1.0)], 1.0)) != 2:
        ok = False
    col = [(float(i), 0.0) for i in range(10)]
    if len(m.dp(col, 0.01)) != 2:
        ok = False
    detail.append('1 点->%d、2 点->%d、10 点共线(eps=0.01)->%d' % (
        len(m.dp([(0.0, 0.0)], 1.0)),
        len(m.dp([(0.0, 0.0), (1.0, 1.0)], 1.0)),
        len(m.dp(col, 0.01))))
    return ok, '退化情形顶点数 %s（应 1/2/2）' % detail[0]


ITEMS = [
    ('缓冲区面积（对 Shapely buffer）', item_area),
    ('格心判定与 Shapely contains 对拍', item_centers),
    ('D-P 偏差约束 ≤ eps', item_dev),
    ('D-P 顶点数 ≤ Shapely simplify + 2', item_vertices),
    ('闭合线简化（首尾同点）', item_closed),
    ('退化折线（1 点/2 点/共线）', item_degenerate),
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
