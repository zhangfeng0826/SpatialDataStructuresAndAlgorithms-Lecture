# -*- coding: utf-8 -*-
"""lab11 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab11.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab11'
TOL_LEN = 0.02          # 解析锥面上等值线长度相对误差上限
TOL_LEN_NOISE = 0.20    # 加噪声后等值线锯齿化，长度必然增长，放宽到 20%
TOL_STATS = 0.05


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def cone(n=81, r=20.0, h=10.0, dx=1.0):
    yy, xx = np.mgrid[0:n, 0:n]
    c = (n - 1) * 0.5
    return h * (1.0 - np.hypot(xx - c, yy - c) * dx / r)


def saddle(n=81, a=0.05):
    yy, xx = np.mgrid[0:n, 0:n]
    c = (n - 1) * 0.5
    return a * ((xx - c) ** 2 - (yy - c) ** 2)


def total_len(lines):
    t = 0.0
    for ln in lines:
        for k in range(len(ln) - 1):
            t += math.hypot(ln[k + 1][0] - ln[k][0], ln[k + 1][1] - ln[k][1])
    return t


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_cone(m):
    dem = cone()
    worst = 0.0
    parts = []
    ok = True
    for level in (2.0, 5.0, 8.0):
        lines = m.contour(dem, level, 1.0)
        r0 = 20.0 * (1.0 - level / 10.0)
        ideal = 2.0 * math.pi * r0
        err = abs(total_len(lines) - ideal) / ideal
        ok = ok and len(lines) == 1 and err <= TOL_LEN
        worst = max(worst, err)
        parts.append('level=%g 环 %d 条 长度误差 %.2f%%' % (level, len(lines), 100 * err))
    return ok, '解析圆锥等值线：%s，最大 %.4f ≤ %.2f（闭合环须为 1 条）' % (
        '，'.join(parts), worst, TOL_LEN)


def item_saddle(m):
    parts = []
    ok = True
    for level in (0.0, 2.0, -2.0):
        lines = m.contour(saddle(), level, 1.0)
        ok = ok and len(lines) == 2
        parts.append('level=%g 分量 %d' % (level, len(lines)))
    return ok, '鞍面等值线：%s（应各为 2）' % '，'.join(parts)


def item_noise(m):
    rng = np.random.default_rng(3)
    dem = cone() + rng.normal(0.0, 0.2, (81, 81))
    lines = m.contour(dem, 5.0, 1.0)
    ideal = 2.0 * math.pi * 10.0
    err = abs(total_len(lines) - ideal) / ideal
    return len(lines) == 1 and err <= TOL_LEN_NOISE, (
        'σ=0.2 m 噪声、level=5：环 %d 条（应 1），长度误差 %.2f%% ≤ %.0f%%（噪声使等值线锯齿化）' % (
            len(lines), 100 * err, 100 * TOL_LEN_NOISE))


def _cloud(hole_rate, seed=5, n_target=4000):
    rng = np.random.default_rng(seed)
    side = 40
    cells = []
    for j in range(side):
        for i in range(side):
            if rng.random() < hole_rate:
                continue
            for _ in range(n_target // (side * side)):
                x = i + rng.random()
                y = j + rng.random()
                z = 5.0 + 0.1 * x + 0.05 * y + rng.normal(0.0, 0.3)
                cells.append((x, y, z))
    return np.array(cells)


def item_grid(m):
    parts = []
    ok = True
    for rate in (0.05, 0.20):
        pts = _cloud(rate)
        g, holes = m.grid_min(pts, 1.0)
        x0 = math.floor(float(pts[:, 0].min()))
        y0 = math.floor(float(pts[:, 1].min()))
        ref = {}
        for x, y, z in pts:
            key = (int((y - y0) // 1.0), int((x - x0) // 1.0))
            if key not in ref or z < ref[key]:
                ref[key] = z
        ref_holes = g.size - len(ref) if g.size else 0
        bad = 0
        for (j, i), z in ref.items():
            if j < g.shape[0] and i < g.shape[1]:
                if not abs(g[j, i] - z) < 1e-9:
                    bad += 1
        ok = ok and bad == 0 and holes == ref_holes
        parts.append('空洞率 %.0f%%：空洞 %d/%d，值不符 %d 格' % (100 * rate, holes, ref_holes, bad))
    return ok, '点云格网取最小高程：%s' % '，'.join(parts)


def item_stats(m):
    rng = np.random.default_rng(9)
    ny, nx = 30, 40
    dtm = 100.0 + rng.normal(0.0, 2.0, (ny, nx))
    h = np.abs(rng.normal(8.0, 2.0, (ny, nx)))
    dsm = dtm + h
    mean, rmse = m.cloud_stats(dsm, dtm)
    t_mean = float(h.mean())
    t_rmse = float(math.sqrt((h ** 2).mean()))
    e1 = abs(mean - t_mean) / t_mean
    e2 = abs(rmse - t_rmse) / t_rmse
    return e1 <= TOL_STATS and e2 <= TOL_STATS, (
        '平均高 %.3f/%.3f（%.2f%%），中误差 %.3f/%.3f（%.2f%%），阈值 %.0f%%' % (
            mean, t_mean, 100 * e1, rmse, t_rmse, 100 * e2, 100 * TOL_STATS))


def item_interval(m):
    dem = cone()
    parts = []
    ok = True
    for step, levels in ((1.0, (1.0, 3.0, 7.0)), (5.0, (5.0,)), (10.0, (0.0,))):
        for level in levels:
            lines = m.contour(dem, level, 1.0)
            r0 = 20.0 * (1.0 - level / 10.0)
            ideal = 2.0 * math.pi * r0
            err = abs(total_len(lines) - ideal) / ideal
            ok = ok and len(lines) == 1 and err <= TOL_LEN
            parts.append('等值距%g/level=%g %.2f%%' % (step, level, 100 * err))
    return ok, '等值距 1/5/10 m：%s，阈值 %.2f' % ('，'.join(parts), TOL_LEN)


ITEMS = [
    ('解析圆锥等值线（环数与总长）', item_cone),
    ('鞍面等值线（鞍点消歧）', item_saddle),
    ('加 σ=0.2 m 噪声', item_noise),
    ('点云格网取最小高程与空洞', item_grid),
    ('cloud_stats 平均高与中误差', item_stats),
    ('等值距 1/5/10 m', item_interval),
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
