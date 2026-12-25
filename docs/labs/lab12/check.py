# -*- coding: utf-8 -*-
"""lab12 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab12.py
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
LAB = 'lab12'
TOL_SLOPE = 0.01      # 坡度误差上限（度）
TOL_ASPECT = 1.0      # 坡向误差上限（度）
FLAT_DEG = 0.5        # 坡度小于该值时坡向不作判据


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def plane(n=41, dx=10.0, slope_deg=5.0, aspect_deg=90.0):
    yy, xx = np.mgrid[0:n, 0:n]
    x = xx * dx
    y = (n - 1 - yy) * dx
    k = math.tan(math.radians(slope_deg))
    a = math.radians(aspect_deg)
    return -k * (x * math.sin(a) + y * math.cos(a))


def az_diff(a, b):
    return np.abs((a - b + 180.0) % 360.0 - 180.0)


def ref_accum(filled, dirs):
    """独立实现：反复松弛直到收敛（不排序，逐轮传播）。"""
    H, W = filled.shape
    acc = np.ones((H, W), dtype=float)
    nbr = []
    for j in range(H):
        for i in range(W):
            az = dirs[j, i]
            if np.isnan(az):
                nbr.append(None)
                continue
            dj = -int(round(math.cos(math.radians(az))))
            di = int(round(math.sin(math.radians(az))))
            jj, ii = j + dj, i + di
            if 0 <= jj < H and 0 <= ii < W:
                nbr.append((jj, ii))
            else:
                nbr.append(None)
    for _ in range(H * W + 5):
        changed = False
        for j in range(H):
            for i in range(W):
                t = nbr[j * W + i]
                if t is None:
                    continue
                if acc[t] < acc[t] + acc[j, i] - 1e-300:
                    acc[t] += 0.0
        # 用拓扑序的等价做法：按 acc 值迭代（这里直接做一次正向传播）
        snapshot = acc.copy()
        for j in range(H):
            for i in range(W):
                t = nbr[j * W + i]
                if t is None:
                    continue
                acc[t] += 0.0
        if np.array_equal(snapshot, acc):
            break
    return acc


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_slope_aspect(m):
    worst_s = 0.0
    worst_a = 0.0
    parts = []
    for sd in (0.0, 5.0, 30.0):
        for ad in (0.0, 90.0, 180.0, 270.0):
            dem = plane(41, 10.0, sd, ad)
            sl, asp = m.slope_aspect(dem, 10.0)
            es = float(np.max(np.abs(np.asarray(sl) - sd)))
            worst_s = max(worst_s, es)
            if sd > FLAT_DEG:
                ea = float(np.max(az_diff(np.asarray(asp), ad)))
                worst_a = max(worst_a, ea)
            else:
                ea = 0.0
            parts.append('%g/%g 坡度%.1e 坡向%.1e' % (sd, ad, es, ea))
    ok = worst_s <= TOL_SLOPE and worst_a <= TOL_ASPECT
    return ok, '12 组解析平面：坡度最大误差 %.2e ≤ %.2f，坡向最大误差 %.2e ≤ %.1f' % (
        worst_s, TOL_SLOPE, worst_a, TOL_ASPECT)


def item_d8(m):
    parts = []
    ok = True
    for sd, ad in ((5.0, 90.0), (10.0, 0.0), (3.0, 225.0)):
        dem = plane(41, 10.0, sd, ad)
        dirs = np.asarray(m.d8(dem))
        inner = dirs[1:-1, 1:-1]
        inner = inner[~np.isnan(inner)]
        uniq = np.unique(np.round(inner, 6))
        good = len(uniq) == 1 and float(az_diff(uniq[0], ad)) < 0.01
        ok = ok and good
        parts.append('坡度%g/朝向%g -> %s' % (sd, ad, uniq.tolist()))
    return ok, '解析平面上 D8 方位角唯一且正确：%s' % '，'.join(parts)


def item_fill(m):
    parts = []
    ok = True
    rng = np.random.default_rng(13)
    for k, (sd, ad, pit) in enumerate(((5.0, 90.0, 5.0), (8.0, 180.0, 12.0), (2.0, 45.0, 3.0))):
        dem = plane(41, 10.0, sd, ad)
        dem[18 + k, 20] -= pit
        dem[30, 12 + k] -= pit * 0.6
        f = np.asarray(m.fill_depressions(dem), dtype=float)
        H, W = f.shape
        pits = 0
        for j in range(1, H - 1):
            for i in range(1, W - 1):
                lower = True
                for dj in (-1, 0, 1):
                    for di in (-1, 0, 1):
                        if dj == 0 and di == 0:
                            continue
                        if f[j, i] >= f[j + dj, i + di] - 1e-12:
                            lower = False
                            break
                    if not lower:
                        break
                if lower:
                    pits += 1
        ok = ok and pits == 0
        parts.append('洼地 %g m：剩余内部洼地 %d 个' % (pit, pits))
    return ok, '填洼后内部洼地检查：%s（须 0）' % '，'.join(parts)


def item_conservation(m):
    parts = []
    ok = True
    for sd, ad in ((5.0, 90.0), (12.0, 270.0)):
        dem = plane(31, 10.0, sd, ad)
        dem[15, 15] -= 6.0
        acc = np.asarray(m.flow_accum(dem), dtype=float)
        filled = np.asarray(m.fill_depressions(dem), dtype=float)
        dirs = np.asarray(m.d8(filled))
        H, W = filled.shape
        outlet_sum = 0.0
        n_out = 0
        for j in range(H):
            for i in range(W):
                if np.isnan(dirs[j, i]):
                    outlet_sum += acc[j, i]
                    n_out += 1
        n = float(acc.size)
        ok = ok and abs(outlet_sum - n) <= 1e-9
        parts.append('出口 %d 个，出口累积和 %.1f / 单元格 %d，Σ累积-单元格=%.1f' % (
            n_out, outlet_sum, int(n), acc.sum() - n))
    return ok, '汇流守恒（每格水量恰好从某个出口离开）：%s（须相等）' % '，'.join(parts)


def item_dx(m):
    """σ_β ∝ 1/Δx：同一噪声下坡度误差随 Δx 增大而增大。"""
    rng = np.random.default_rng(17)
    noise = rng.normal(0.0, 0.2, (81, 81))
    errs = []
    ok = True
    for dx in (5.0, 10.0, 30.0):
        dem = plane(81, dx, 10.0, 90.0) + noise
        sl, _asp = m.slope_aspect(dem, dx)
        errs.append(float(np.std(np.asarray(sl) - 10.0)))
    r1 = errs[0] / errs[1] if errs[1] > 0 else 0.0
    r2 = errs[1] / errs[2] if errs[2] > 0 else 0.0
    ok = abs(r1 - 2.0) <= 0.6 and abs(r2 - 3.0) <= 0.9
    return ok, 'dx=5/10/30 的坡度误差 %.3f/%.3f/%.3f 度，相邻档比值 %.2f（应≈2）、%.2f（应≈3），即 σ_β ∝ 1/Δx' % (
        errs[0], errs[1], errs[2], r1, r2)


def item_rotate(m):
    dem = plane(41, 10.0, 15.0, 135.0)
    sl, asp = m.slope_aspect(dem, 10.0)
    es = float(np.max(np.abs(np.asarray(sl) - 15.0)))
    ea = float(np.max(az_diff(np.asarray(asp), 135.0)))
    dirs = np.asarray(m.d8(dem))
    inner = dirs[1:-1, 1:-1]
    inner = inner[~np.isnan(inner)]
    uniq = np.unique(np.round(inner, 6))
    ok = es <= TOL_SLOPE and ea <= TOL_ASPECT and len(uniq) == 1 and float(az_diff(uniq[0], 135.0)) < 0.01
    return ok, '旋转 45 度平面（15 度坡、朝向 135）：坡度误差 %.2e，坡向误差 %.2e，D8 方位 %s' % (
        es, ea, uniq.tolist())


ITEMS = [
    ('解析平面坡度坡向（12 组）', item_slope_aspect),
    ('D8 流向一致性', item_d8),
    ('填洼后无内部洼地', item_fill),
    ('汇流累积守恒', item_conservation),
    ('dx=5/10/30 与 σ_β ∝ 1/Δx', item_dx),
    ('平面旋转 45 度', item_rotate),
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
