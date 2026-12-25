# -*- coding: utf-8 -*-
"""lab09 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab09.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab09'
TOL_SPEEDUP = 5.0        # 加速比下限（式 E-2）
TOL_VISIT = 0.20         # 访问结点数占 n 的比例上限


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def gen_points(n, seed=2026, clustered=False):
    rng = np.random.default_rng(seed)
    if not clustered:
        return rng.random((n, 2))
    c = rng.random((8, 2))
    idx = rng.integers(0, 8, n)
    pts = c[idx] + rng.normal(0.0, 0.02, (n, 2))
    return np.clip(pts, 0.0, 1.0)


def gen_rects(nq, seed=7):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(nq):
        x = rng.random() * 0.8
        y = rng.random() * 0.8
        w = 0.02 + rng.random() * 0.18
        h = 0.02 + rng.random() * 0.18
        out.append((x, y, x + w, y + h))
    return out


def gen_queries(nq, seed=8):
    rng = np.random.default_rng(seed)
    return [(float(rng.random()), float(rng.random())) for _ in range(nq)]


def brute_range(plist, rect):
    x0, y0, x1, y1 = rect
    return set(i for i, (x, y) in enumerate(plist) if x0 <= x <= x1 and y0 <= y <= y1)


def brute_knn(plist, q, k):
    qx, qy = q
    d = [(x - qx) ** 2 + (y - qy) ** 2 for x, y in plist]
    order = sorted(range(len(d)), key=lambda i: d[i])[:k]
    return set(order)


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_kd_range(m):
    pts = gen_points(5000)
    plist = pts.tolist()
    kd = m.KDTree(pts).build()
    bad = 0
    for rect in gen_rects(200):
        if set(kd.range_query(rect)) != brute_range(plist, rect):
            bad += 1
    return bad == 0, 'n=5000，200 次矩形查询，与暴力不一致 %d 次（须 0）' % bad


def item_kd_knn(m):
    pts = gen_points(5000, seed=11)
    plist = pts.tolist()
    kd = m.KDTree(pts).build()
    bad = 0
    for q in gen_queries(100):
        for k in (1, 10, 50):
            if set(kd.knn(q, k)) != brute_knn(plist, q, k):
                bad += 1
    return bad == 0, 'n=5000，100 点 x k=1/10/50，与暴力不一致 %d 组（须 0）' % bad


def item_speed_range(m):
    pts = gen_points(50000, seed=13)
    plist = pts.tolist()
    kd = m.KDTree(pts).build()
    rects = gen_rects(40)
    t0 = time.perf_counter()
    for r in rects:
        brute_range(plist, r)
    tb = time.perf_counter() - t0
    t0 = time.perf_counter()
    for r in rects:
        kd.range_query(r)
    ti = time.perf_counter() - t0
    s = tb / ti if ti > 0 else 0.0
    return s >= TOL_SPEEDUP, 'n=5e4、40 次矩形查询：暴力 %.3f s / 索引 %.3f s，加速比 %.1f ≥ %.1f' % (
        tb, ti, s, TOL_SPEEDUP)


def item_speed_knn(m):
    pts = gen_points(50000, seed=17)
    plist = pts.tolist()
    kd = m.KDTree(pts).build()
    qs = gen_queries(40)
    t0 = time.perf_counter()
    for q in qs:
        brute_knn(plist, q, 10)
    tb = time.perf_counter() - t0
    t0 = time.perf_counter()
    for q in qs:
        kd.knn(q, 10)
    ti = time.perf_counter() - t0
    s = tb / ti if ti > 0 else 0.0
    return s >= TOL_SPEEDUP, 'n=5e4、40 次 kNN(k=10)：暴力 %.3f s / 索引 %.3f s，加速比 %.1f ≥ %.1f' % (
        tb, ti, s, TOL_SPEEDUP)


def item_visits(m):
    pts = gen_points(50000, seed=19)
    kd = m.KDTree(pts).build()
    worst = 0
    for r in gen_rects(50):
        kd.range_query(r)
        worst = max(worst, kd.last_visited)
    ratio = worst / float(len(pts))
    return ratio <= TOL_VISIT, '50 次查询中最大访问结点 %d，占 n=5e4 的 %.2f%% ≤ %.0f%%' % (
        worst, 100.0 * ratio, 100.0 * TOL_VISIT)


def item_rtree(m):
    bad = 0
    details = []
    for n in (1000, 10000):
        pts = gen_points(n, seed=23)
        plist = pts.tolist()
        rt = m.RTree([]).bulk_load(plist, 16)
        cnt = 0
        for rect in gen_rects(60):
            if set(rt.range_query(rect)) != brute_range(plist, rect):
                cnt += 1
        bad += cnt
        details.append('n=%d 不一致 %d 次' % (n, cnt))
    return bad == 0, 'R 树 bulk_load(cap=16) 范围查询：%s（须 0）' % '，'.join(details)


def item_scale(m):
    parts = []
    ok = True
    for n, clustered in ((1000, False), (10000, True), (100000, False)):
        pts = gen_points(n, seed=29, clustered=clustered)
        plist = pts.tolist()
        kd = m.KDTree(pts).build()
        cnt = 0
        for rect in gen_rects(10):
            if set(kd.range_query(rect)) != brute_range(plist, rect):
                cnt += 1
        ok = ok and cnt == 0
        parts.append('n=%d%s 不一致 %d' % (n, '(聚簇)' if clustered else '', cnt))
    return ok, 'k-d 树规模与分布变式：%s（须 0）' % '，'.join(parts)


ITEMS = [
    ('k-d 树范围查询正确性', item_kd_range),
    ('k-d 树 kNN 正确性（k=1/10/50）', item_kd_knn),
    ('范围查询加速比', item_speed_range),
    ('kNN 加速比', item_speed_knn),
    ('k-d 树访问结点数', item_visits),
    ('R 树范围查询正确性', item_rtree),
    ('n=1e3/1e4/1e5 与聚簇分布', item_scale),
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
