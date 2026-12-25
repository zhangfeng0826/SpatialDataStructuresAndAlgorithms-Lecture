# -*- coding: utf-8 -*-
"""lab14 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab14.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra as sp_dijkstra

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab14'
TOL_DIST = 1e-9


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def grid_graph(n=40, step=10.0, seed=3):
    """n×n 网格图（8 邻域，权为长度扰动），返回 (indptr, indices, weights, coords)。

    权值对 (u, v) 与 (v, u) 取同一个值，保证图是无向且对称的。
    """
    rows = [[] for _ in range(n * n)]
    coords = []
    for j in range(n):
        for i in range(n):
            coords.append((i * step, (n - 1 - j) * step))

    def w_of(u, v):
        a, b = min(u, v), max(u, v)
        jitter = 1.0 + 0.05 * (((a * 37 + b * 91) % 100) / 100.0)
        dj = (b // n) - (a // n)
        di = (b % n) - (a % n)
        base = step * (math.sqrt(2.0) if (dj != 0 and di != 0) else 1.0)
        return base * jitter

    for j in range(n):
        for i in range(n):
            u = j * n + i
            for dj in (-1, 0, 1):
                for di in (-1, 0, 1):
                    if dj == 0 and di == 0:
                        continue
                    jj, ii = j + dj, i + di
                    if not (0 <= jj < n and 0 <= ii < n):
                        continue
                    v = jj * n + ii
                    rows[u].append((v, w_of(u, v)))
    indptr = [0]
    indices = []
    weights = []
    for r in rows:
        r.sort()
        for v, w in r:
            indices.append(v)
            weights.append(w)
        indptr.append(len(indices))
    return (np.array(indptr, dtype=np.int32), np.array(indices, dtype=np.int32),
            np.array(weights, dtype=np.float64), coords)


def to_sparse(indptr, indices, weights, n):
    data = np.asarray(weights, dtype=float)
    m = csr_matrix((data, np.asarray(indices), np.asarray(indptr)), shape=(n, n))
    return m


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_dijkstra(m):
    indptr, indices, weights, _c = grid_graph(40)
    n = 40 * 40
    sp = to_sparse(indptr, indices, weights, n)
    ref = sp_dijkstra(sp, directed=False, indices=0)
    worst = 0.0
    for src in (0, 123, 800):
        dist = np.asarray(m.dijkstra(indptr, indices, weights, [src]), dtype=float)
        r = sp_dijkstra(sp, directed=False, indices=src)
        worst = max(worst, float(np.max(np.abs(dist - r))))
    d0 = np.asarray(m.dijkstra(indptr, indices, weights, [0]), dtype=float)
    worst = max(worst, float(np.max(np.abs(d0 - ref))))
    return worst <= TOL_DIST, '单源 3 组 + 首源，与 scipy csgraph.dijkstra 最大偏差 %.2e ≤ 1e-09' % worst


def item_dijkstra_multi(m):
    indptr, indices, weights, _c = grid_graph(40)
    n = 40 * 40
    sp = to_sparse(indptr, indices, weights, n)
    srcs = [0, 1599, 820]
    dist = np.asarray(m.dijkstra(indptr, indices, weights, srcs), dtype=float)
    ref = sp_dijkstra(sp, directed=False, indices=srcs)
    ref = ref.min(axis=0)
    worst = float(np.max(np.abs(dist - ref)))
    return worst <= TOL_DIST, '3 个源点的多源最短路，与 scipy 逐源取最小比较，最大偏差 %.2e ≤ 1e-09' % worst


def item_astar(m):
    indptr, indices, weights, coords = grid_graph(40)
    n = 40 * 40
    s, t = 0, n - 1
    dist_d = np.asarray(m.dijkstra(indptr, indices, weights, [s]), dtype=float)
    m.dijkstra(indptr, indices, weights, [s])
    pop_d = getattr(m.dijkstra, 'last_popped', None)
    if pop_d is None:
        return False, 'dijkstra 未记录 last_popped'
    tx, ty = coords[t]

    def h(i):
        x, y = coords[i]
        return math.hypot(x - tx, y - ty) * 0.9

    d_a, pop_a = m.astar(indptr, indices, weights, s, t, h)
    ok = abs(float(d_a) - float(dist_d[t])) <= TOL_DIST and pop_a <= pop_d
    return ok, 'A*(h=0.9x欧氏) 距离 %.4f / Dijkstra %.4f，弹出 %d ≤ %d' % (
        d_a, dist_d[t], pop_a, pop_d)


def item_stale(m):
    indptr, indices, weights, _c = grid_graph(40)
    n = 40 * 40
    m.dijkstra(indptr, indices, weights, [0])
    pop = getattr(m.dijkstra, 'last_popped', None)
    if pop is None:
        return False, 'dijkstra 未记录 last_popped'
    return pop <= n, '单源 Dijkstra 弹出结点 %d 个（≤ n=%d，说明做了陈旧项判断）' % (pop, n)


def item_service(m):
    indptr, indices, weights, _c = grid_graph(40)
    n = 40 * 40
    dist = np.asarray(m.dijkstra(indptr, indices, weights, [0]), dtype=float)
    parts = []
    ok = True
    for th in (5, 10, 15):
        idx, st = m.service_area(dist, th)
        want = set(int(i) for i in np.nonzero(dist <= th * 60.0)[0])
        got = set(int(i) for i in idx)
        ok = ok and got == want and st['n'] == len(want)
        parts.append('%d min 实测 %d/暴力 %d' % (th, len(got), len(want)))
    return ok, '服务区（5/10/15 min，速度 1 m/s）：%s' % '，'.join(parts)


def item_directed(m):
    """有向单行道：只保留 u->v 方向，验证最短路非对称。"""
    n = 6
    edges = csr_matrix((np.array([1.0, 1.0, 1.0]),
                        (np.array([0, 1, 2]), np.array([1, 2, 3]))), shape=(n, n))
    indptr = edges.indptr.astype(np.int32)
    indices = edges.indices.astype(np.int32)
    weights = edges.data.astype(np.float64)
    d_fwd = np.asarray(m.dijkstra(indptr, indices, weights, [0]), dtype=float)
    d_bwd = np.asarray(m.dijkstra(indptr, indices, weights, [3]), dtype=float)
    ok = abs(d_fwd[3] - 3.0) < 1e-12 and math.isinf(d_bwd[0])
    return ok, '有向链 0->1->2->3：正向到 3 = %.1f（应 3），反向到 0 = %s（应 inf）' % (
        d_fwd[3], d_bwd[0])


ITEMS = [
    ('单源 Dijkstra（对 scipy csgraph）', item_dijkstra),
    ('多源 Dijkstra', item_dijkstra_multi),
    ('A* 与 Dijkstra 一致且弹出更少', item_astar),
    ('陈旧项判断（弹出数 ≤ n）', item_stale),
    ('服务区 5/10/15 min', item_service),
    ('有向单行道', item_directed),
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
