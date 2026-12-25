# -*- coding: utf-8 -*-
"""lab13 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab13.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import os
import sys
import time
from collections import deque

import numpy as np
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab13'
TOL_BYTES = 0.15


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def gen_graph(n, m, seed=13, dup=False):
    rng = np.random.default_rng(seed)
    edges = []
    for i in range(1, n):
        edges.append((int(rng.integers(0, i)), i, float(1.0 + rng.random())))
    while len(edges) < m:
        u = int(rng.integers(0, n))
        v = int(rng.integers(0, n))
        if u == v:
            continue
        edges.append((u, v, float(1.0 + rng.random())))
        if dup and rng.random() < 0.3:
            edges.append((v, u, float(0.5 + rng.random())))
    return edges


def ref_adj(edges, n):
    adj = [dict() for _ in range(n)]
    for u, v, w in edges:
        if u == v:
            continue
        for a, b in ((u, v), (v, u)):
            if b not in adj[a] or w < adj[a][b]:
                adj[a][b] = float(w)
    return adj


def ref_components(adj):
    n = len(adj)
    seen = [False] * n
    cnt = 0
    for s in range(n):
        if seen[s]:
            continue
        cnt += 1
        seen[s] = True
        q = deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    q.append(v)
    return cnt


def rows_of(indptr, indices, n):
    out = []
    for i in range(n):
        a, b = int(indptr[i]), int(indptr[i + 1])
        out.append([int(v) for v in indices[a:b]])
    return out


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_csr(m):
    n = 200
    edges = gen_graph(n, 800)
    indptr, indices, weights = m.build_csr(edges, n)
    indptr = np.asarray(indptr)
    indices = np.asarray(indices)
    if len(indptr) != n + 1:
        return False, 'indptr 长度 %d（应为 n+1=%d）' % (len(indptr), n + 1)
    got = rows_of(indptr, indices, n)
    adj = ref_adj(edges, n)
    want = [sorted(adj[i].keys()) for i in range(n)]
    bad = sum(1 for i in range(n) if got[i] != want[i])
    return bad == 0, 'n=200、m=%d：indptr/indices 与对称邻接表逐行比较，不一致 %d 行（须 0）' % (
        len(edges), bad)


def item_weights(m):
    n = 120
    edges = gen_graph(n, 500)
    indptr, indices, weights = m.build_csr(edges, n)
    indptr = np.asarray(indptr)
    indices = np.asarray(indices)
    weights = np.asarray(weights)
    adj = ref_adj(edges, n)
    bad = 0
    for i in range(n):
        for k in range(int(indptr[i]), int(indptr[i + 1])):
            v = int(indices[k])
            if abs(float(weights[k]) - adj[i][v]) > 1e-12:
                bad += 1
    return bad == 0, 'weights 与 indices 的位置对应关系：错位 %d 处（须 0，含平行边取最小权）' % bad


def item_components(m):
    parts = []
    ok = True
    for n, mm, seed in ((300, 400, 21), (400, 600, 22), (500, 500, 23)):
        edges = gen_graph(n, mm, seed)
        indptr, indices, _w = m.build_csr(edges, n)
        indptr = np.asarray(indptr)
        indices = np.asarray(indices)
        seen = set()
        cnt = 0
        for s in range(n):
            if s in seen:
                continue
            dist = m.csr_bfs(indptr, indices, s)
            cnt += 1
            for i, d in enumerate(dist):
                if d >= 0:
                    seen.add(i)
        ref = ref_components(ref_adj(edges, n))
        ok = ok and cnt == ref
        parts.append('n=%d 实测 %d/参考 %d' % (n, cnt, ref))
    return ok, '连通分量数（BFS 遍历次数 对 暴力）：%s' % '，'.join(parts)


def item_bytes(m):
    parts = []
    ok = True
    for n, mm in ((1000, 4000), (10000, 40000), (100000, 400000)):
        edges = []
        for off in (1, 7, 13, 29):
            edges.extend([(i, (i + off) % n, 1.0) for i in range(n)])
        mm = len(edges)
        indptr, indices, weights = m.build_csr(edges, n)
        meas = np.asarray(indptr).nbytes + np.asarray(indices).nbytes + np.asarray(weights).nbytes
        est = float(m.estimate_csr_bytes(n, mm))
        dev = abs(est - meas) / max(meas, 1)
        ok = ok and dev <= TOL_BYTES
        parts.append('n=%d m=%d 偏差 %.2f%%' % (n, mm, 100 * dev))
    return ok, 'CSR 字节估算对实测：%s，阈值 %.2f' % ('，'.join(parts), TOL_BYTES)


def item_bfs_speed(m):
    parts = []
    ok = True
    for n in (50000, 100000):
        edges = [(i, i + 1, 1.0) for i in range(n - 1)]
        edges += [(int(i * 3 % n), int((i * 7 + 5) % n), 1.0) for i in range(n)]
        indptr, indices, _w = m.build_csr(edges, n)
        t0 = time.perf_counter()
        dist = m.csr_bfs(np.asarray(indptr), np.asarray(indices), 0)
        dt = time.perf_counter() - t0
        reach = sum(1 for d in dist if d >= 0)
        ok = ok and reach == n and dt < 2.0
        parts.append('n=%d 可达 %d/%d 用时 %.3fs' % (n, reach, n, dt))
    return ok, 'BFS 线性性检查（须全部可达、单次 < 2 s）：%s' % '，'.join(parts)


def item_parallel(m):
    n = 60
    edges = [(0, 1, 5.0), (1, 0, 2.0), (0, 1, 9.0)]
    edges += [(i, i + 1, 1.0) for i in range(1, n - 1)]
    indptr, indices, weights = m.build_csr(edges, n)
    indptr = np.asarray(indptr)
    indices = np.asarray(indices)
    weights = np.asarray(weights)
    row0 = {}
    for k in range(int(indptr[0]), int(indptr[1])):
        row0[int(indices[k])] = float(weights[k])
    ok = len(row0) == 1 and abs(row0.get(1, -1.0) - 2.0) < 1e-12
    return ok, '平行边（3 条 0-1 边）保留最小权：行 0 邻居 %s，权重应 2.0' % row0


ITEMS = [
    ('CSR 结构（对 scipy csr_matrix）', item_csr),
    ('weights 与 indices 对齐', item_weights),
    ('连通分量数（对暴力 BFS）', item_components),
    ('CSR 字节估算（n=1e3/1e4/1e5）', item_bytes),
    ('BFS 线性性与规模', item_bfs_speed),
    ('平行边保留最小权', item_parallel),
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
