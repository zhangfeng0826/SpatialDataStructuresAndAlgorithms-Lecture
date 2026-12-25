# -*- coding: utf-8 -*-
"""lab13 建图与 CSR —— 教师版完整实现。

教师备注（学生版 lab13.py 中埋设的 3 处陷阱）：

  陷阱 1（_indptr 把累加结果写进 ptr[i] 而不是 ptr[i+1]）
      错因：CSR 的行偏移数组是 [0, c0, c0+c1, ...]，长度 n+1，ptr[0] 必须
            是 0。写成 ptr[i] = s 后整个数组左移一格、末尾多出一个 0，
            每行的起止下标全部错位，第 0 行读成空、最后一行越界。
      正确：ptr[i + 1] = s。

  陷阱 2（_row_lists 只加了一个方向的邻接）
      错因：道路网络是无向图，边 (u, v) 必须在 u 与 v 的邻接表里各放一次。
            只加 u 方向时，从 v 出发的遍历完全走不出去，连通分量数偏大、
            BFS 只能到达一半结点。
      正确：rows[u].append((v, w)) 与 rows[v].append((u, w)) 成对出现。

  陷阱 3（_sorted_row 把 indices 与 weights 分别排序）
      错因：按邻居索引排序时权重必须跟着搬家。两者各自排序后，权重与
            索引的对应关系被打乱，Dijkstra 会用错误的边权，结果全错。
      正确：对 (邻居, 权重) 二元组整体排序再拆开。
"""

from collections import deque

import numpy as np


def _row_lists(edges, n):
    """邻接表：每行是 [(邻居, 权重)]。"""
    rows = [[] for _ in range(n)]
    for u, v, w in edges:
        u = int(u)
        v = int(v)
        if u == v or not (0 <= u < n) or not (0 <= v < n):
            continue
        rows[u].append((v, float(w)))
        rows[v].append((u, float(w)))
    return rows


def _sorted_row(pairs):
    """把 (邻居, 权重) 按邻居排序后拆成两个列表。"""
    pairs = sorted(pairs, key=lambda t: t[0])
    idx = [p[0] for p in pairs]
    w = [p[1] for p in pairs]
    return idx, w


def _indptr(rows):
    """CSR 行偏移数组（长度 n+1）。"""
    ptr = np.zeros(len(rows) + 1, dtype=np.int32)
    s = 0
    for i, r in enumerate(rows):
        s += len(r)
        ptr[i + 1] = s
    return ptr


def build_csr(edges, n):
    """由 (u, v, w) 边表构造对称 CSR，返回 (indptr, indices, weights)。

    平行边只保留最小权重。
    """
    best = {}
    for u, v, w in edges:
        u = int(u)
        v = int(v)
        if u == v or not (0 <= u < n) or not (0 <= v < n):
            continue
        w = float(w)
        for a, b in ((u, v), (v, u)):
            key = (a, b)
            if key not in best or w < best[key]:
                best[key] = w
    rows = [[] for _ in range(n)]
    for (a, b), w in best.items():
        rows[a].append((b, w))
    indptr = _indptr(rows)
    indices = []
    weights = []
    for r in rows:
        idx, w = _sorted_row(r)
        indices.extend(idx)
        weights.extend(w)
    return (indptr,
            np.array(indices, dtype=np.int32),
            np.array(weights, dtype=np.float64))


def csr_bfs(indptr, indices, s):
    """CSR 上的广度优先遍历，返回跳数数组（-1 表示不可达）。"""
    n = len(indptr) - 1
    dist = [-1] * n
    if n <= 0 or not (0 <= s < n):
        return dist
    dist[s] = 0
    q = deque([s])
    while q:
        u = q.popleft()
        for k in range(int(indptr[u]), int(indptr[u + 1])):
            v = int(indices[k])
            if dist[v] < 0:
                dist[v] = dist[u] + 1
                q.append(v)
    return dist


def estimate_csr_bytes(n, m):
    """估算 n 结点、m 条无向边的对称 CSR 占用字节数。"""
    n = int(n)
    m = int(m)
    return (n + 1) * 4 + (2 * m) * 4 + (2 * m) * 8


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab13 建图与 CSR ==')
    import random
    rng = random.Random(13)
    n = 12
    edges = []
    for i in range(n - 1):
        edges.append((i, i + 1, 1.0 + rng.random()))
    for _ in range(8):
        u = rng.randrange(n)
        v = rng.randrange(n)
        edges.append((u, v, 1.0 + rng.random()))
    indptr, indices, weights = build_csr(edges, n)
    print('indptr 长度 %d（n+1=%d）' % (len(indptr), n + 1))
    print('indices 长度 %d，weights 长度 %d' % (len(indices), len(weights)))
    dist = csr_bfs(indptr, indices, 0)
    print('从 0 出发可达 %d 个结点，最远 %d 跳' % (
        sum(1 for d in dist if d >= 0), max(dist)))
    print('估算字节 %d，实测 %d' % (
        estimate_csr_bytes(n, len(edges)),
        indptr.nbytes + indices.nbytes + weights.nbytes))


if __name__ == '__main__':
    demo()
