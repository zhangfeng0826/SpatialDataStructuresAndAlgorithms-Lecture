# -*- coding: utf-8 -*-
"""lab13 建图与 CSR —— 学生版骨架。

运行： python lab13.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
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
    return rows


def _sorted_row(pairs):
    """把 (邻居, 权重) 排序后拆成两个列表。"""
    idx = sorted(p[0] for p in pairs)
    w = sorted(p[1] for p in pairs)
    return idx, w


def _indptr(rows):
    """CSR 行偏移数组。"""
    ptr = np.zeros(len(rows) + 1, dtype=np.int32)
    s = 0
    for i, r in enumerate(rows):
        s += len(r)
        ptr[i] = s
    return ptr


def build_csr(edges, n):
    """由 (u, v, w) 边表构造对称 CSR，返回 (indptr, indices, weights)。

    平行边只保留最小权重。
    """
    # TODO(缺口1): 去重（平行边取最小权）后构造对称邻接表，
    #   再用 _indptr / _sorted_row 组装出 (indptr, indices, weights)
    #   indices 用 np.int32，weights 用 np.float64
    indptr = np.zeros(n + 1, dtype=np.int32)
    indices = np.zeros(0, dtype=np.int32)
    weights = np.zeros(0, dtype=np.float64)
    return indptr, indices, weights


def csr_bfs(indptr, indices, s):
    """CSR 上的广度优先遍历，返回跳数数组（-1 表示不可达）。"""
    n = len(indptr) - 1
    dist = [-1] * n
    # TODO(缺口2): 用队列做 BFS，沿 CSR 的行区间遍历邻居，记录跳数
    return dist


def estimate_csr_bytes(n, m):
    """估算 n 结点、m 条无向边的对称 CSR 占用字节数。"""
    # TODO(缺口3): 行偏移 (n+1) 个 int32 + 2m 个 int32 索引 + 2m 个 float64 权重
    return 0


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
    try:
        print('从 0 出发可达 %d 个结点，最远 %d 跳' % (
            sum(1 for d in dist if d >= 0), max(dist)))
    except Exception as exc:
        print('（BFS 尚未实现：%s）' % type(exc).__name__)
    print('估算字节 %d，实测 %d' % (
        estimate_csr_bytes(n, len(edges)),
        indptr.nbytes + indices.nbytes + weights.nbytes))


if __name__ == '__main__':
    demo()
