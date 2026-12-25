# -*- coding: utf-8 -*-
"""lab14 最短路与服务区 —— 教师版完整实现。

教师备注（学生版 lab14.py 中埋设的 3 处陷阱）：

  陷阱 1（_is_stale 永远返回 False，不做陈旧项判断）
      错因：惰性删除的 Dijkstra 堆里可能同时存在同一个结点的多个版本。
            弹出时必须比较 dist[u] 与该条记录的距离，过期就直接丢弃。缺了
            这一步结果仍然正确，但同一个结点会被重复展开，弹出次数从 n 涨到
            O(m)，服务区/最短路规模一大就明显变慢。
      正确：return dist[u] < d。

  陷阱 2（_init_heap 只把第一个源点放进堆）
      错因：多源最短路要求所有源点初值 0 并全部入堆。只放第一个源点时，
            其余源点的近邻都要“绕回去”，服务区与多源距离全错。
      正确：遍历全部 sources 逐个入堆。

  陷阱 3（_limit 把“分钟”当“秒”用，漏乘 60）
      错因：服务区阈值以分钟给出、dist 以秒计，必须换单位。漏乘 60 后
            5 min 的阈值只有 5 s 的距离，服务区小到几乎为空。
      正确：return thresh * 60.0。
"""

import heapq

INF = float('inf')


def _init_heap(sources, dist, h=None):
    """把全部源点（初值 0）放进堆。"""
    heap = []
    for s in sources:
        s = int(s)
        if 0 <= s < len(dist):
            dist[s] = 0.0
            hv = 0.0 if h is None else float(h[s])
            heapq.heappush(heap, (hv, 0.0, s))
    return heap


def _is_stale(dist, u, d):
    """弹出的 (d, u) 是否已过期。"""
    return dist[u] < d


def _limit(thresh, speed=1.0):
    """把分钟阈值换成与 dist 一致的距离单位（米）。"""
    return float(thresh) * 60.0 * float(speed)


def dijkstra(indptr, indices, weights, sources):
    """多源 Dijkstra，返回距离数组（不可达为 inf）。"""
    n = len(indptr) - 1
    dist = [INF] * n
    heap = _init_heap(sources, dist)
    popped = 0
    while heap:
        d, u = heapq.heappop(heap)[1:]
        if _is_stale(dist, u, d):
            continue
        popped += 1
        for k in range(int(indptr[u]), int(indptr[u + 1])):
            v = int(indices[k])
            nd = d + float(weights[k])
            if nd < dist[v]:
                dist[v] = nd
                heapq.heappush(heap, (nd, nd, v))
    dijkstra.last_popped = popped
    return dist


def astar(indptr, indices, weights, s, t, h):
    """A* 单源单汇，返回 (s 到 t 的距离, 弹出结点数)。"""
    n = len(indptr) - 1
    if not (0 <= s < n and 0 <= t < n):
        return INF, 0
    if callable(h):
        hv = [float(h(i)) for i in range(n)]
    elif h is None:
        hv = [0.0] * n
    else:
        hv = [float(v) for v in h]
    g = [INF] * n
    g[s] = 0.0
    heap = [(hv[s], 0.0, s)]
    closed = [False] * n
    popped = 0
    while heap:
        f, d, u = heapq.heappop(heap)
        if _is_stale(g, u, d) or closed[u]:
            continue
        closed[u] = True
        popped += 1
        if u == t:
            break
        for k in range(int(indptr[u]), int(indptr[u + 1])):
            v = int(indices[k])
            nd = d + float(weights[k])
            if nd < g[v]:
                g[v] = nd
                heapq.heappush(heap, (nd + hv[v], nd, v))
    astar.last_popped = popped
    return g[t], popped


def service_area(dist, thresh, speed=1.0):
    """服务区：返回 (可达结点索引列表, 统计字典)。thresh 以分钟计。"""
    limit = _limit(thresh, speed)
    n = len(dist)
    idx = [i for i in range(n) if dist[i] <= limit]
    return idx, {'n': len(idx), 'total': n, 'fraction': (len(idx) / float(n)) if n else 0.0}


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab14 最短路与服务区 ==')
    import numpy as np
    n = 20
    rows = [[] for _ in range(n * n)]
    for j in range(n):
        for i in range(n):
            u = j * n + i
            if i + 1 < n:
                rows[u].append((u + 1, 10.0))
                rows[u + 1].append((u, 10.0))
            if j + 1 < n:
                rows[u].append((u + n, 10.0))
                rows[u + n].append((u, 10.0))
    indptr = [0]
    indices = []
    weights = []
    for r in rows:
        r.sort()
        for v, w in r:
            indices.append(v)
            weights.append(w)
        indptr.append(len(indices))
    indptr = np.array(indptr, dtype=np.int32)
    indices = np.array(indices, dtype=np.int32)
    weights = np.array(weights, dtype=np.float64)
    dist = dijkstra(indptr, indices, weights, [0])
    print('单源最短路到 (19,19) = %.1f m，弹出 %d 个结点' % (dist[-1], dijkstra.last_popped))
    d2, popped = astar(indptr, indices, weights, 0, n * n - 1, [0.0] * (n * n))
    print('A*(h=0) 到终点 = %.1f m，弹出 %d 个结点' % (d2, popped))
    for th in (5, 10, 15):
        idx, st = service_area(dist, th)
        print('%2d min 服务区：%d/%d 个结点（%.1f%%）' % (
            th, st['n'], st['total'], 100.0 * st['fraction']))


if __name__ == '__main__':
    demo()
