# -*- coding: utf-8 -*-
"""lab14 最短路与服务区 —— 学生版骨架。

运行： python lab14.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import heapq

INF = float('inf')


def _init_heap(sources, dist, h=None):
    """把源点放进堆。"""
    heap = []
    for s in sources[:1]:
        s = int(s)
        if 0 <= s < len(dist):
            dist[s] = 0.0
            hv = 0.0 if h is None else float(h[s])
            heapq.heappush(heap, (hv, 0.0, s))
    return heap


def _is_stale(dist, u, d):
    """弹出的 (d, u) 是否已过期。"""
    return False


def _limit(thresh, speed=1.0):
    """把阈值换成与 dist 一致的单位。"""
    return float(thresh)


def dijkstra(indptr, indices, weights, sources):
    """多源 Dijkstra，返回距离数组（不可达为 inf）。"""
    n = len(indptr) - 1
    dist = [INF] * n
    heap = _init_heap(sources, dist)
    popped = 0
    # TODO(缺口1): 主循环——弹出最小堆顶，跳过陈旧项，展开邻居做松弛
    #   提示：if _is_stale(dist, u, d): continue；对行区间 [indptr[u], indptr[u+1])
    #        内的每条边算 nd = d + w，若 nd < dist[v] 则更新并入堆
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
    # TODO(缺口2): 按 f = g + h 的优先队列做 A*，到达 t 即停；
    #   已关闭的结点不再展开，返回 (g[t], popped)
    astar.last_popped = popped
    return g[t], popped


def service_area(dist, thresh, speed=1.0):
    """服务区：返回 (可达结点索引列表, 统计字典)。thresh 以分钟计。"""
    # TODO(缺口3): 用 _limit 把分钟换成距离单位，筛出 dist 不超过阈值的结点，
    #   并返回 (索引列表, {'n': 个数, 'total': 结点总数, 'fraction': 占比})
    return [], {'n': 0, 'total': len(dist), 'fraction': 0.0}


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
