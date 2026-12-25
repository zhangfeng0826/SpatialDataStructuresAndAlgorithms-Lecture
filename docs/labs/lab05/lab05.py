# -*- coding: utf-8 -*-
"""lab05 缓冲区与 D-P 简化（对 Shapely）—— 学生版骨架。

运行： python lab05.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math

import numpy as np


def _axis_centers(x0, n, dx):
    """坐标序列。"""
    return [x0 + i * dx for i in range(n)]


def _dist_point_seg(px, py, a, b):
    """点到线段的欧氏距离。"""
    ax, ay = a[0], a[1]
    bx, by = b[0], b[1]
    dx = bx - ax
    dy = by - ay
    l2 = dx * dx + dy * dy
    if l2 == 0.0:
        return math.hypot(px - ax, py - ay)
    t = ((px - ax) * dx + (py - ay) * dy) / l2
    t = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)
    return math.hypot(px - (ax + t * dx), py - (ay + t * dy))


def _dist_point_polyline(px, py, pts):
    """点到折线（首尾相接的线段串）的最小距离。"""
    if len(pts) == 1:
        return math.hypot(px - pts[0][0], py - pts[0][1])
    return min(_dist_point_seg(px, py, pts[i], pts[i + 1]) for i in range(len(pts) - 1))


def buffer_mask(pts, r, dx):
    """距离场法生成线状目标的缓冲区掩膜（格心判定）。

    返回 (mask, x0, y0)：mask[j, i] 为 True 表示格心落在缓冲区内；
    x0/y0 为网格原点（第 0 行第 0 列像元的左下角）。
    """
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    x0 = min(xs) - r - dx
    y0 = min(ys) - r - dx
    nx = int(math.ceil((max(xs) + r + dx - x0) / dx))
    ny = int(math.ceil((max(ys) + r + dx - y0) / dx))
    cxs = _axis_centers(x0, nx, dx)
    cys = _axis_centers(y0, ny, dx)
    mask = np.zeros((ny, nx), dtype=bool)
    # TODO(缺口1): 逐像元用格心到折线的距离与 r 比较，填充掩膜
    #   提示：for j in range(ny): for i in range(nx): 用 _dist_point_polyline(cxs[i], cys[j], pts) <= r
    return mask, x0, y0


def _seg_dev(p, a, b):
    """点 p 到弦 ab 所在直线的距离。"""
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    l2 = dx * dx + dy * dy
    if l2 == 0.0:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    return abs((p[0] - a[0]) * dy - (p[1] - a[1]) * dx) / math.sqrt(l2)


def _max_dev(points, i, j):
    """在 points[i..j] 之间找偏离弦 points[i]-points[j] 最大的点。

    返回 (最大偏差, 点索引)；区间内无点时返回 (-1.0, -1)。
    """
    # TODO(缺口2): 遍历 i+1..j-1，用 _seg_dev 求偏差并记录最大者
    return -1.0, -1


def dp(points, eps):
    """Douglas-Peucker 折线简化，首尾点强制保留。"""
    n = len(points)
    if n < 3 or eps < 0:
        return list(points)
    keep = [False] * n
    keep[0] = True
    keep[n - 1] = True
    stack = [(0, n - 1)]
    while stack:
        i, j = stack.pop()
        dmax, k = _max_dev(points, i, j)
        if dmax > eps and k > i and k < j:
            keep[k] = True
            stack.append((k, j))
    return [points[t] for t in range(n) if keep[t]]


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab05 缓冲区与 D-P 简化 ==')
    pts = [(0.0, 0.0), (40.0, 0.0), (40.0, 20.0)]
    for r in (5.0, 20.0, 50.0):
        dx = r / 8.0
        mask, x0, y0 = buffer_mask(pts, r, dx)
        print('r=%5.1f dx=%5.2f 网格 %dx%d 面积 %.1f' % (
            r, dx, mask.shape[1], mask.shape[0], mask.sum() * dx * dx))
    line = [(0.0, 0.0), (2.0, 0.1), (4.0, -0.1), (6.0, 5.0), (8.0, 6.0), (10.0, 6.1)]
    for eps in (0.5, 2.0, 5.0):
        s = dp(line, eps)
        print('eps=%.1f 顶点 %d -> %d' % (eps, len(line), len(s)))


if __name__ == '__main__':
    demo()
