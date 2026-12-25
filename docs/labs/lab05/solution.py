# -*- coding: utf-8 -*-
"""lab05 缓冲区与 D-P 简化（对 Shapely）—— 教师版完整实现。

教师备注（学生版 lab05.py 中埋设的 3 处陷阱）：

  陷阱 1（_axis_centers 返回格角坐标而不是格心坐标）
      错因：掩膜判定必须用像元中心（格心）代表整个像元。用格角 x0+i*dx
            等于把整个距离场平移半个像元，缓冲区边界处的像元系统性多算，
            面积相对误差从 <1% 涨到 3.7%~5.5%，越过 3% 判据。
      正确：return [x0 + (i + 0.5) * dx for i in range(n)]。

  陷阱 2（_seg_dev 用“点到无限直线”的距离）
      错因：D-P 的偏差是点到“线段”的距离。对落在段外侧的点，直线距离恒
            小于真实距离，偏差被低估，本该保留的拐点被删掉，简化结果既不
            满足 ≤ eps 的约束也丢形状。
      正确：先求投影参数并截断到 [0,1]，再算点到投影点的距离。

  陷阱 3（dp 的栈只压入右半段，丢掉了左半段）
      错因：找到最大偏差点 k 后必须把 (i, k) 与 (k, j) 两段都压栈，只压
            右半段会让左半段的拐点全部丢失，输出的折线严重变形。
      正确：stack.append((i, k)) 与 stack.append((k, j)) 成对出现。
"""

import math

import numpy as np


def _axis_centers(x0, n, dx):
    """格心坐标序列（第 i 个像元的中心）。"""
    return [x0 + (i + 0.5) * dx for i in range(n)]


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
    for j in range(ny):
        cy = cys[j]
        for i in range(nx):
            if _dist_point_polyline(cxs[i], cy, pts) <= r:
                mask[j, i] = True
    return mask, x0, y0


def _seg_dev(p, a, b):
    """点 p 到线段 ab 的距离（D-P 的偏差量）。"""
    return _dist_point_seg(p[0], p[1], a, b)


def _max_dev(points, i, j):
    """在 points[i..j] 之间找偏离弦 points[i]-points[j] 最大的点。

    返回 (最大偏差, 点索引)；区间内无点时返回 (-1.0, -1)。
    """
    dmax = -1.0
    k = -1
    a = points[i]
    b = points[j]
    for m in range(i + 1, j):
        d = _seg_dev(points[m], a, b)
        if d > dmax:
            dmax = d
            k = m
    return dmax, k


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
            stack.append((i, k))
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
