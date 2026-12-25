# -*- coding: utf-8 -*-
"""lab10 空间内插与 TIN —— 学生版骨架。

运行： python lab10.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math

import numpy as np


def idw(xs, ys, zs, qx, qy, p=2):
    """反距离权重插值（p 次幂），返回 (qx, qy) 处的估值。"""
    s = 0.0
    wsum = 0.0
    # TODO(缺口1): 累加权重与加权值：w = 1 / d^p（d 为欧氏距离），
    #   注意 d == 0 时直接返回该点高程
    return s / wsum if wsum else 0.0


def bilinear(grid, x0, y0, dx, qx, qy):
    """规则网格双线性内插，grid[j, i] 对应 (x0 + i*dx, y0 + j*dx)。"""
    g = np.asarray(grid, dtype=float)
    ny, nx = g.shape
    fx = qx / dx
    fy = qy / dx
    i = int(math.floor(fx))
    j = int(math.floor(fy))
    if i < 0:
        i = 0
    if j < 0:
        j = 0
    if i > nx - 2:
        i = nx - 2
    if j > ny - 2:
        j = ny - 2
    tx = fx - i
    ty = fy - j
    z00 = g[j, i]
    z10 = g[j, i + 1]
    z01 = g[j + 1, i]
    z11 = g[j + 1, i + 1]
    return ((1 - tx) * (1 - ty) * z00 + tx * (1 - ty) * z10 +
            (1 - tx) * ty * z01 + tx * ty * z11)


def _orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _in_circle(a, b, c, p):
    """p 是否在三角形 abc 的外接圆内。"""
    ax, ay = a[0] - p[0], a[1] - p[1]
    bx, by = b[0] - p[0], b[1] - p[1]
    cx, cy = c[0] - p[0], c[1] - p[1]
    det = ((ax * ax + ay * ay) * (bx * cy - by * cx)
           - (bx * bx + by * by) * (ax * cy - ay * cx)
           + (cx * cx + cy * cy) * (ax * by - ay * bx))
    return det > 0.0


def delaunay(points):
    """Bowyer-Watson 建三角网，返回三角形顶点索引三元组列表。"""
    pts = [(float(p[0]), float(p[1])) for p in points]
    n = len(pts)
    if n < 3:
        return []
    minx = min(p[0] for p in pts)
    maxx = max(p[0] for p in pts)
    miny = min(p[1] for p in pts)
    maxy = max(p[1] for p in pts)
    d = max(maxx - minx, maxy - miny)
    if d == 0.0:
        return []
    mx = 0.5 * (minx + maxx)
    my = 0.5 * (miny + maxy)
    big = 1.01 * d
    allp = pts + [(mx - big, my - big), (mx, my + big), (mx + big, my - big)]
    tris = [(n, n + 1, n + 2)]
    for i in range(n):
        p = pts[i]
        # TODO(缺口2): Bowyer-Watson 插入一个点
        #   1) 找出外接圆包含 p 的三角形集合 bad
        #   2) 统计这些三角形的边，出现一次的即边界边
        #   3) 从 tris 删除 bad，用边界边与 p 组成新三角形
        pass
    out = []
    for t in tris:
        if t[0] < n and t[1] < n and t[2] < n:
            out.append(t)
    return out


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab10 空间内插与 TIN ==')
    rng = np.random.default_rng(10)
    xs = rng.random(12) * 100.0
    ys = rng.random(12) * 100.0
    zs = 10.0 + 0.2 * xs - 0.1 * ys
    print('IDW(50,50,p=2) = %.4f' % idw(xs, ys, zs, 50.0, 50.0, 2))
    g = np.add.outer(np.arange(6.0), np.arange(5.0))
    print('双线性 (12.5, 3.5) = %.4f' % bilinear(g, 0.0, 0.0, 5.0, 12.5, 3.5))
    pts = rng.random((40, 2)) * 100.0
    tris = delaunay(pts)
    print('三角网三角形 %d 个（n=40）' % len(tris))


if __name__ == '__main__':
    demo()
