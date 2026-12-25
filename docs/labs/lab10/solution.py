# -*- coding: utf-8 -*-
"""lab10 空间内插与 TIN —— 教师版完整实现。

教师备注（学生版 lab10.py 中埋设的 3 处陷阱）：

  陷阱 1（bilinear 用 int(qx / dx) 算列号，漏了 x0 平移）
      错因：网格索引必须相对网格原点算：i = floor((qx - x0)/dx)。写成
            floor(qx/dx) 相当于默认 x0 == 0，x0 不为 0 时整体错一格到几格，
            插值结果错位。
      正确：fx = (qx - x0) / dx。

  陷阱 2（_in_circle 直接用行列式 > 0，没管三角形的顶点定向）
      错因：外接圆判据的行列式符号与 (a, b, c) 的定向有关：逆时针时 det > 0
            表示 p 在圆内，顺时针时恰好相反。不乘定向符号会把一半三角形
            判错，Bowyer-Watson 删除/新增的三角形全乱。
      正确：det * (1 if 逆时针 else -1) > 0。

  陷阱 3（超级三角形只放大 1.01 倍）
      错因：Bowyer-Watson 要求超级三角形把全部点严格包在内部且外接圆足够大。
            只放大 1.01 倍时，凸包附近的点落在超级三角形外接圆之外，与超级
            顶点相关的三角形不会被删除，凸包边缘的三角形丢失。
      正确：用 20 倍尺度构造超级三角形。
"""

import math

import numpy as np


def idw(xs, ys, zs, qx, qy, p=2):
    """反距离权重插值（p 次幂），返回 (qx, qy) 处的估值。"""
    s = 0.0
    wsum = 0.0
    pw = p * 0.5
    for k in range(len(xs)):
        dx = xs[k] - qx
        dy = ys[k] - qy
        d2 = dx * dx + dy * dy
        if d2 == 0.0:
            return float(zs[k])
        w = 1.0 / (d2 ** pw)
        s += w * zs[k]
        wsum += w
    return s / wsum


def bilinear(grid, x0, y0, dx, qx, qy):
    """规则网格双线性内插，grid[j, i] 对应 (x0 + i*dx, y0 + j*dx)。"""
    g = np.asarray(grid, dtype=float)
    ny, nx = g.shape
    fx = (qx - x0) / dx
    fy = (qy - y0) / dx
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
    return det * (1.0 if _orient(a, b, c) > 0 else -1.0) > 0.0


def _point_in_tri(a, b, c, p):
    """点是否在三角形内（含边界），用于数值退化时兜底定位。"""
    d1 = _orient(a, b, p)
    d2 = _orient(b, c, p)
    d3 = _orient(c, a, p)
    has_neg = (d1 < 0) or (d2 < 0) or (d3 < 0)
    has_pos = (d1 > 0) or (d2 > 0) or (d3 > 0)
    return not (has_neg and has_pos)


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
    big = 100.0 * d
    allp = pts + [(mx - big, my - big), (mx, my + big), (mx + big, my - big)]
    tris = [(n, n + 1, n + 2)]
    for i in range(n):
        p = pts[i]
        bad = [t for t in tris if _in_circle(allp[t[0]], allp[t[1]], allp[t[2]], p)]
        if not bad:
            # 数值退化（点落在某条边或外接圆上）：取包含该点的三角形兜底
            for t in tris:
                if _point_in_tri(allp[t[0]], allp[t[1]], allp[t[2]], p):
                    bad.append(t)
        edge_cnt = {}
        for t in bad:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                key = (min(e), max(e))
                edge_cnt[key] = edge_cnt.get(key, 0) + 1
        bset = set(bad)
        tris = [t for t in tris if t not in bset]
        for (u, v), c in edge_cnt.items():
            if c == 1:
                tris.append((u, v, i))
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
