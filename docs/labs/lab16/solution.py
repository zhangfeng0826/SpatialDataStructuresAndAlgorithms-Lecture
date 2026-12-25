# -*- coding: utf-8 -*-
"""lab16 等时圈面积、蒙特卡洛与灵敏度 —— 教师版完整实现。

教师备注（学生版 lab16.py 中埋设的 3 处陷阱）：

  陷阱 1（_hull 的下链弹出条件写成 cross >= 0）
      错因：Andrew 单调链构造逆时针凸包时，遇到“非左转”（cross <= 0）才弹栈。
            写成 >= 0 会把左转点全部弹掉，剩下的是一条几乎退化的折线，
            鞋带面积远小于真实凸包。
      正确：while len(stk) >= 2 and _cross(stk[-2], stk[-1], p) <= 0: stk.pop()。

  陷阱 2（_circumradius 漏乘 4）
      错因：外接圆半径 R = a·b·c / (4·Δ)。少乘 4 后半径被放大 4 倍，
            alpha 形状的保留判据 R <= 1/alpha 过于宽松，大量边缘三角形被
            保留，凹包退化成凸包，凹形区域面积虚高。
      正确：return a * b * c / (4.0 * area)。

  陷阱 3（_stderr 写成 sqrt(p(1-p))/n）
      错因：比例估计的标准误是 sqrt(p(1-p)/n)，根号要罩住整个分式。
            写成 sqrt(p(1-p))/n 后标准误被缩小 sqrt(n) 倍，蒙特卡洛的
            置信区间与收敛判据全部失效。
      正确：return math.sqrt(p * (1.0 - p) / n)。
"""

import math

import numpy as np


def _cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _hull(points):
    """Andrew 单调链凸包，返回逆时针顶点列表。"""
    pts = sorted(set((float(x), float(y)) for x, y in points))
    if len(pts) <= 2:
        return pts
    lower = []
    for p in pts:
        while len(lower) >= 2 and _cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and _cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def _shoelace(ring):
    """多边形面积（m²）。"""
    n = len(ring)
    if n < 3:
        return 0.0
    s = 0.0
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return abs(s) * 0.5


def _tri_area(a, b, c):
    return abs((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) * 0.5


def _circumradius(a, b, c):
    """三角形外接圆半径。"""
    area = _tri_area(a, b, c)
    if area <= 1e-15:
        return float('inf')
    la = math.hypot(b[0] - a[0], b[1] - a[1])
    lb = math.hypot(c[0] - b[0], c[1] - b[1])
    lc = math.hypot(a[0] - c[0], a[1] - c[1])
    return la * lb * lc / (4.0 * area)


def _in_circle(a, b, c, d):
    ax, ay = a[0] - d[0], a[1] - d[1]
    bx, by = b[0] - d[0], b[1] - d[1]
    cx, cy = c[0] - d[0], c[1] - d[1]
    det = ((ax * ax + ay * ay) * (bx * cy - by * cx)
           - (bx * bx + by * by) * (ax * cy - ay * cx)
           + (cx * cx + cy * cy) * (ax * by - ay * bx))
    orient = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
    return det * (1.0 if orient > 0 else -1.0) > 0.0


def _delaunay(points):
    """Bowyer-Watson 三角剖分，返回三角形（顶点下标）列表。"""
    pts = [(float(x), float(y)) for x, y in points]
    n = len(pts)
    if n < 3:
        return []
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    d = max(max(xs) - min(xs), max(ys) - min(ys), 1e-9) * 100.0
    cx = (max(xs) + min(xs)) * 0.5
    cy = (max(ys) + min(ys)) * 0.5
    st = pts + [(cx - d, cy - d), (cx + d, cy - d), (cx, cy + d)]
    tris = [(n, n + 1, n + 2)]
    for i in range(n):
        bad = []
        keep = []
        for t in tris:
            if _in_circle(st[t[0]], st[t[1]], st[t[2]], pts[i]):
                bad.append(t)
            else:
                keep.append(t)
        edges = {}
        for t in bad:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                key = (min(e), max(e))
                edges[key] = edges.get(key, 0) + 1
        tris = keep
        for (u, v), cnt in edges.items():
            if cnt == 1:
                tris.append((u, v, i))
    return [t for t in tris if max(t) < n]


def _nearest_scale(points):
    """中位最近邻距离，用作 alpha 的尺度。"""
    pts = np.asarray(points, dtype=float)
    if len(pts) > 2000:
        pts = pts[:2000]
    if len(pts) < 2:
        return 1.0
    d2 = ((pts[:, None, :] - pts[None, :, :]) ** 2).sum(axis=2)
    np.fill_diagonal(d2, np.inf)
    nn = np.sqrt(d2.min(axis=1))
    return float(np.median(nn))


def _alpha_default(points):
    """alpha 形状的默认尺度：外接圆半径上限取 4 倍中位最近邻距离。"""
    return 1.0 / (4.0 * _nearest_scale(points))


def _stderr(p, n):
    """比例估计的标准误。"""
    if n <= 0:
        return 0.0
    return math.sqrt(p * (1.0 - p) / n)


def isochrone(points, thresh=0.0, method='convex', param=None):
    """由可达点估计等时圈面积（m²）。

    method='convex' 凸包；'concave' alpha 形状（param 为 alpha）；
    'grid' 栅格化（param 为格网边长 dx）。
    """
    pts = [(float(x), float(y)) for x, y in points]
    if len(pts) < 3:
        return 0.0
    if method == 'convex':
        return _shoelace(_hull(pts))
    if method == 'concave':
        alpha = float(param) if param else _alpha_default(pts)
        rmax = 1.0 / alpha
        area = 0.0
        for i, j, k in _delaunay(pts):
            a, b, c = pts[i], pts[j], pts[k]
            if _circumradius(a, b, c) <= rmax:
                area += _tri_area(a, b, c)
        return area
    if method == 'grid':
        dx = float(param) if param else max(float(thresh) / 40.0, 1e-6)
        keys = set((int(math.floor(x / dx)), int(math.floor(y / dx))) for x, y in pts)
        return len(keys) * dx * dx
    raise ValueError('未知方法 %r' % (method,))


def monte_carlo(is_in, bbox, n=2000, seed=1):
    """在 bbox 内均匀抽样，返回 (服务区面积占比估计, 标准误)。"""
    x0, y0, x1, y1 = [float(v) for v in bbox]
    rng = np.random.default_rng(seed)
    xs = rng.uniform(x0, x1, n)
    ys = rng.uniform(y0, y1, n)
    k = 0
    for x, y in zip(xs, ys):
        if is_in(float(x), float(y)):
            k += 1
    p = k / float(n)
    return p, _stderr(p, n)


def sensitivity(area_fn, t, dt):
    """中心差分灵敏度（百分点 / 单位阈值）。"""
    a0 = float(area_fn(t))
    ap = float(area_fn(t + dt))
    am = float(area_fn(t - dt))
    if a0 == 0.0 or dt == 0.0:
        return 0.0
    return (ap - am) / (2.0 * dt) / a0 * 100.0


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def _disc_points(r, n=300, seed=2):
    rng = np.random.default_rng(seed)
    rs = r * np.sqrt(rng.random(n))
    th = rng.random(n) * 2.0 * np.pi
    return np.column_stack([rs * np.cos(th), rs * np.sin(th)])


def demo():
    print('== lab16 等时圈面积、蒙特卡洛与灵敏度 ==')
    pts = _disc_points(100.0, 400)
    print('圆盘：凸包面积 %.1f（解析 %.1f）' % (
        isochrone(pts, method='convex'), math.pi * 100.0 ** 2))
    print('圆盘：格网面积 %.1f（dx=25）' % isochrone(pts, method='grid', param=25.0))
    p, se = monte_carlo(lambda x, y: x * x + y * y <= 100.0 ** 2, (-100, -100, 100, 100), 4000, 1)
    print('蒙特卡洛占比 %.4f ± %.4f（解析 %.4f）' % (p, se, math.pi / 4.0))
    s = sensitivity(lambda t: math.pi * t * t, 600.0, 30.0)
    print('灵敏度 %.4f 百分点/单位（解析 %.4f）' % (s, 200.0 / 600.0))


if __name__ == '__main__':
    demo()
