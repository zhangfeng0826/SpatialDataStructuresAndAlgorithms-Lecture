# -*- coding: utf-8 -*-
"""lab03 距离与面积（对 Shapely）—— 教师版完整实现。

教师备注（学生版 lab03.py 中埋设的 3 处陷阱）：

  陷阱 1（shoelace 漏了 1/2）
      错因：Σ(x_i·y_{i+1} − x_{i+1}·y_i) 是“二倍面积”，必须再乘 0.5。
            漏掉后面积放大 2 倍，相对误差 1.0；连带面积加权质心的分母也错。
      正确：return 0.5 * s。

  陷阱 2（haversine 里把地球半径写成 6371000.0）
      错因：地球平均半径应为 6371008.8 m（IUGG 平均半径）。差 8.8 m 看似
            可忽略，但相对误差 8.8/6371000 ≈ 1.4e-6，恰好越过 1e-6 判据。
      正确：R = 6371008.8。

  陷阱 3（_clamp01 只截了上界，缺下界）
      错因：点到线段距离的投影参数 t 必须截断到 [0, 1]。只截上界时，落入
            a 端外侧（t < 0）的点仍然按直线延长线取值，静默给出错误的
            （有时偏小的）距离。
      正确：return 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)。
"""

import math

R_EARTH = 6371008.8          # 地球平均半径（米）


def haversine(lon1, lat1, lon2, lat2):
    """球面大圆距离（米），Haversine 公式。"""
    p1 = math.radians(lat1)
    p2 = math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp * 0.5) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl * 0.5) ** 2
    a = min(1.0, max(0.0, a))
    return 2.0 * R_EARTH * math.asin(math.sqrt(a))


def _clamp01(t):
    """把投影参数截断到闭区间 [0, 1]。"""
    if t < 0.0:
        return 0.0
    if t > 1.0:
        return 1.0
    return t


def point_seg_dist(p, a, b):
    """点 p 到线段 ab 的欧氏距离（米）。"""
    ax, ay = float(a[0]), float(a[1])
    bx, by = float(b[0]), float(b[1])
    px, py = float(p[0]), float(p[1])
    dx = bx - ax
    dy = by - ay
    l2 = dx * dx + dy * dy
    if l2 == 0.0:                     # 退化线段：退化为点到点距离
        return math.hypot(px - ax, py - ay)
    t = ((px - ax) * dx + (py - ay) * dy) / l2
    t = _clamp01(t)
    cx = ax + t * dx
    cy = ay + t * dy
    return math.hypot(px - cx, py - cy)


def shoelace(ring):
    """环的面积（鞋带公式，逆时针为正，顺时针为负）。

    ring 为首尾不重复的 [(x, y), ...]。
    """
    n = len(ring)
    if n < 3:
        return 0.0
    s = 0.0
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return 0.5 * s


def centroid(ring):
    """面（环）的面积加权质心，返回 (cx, cy)。"""
    n = len(ring)
    if n < 3:
        raise ValueError('环至少需要 3 个点')
    a2 = 0.0
    cx = 0.0
    cy = 0.0
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        cr = x1 * y2 - x2 * y1
        a2 += cr
        cx += (x1 + x2) * cr
        cy += (y1 + y2) * cr
    if a2 == 0.0:
        raise ValueError('环面积为零，质心无定义')
    return cx / (3.0 * a2), cy / (3.0 * a2)


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab03 距离与面积 ==')
    print('赤道 1 度经差 = %.1f m' % haversine(0.0, 0.0, 1.0, 0.0))
    print('点(5,5) 到线段(0,0)-(10,0) 距离 = %.3f m' % point_seg_dist((5, 5), (0, 0), (10, 0)))
    print('点(-5,3) 到线段(0,0)-(10,0) 距离 = %.3f m（端点外，应 5.831）'
          % point_seg_dist((-5, 3), (0, 0), (10, 0)))
    ring = [(0.0, 0.0), (10.0, 0.0), (10.0, 5.0), (0.0, 5.0)]
    print('矩形面积 = %.1f，质心 = %s' % (shoelace(ring), centroid(ring)))
    bow = [(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]
    print('8 字形自相交环的代数面积 = %.1f（两块反向面积抵消）' % shoelace(bow))


if __name__ == '__main__':
    demo()
