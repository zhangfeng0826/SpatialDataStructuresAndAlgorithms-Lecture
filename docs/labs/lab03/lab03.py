# -*- coding: utf-8 -*-
"""lab03 距离与面积（对 Shapely）—— 学生版骨架。

运行： python lab03.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math

R_EARTH = 6371000.0          # 地球平均半径（米）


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
    # TODO(缺口1): 求投影参数 t（用点积），交给 _clamp01 截断到 [0,1]，
    #             再算投影点坐标并返回点到投影点的欧氏距离
    return 0.0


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
    return s


def centroid(ring):
    """面（环）的面积加权质心，返回 (cx, cy)。"""
    n = len(ring)
    if n < 3:
        raise ValueError('环至少需要 3 个点')
    # TODO(缺口2): 按面积加权求质心
    #   提示：a2 = Σ(x1*y2 - x2*y1)，cx = Σ(x1+x2)*cr / (3*a2)，cy 同理；
    #        注意必须用“带符号的二倍面积”，而不是顶点算术平均
    a2 = 0.0
    if a2 == 0.0:
        raise ValueError('环面积或质心尚未实现')
    return 0.0, 0.0


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def _try(fmt, fn):
    """演示用容错输出：缺口未实现时给出提示而不是中断。"""
    try:
        print(fmt % fn())
    except Exception as exc:
        print('（该项尚未实现：%s）' % type(exc).__name__)


def demo():
    print('== lab03 距离与面积 ==')
    _try('赤道 1 度经差 = %.1f m', lambda: haversine(0.0, 0.0, 1.0, 0.0))
    _try('点(5,5) 到线段(0,0)-(10,0) 距离 = %.3f m',
         lambda: point_seg_dist((5, 5), (0, 0), (10, 0)))
    _try('点(-5,3) 到线段(0,0)-(10,0) 距离 = %.3f m（端点外，应 5.831）',
         lambda: point_seg_dist((-5, 3), (0, 0), (10, 0)))
    ring = [(0.0, 0.0), (10.0, 0.0), (10.0, 5.0), (0.0, 5.0)]
    _try('矩形面积 = %.1f', lambda: shoelace(ring))
    _try('矩形质心 = %s', lambda: centroid(ring))
    bow = [(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]
    _try('8 字形自相交环的代数面积 = %.1f（两块反向面积抵消）', lambda: shoelace(bow))


if __name__ == '__main__':
    demo()
