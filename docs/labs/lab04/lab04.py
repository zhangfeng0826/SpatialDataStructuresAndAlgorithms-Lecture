# -*- coding: utf-8 -*-
"""lab04 DE-9IM 八关系 —— 学生版骨架。

运行： python lab04.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

EPS = 1e-9


class _Geom(object):
    """把 ('POINT', ...) / ('LINE', ...) / ('POLY', ...) 归一成可计算的几何。"""

    def __init__(self, g):
        kind, data = g[0], g[1]
        self.kind = kind
        self.rings = []
        if kind == 'POINT':
            self.dim = 0
            self.pt = (float(data[0]), float(data[1]))
            self.pts = [self.pt]
            self.segs = []
            self.closed = False
        elif kind == 'LINE':
            self.dim = 1
            self.pts = [(float(p[0]), float(p[1])) for p in data]
            self.segs = [(self.pts[i], self.pts[i + 1]) for i in range(len(self.pts) - 1)]
            self.closed = len(self.pts) > 2 and _eq(self.pts[0], self.pts[-1])
            self.pt = self.pts[0]
        elif kind == 'POLY':
            self.dim = 2
            for r in data:
                rr = [(float(p[0]), float(p[1])) for p in r]
                if not _eq(rr[0], rr[-1]):
                    rr = rr + [rr[0]]
                self.rings.append(rr)
            self.segs = []
            for rr in self.rings:
                self.segs.extend((rr[i], rr[i + 1]) for i in range(len(rr) - 1))
            self.pts = [p for rr in self.rings for p in rr[:-1]]
            self.pt = self.pts[0]
            self.closed = True
        else:
            raise ValueError('未知几何类型: %r' % (kind,))


def _eq(p, q):
    return abs(p[0] - q[0]) <= EPS and abs(p[1] - q[1]) <= EPS


def _cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _point_on_seg(a, b, p):
    """点是否落在线段 ab 上（含端点）。"""
    if abs(_cross(a, b, p)) > 1e-9:
        return False
    if min(a[0], b[0]) - EPS <= p[0] <= max(a[0], b[0]) + EPS and \
       min(a[1], b[1]) - EPS <= p[1] <= max(a[1], b[1]) + EPS:
        return True
    return False


def _param(p, q, m):
    """点 m 在段 pq 上的参数 t（0..1）。"""
    dx = q[0] - p[0]
    dy = q[1] - p[1]
    l2 = dx * dx + dy * dy
    if l2 == 0.0:
        return 0.0
    return ((m[0] - p[0]) * dx + (m[1] - p[1]) * dy) / l2


def _lerp(p, q, t):
    return (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t)


def _point_in_ring(p, ring):
    """射线法判点是否在环内（环首尾重复）。"""
    inside = False
    n = len(ring)
    j = n - 1
    for i in range(n):
        xi, yi = ring[i]
        xj, yj = ring[j]
        if (yi > p[1]) != (yj > p[1]):
            xat = xi + (p[1] - yi) * (xj - xi) / (yj - yi)
            if p[0] < xat:
                inside = not inside
        j = i
    return inside


def _locate(g, p):
    """点 p 相对几何 g 的位置：'I' 内部 / 'B' 边界 / 'E' 外部。"""
    if g.dim == 0:
        return 'I' if _eq(p, g.pt) else 'E'
    if g.dim == 1:
        on = False
        for s in g.segs:
            if _point_on_seg(s[0], s[1], p):
                on = True
                break
        if not on:
            return 'E'
        if g.closed:
            return 'I'
        if _eq(p, g.pts[0]) or _eq(p, g.pts[-1]):
            return 'B'
        return 'I'
    for s in g.segs:
        if _point_on_seg(s[0], s[1], p):
            return 'I'
    inside = False
    for rr in g.rings:
        if _point_in_ring(p, rr):
            inside = not inside
    return 'I' if inside else 'E'


def _boundary_feats(g):
    """返回 (边界点列表, 边界段列表)。"""
    if g.dim == 0:
        return [], []
    if g.dim == 1:
        if g.closed:
            return [g.pts[0], g.pts[-1]], []
        return [], []
    return [], list(g.segs)


def _seg_intersect(a1, a2, b1, b2, eps=1e-12):
    """线段求交，返回 (维数, 特征)。维数 -1 无交、0 单点、1 重叠段。"""
    rx = a2[0] - a1[0]
    ry = a2[1] - a1[1]
    sx = b2[0] - b1[0]
    sy = b2[1] - b1[1]
    qx = b1[0] - a1[0]
    qy = b1[1] - a1[1]
    den = rx * sy - ry * sx
    if abs(den) > 1e-14:
        t = (qx * sy - qy * sx) / den
        u = (qx * ry - qy * rx) / den
        if -1e-12 <= t <= 1.0 + 1e-12 and -1e-12 <= u <= 1.0 + 1e-12:
            return 0, (a1[0] + t * rx, a1[1] + t * ry)
        return -1, None
    if abs(qx * ry - qy * rx) > 1e-12:
        return -1, None                      # 平行不共线
    l2 = rx * rx + ry * ry
    if l2 == 0.0:
        if _point_on_seg(b1, b2, a1):
            return 0, a1
        return -1, None
    tb1 = (qx * rx + qy * ry) / l2
    tb2 = ((b2[0] - a1[0]) * rx + (b2[1] - a1[1]) * ry) / l2
    lo = max(0.0, min(tb1, tb2))
    hi = min(1.0, max(tb1, tb2))
    if hi < lo - eps:
        return -1, None
    if hi - lo <= eps:
        if -eps <= lo <= 1.0 + eps:
            return 0, (a1[0] + lo * rx, a1[1] + lo * ry)
        return -1, None
    return 1, ((a1[0] + lo * rx, a1[1] + lo * ry), (a1[0] + hi * rx, a1[1] + hi * ry))


def _seg_vs_geom(p, q, g, want):
    """段 pq 与“g 的 want 位置集合”相交的最大维数（1 / 0 / -1）。"""
    if g.dim == 0:
        if want == 'E':
            if abs(p[0] - q[0]) <= EPS and abs(p[1] - q[1]) <= EPS:
                return 0 if _locate(g, p) == 'E' else -1
            return 1
        return 0 if _locate(g, g.pt) != 'E' and _point_on_seg(p, q, g.pt) else -1
    ts = [0.0, 1.0]
    for s in g.segs:
        d, feat = _seg_intersect(p, q, s[0], s[1])
        if d == 0:
            ts.append(_param(p, q, feat))
        elif d == 1:
            ts.append(_param(p, q, feat[0]))
            ts.append(_param(p, q, feat[1]))
    ts = sorted(t for t in ts if -1e-9 <= t <= 1.0 + 1e-9)
    best = -1
    for i in range(len(ts) - 1):
        t0, t1 = ts[i], ts[i + 1]
        if t1 - t0 <= 1e-12:
            continue
        m = _lerp(p, q, 0.5 * (t0 + t1))
        if _locate(g, m) == want:
            return 1
    for t in ts:
        if _locate(g, _lerp(p, q, t)) == want:
            best = 0
    return best


def _proper_cross(s, t):
    """两段是否在各自内部真交叉（交点不等于任一段端点）。"""
    d, feat = _seg_intersect(s[0], s[1], t[0], t[1])
    if d != 0:
        return False
    for e in (s[0], s[1], t[0], t[1]):
        if _eq(feat, e):
            return False
    return True


def _ring_centroid(ring):
    a2 = 0.0
    cx = cy = 0.0
    n = len(ring) - 1
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[i + 1]
        cr = x1 * y2 - x2 * y1
        a2 += cr
        cx += (x1 + x2) * cr
        cy += (y1 + y2) * cr
    if a2 == 0.0:
        return None
    return (cx / (3.0 * a2), cy / (3.0 * a2))


def _polys_overlap(a, b):
    """两个面（多边形）的内部是否有公共面积。"""
    for p in a.pts:
        if _locate(b, p) == 'I':
            return True
    for p in b.pts:
        if _locate(a, p) == 'I':
            return True
    for s in a.segs:
        for t in b.segs:
            d, feat = _seg_intersect(s[0], s[1], t[0], t[1])
            if d == 0 and _locate(a, feat) == 'I' and _locate(b, feat) == 'I':
                return True
    ca = _ring_centroid(a.rings[0])
    cb = _ring_centroid(b.rings[0])
    if ca is not None and _locate(a, ca) == 'I' and _locate(b, ca) == 'I':
        return True
    if cb is not None and _locate(b, cb) == 'I' and _locate(a, cb) == 'I':
        return True
    return False


def _covered(x, y):
    """判断 x 是否被 y 闭合覆盖（用于“面是否还有外部部分”）。"""
    if y.dim < 2:
        return False
    for p in x.pts:
        if _locate(y, p) == 'E':
            return False
    for s in x.segs:
        for t in y.segs:
            if _proper_cross(s, t):
                return False
    return True


def _area_outside(x, y):
    """面 x 的内部是否有一部分落在 y 的外部。"""
    return True


def _outside_dim(x, y):
    """返回 (dim(I(x) ∩ E(y)), dim(B(x) ∩ E(y)))。"""
    # TODO(缺口2): 分别求 x 的内部、边界落在 y 外部的那部分的维数
    #   提示：x.dim==0 用 _locate(y, x.pt)；x.dim==1 用 _seg_vs_geom(..., 'E')；
    #        x.dim==2 用 _area_outside(x, y) 判 2 或 F；
    #        边界部分用 _boundary_feats(x) 拿到点/段再依次判定
    return -1, -1


def _ii_dim(a, b):
    """dim(I(a) ∩ I(b))。"""
    # TODO(缺口1): 分维数组合实现内部交集维数
    #   0-0：同点为 0；0-1/1-0/0-2/2-0：点位为 I 时 0；
    #   2-2：用 _polys_overlap 判 2；
    #   1-1：逐段求交，重叠段为 1、交点为 I 时为 0；
    #   1-2/2-1：用 _seg_vs_geom(段, 面, 'I')
    return -1


def _ib_dim(x, y):
    """dim(I(x) ∩ B(y))。"""
    bp, bs = _boundary_feats(y)
    if not bp and not bs:
        return -1
    best = -1
    for p in bp:
        if _locate(x, p) == 'I':
            best = 0
    for s in bs:
        best = max(best, _seg_vs_geom(s[0], s[1], x, 'I'))
    return best


def _bb_dim(a, b):
    """dim(B(a) ∩ B(b))。"""
    pa, sa = _boundary_feats(a)
    pb, sb = _boundary_feats(b)
    best = -1
    for p in pa:
        for q in pb:
            if _eq(p, q):
                best = 0
        for t in sb:
            if _point_on_seg(t[0], t[1], p):
                best = 0
    for p in pb:
        for t in sa:
            if _point_on_seg(t[0], t[1], p):
                best = 0
    for s in sa:
        for t in sb:
            d, _feat = _seg_intersect(s[0], s[1], t[0], t[1])
            if d == 1:
                return 1
            if d == 0:
                best = 0
    return best


def _matrix(a, b):
    ga = _Geom(a)
    gb = _Geom(b)
    ie_a, be_a = _outside_dim(ga, gb)      # 对 a 的外部
    ie_b, be_b = _outside_dim(gb, ga)      # 对 b 的外部
    return [
        _ii_dim(ga, gb), _ib_dim(ga, gb), ie_a,
        _ib_dim(gb, ga), _bb_dim(ga, gb), be_a,
        ie_b, be_b, 2,
    ]


def relate(a, b):
    """返回 9 字符 DE-9IM 矩阵串（行优先：II IB IE / BI BB BE / EI EB EE）。"""
    out = []
    for v in _matrix(a, b):
        out.append('F' if v < 0 else str(v))
    return ''.join(out)


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab04 DE-9IM 八关系 ==')
    sq = ('POLY', [[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]])
    sq2 = ('POLY', [[(2.0, 2.0), (6.0, 2.0), (6.0, 6.0), (2.0, 6.0)]])
    cases = [
        ('点—点 相同', ('POINT', (2.0, 2.0)), ('POINT', (2.0, 2.0))),
        ('点—线 内部', ('POINT', (2.0, 0.0)), ('LINE', [(0.0, 0.0), (4.0, 0.0)])),
        ('点—面 内部', ('POINT', (2.0, 2.0)), sq),
        ('线—线 相交', ('LINE', [(0.0, 0.0), (4.0, 4.0)]), ('LINE', [(0.0, 4.0), (4.0, 0.0)])),
        ('线—面 穿越', ('LINE', [(0.0, 2.0), (4.0, 2.0)]), sq),
        ('面—面 重叠', sq, sq2),
        ('面—面 相同', sq, sq),
        ('环—面 内含', ('LINE', [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 1.0)]), sq),
    ]
    for name, a, b in cases:
        print('%-10s %s' % (name, relate(a, b)))


if __name__ == '__main__':
    demo()
