# -*- coding: utf-8 -*-
"""lab11 等值线与点云表面 —— 学生版骨架。

运行： python lab11.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math

import numpy as np


def _edge_point(z1, z2, level, p1, p2):
    """边上按线性内插求 level 交点。"""
    if z2 == z1:
        t = 0.5
    else:
        t = (level - z2) / (z1 - z2)
    return (p1[0] + (p2[0] - p1[0]) * t, p1[1] + (p2[1] - p1[1]) * t)


def _stitch(segs):
    """把零散线段拼成折线（含闭合环）。"""
    if not segs:
        return []
    coord = {}
    adj = {}

    def key(p):
        return (round(p[0], 9), round(p[1], 9))

    for idx, (p, q) in enumerate(segs):
        kp, kq = key(p), key(q)
        coord[kp] = p
        coord[kq] = q
        adj.setdefault(kp, []).append((kq, idx))
        adj.setdefault(kq, []).append((kp, idx))
    used = [False] * len(segs)
    lines = []
    starts = [k for k in adj if len(adj[k]) == 1] + list(adj.keys())
    for s in starts:
        if all(used[i] for _n, i in adj[s]):
            continue
        line = [coord[s]]
        cur = s
        while True:
            nxt = None
            for n, i in adj[cur]:
                if not used[i]:
                    nxt = (n, i)
                    break
            if nxt is None:
                break
            used[nxt[1]] = True
            cur = nxt[0]
            line.append(coord[cur])
        if len(line) > 1:
            lines.append(line)
    return lines


def contour(dem, level, dx):
    """Marching Squares 提取等值线，返回折线列表（层坐标）。"""
    z = np.asarray(dem, dtype=float)
    ny, nx = z.shape
    segs = []
    for j in range(ny - 1):
        for i in range(nx - 1):
            v00 = z[j, i]
            v10 = z[j, i + 1]
            v11 = z[j + 1, i + 1]
            v01 = z[j + 1, i]
            p00 = (i * dx, j * dx)
            p10 = ((i + 1) * dx, j * dx)
            p11 = ((i + 1) * dx, (j + 1) * dx)
            p01 = (i * dx, (j + 1) * dx)
            cross = {}
            # TODO(缺口1): 四条边（0 下、1 右、2 上、3 左）分别判断两端点是否
            #   跨过 level，跨过则用 _edge_point 求交点放进 cross[边号]
            if len(cross) == 2:
                e = sorted(cross)
                segs.append((cross[e[0]], cross[e[1]]))
            elif len(cross) == 4:
                pairs = [(0, 1), (2, 3)]
                for a, b in pairs:
                    segs.append((cross[a], cross[b]))
    # 去掉零长线段（等值线恰好过格点时会产生），否则会拼出假环与断头
    segs = [(p, q) for p, q in segs
            if abs(p[0] - q[0]) > 1e-12 or abs(p[1] - q[1]) > 1e-12]
    return _stitch(segs)


def grid_min(points, size, zscale=1.0):
    """点云按格取最小高程，返回 (网格, 空洞数)。"""
    pts = np.asarray(points, dtype=float)
    if pts.size == 0:
        return np.zeros((0, 0)), 0
    xs = pts[:, 0]
    ys = pts[:, 1]
    zs = pts[:, 2] * zscale
    x0 = math.floor(xs.min())
    y0 = math.floor(ys.min())
    nx = int(math.floor((xs.max() - x0) / size)) + 1
    ny = int(math.floor((ys.max() - y0) / size)) + 1
    g = np.full((ny, nx), np.nan)
    acc = {}
    # TODO(缺口2): 逐点累加到所属格，取最小高程；统计仍为 nan 的空洞格数
    return g, int(np.isnan(g).sum())


def cloud_stats(dem_dsm, dem_dtm):
    """返回 (平均高, 中误差)。"""
    a = np.asarray(dem_dsm, dtype=float)
    b = np.asarray(dem_dtm, dtype=float)
    d = a - b
    mask = ~(np.isnan(d))
    if not np.any(mask):
        return 0.0, 0.0
    mean = float(np.mean(d[mask]))
    rmse = float(np.mean(np.abs(d[mask])))
    return mean, rmse


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def cone(n=81, r=20.0, h=10.0, dx=1.0):
    yy, xx = np.mgrid[0:n, 0:n]
    cx = cy = (n - 1) * 0.5
    rr = np.hypot(xx - cx, yy - cy) * dx
    return h * (1.0 - rr / r)


def demo():
    print('== lab11 等值线与点云表面 ==')
    dem = cone()
    for level in (2.0, 5.0, 8.0):
        lines = contour(dem, level, 1.0)
        total = 0.0
        for ln in lines:
            for k in range(len(ln) - 1):
                total += math.hypot(ln[k + 1][0] - ln[k][0], ln[k + 1][1] - ln[k][1])
        print('level=%.0f 折线 %d 条，总长 %.2f' % (level, len(lines), total))
    rng = np.random.default_rng(11)
    pts = np.column_stack([rng.random(2000) * 10, rng.random(2000) * 10,
                           rng.random(2000) * 5])
    g, holes = grid_min(pts, 1.0)
    print('点云格网 %s，空洞 %d 个' % (g.shape, holes))
    print('平均高 %.3f 中误差 %.3f' % cloud_stats(g * 0 + 3.0, g * 0 + 1.0))


if __name__ == '__main__':
    demo()
