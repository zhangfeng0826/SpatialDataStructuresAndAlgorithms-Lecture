# -*- coding: utf-8 -*-
"""lab11 等值线与点云表面 —— 教师版完整实现。

教师备注（学生版 lab11.py 中埋设的 3 处陷阱）：

  陷阱 1（Marching Squares 的鞍点两情形（5 号、10 号）不做消歧）
      错因：对角两高两低时，四个边都有交点，连线有两种组合。不按格心值
            （四角平均）判断哪一对角连通，就会随机取一种组合，相邻格的
            等值线接不上，出现交叉与断头。
      正确：center = 四角平均；center 与对角高低关系决定 (0,1)/(2,3) 还是
            (3,0)/(1,2)。

  陷阱 2（线性内插时把两端点高程写反）
      错因：边上交点的比例是 (level - z1) / (z2 - z1)，z1 必须与该边的起点
            对应。两个高程对不上边时，交点关于边中点镜像，等值线整体偏移
            半个像元到一个像元，长度与位置都错。
      正确：始终用“边起点 / 边终点”的配对顺序代入公式。

  陷阱 3（grid_min 取格内平均高程）
      错因：点云格网化要按用途取值：DSM 取最高、DTM 取最低，平均值会把
            树冠与地面糊在一起，高程差被系统性压低。
      正确：逐点比较保留最小（或最大）值。
"""

import math

import numpy as np


def _edge_point(z1, z2, level, p1, p2):
    """边上按线性内插求 level 交点。"""
    if z2 == z1:
        t = 0.5
    else:
        t = (level - z1) / (z2 - z1)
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
    """Marching Squares 提取等值线（含鞍点消歧），返回折线列表（层坐标）。"""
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
            if (v00 > level) != (v10 > level):
                cross[0] = _edge_point(v00, v10, level, p00, p10)
            if (v10 > level) != (v11 > level):
                cross[1] = _edge_point(v10, v11, level, p10, p11)
            if (v11 > level) != (v01 > level):
                cross[2] = _edge_point(v11, v01, level, p11, p01)
            if (v01 > level) != (v00 > level):
                cross[3] = _edge_point(v01, v00, level, p01, p00)
            if len(cross) == 2:
                e = sorted(cross)
                segs.append((cross[e[0]], cross[e[1]]))
            elif len(cross) == 4:
                center = 0.25 * (v00 + v10 + v11 + v01)
                hi_diag_main = (v00 > level) and (v11 > level)
                if hi_diag_main:
                    pairs = [(0, 1), (2, 3)] if center > level else [(3, 0), (1, 2)]
                else:
                    pairs = [(3, 0), (1, 2)] if center > level else [(0, 1), (2, 3)]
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
    for k in range(pts.shape[0]):
        i = int((xs[k] - x0) // size)
        j = int((ys[k] - y0) // size)
        if 0 <= i < nx and 0 <= j < ny:
            if np.isnan(g[j, i]) or zs[k] < g[j, i]:
                g[j, i] = zs[k]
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
    rmse = float(math.sqrt(np.mean(d[mask] ** 2)))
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
