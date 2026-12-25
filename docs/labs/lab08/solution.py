# -*- coding: utf-8 -*-
"""lab08 栅格化与矢量化闭环 —— 教师版完整实现。

教师备注（学生版 lab08.py 中埋设的 3 处陷阱）：

  陷阱 1（_cell_c 返回格角坐标而不是格心）
      错因：像元归属必须用像元中心判断。用格角（x0 + i*dx）等于把整个掩膜
            平移半格，边界像元整体错位一格，栅格面积与矢量面积对不上，
            面积往返误差从 <1% 涨到 5% 以上。
      正确：return x0 + (i + 0.5) * dx。

  陷阱 2（_NEIGH 只给了 4 邻域）
      错因：Moore 邻域跟踪必须用 8 邻域（含对角）。4 邻域下 45 度斜边被切断，
            跟踪会在拐角处跳步，环不闭合或漏掉整条斜边像元。
      正确：8 个方向，按顺时针排列。

  陷阱 3（扫描线填充的右端点下标多加了 1）
      错因：格心落在 [xa, xb) 内的像元下标是 ceil((xa-x0)/dx-0.5) 到
            floor((xb-x0)/dx-0.5)，两端都闭会让每个 span 多算 1 个像元，
            每行都多，面积系统性偏大（正方形上约 +5%）。
      正确：右端点不加 1。
"""

import math

import numpy as np

# 顺时针 8 邻域（从东开始）
_NEIGH = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]


def _cell_c(x0, i, dx):
    """第 i 个像元的中心坐标。"""
    return x0 + (i + 0.5) * dx


def rasterize(ring, dx):
    """扫描线 + 奇偶规则把环栅格化（格心判定）。

    返回 (mask, x0, y0)；mask[j, i] 的像元覆盖
    [x0+i*dx, x0+(i+1)*dx] × [y0+j*dx, y0+(j+1)*dx]。
    """
    xs = [p[0] for p in ring]
    ys = [p[1] for p in ring]
    x0 = math.floor(min(xs) / dx) * dx
    y0 = math.floor(min(ys) / dx) * dx
    nx = int(math.ceil((max(xs) - x0) / dx)) + 1
    ny = int(math.ceil((max(ys) - y0) / dx)) + 1
    mask = np.zeros((ny, nx), dtype=bool)
    n = len(ring)
    for j in range(ny):
        cy = _cell_c(y0, j, dx)
        cross = []
        for k in range(n):
            x1, y1 = ring[k]
            x2, y2 = ring[(k + 1) % n]
            if (y1 > cy) != (y2 > cy):
                cross.append(x1 + (cy - y1) * (x2 - x1) / (y2 - y1))
        if not cross:
            continue
        cross.sort()
        for k in range(0, len(cross) - 1, 2):
            i0 = int(math.ceil((cross[k] - x0) / dx - 0.5))
            i1 = int(math.floor((cross[k + 1] - x0) / dx - 0.5))
            for i in range(max(0, i0), min(nx, i1 + 1)):
                mask[j, i] = True
    return mask, x0, y0


def trace_boundary(mask):
    """Moore 邻域跟踪提取边界像元环，返回格心坐标环（首尾相同）。"""
    m = np.asarray(mask).astype(bool)
    H, W = m.shape
    start = None
    for y in range(H):
        row = np.nonzero(m[y])[0]
        if len(row):
            start = (int(row[0]), y)
            break
    if start is None:
        return []
    cur = start
    bdir = 4                     # 起始回溯方向：西
    ring = [cur]
    limit = 8 * H * W + 16
    steps = 0
    while steps < limit:
        steps += 1
        nxt = None
        for k in range(8):
            d = (bdir + 1 + k) % 8
            nx = cur[0] + _NEIGH[d][0]
            ny = cur[1] + _NEIGH[d][1]
            if 0 <= nx < W and 0 <= ny < H and m[ny, nx]:
                nxt = (nx, ny)
                bdir = (d + 4) % 8
                break
        if nxt is None:
            break
        if nxt == start:
            ring.append(start)
            break
        ring.append(nxt)
        cur = nxt
    if len(ring) == 1:
        ring.append(ring[0])
    return [(_cell_c(0.0, p[0], 1.0), _cell_c(0.0, p[1], 1.0)) for p in ring]


def polygon_area(ring, dx):
    """格心坐标环的栅格面积（鞋带公式 × 像元面积）。"""
    n = len(ring)
    if n < 3:
        return 0.0
    s = 0.0
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return abs(0.5 * s) * dx * dx


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab08 栅格化与矢量化闭环 ==')
    sq = [(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)]
    for dx in (1.0, 0.5, 0.1):
        mask, x0, y0 = rasterize(sq, dx)
        ring = trace_boundary(mask)
        peri = sum(math.hypot(ring[i + 1][0] - ring[i][0], ring[i + 1][1] - ring[i][1])
                   for i in range(len(ring) - 1)) * dx
        print('dx=%.1f 像元 %d 面积 %.2f 环上像元 %d 环长 %.2f' % (
            dx, int(mask.sum()), mask.sum() * dx * dx, max(0, len(ring) - 1), peri))
    ring45 = [(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0), (10.0, 20.0), (0.0, 20.0)]
    mask, _x, _y = rasterize(ring45, 1.0)
    print('45 度凹凸面 dx=1 面积 %.1f（矢量 300.0）' % (mask.sum() * 1.0))


if __name__ == '__main__':
    demo()
