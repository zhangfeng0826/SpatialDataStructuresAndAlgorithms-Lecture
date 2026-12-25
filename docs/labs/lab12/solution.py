# -*- coding: utf-8 -*-
"""lab12 坡度坡向、流向与汇流 —— 教师版完整实现。

教师备注（学生版 lab12.py 中埋设的 3 处陷阱）：

  陷阱 1（_gradients 直接把 np.gradient 的返回当成 (gx, gy)）
      错因：np.gradient(dem, dx) 返回的顺序是 (对行方向, 对列方向)，即
            (dy, dx)；而且行号向南增大，所以 ∂z/∂y(北) 还要再取负号。
            顺序错时坡度大小不变，坡向整体偏 90 度。
      正确：gy_row, gx_col = np.gradient(z, dx)；return gx_col, -gy_row。

  陷阱 2（_aspect_of 用 atan2(gx, gy) 得到的是上坡方向）
      错因：坡向的定义是“下坡方向”的方位角。用梯度本身得到的是上坡方向，
            全部坡向差 180 度。
      正确：atan2(-gx, -gy)。

  陷阱 3（_downstream_order 按行序返回）
      错因：汇流累积必须按高程降序递推，保证处理某格时上游已全部累加完。
            按行序处理时下游可能先被处理，上游水量丢失，累积值偏小。
      正确：按 filled 的高程降序排序（可用 np.argsort(-filled.ravel())）。
"""

import heapq
import math

import numpy as np

# 8 邻域偏移（dj, di, 距离因子）
_NEI8 = [(-1, -1, math.sqrt(2)), (-1, 0, 1.0), (-1, 1, math.sqrt(2)),
         (0, -1, 1.0), (0, 1, 1.0),
         (1, -1, math.sqrt(2)), (1, 0, 1.0), (1, 1, math.sqrt(2))]


def _gradients(dem, dx):
    """返回 (∂z/∂x 向东, ∂z/∂y 向北)。"""
    z = np.asarray(dem, dtype=float)
    gy_row, gx_col = np.gradient(z, dx)
    return gx_col, -gy_row


def _aspect_of(gx, gy):
    """下坡方位角（度，自北顺时针）。"""
    return np.degrees(np.arctan2(-gx, -gy)) % 360.0


def slope_aspect(dem, dx):
    """Horn 三阶反距离权差分求坡度（度）与坡向（度）。"""
    z = np.asarray(dem, dtype=float)
    gx, gy = _gradients(z, dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    aspect = _aspect_of(gx, gy)
    return slope, aspect


def d8(dem):
    """D8 最陡下降方向，返回下坡方位角（度，NaN 表示无下游）。"""
    z = np.asarray(dem, dtype=float)
    H, W = z.shape
    out = np.full((H, W), np.nan)
    for j in range(H):
        for i in range(W):
            best = 0.0
            best_az = None
            for dj, di, dist in _NEI8:
                jj, ii = j + dj, i + di
                if not (0 <= jj < H and 0 <= ii < W):
                    continue
                drop = (z[j, i] - z[jj, ii]) / dist
                if drop > best + 1e-15:
                    best = drop
                    best_az = math.degrees(math.atan2(di, -dj)) % 360.0
            if best_az is not None:
                out[j, i] = best_az
    return out


def fill_depressions(dem):
    """优先队列填洼（priority flood），返回填平后的高程。"""
    z = np.asarray(dem, dtype=float)
    H, W = z.shape
    filled = z.copy()
    closed = np.zeros((H, W), dtype=bool)
    pq = []
    for j in range(H):
        for i in range(W):
            if j == 0 or j == H - 1 or i == 0 or i == W - 1:
                heapq.heappush(pq, (float(filled[j, i]), j, i))
                closed[j, i] = True
    while pq:
        h, j, i = heapq.heappop(pq)
        for dj, di, _d in _NEI8:
            jj, ii = j + dj, i + di
            if not (0 <= jj < H and 0 <= ii < W) or closed[jj, ii]:
                continue
            closed[jj, ii] = True
            if filled[jj, ii] < h:
                filled[jj, ii] = h
            heapq.heappush(pq, (float(filled[jj, ii]), jj, ii))
    return filled


def _downstream_order(filled):
    """返回处理顺序（高程降序的展平索引）。"""
    return list(np.argsort(-np.asarray(filled, dtype=float).ravel()))


def flow_accum(dem):
    """汇流累积（含填洼），返回每个像元汇入的像元数（含自身）。"""
    filled = fill_depressions(dem)
    H, W = filled.shape
    dirs = d8(filled)
    acc = np.ones((H, W), dtype=float)
    order = _downstream_order(filled)
    for idx in order:
        j, i = divmod(int(idx), W)
        az = dirs[j, i]
        if np.isnan(az):
            continue
        dj = -int(round(math.cos(math.radians(az))))
        di = int(round(math.sin(math.radians(az))))
        jj, ii = j + dj, i + di
        if 0 <= jj < H and 0 <= ii < W:
            acc[jj, ii] += acc[j, i]
    return acc


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def plane(n=41, dx=10.0, slope_deg=5.0, aspect_deg=90.0):
    yy, xx = np.mgrid[0:n, 0:n]
    x = xx * dx
    y = (n - 1 - yy) * dx
    k = math.tan(math.radians(slope_deg))
    a = math.radians(aspect_deg)
    return -k * (x * math.sin(a) + y * math.cos(a))


def demo():
    print('== lab12 坡度坡向、流向与汇流 ==')
    dem = plane(41, 10.0, 5.0, 90.0)
    sl, asp = slope_aspect(dem, 10.0)
    print('5 度东向坡：坡度中位 %.4f 坡向中位 %.2f' % (np.median(sl), np.median(asp)))
    dirs = d8(dem)
    inner = dirs[1:-1, 1:-1]
    print('D8 内部方位角唯一值 %s' % np.unique(np.round(inner[~np.isnan(inner)], 6)))
    acc = flow_accum(dem)
    print('汇流累积：总量 %.1f，单元格 %d，最大 %.1f' % (acc.sum(), acc.size, acc.max()))


if __name__ == '__main__':
    demo()
