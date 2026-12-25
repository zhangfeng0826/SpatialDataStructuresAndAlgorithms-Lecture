# -*- coding: utf-8 -*-
"""lab12 坡度坡向、流向与汇流 —— 学生版骨架。

运行： python lab12.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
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
    g = np.gradient(np.asarray(dem, dtype=float), dx)
    return g[0], g[1]


def _aspect_of(gx, gy):
    """方位角（度，自北顺时针）。"""
    return np.degrees(np.arctan2(gx, gy)) % 360.0


def slope_aspect(dem, dx):
    """Horn 三阶反距离权差分求坡度（度）与坡向（度）。"""
    z = np.asarray(dem, dtype=float)
    # TODO(缺口1): 由 _gradients 得到 gx, gy，坡度 = arctan(hypot(gx, gy))，
    #   坡向由 _aspect_of(gx, gy) 给出，二者都转成度并返回 (坡度, 坡向)
    slope = np.zeros_like(z)
    aspect = np.zeros_like(z)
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
    # TODO(缺口2): 从边界向内做优先队列“注水”：
    #   弹出最小高程格，对其未处理邻居取 max(邻居高程, 当前高程) 后入队
    return filled


def _downstream_order(filled):
    """返回处理顺序（展平索引）。"""
    return list(np.ndindex(filled.shape))


def flow_accum(dem):
    """汇流累积（含填洼），返回每个像元汇入的像元数（含自身）。"""
    filled = fill_depressions(dem)
    H, W = filled.shape
    dirs = d8(filled)
    acc = np.ones((H, W), dtype=float)
    # TODO(缺口3): 按 _downstream_order 的顺序把当前格水量加到下游格
    #   提示：az = dirs[j, i]，NaN 表示无下游；
    #        dj = -round(cos(az))，di = round(sin(az))，越界则跳过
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
