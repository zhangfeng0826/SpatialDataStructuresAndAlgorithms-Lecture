# -*- coding: utf-8 -*-
"""lab07 卷积、连通域、距离变换（对 SciPy）—— 学生版骨架。

运行： python lab07.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import numpy as np


def _reflect_index(i, n):
    """半样本对称镜像索引（scipy 的 mode='reflect'）。"""
    if n == 1:
        return 0
    if i < 0:
        return -i
    if i >= n:
        return 2 * n - i
    return i


def convolve2d(a, k, mode='reflect'):
    """二维卷积（自实现），mode 支持 'reflect' 与 'zero'。"""
    a = np.asarray(a, dtype=float)
    k = np.asarray(k, dtype=float)
    if k.ndim != 2 or a.ndim != 2:
        raise ValueError('只支持二维')
    H, W = a.shape
    kh, kw = k.shape
    cy, cx = kh // 2, kw // 2
    out = np.zeros((H, W), dtype=float)
    for y in range(H):
        for x in range(W):
            # TODO(缺口1): 对核的每个元素取邻域（越界按 mode 处理）加权求和
            #   提示：邻域下标 yy = y + cy - u、xx = x + cx - v；
            #        mode=='zero' 时越界跳过，否则用 _reflect_index 折回
            out[y, x] = 0.0
    return out


def label_cc(mask, conn=8):
    """两遍扫描 + 并查集连通域标记，返回 (标签数组, 连通块个数)。"""
    m = np.asarray(mask).astype(bool)
    H, W = m.shape
    labels = np.zeros((H, W), dtype=np.int32)
    parent = [0]

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if conn == 8:
        nbr = [(-1, -1), (-1, 0), (-1, 1), (0, -1)]
    else:
        nbr = [(-1, 0), (0, -1)]
    nxt = 0
    for y in range(H):
        for x in range(W):
            if not m[y, x]:
                continue
            # TODO(缺口2): 查已扫描邻居的标签
            #   无标签 -> 新开一个标签；有标签 -> 取最小者，并与其它邻居标签 union
            pass
    # 第二遍：把标签规约成连通块根
    out = np.zeros((H, W), dtype=np.int32)
    cnt = 0
    for y in range(H):
        for x in range(W):
            if labels[y, x] > 0:
                out[y, x] = find(int(labels[y, x]))
    if nxt > 0:
        cnt = len(set(find(i) for i in range(1, nxt + 1)))
    return out, cnt


def chamfer(mask):
    """3-4 倒角距离变换（两遍扫描），前景到最近背景的倒角距离。"""
    m = np.asarray(mask).astype(bool)
    H, W = m.shape
    INF = 1 << 20
    d = np.where(m, INF, 0).astype(np.int64)
    # 第一遍：左上 -> 右下
    # TODO(缺口3): 用上、左、左上、右上的已处理邻居 +3/+4 修正当前像元
    # 第二遍：用下、右、右下、左下邻居修正
    for y in range(H):
        for x in range(W):
            if d[y, x] == 0:
                continue
            best = d[y, x]
            if y + 1 < H:
                best = min(best, d[y + 1, x] + 3)
                if x > 0:
                    best = min(best, d[y + 1, x - 1] + 4)
                if x + 1 < W:
                    best = min(best, d[y + 1, x + 1] + 4)
            if x + 1 < W:
                best = min(best, d[y, x + 1] + 3)
            d[y, x] = best
    return d


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab07 卷积、连通域、距离变换 ==')
    a = np.arange(16.0).reshape(4, 4)
    k = np.array([[0.0, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 0.0]])
    print('3x3 均值核卷积（reflect）首行 %s' % np.round(convolve2d(a, k)[0], 2))
    mask = np.zeros((20, 20), dtype=bool)
    mask[2:8, 2:8] = True
    mask[12:17, 12:17] = True
    lab, n = label_cc(mask)
    print('连通域 8 邻域：%d 个' % n)
    lab4, n4 = label_cc(mask, conn=4)
    print('连通域 4 邻域：%d 个' % n4)
    d = chamfer(mask)
    print('倒角距离最大 %d，中心附近 %d' % (int(d.max()), int(d[4, 4])))


if __name__ == '__main__':
    demo()
