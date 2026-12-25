# -*- coding: utf-8 -*-
"""lab07 卷积、连通域、距离变换（对 SciPy）—— 教师版完整实现。

教师备注（学生版 lab07.py 中埋设的 3 处陷阱）：

  陷阱 1（_reflect_index 的镜像写成 -i）
      错因：半样本对称镜像（reflect）的下界映射是 index = -i - 1（例如 -1 -> 0，
            -2 -> 1），写成 -i 时 -1 会变成 1，越界后数组访问绕到另一端，
            边界一圈结果全错；i >= n 时同理应为 2n - i - 1。
      正确：if i < 0: return -i - 1；if i >= n: return 2*n - i - 1。

  陷阱 2（并查集只做 union，没有把标签规约成连通块里的最小标签）
      错因：两遍扫描的第二次扫描必须写 find(r) 的根标签，并且根标签还要再
            取一次“最小根”，否则同一连通块会出现多个标签号；标签数也偏大，
            与 scipy.ndimage.label 的分区不再等价。
      正确：第二次扫描写 labels = [root_min[find(l)] for ...]。

  陷阱 3（倒角变换的第二遍扫描方向写成左上→右下）
      错因：两遍扫描必须互逆：第一遍从左到右、从上到下（用上、左、左上、
            右上四个已处理邻居），第二遍从右到左、从下到上（用下、右、右下、
            左下）。两遍同向时右下方传播不到，距离图出现大片偏大值。
      正确：第二遍 for y in reversed(range(...)) / for x in reversed(range(...))。
"""

import numpy as np


def _reflect_index(i, n):
    """半样本对称镜像索引（scipy 的 mode='reflect'）。"""
    if n == 1:
        return 0
    if i < 0:
        return -i - 1
    if i >= n:
        return 2 * n - i - 1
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
            s = 0.0
            for u in range(kh):
                yy = y + cy - u
                if mode == 'zero':
                    if yy < 0 or yy >= H:
                        continue
                else:
                    yy = _reflect_index(yy, H)
                for v in range(kw):
                    xx = x + cx - v
                    if mode == 'zero':
                        if xx < 0 or xx >= W:
                            continue
                    else:
                        xx = _reflect_index(xx, W)
                    s += a[yy, xx] * k[u, v]
            out[y, x] = s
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
            found = []
            for dy, dx in nbr:
                yy, xx = y + dy, x + dx
                if 0 <= yy < H and 0 <= xx < W and labels[yy, xx] > 0:
                    found.append(int(labels[yy, xx]))
            if not found:
                nxt += 1
                parent.append(nxt)
                labels[y, x] = nxt
            else:
                lo = min(found)
                labels[y, x] = lo
                for f in found:
                    ra, rb = find(f), find(lo)
                    if ra != rb:
                        parent[max(ra, rb)] = min(ra, rb)
    # 第二遍：把标签规约成最小根
    roots = sorted(set(find(i) for i in range(1, nxt + 1)))
    remap = {r: k + 1 for k, r in enumerate(roots)}
    out = np.zeros((H, W), dtype=np.int32)
    for y in range(H):
        for x in range(W):
            if labels[y, x] > 0:
                out[y, x] = remap[find(int(labels[y, x]))]
    return out, len(remap)


def chamfer(mask):
    """3-4 倒角距离变换（两遍扫描），前景到最近背景的倒角距离。"""
    m = np.asarray(mask).astype(bool)
    H, W = m.shape
    INF = 1 << 20
    d = np.where(m, INF, 0).astype(np.int64)
    for y in range(H):
        for x in range(W):
            if d[y, x] == 0:
                continue
            best = d[y, x]
            if y > 0:
                best = min(best, d[y - 1, x] + 3)
                if x > 0:
                    best = min(best, d[y - 1, x - 1] + 4)
                if x + 1 < W:
                    best = min(best, d[y - 1, x + 1] + 4)
            if x > 0:
                best = min(best, d[y, x - 1] + 3)
            d[y, x] = best
    for y in range(H - 1, -1, -1):
        for x in range(W - 1, -1, -1):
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
    print('倒角距离最大 %d，中心附近 %d' % (d.max(), d[4, 4]))


if __name__ == '__main__':
    demo()
