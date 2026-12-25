# -*- coding: utf-8 -*-
"""lab06 游程编码、线性四叉树、块式编码 —— 学生版骨架。

运行： python lab06.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math

import numpy as np


# ---------------------------------------------------------------------------
# 游程编码
# ---------------------------------------------------------------------------
def rle_encode(mask):
    """按行游程编码，返回 [(值, 长度), ...]（行优先顺序）。"""
    m = np.asarray(mask)
    out = []
    for r in range(m.shape[0]):
        # TODO(缺口1): 扫描第 r 行，把相邻同值像元合并成 (值, 长度)；
        #             行尾不要把最后一个游程漏掉
        pass
    return out


def rle_decode(runs, ncols):
    """游程解码，ncols 为每行像元数（行数由总长度推断）。"""
    vals = []
    for v, ln in runs:
        vals.extend([int(v)] * int(ln))
    n = len(vals)
    if ncols <= 0 or n % ncols != 0:
        raise ValueError('游程总长度与列数不整除')
    return np.array(vals, dtype=np.uint8).reshape(n // ncols, ncols)


def redundancy(nruns, nrows, ncols):
    """冗余度 R_e = 1 - Q/(m*n)（教材式 4-2）。"""
    return 1.0 - float(nruns) / float(nrows * ncols)


# ---------------------------------------------------------------------------
# 线性四叉树
# ---------------------------------------------------------------------------
def _interleave(lx, ly, bits):
    code = 0
    for b in range(bits):
        code |= ((ly >> b) & 1) << (2 * b)
        code |= ((lx >> b) & 1) << (2 * b + 1)
    return code


def _deinterleave(code, bits):
    lx = 0
    ly = 0
    for b in range(bits):
        ly |= ((code >> (2 * b)) & 1) << b
        lx |= ((code >> (2 * b + 1)) & 1) << b
    return lx, ly


def _morton(x, y, level, size):
    """块左上角 (x, y) 在 level 层的 Morton 码。"""
    bits = int(round(math.log2(size))) - level
    return _interleave(x >> level, y >> level, bits)


def _unmorton(code, level, size):
    """Morton 码还原为块左上角像元坐标 (x, y)。"""
    bits = int(round(math.log2(size))) - level
    lx, ly = _deinterleave(code, bits)
    return lx << level, ly << level


def _qt_rec(m, x, y, s, level, out):
    """递归细分：均匀块直接输出叶子（只输出值为 1 的叶子）。"""
    blk = m[y:y + s, x:x + s]
    lo = int(blk.min())
    hi = int(blk.max())
    if lo == hi:
        if lo == 1:
            out.append((level, _morton(x, y, level, m.shape[0])))
        return
    h = s // 2
    for dx in (0, 1):
        for dy in (0, 1):
            _qt_rec(m, x + dx * h, y + dy * h, h, level - 1, out)


def quadtree_codes(mask):
    """线性四叉树编码：返回 [(level, morton), ...]，只含值为 1 的叶子。"""
    m = np.asarray(mask).astype(np.uint8)
    n0, n1 = m.shape
    # TODO(缺口2): 把掩膜补成边长 2 的幂的正方形，再调用 _qt_rec 收集叶子
    #   提示：size = 1; while size < max(n0, n1): size *= 2；
    #        补齐用 np.zeros((size, size)) 并把原掩膜写入左上角
    out = []
    return out


def mask_from_quadtree(codes, size):
    """由线性四叉树叶子码重建掩膜（叶子值为 1）。"""
    m = np.zeros((size, size), dtype=np.uint8)
    for level, code in codes:
        bs = 1 << (int(level) + 1)
        x, y = _unmorton(int(code), int(level), size)
        m[y:y + bs, x:x + bs] = 1
    return m


# ---------------------------------------------------------------------------
# 块式编码
# ---------------------------------------------------------------------------
def _block_index(by, bx):
    """块码中的 (行号, 列号)。"""
    return (bx, by)


def block_codes(mask, k):
    """块式编码：k×k 块，返回 [(行号, 列号, 值)]，混合块值为 -1。"""
    m = np.asarray(mask).astype(np.int8)
    ny, nx = m.shape
    out = []
    # TODO(缺口3): 按 k×k 分块扫描，块内同值则记该值、否则记 -1，
    #             行号/列号用 _block_index(by, bx) 转换
    return out


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab06 游程编码、线性四叉树、块式编码 ==')
    rng = np.random.default_rng(2024)
    mask = (rng.random((256, 256)) < 0.5).astype(np.uint8)
    for d in (0.05, 0.5, 0.95):
        mk = (rng.random((256, 256)) < d).astype(np.uint8)
        runs = rle_encode(mk)
        try:
            back = rle_decode(runs, 256)
            same = np.array_equal(mk, back)
        except Exception:
            same = False
        print('密度 %.2f: 游程 %d 冗余度 %.3f 往返%s' % (
            d, len(runs), redundancy(len(runs), 256, 256) if runs else 0.0,
            '一致' if same else '不一致'))
    codes = quadtree_codes(mask)
    print('四叉树叶 %d 个，叶子面积和 %d，掩膜面积 %d' % (
        len(codes), sum(1 << (2 * lv) for lv, _c in codes), int(mask.sum())))
    for k in (4, 8, 16):
        bc = block_codes(mask, k)
        print('k=%2d 块码 %d 条' % (k, len(bc)))


if __name__ == '__main__':
    demo()
