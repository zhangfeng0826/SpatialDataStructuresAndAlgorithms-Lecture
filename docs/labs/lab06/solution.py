# -*- coding: utf-8 -*-
"""lab06 游程编码、线性四叉树、块式编码 —— 教师版完整实现。

教师备注（学生版 lab06.py 中埋设的 3 处陷阱）：

  陷阱 1（_morton / _unmorton 把 x、y 的位交错顺序写反）
      错因：Morton 码约定 x 占偶数位、y 占奇数位（_interleave 的 x 位移 2b，
            y 位移 2b+1）。编码与解码同时写反时“能重建”，但码值与线性四叉树
            的标准约定不一致：按码排序得到的空间顺序、按码做邻域检索都会错。
      正确：x → 位 2b，y → 位 2b+1。

  陷阱 2（mask_from_quadtree 里块边长用了 2**(level+1)）
      错因：约定 level = log2(块边长)，level 0 是单像元。写成 2**(level+1)
            等于把 level 当成“从 1 开始”，所有叶子放大了 4 倍面积、行列偏移也
            翻倍，重建结果被撑开。
      正确：bs = 2 ** level，偏移 x = lx * bs、y = ly * bs。

  陷阱 3（_block_index 把行号、列号写反）
      错因：块码 (行号, 列号, 值) 中行号对应 y、列号对应 x。写反后重建出的
            图案是原图的转置，块内取值与块外布局错位，但块数、面积统计仍然
            “看起来正常”。
      正确：return (by, bx)。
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
        row = m[r]
        cur = int(row[0])
        ln = 1
        for c in range(1, m.shape[1]):
            v = int(row[c])
            if v == cur:
                ln += 1
            else:
                out.append((cur, ln))
                cur = v
                ln = 1
        out.append((cur, ln))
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
        code |= ((lx >> b) & 1) << (2 * b)
        code |= ((ly >> b) & 1) << (2 * b + 1)
    return code


def _deinterleave(code, bits):
    lx = 0
    ly = 0
    for b in range(bits):
        lx |= ((code >> (2 * b)) & 1) << b
        ly |= ((code >> (2 * b + 1)) & 1) << b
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
    size = 1
    while size < max(n0, n1):
        size *= 2
    if n0 != size or n1 != size:
        pad = np.zeros((size, size), dtype=np.uint8)
        pad[:n0, :n1] = m
        m = pad
    out = []
    _qt_rec(m, 0, 0, size, int(round(math.log2(size))), out)
    return out


def mask_from_quadtree(codes, size):
    """由线性四叉树叶子码重建掩膜（叶子值为 1）。"""
    m = np.zeros((size, size), dtype=np.uint8)
    for level, code in codes:
        bs = 1 << int(level)
        x, y = _unmorton(int(code), int(level), size)
        m[y:y + bs, x:x + bs] = 1
    return m


# ---------------------------------------------------------------------------
# 块式编码
# ---------------------------------------------------------------------------
def _block_index(by, bx):
    """块码中的 (行号, 列号)。"""
    return (by, bx)


def block_codes(mask, k):
    """块式编码：k×k 块，返回 [(行号, 列号, 值)]，混合块值为 -1。"""
    m = np.asarray(mask).astype(np.int8)
    ny, nx = m.shape
    out = []
    for by in range(0, ny - k + 1, k):
        for bx in range(0, nx - k + 1, k):
            blk = m[by:by + k, bx:bx + k]
            lo = int(blk.min())
            hi = int(blk.max())
            v = lo if lo == hi else -1
            r, c = _block_index(by, bx)
            out.append((r, c, v))
    return out


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab06 游程编码、线性四叉树、块式编码 ==')
    rng = np.random.default_rng(2024)
    for d in (0.05, 0.5, 0.95):
        mask = (rng.random((256, 256)) < d).astype(np.uint8)
        runs = rle_encode(mask)
        back = rle_decode(runs, 256)
        print('密度 %.2f: 游程 %d 冗余度 %.3f 往返%s' % (
            d, len(runs), redundancy(len(runs), 256, 256),
            '一致' if np.array_equal(mask, back) else '不一致'))
    codes = quadtree_codes(mask)
    print('四叉树叶 %d 个，叶子面积和 %d，掩膜面积 %d' % (
        len(codes), sum(1 << (2 * lv) for lv, _c in codes), int(mask.sum())))
    for k in (4, 8, 16):
        bc = block_codes(mask, k)
        print('k=%2d 块码 %d 条' % (k, len(bc)))


if __name__ == '__main__':
    demo()
