# -*- coding: utf-8 -*-
"""lab01 数据与环境自检 —— 学生版骨架。

运行： python lab01.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import gc
import sys
import time

import numpy as np

# ---------------------------------------------------------------------------
# 常量：CPython 3.12 在 64 位平台上的对象开销
# ---------------------------------------------------------------------------
TUPLE_BYTES = 56          # 空 tuple 头部；2 元 tuple = 56 字节
FLOAT_BYTES = 24          # float 对象：16 字节对象头 + 8 字节值
LIST_BYTES = 56           # 空 list 头部
PTR_BYTES = 8             # 64 位指针
F8 = 8                    # float64
F4 = 4                    # float32
I4 = 4                    # int32


def estimate_bytes(n, layout):
    """按数据结构的理论布局推算 n 个要素占用的字节数（不含解释器开销细节）。

    layout:
        'soa'  —— 两个 float64 数组（分离式）
        'aos'  —— (n, 2) float64 数组（结构体数组）
        'list' —— Python list of tuple，每个元素 (x, y)
        'csr'  —— n 个结点 + 2n 条有向边：坐标 float64、索引 int32、权重 float64
    """
    n = int(n)
    if layout == 'soa':
        return 2 * n * F8
    if layout == 'aos':
        return n * 2 * F8
    if layout == 'list':
        # TODO(缺口1): 按 list of tuple 的真实内存布局推导字节数
        #   提示：列表头 + 指针数组 + 每个元素一个 tuple 对象 + 两个 float 对象
        return 0
    if layout == 'csr':
        # TODO(缺口2): 按 csr 布局推导字节数（坐标 + 索引 + 权重 + 行偏移）
        return 0
    raise ValueError('未知 layout: %r' % (layout,))


def _build_csr_arrays(n):
    """构造 csr 布局的三个真实数组，便于实测。"""
    n = int(n)
    xy = np.zeros((n, 2), dtype=np.float64)
    idx = np.zeros(2 * n, dtype=np.int64)
    w = np.zeros(2 * n, dtype=np.float64)
    indptr = np.zeros(n + 1, dtype=np.int32)
    return xy, idx, w, indptr


def measure_bytes(n, layout):
    """用 sys.getsizeof 与 ndarray.nbytes 实测存储量（字节）。"""
    n = int(n)
    if layout == 'soa':
        x = np.zeros(n, dtype=np.float64)
        y = np.zeros(n, dtype=np.float64)
        return int(x.nbytes + y.nbytes)
    if layout == 'aos':
        p = np.zeros((n, 2), dtype=np.float64)
        return int(p.nbytes + p.T.nbytes)
    if layout == 'list':
        lst = [(0.0, 0.0) for _ in range(n)]
        return int(sys.getsizeof(lst))
    if layout == 'csr':
        xy, idx, w, indptr = _build_csr_arrays(n)
        return int(xy.nbytes + idx.nbytes + w.nbytes + indptr.nbytes)
    raise ValueError('未知 layout: %r' % (layout,))


# ---------------------------------------------------------------------------
# 复杂度对比基准
# ---------------------------------------------------------------------------
def _merge_sort(src):
    """纯 Python 自底向上归并排序，O(n log n)，用于与 O(n^2) 双层循环对时。"""
    n = len(src)
    if n < 2:
        return list(src)
    src = list(src)
    dst = [0.0] * n
    width = 1
    while width < n:
        i = 0
        while i < n:
            mid = min(i + width, n)
            hi = min(i + 2 * width, n)
            p, q, k = i, mid, i
            while p < mid and q < hi:
                if src[p] <= src[q]:
                    dst[k] = src[p]
                    p += 1
                else:
                    dst[k] = src[q]
                    q += 1
                k += 1
            while p < mid:
                dst[k] = src[p]
                p += 1
                k += 1
            while q < hi:
                dst[k] = src[q]
                q += 1
                k += 1
            i += 2 * width
        src, dst = dst, src
        width *= 2
    return src


def _brute_min_d2(pts, r0, r1):
    """O(n^2) 双层循环：暴力求最近点对（平方距离），i 只取 r0..r1 行。

    pts 为 list of tuple（AoS 布局），与 'list' 布局的存储形式一致。
    """
    n = len(pts)
    best = float('inf')
    for i in range(r0, r1):
        xi, yi = pts[i]
        for j in range(n):
            pj = pts[j]
            dx = xi - pj[0]
            dy = yi - pj[1]
            d2 = dx * dx + dy * dy
            if d2 < best:
                best = d2
    return best


def _block_time(fn):
    """执行一次 fn 并返回耗时（秒），期间关闭 GC 以减小抖动。"""
    gc.disable()
    t0 = time.perf_counter()
    fn()
    dt = time.perf_counter() - t0
    gc.enable()
    return dt


def bench_ratio(n=2000, rounds=7, sorts=5, chunks=16):
    """返回 O(n^2) 双层循环与 O(n log n) 排序的实测耗时比。

    理论比值 = n / log2(n)（工作量之比）。为避免机器频率漂移把两次测量
    拉偏，采用“交替测量 + 每轮算一个比值 + 取中位数”的做法。
    """
    n = int(n)
    if n > 3000:              # 截断，避免 O(n^2) 太慢
        n = 3000
    rng = np.random.default_rng(20240101)   # 固定种子保证复跑一致
    r = rng.random(n)
    pts = [(float(r[i]), float(r[i - 1])) for i in range(n)]
    xs = [p[0] for p in pts]
    step = max(1, n // chunks)
    _merge_sort(xs)                          # 预热
    _brute_min_d2(pts, 0, step)
    ratios = []
    for k in range(rounds):
        r0 = (k % chunks) * step
        r1 = min(r0 + step, n)
        # TODO(缺口3): 交替测量两种复杂度并累计每轮比值
        #   提示：t_sort = _block_time(排序 sorts 次)/sorts，
        #         t_loop = _block_time(暴力循环 r0..r1 行) * n / (r1 - r0)
        ratios.append(0.0)
    if not ratios:
        return float('inf')
    ratios.sort()
    return ratios[len(ratios) // 2]


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab01 数据与环境自检 ==')
    print('解释器: %s' % sys.version.split()[0])
    print('%-6s %12s %12s %10s' % ('layout', 'estimate', 'measure', '偏差'))
    for layout in ('soa', 'aos', 'list', 'csr'):
        n = 10000
        e = estimate_bytes(n, layout)
        m = measure_bytes(n, layout)
        dev = abs(e - m) / float(m) if m else float('nan')
        print('%-6s %12d %12d %9.2f%%' % (layout, e, m, 100.0 * dev))
    r = bench_ratio(2000)
    theory = 2000.0 / np.log2(2000.0)
    print('bench_ratio(2000) = %.1f，理论 n/log2(n) = %.1f' % (r, theory))


if __name__ == '__main__':
    demo()
