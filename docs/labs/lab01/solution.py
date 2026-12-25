# -*- coding: utf-8 -*-
"""lab01 数据与环境自检 —— 教师版完整实现。

教师备注（学生版 lab01.py 中埋设的 3 处陷阱）：

  陷阱 1（measure_bytes 的 'list' 分支只调用了 sys.getsizeof(lst)）
      错因：sys.getsizeof(list) 只返回 list 对象头 + 指针数组（56 + 8n），
            不含 n 个 tuple 对象（各 56 字节）与 2n 个 float 对象（各 24 字节）。
            结果实测值偏小约 13 倍（114 字节/元素 vs 8 字节/元素），
            与 estimate_bytes 的相对偏差远超 15%。
      正确：逐个元素累加 sys.getsizeof(tuple) 与 sys.getsizeof(float)。

  陷阱 2（measure_bytes 的 'aos' 分支把 p 与 p.T 的字节数相加）
      错因：p.T 是视图（view），不复制缓冲区，base 指向 p；再加一遍等于把
            同一块 16n 字节的缓冲区数了两次，实测值正好是估算值的 2 倍。
      正确：只数一次 p.nbytes（视图/切片的 nbytes 不应重复计入）。

  陷阱 3（_build_csr_arrays 用 np.int64 建索引数组）
      错因：estimate_bytes 按 int32（4 字节）推算，实测却是 8 字节/索引，
            csr 布局实测偏大 8n/(44n) ≈ 18%，超过 15% 判据。
      正确：索引（indices / indptr）统一用 np.int32。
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
        # 列表头 + 指针数组 + 每元素 (tuple 头 + 2 个 float 对象)
        return LIST_BYTES + n * (PTR_BYTES + TUPLE_BYTES + 2 * FLOAT_BYTES)
    if layout == 'csr':
        # 16n 坐标 + 2n*4 索引 + 2n*8 权重 + (n+1)*4 行偏移
        return n * 2 * F8 + 2 * n * I4 + 2 * n * F8 + (n + 1) * I4
    raise ValueError('未知 layout: %r' % (layout,))


def _build_csr_arrays(n):
    """构造 csr 布局的三个真实数组，便于实测。"""
    n = int(n)
    xy = np.zeros((n, 2), dtype=np.float64)
    idx = np.zeros(2 * n, dtype=np.int32)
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
        return int(p.nbytes)
    if layout == 'list':
        lst = [(0.0, 0.0) for _ in range(n)]
        total = sys.getsizeof(lst)
        for item in lst:
            total += sys.getsizeof(item)
            for v in item:
                total += sys.getsizeof(v)
        return int(total)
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
        t_sort = _block_time(lambda: [_merge_sort(xs) for _ in range(sorts)]) / float(sorts)
        t_loop = _block_time(lambda: _brute_min_d2(pts, r0, r1)) * n / float(r1 - r0)
        if t_sort > 0.0:
            ratios.append(t_loop / t_sort)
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
