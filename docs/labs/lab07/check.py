# -*- coding: utf-8 -*-
"""lab07 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab07.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import heapq
import importlib.util
import os
import sys
import time

import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab07'
TOL_CONV = 1e-9


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def make_masks():
    rng = np.random.default_rng(2025)
    out = {}
    a = np.zeros((24, 24), dtype=bool)
    yy, xx = np.mgrid[0:24, 0:24]
    a[((xx - 12) ** 2 + (yy - 12) ** 2) <= 49] = True
    out['圆盘'] = a
    b = np.zeros((16, 16), dtype=bool)
    for i in range(16):
        b[i, i] = True
    out['对角细线'] = b
    c = np.zeros((15, 15), dtype=bool)
    c[2, 2] = c[2, 9] = c[9, 2] = c[9, 9] = c[12, 6] = True
    out['孤立点阵列'] = c
    d = np.zeros((9, 9), dtype=bool)
    d[4, 4] = True
    out['单像素'] = d
    e = (rng.random((20, 20)) < 0.5).astype(bool)
    out['随机'] = e
    return out


def brute_chamfer(mask):
    """Dijkstra：从所有背景像元出发，正交步 3、对角步 4。"""
    m = np.asarray(mask).astype(bool)
    H, W = m.shape
    INF = 1 << 20
    d = np.where(m, INF, 0).astype(np.int64)
    pq = [(0, y, x) for y in range(H) for x in range(W) if not m[y, x]]
    heapq.heapify(pq)
    while pq:
        du, y, x = heapq.heappop(pq)
        if du > d[y, x]:
            continue
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                if dy == 0 and dx == 0:
                    continue
                yy, xx = y + dy, x + dx
                if not (0 <= yy < H and 0 <= xx < W):
                    continue
                w = 4 if (dy != 0 and dx != 0) else 3
                if d[yy, xx] > du + w:
                    d[yy, xx] = du + w
                    heapq.heappush(pq, (du + w, yy, xx))
    return d


def partition(lab):
    groups = {}
    it = np.nditer(lab, flags=['multi_index'])
    for v in it:
        v = int(v)
        if v > 0:
            groups.setdefault(v, set()).add(it.multi_index)
    return set(frozenset(s) for s in groups.values())


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_conv(m):
    a = np.arange(36.0).reshape(6, 6) * 1.5 - 7.0
    k3 = np.array([[0.0, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 0.0]])
    k5 = np.arange(25.0).reshape(5, 5) / 7.0 - 1.0
    worst = 0.0
    parts = []
    for k in (k3, k5):
        for mode, ref_mode in (('reflect', 'reflect'), ('zero', 'constant')):
            got = m.convolve2d(a, k, mode=mode)
            ref = ndimage.convolve(a, k, mode=ref_mode, cval=0.0)
            dev = float(np.max(np.abs(np.asarray(got) - ref)))
            worst = max(worst, dev)
            parts.append('%dx%d/%s %.1e' % (k.shape[0], k.shape[1], mode, dev))
    return worst <= TOL_CONV, '3x3 与 5x5 核、reflect/zero 边界，最大偏差 %.2e ≤ %.1e（%s）' % (
        worst, TOL_CONV, '，'.join(parts))


def item_label8(m):
    bad = []
    for name, mk in make_masks().items():
        lab, n = m.label_cc(mk, conn=8)
        ref, nref = ndimage.label(mk, structure=np.ones((3, 3)))
        if n != nref or partition(np.asarray(lab)) != partition(ref):
            bad.append('%s(%d/%d)' % (name, n, nref))
    return not bad, '5 种掩膜 8 邻域分区与 scipy.ndimage.label 比较，不一致的：%s' % (bad or '无')


def item_label4(m):
    bad = []
    for name, mk in make_masks().items():
        lab, n = m.label_cc(mk, conn=4)
        ref, nref = ndimage.label(mk, structure=np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]]))
        if n != nref or partition(np.asarray(lab)) != partition(ref):
            bad.append('%s(%d/%d)' % (name, n, nref))
    return not bad, '5 种掩膜 4 邻域分区与 ndimage.label 比较，不一致的：%s' % (bad or '无')


def item_chamfer(m):
    bad = []
    for name, mk in make_masks().items():
        got = np.asarray(m.chamfer(mk))
        ref = brute_chamfer(mk)
        if not np.array_equal(got, ref):
            diff = int(np.max(np.abs(got - ref)))
            bad.append('%s(最大差 %d)' % (name, diff))
    return not bad, '5 种掩膜与 Dijkstra 逐像元倒角距离比较，不一致的：%s' % (bad or '无')


def item_degenerate(m):
    parts = []
    ok = True
    for name in ('单像素', '对角细线', '孤立点阵列'):
        mk = make_masks()[name]
        lab, n = m.label_cc(mk, conn=8)
        ref, nref = ndimage.label(mk, structure=np.ones((3, 3)))
        same = (n == nref) and partition(np.asarray(lab)) == partition(ref)
        dmax = int(np.asarray(m.chamfer(mk)).max())
        dref = int(brute_chamfer(mk).max())
        ok = ok and same and dmax == dref
        parts.append('%s 连通 %d/%d 倒角峰值 %d/%d' % (name, n, nref, dmax, dref))
    return ok, '退化情形：%s' % '，'.join(parts)


ITEMS = [
    ('卷积（对 scipy.ndimage.convolve）', item_conv),
    ('连通域 8 邻域（对 scipy.ndimage.label）', item_label8),
    ('连通域 4 邻域', item_label4),
    ('倒角距离（对暴力 Dijkstra）', item_chamfer),
    ('退化情形 单像素/对角细线/点阵', item_degenerate),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--solution', action='store_true')
    args = ap.parse_args()
    name = 'solution' if args.solution else LAB
    tag = '教师版' if args.solution else '学生版'
    print('== %s 自测（%s %s.py）==' % (LAB, tag, name))
    t0 = time.perf_counter()
    try:
        mod = load_module(name)
        load_err = ''
    except Exception as exc:
        mod = None
        load_err = '%s: %s' % (type(exc).__name__, exc)
    npass = 0
    for i, (title, fn) in enumerate(ITEMS, 1):
        if mod is None:
            ok, detail = False, '模块导入失败 %s' % load_err
        else:
            try:
                ok, detail = fn(mod)
            except Exception as exc:
                ok, detail = False, '调用异常 %s: %s' % (type(exc).__name__, exc)
        npass += 1 if ok else 0
        print('[%s] %d %s %s' % ('PASS' if ok else 'FAIL', i, title, detail))
    dt = time.perf_counter() - t0
    print('耗时 %.2f s' % dt)
    total = len(ITEMS)
    print('结果：%d/%d 通过 —— %s' % (npass, total, '验收通过' if npass == total else '验收不通过'))
    return 0 if npass == total else 1


if __name__ == '__main__':
    sys.exit(main())
