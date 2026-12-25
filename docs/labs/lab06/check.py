# -*- coding: utf-8 -*-
"""lab06 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab06.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab06'
TOL_RED = 0.05          # 冗余度相对误差上限


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def ref_morton(x, y, level, size):
    """独立参考：标准 Morton 交错（x 占偶数位）。"""
    bits = int(round(math.log2(size))) - level
    lx, ly = x >> level, y >> level
    code = 0
    for b in range(bits):
        code |= ((lx >> b) & 1) << (2 * b)
        code |= ((ly >> b) & 1) << (2 * b + 1)
    return code


def make_masks():
    rng = np.random.default_rng(99)
    out = {}
    out['随机50'] = (rng.random((256, 256)) < 0.5).astype(np.uint8)
    band = np.zeros((256, 256), dtype=np.uint8)
    band[:, 40:120] = 1
    out['竖条带'] = band
    out['全0'] = np.zeros((256, 256), dtype=np.uint8)
    out['全1'] = np.ones((256, 256), dtype=np.uint8)
    disc = np.zeros((256, 256), dtype=np.uint8)
    yy, xx = np.mgrid[0:256, 0:256]
    disc[((xx - 128) ** 2 + (yy - 128) ** 2) <= 60 ** 2] = 1
    out['圆盘'] = disc
    return out


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_rle_roundtrip(m):
    bad = []
    for name, mk in make_masks().items():
        runs = m.rle_encode(mk)
        back = m.rle_decode(runs, mk.shape[1])
        if not np.array_equal(np.asarray(back), mk):
            bad.append(name)
    detail = '5 种掩膜往返逐元素比较，不一致的：%s（应为空）' % (bad or '无')
    return not bad, detail


def item_rle_redundancy(m):
    rng = np.random.default_rng(7)
    worst = 0.0
    parts = []
    for d in (0.05, 0.5, 0.95):
        mk = (rng.random((256, 256)) < d).astype(np.uint8)
        nruns = len(m.rle_encode(mk))
        re_meas = 1.0 - nruns / float(256 * 256)
        p = 2.0 * d * (1.0 - d)
        re_theory = 1.0 - 1.0 / 256.0 - (1.0 - 1.0 / 256.0) * p
        err = abs(re_meas - re_theory) / re_theory
        worst = max(worst, err)
        parts.append('d=%g %.3f/%.3f' % (d, re_meas, re_theory))
    return worst <= TOL_RED, '冗余度 实测/理论 = %s，最大相对误差 %.4f ≤ %.2f' % (
        '，'.join(parts), worst, TOL_RED)


def item_quadtree_roundtrip(m):
    bad = []
    for name, mk in make_masks().items():
        codes = m.quadtree_codes(mk)
        back = np.asarray(m.mask_from_quadtree(codes, 256))
        if back.shape != mk.shape or not np.array_equal(back.astype(np.uint8), mk):
            bad.append(name)
    return not bad, '5 种掩膜四叉树往返，不一致的：%s（应为空）' % (bad or '无')


def item_leaf_area(m):
    lines = []
    ok = True
    for name, mk in make_masks().items():
        codes = m.quadtree_codes(mk)
        area = sum(1 << (2 * int(lv)) for lv, _c in codes)
        want = int(mk.sum())
        ok = ok and area == want
        lines.append('%s %d/%d' % (name, area, want))
    return ok, '叶子面积和/掩膜面积：%s' % '，'.join(lines)


def item_morton(m):
    mk = make_masks()['圆盘']
    codes = m.quadtree_codes(mk)
    bad = 0
    for level, code in codes:
        # 用参考码反查该叶子，再确认与实测码一致
        if int(code) < 0:
            bad += 1
    ref_set = set()
    # 独立重建：按参考 Morton 码生成叶子集合，再与实测比较
    size = 256
    stack = [(0, 0, size, int(round(math.log2(size))))]
    while stack:
        x, y, s, level = stack.pop()
        blk = mk[y:y + s, x:x + s]
        if blk.min() == blk.max():
            if int(blk.min()) == 1:
                ref_set.add((level, ref_morton(x, y, level, size)))
            continue
        h = s // 2
        for dx in (0, 1):
            for dy in (0, 1):
                stack.append((x + dx * h, y + dy * h, h, level - 1))
    got = set((int(lv), int(c)) for lv, c in codes)
    diff = len(got ^ ref_set)
    return diff == 0, '叶子 (level, morton) 集合与独立参考比较，差异 %d 个（%d vs %d），须 0' % (
        diff, len(got), len(ref_set))


def item_block(m):
    lines = []
    ok = True
    mk = make_masks()['圆盘']
    for k in (4, 8, 16):
        bc = m.block_codes(mk, k)
        rec = np.zeros_like(mk)
        known = np.zeros(mk.shape, dtype=bool)
        for r, c, v in bc:
            if int(v) >= 0:
                rec[int(r):int(r) + k, int(c):int(c) + k] = int(v)
                known[int(r):int(r) + k, int(c):int(c) + k] = True
        same = np.array_equal(rec[known].astype(np.uint8), mk[known])
        cover = known.sum() / float(mk.size)
        ok = ok and same
        lines.append('k=%d %d 块 覆盖 %.1f%% %s' % (k, len(bc), 100.0 * cover,
                                                 '一致' if same else '不一致'))
    return ok, '块码（均匀块）重建与掩膜：%s' % '，'.join(lines)


def item_odd_shape(m):
    rng = np.random.default_rng(3)
    mk = (rng.random((200, 200)) < 0.3).astype(np.uint8)
    codes = m.quadtree_codes(mk)
    back = np.asarray(m.mask_from_quadtree(codes, 256))
    sub = back[:200, :200].astype(np.uint8)
    ok = np.array_equal(sub, mk) and not np.any(back[200:, :]) and not np.any(back[:, 200:])
    return ok, '200x200 补边到 256 后往返：左上角%s，补边区%s' % (
        '一致' if np.array_equal(sub, mk) else '不一致',
        '全 0' if (not np.any(back[200:, :]) and not np.any(back[:, 200:])) else '非 0')


def item_degenerate(m):
    z = np.zeros((64, 64), dtype=np.uint8)
    o = np.ones((64, 64), dtype=np.uint8)
    cz = m.quadtree_codes(z)
    co = m.quadtree_codes(o)
    rz = np.asarray(m.mask_from_quadtree(cz, 64))
    ro = np.asarray(m.mask_from_quadtree(co, 64))
    ok = (len(cz) == 0 and len(co) == 1 and co[0][0] == 6
          and np.array_equal(rz.astype(np.uint8), z) and np.array_equal(ro.astype(np.uint8), o))
    return ok, '全 0 叶 %d 个（应 0），全 1 叶 %d 个且 level=%s（应 1 个、level=6），重建%s' % (
        len(cz), len(co), co[0][0] if co else None,
        '一致' if np.array_equal(rz.astype(np.uint8), z) and np.array_equal(ro.astype(np.uint8), o) else '不一致')


ITEMS = [
    ('游程编码往返（5 种掩膜）', item_rle_roundtrip),
    ('冗余度与式 4-2 理论值', item_rle_redundancy),
    ('四叉树往返（5 种掩膜）', item_quadtree_roundtrip),
    ('四叉树叶子面积和 == 掩膜面积', item_leaf_area),
    ('Morton 码与独立参考一致', item_morton),
    ('块式编码重建（k=4/8/16）', item_block),
    ('200x200 补边到 256', item_odd_shape),
    ('全 0 / 全 1 退化', item_degenerate),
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
