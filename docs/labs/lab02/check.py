# -*- coding: utf-8 -*-
"""lab02 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab02.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab02'


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# 独立参考实现（暴力 O(n^2) 归并，与骨架的网格哈希法互不依赖）
# ---------------------------------------------------------------------------
def ref_topology(rings, tol):
    nodes = []

    def find(p):
        best, bd = -1, tol * tol
        for i, q in enumerate(nodes):
            d2 = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2
            if d2 <= bd:
                bd, best = d2, i
        if best < 0:
            nodes.append((float(p[0]), float(p[1])))
            return len(nodes) - 1
        return best

    arcs = set()
    for poly in rings:
        for ring in poly:
            ids = [find(p) for p in ring]
            m = len(ids)
            for k in range(m):
                a, b = ids[k], ids[(k + 1) % m]
                if a != b:
                    arcs.add((min(a, b), max(a, b)))
    nf = 0
    for poly in rings:
        if poly and len(poly[0]) >= 3:
            nf += 1
    return len(nodes), len(arcs), nf


def ref_components(rings, tol):
    v, e, _ = ref_topology(rings, tol)
    return v, ref_arcs(rings, tol)


def ref_arcs(rings, tol):
    nodes = []

    def find(p):
        best, bd = -1, tol * tol
        for i, q in enumerate(nodes):
            d2 = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2
            if d2 <= bd:
                bd, best = d2, i
        if best < 0:
            nodes.append((float(p[0]), float(p[1])))
            return len(nodes) - 1
        return best

    arcs = set()
    for poly in rings:
        for ring in poly:
            ids = [find(p) for p in ring]
            m = len(ids)
            for k in range(m):
                a, b = ids[k], ids[(k + 1) % m]
                if a != b:
                    arcs.add((min(a, b), max(a, b)))
    return arcs


def ref_component_count(rings, tol):
    v = ref_topology(rings, tol)[0]
    arcs = ref_arcs(rings, tol)
    parent = list(range(v))

    def find_(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in arcs:
        ra, rb = find_(a), find_(b)
        if ra != rb:
            parent[ra] = rb
    return len({find_(i) for i in range(v)})


# ---------------------------------------------------------------------------
# 测试数据
# ---------------------------------------------------------------------------
RECT = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]]]
SHARE = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]],
         [[(10.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0)]]]
HOLE = [[[(0.0, 0.0), (30.0, 0.0), (30.0, 30.0), (0.0, 30.0)],
         [(10.0, 10.0), (20.0, 10.0), (20.0, 20.0), (10.0, 20.0)]]]
SHIFT = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]],
         [[(10.3, 0.0), (20.0, 0.0), (20.0, 10.0), (10.3, 10.0)]]]
DANGLE = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]],
          [[(10.0, 0.0), (15.0, -5.0)]]]


def make_mosaic():
    """3x3 个 10x10 方格拼成的格网，四角坐标带 <0.2 m 抖动。"""
    import math
    rings = []
    for i in range(3):
        for j in range(3):
            x0, y0 = 10.0 * i, 10.0 * j
            jitter = lambda v: v + 0.15 * math.sin(v * 7.3)
            ring = [(jitter(x0), jitter(y0)), (jitter(x0 + 10), jitter(y0)),
                    (jitter(x0 + 10), jitter(y0 + 10)), (jitter(x0), jitter(y0 + 10))]
            rings.append([ring])
    return rings


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def _cmp_vef(topo, want, label):
    got = (topo['V'], topo['E'], topo['F'])
    detail = '%s V/E/F = %d/%d/%d，手算值 %d/%d/%d' % ((label,) + got + want)
    return got == want, detail


def item_rect(m):
    t = m.build_topology(RECT, 0.5)
    ok, detail = _cmp_vef(t, (4, 4, 1), '单环矩形')
    ok2 = m.euler(t) == 1
    return ok and ok2, detail + '，V-E+F=%d' % m.euler(t)


def item_share(m):
    t = m.build_topology(SHARE, 0.5)
    ok, detail = _cmp_vef(t, (6, 7, 2), '两环共边')
    return ok and m.euler(t) == 1, detail + '，V-E+F=%d（应为 1）' % m.euler(t)


def item_hole(m):
    t = m.build_topology(HOLE, 0.5)
    ok, detail = _cmp_vef(t, (8, 8, 1), '带洞面')
    return ok and m.euler(t) == 1, detail + '，V-E+F=%d（应为 1）' % m.euler(t)


def item_tol(m):
    t1 = m.build_topology(SHIFT, 0.5)
    t2 = m.build_topology(SHIFT, 0.01)
    a = (t1['V'], t1['E'], t1['F'], m.euler(t1), m.components(t1))
    b = (t2['V'], t2['E'], t2['F'], m.euler(t2), m.components(t2))
    wa = (6, 7, 2, 1, 1)
    wb = (8, 8, 2, 2, 2)
    detail = 'tol=0.5 得 %s（应 %s），tol=0.01 得 %s（应 %s）' % (a, wa, b, wb)
    return a == wa and b == wb, detail


def item_dangle(m):
    t = m.build_topology(DANGLE, 0.5)
    h = sorted(m.hanging_nodes(t))
    deg = {}
    for a, b in t['arcs']:
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
    detail = 'V/E/F=%d/%d/%d，悬挂结点 %s（应 [4]），最大度 %d' % (
        t['V'], t['E'], t['F'], h, max(deg.values()))
    return h == [4] and t['V'] == 5 and t['E'] == 5 and max(deg.values()) == 3, detail


def item_comp(m):
    got = [m.components(m.build_topology(HOLE, 0.5)),
           m.components(m.build_topology(SHARE, 0.5)),
           m.components(m.build_topology(DANGLE, 0.5))]
    want = [2, 1, 1]
    detail = '带洞面/共边/悬挂 的分量数 = %s（应 %s）' % (got, want)
    return got == want, detail


def item_mosaic(m):
    rings = make_mosaic()
    lines = []
    ok = True
    for tol in (0.01, 0.5, 5.0):
        t = m.build_topology(rings, tol)
        got = (t['V'], t['E'], t['F'])
        want = ref_topology(rings, tol)
        refc = ref_component_count(rings, tol)
        gotc = m.components(t)
        ok = ok and got == want and gotc == refc
        lines.append('tol=%g 实测 %s 参考 %s，分量 %d/%d' % (tol, got, want, gotc, refc))
    return ok, '；'.join(lines)


ITEMS = [
    ('单环矩形 V/E/F', item_rect),
    ('两环共边 V/E/F 与欧拉值', item_share),
    ('带洞面 V/E/F', item_hole),
    ('容差 0.5 合并 0.3 m 错位端点', item_tol),
    ('悬挂弧与悬挂结点', item_dangle),
    ('连通分量数', item_comp),
    ('3x3 面片与暴力参考对拍', item_mosaic),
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
