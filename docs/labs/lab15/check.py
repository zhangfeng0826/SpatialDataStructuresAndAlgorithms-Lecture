# -*- coding: utf-8 -*-
"""lab15 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab15.py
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
LAB = 'lab15'
TOL_DIST = 1e-12
DESIGN_BLOCKS = 54


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# 独立暴力参考实现（直接解析 way，不复用被测代码）
# ---------------------------------------------------------------------------
def ref_report(osm):
    pos = {}
    seen = {}
    dup = 0
    for nid, x, y in osm['nodes']:
        pos[nid] = (float(x), float(y))
        k = (float(x), float(y))
        if k in seen:
            dup += 1
        else:
            seen[k] = nid
    deg = {}
    for _wid, seq, _tags in osm['ways']:
        for a, b in zip(seq, seq[1:]):
            if a == b:
                continue
            deg[a] = deg.get(a, 0) + 1
            deg[b] = deg.get(b, 0) + 1
    dangling = sum(1 for v in deg.values() if v == 1)
    short = sum(1 for _w, s, _t in osm['ways'] if len(s) <= 2)
    loops = sum(1 for _w, s, _t in osm['ways'] if any(a == b for a, b in zip(s, s[1:])))
    untagged = sum(1 for _w, _s, t in osm['ways'] if 'highway' not in t)
    return {'n_nodes': len(osm['nodes']), 'n_ways': len(osm['ways']),
            'dup_nodes': dup, 'dangling': dangling, 'short_ways': short,
            'self_loops': loops, 'untagged': untagged}


def ref_graph(osm):
    pos = {nid: (float(x), float(y)) for nid, x, y in osm['nodes']}
    best = {}
    for _wid, seq, tags in osm['ways']:
        oneway = str(tags.get('oneway', 'no')).lower() in ('yes', 'true', '1')
        for a, b in zip(seq, seq[1:]):
            if a == b:
                continue
            w = math.hypot(pos[a][0] - pos[b][0], pos[a][1] - pos[b][1])
            pairs = [(a, b)] if oneway else [(a, b), (b, a)]
            for u, v in pairs:
                if (u, v) not in best or w < best[(u, v)]:
                    best[(u, v)] = w
    return best


def directed_of(mod_graph):
    indptr = np.asarray(mod_graph['indptr'])
    indices = np.asarray(mod_graph['indices'])
    weights = np.asarray(mod_graph['weights'])
    ids = list(mod_graph['ids'])
    out = {}
    for i, nid in enumerate(ids):
        for k in range(int(indptr[i]), int(indptr[i + 1])):
            out[(nid, ids[int(indices[k])])] = float(weights[k])
    return out


def big_osm(rows=30, cols=40):
    nodes = []
    ways = []
    nid = 1
    grid = {}
    for j in range(rows):
        for i in range(cols):
            nodes.append((nid, 80.0 * i, 60.0 * j + (0.1 * ((i * 7 + j * 3) % 5))))
            grid[(j, i)] = nid
            nid += 1
    wid = 1
    for j in range(rows):
        ways.append((wid, [grid[(j, i)] for i in range(cols)], {'highway': 'residential'}))
        wid += 1
    for i in range(cols):
        tags = {'highway': 'primary'}
        if i % 9 == 0:
            tags['oneway'] = 'yes'
        ways.append((wid, [grid[(j, i)] for j in range(rows)], tags))
        wid += 1
    return {'nodes': nodes, 'ways': ways}


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_determinism(m):
    a = m.make_osm_like(7)
    b = m.make_osm_like(7)
    same = a['nodes'] == b['nodes'] and a['ways'] == b['ways']
    c = m.make_osm_like(11)
    diff = c['nodes'] != a['nodes']
    return same and diff, 'seed=7 两次调用完全一致 %s，seed=11 与 seed=7 不同 %s' % (same, diff)


def item_report(m):
    osm = m.make_osm_like(7)
    got = m.quality_report(osm)
    ref = ref_report(osm)
    bad = [k for k in ref if int(got.get(k, -999)) != int(ref[k])]
    return not bad, '质检 7 项对暴力参考：不一致项 %s（须空），参考 %s' % (
        bad, {k: ref[k] for k in ('dup_nodes', 'dangling', 'short_ways', 'self_loops', 'untagged')})


def item_graph(m):
    osm = m.make_osm_like(7)
    got = directed_of(m.build_graph(osm))
    ref = ref_graph(osm)
    missing = [k for k in ref if k not in got]
    extra = [k for k in got if k not in ref]
    worst = max((abs(got[k] - ref[k]) for k in ref if k in got), default=0.0)
    ok = not missing and not extra and worst <= TOL_DIST
    return ok, '建图有向边 %d 条对参考 %d 条：缺 %d、多 %d，权重最大偏差 %.1e ≤ 1e-12' % (
        len(got), len(ref), len(missing), len(extra), worst)


def item_multi_seed(m):
    parts = []
    ok = True
    for seed in (7, 11, 23):
        osm = m.make_osm_like(seed)
        rep_ok = m.quality_report(osm) == ref_report(osm)
        g = directed_of(m.build_graph(osm))
        ref = ref_graph(osm)
        g_ok = set(g) == set(ref) and all(abs(g[k] - ref[k]) <= TOL_DIST for k in ref)
        ok = ok and rep_ok and g_ok
        parts.append('seed=%d 质检%s 建图%s' % (seed, '对' if rep_ok else '错', '对' if g_ok else '错'))
    return ok, '多 seed 一致性：%s' % '，'.join(parts)


def item_blocks(m):
    osm = m.make_osm_like(7)
    got = int(m.block_count(osm))
    return got == DESIGN_BLOCKS, '街区数 E−V+C = %d（设计值 9×6 = %d）' % (got, DESIGN_BLOCKS)


def item_scale(m):
    osm = big_osm()
    t0 = time.perf_counter()
    g = m.build_graph(osm)
    dt = time.perf_counter() - t0
    ref = ref_graph(osm)
    got = directed_of(g)
    ok = set(got) == set(ref) and dt < 1.0
    return ok, '30×40 网格（%d 结点、%d 条有向边）建图用时 %.3f s（< 1 s），边集一致 %s' % (
        len(osm['nodes']), len(got), dt, set(got) == set(ref))


ITEMS = [
    ('造数确定性', item_determinism),
    ('质检计数（对暴力参考）', item_report),
    ('建图边集与权重（完全相等）', item_graph),
    ('多 seed 一致性（7/11/23）', item_multi_seed),
    ('街区数 E−V+C', item_blocks),
    ('大规模建图性能', item_scale),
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
