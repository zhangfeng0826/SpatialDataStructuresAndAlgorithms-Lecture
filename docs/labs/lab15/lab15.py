# -*- coding: utf-8 -*-
"""lab15 OSM 式数据处理：造数、质检与建图 —— 学生版骨架。

运行： python lab15.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math

import numpy as np


def _segments(osm):
    """所有 way 的线段。"""
    segs = []
    for _wid, nodes, _tags in osm['ways']:
        for a, b in zip(nodes, nodes[1:]):
            if a != b:
                segs.append((a, b))
    return list(set(segs))


def _dup_key(x, y):
    """重复结点判据。"""
    return (round(float(x), 2), round(float(y), 2))


def _geom(p, q):
    """两点距离（米）。"""
    return abs(float(p[0]) - float(q[0])) + abs(float(p[1]) - float(q[1]))


def make_osm_like(seed=7):
    """生成模拟 OSM 数据（确定性），内含若干典型缺陷。

    返回 {'nodes': [(id, x, y)], 'ways': [(id, [结点 id...], tags)]}
    """
    rng = np.random.default_rng(seed)
    nodes = []
    grid = {}
    nid = 1
    jit = rng.normal(0.0, 0.4, (7, 10))
    for j in range(7):
        for i in range(10):
            x = 80.0 * i
            y = 60.0 * j + float(jit[j, i])
            nodes.append((nid, round(x, 6), round(y, 6)))
            grid[(j, i)] = nid
            nid += 1
    ways = []
    wid = 1
    for j in range(7):
        ways.append((wid, [grid[(j, i)] for i in range(10)],
                     {'highway': 'residential', 'name': 'R%d' % j}))
        wid += 1
    for i in range(10):
        tags = {'highway': 'primary'}
        if i in (2, 7):
            tags['oneway'] = 'yes'
        ways.append((wid, [grid[(j, i)] for j in range(7)], tags))
        wid += 1

    spurs = [((0, 5), 160.0, 0.0), ((6, 2), 0.0, 120.0)]
    for (j, i), dx, dy in spurs:
        base = nodes[grid[(j, i)] - 1]
        nodes.append((nid, round(base[1] + dx, 6), round(base[2] + dy, 6)))
        p = nid
        nid += 1
        nodes.append((nid, round(base[1] + 2 * dx, 6), round(base[2] + 2 * dy, 6)))
        q = nid
        nid += 1
        ways.append((wid, [grid[(j, i)], p, q], {'highway': 'service'}))
        wid += 1

    base = nodes[grid[(3, 0)] - 1]
    nodes.append((nid, round(base[1] - 160.0, 6), round(base[2], 6)))
    c1 = nid
    nid += 1
    nodes.append((nid, round(base[1] - 320.0, 6), round(base[2], 6)))
    c2 = nid
    nid += 1
    ways.append((wid, [grid[(3, 0)], c1, c2], {'highway': 'service'}))
    wid += 1
    ways.append((wid, [c1, c2], {'highway': 'service'}))
    wid += 1

    for (j, i) in ((1, 1), (5, 8)):
        _idx, x, y = nodes[grid[(j, i)] - 1]
        nodes.append((nid, x, y))
        ways.append((wid, [grid[(j, i)], nid], {'highway': 'service'}))
        wid += 1
        nid += 1

    x0, y0 = nodes[grid[(2, 6)] - 1][1], nodes[grid[(2, 6)] - 1][2]
    nodes.append((nid, round(x0, 6), round(y0 + 200.0, 6)))
    m1 = nid
    nid += 1
    nodes.append((nid, round(x0, 6), round(y0 + 200.004, 6)))
    m2 = nid
    nid += 1
    ways.append((wid, [grid[(2, 6)], m1, m2], {'highway': 'service'}))
    wid += 1

    ways.append((wid, [grid[(4, 4)], grid[(4, 4)]], {'highway': 'footway'}))
    wid += 1

    base = nodes[grid[(2, 2)] - 1]
    nodes.append((nid, round(base[1] - 100.0, 6), round(base[2] - 100.0, 6)))
    u1 = nid
    nid += 1
    ways.append((wid, [grid[(2, 2)], u1], {'name': '无名路'}))
    wid += 1

    return {'nodes': nodes, 'ways': ways}


def quality_report(osm):
    """数据质检：返回缺陷计数字典。"""
    # TODO(缺口1): 统计 dup_nodes（同坐标不同 id）、dangling（度数为 1 的结点）、
    #   short_ways（结点数 ≤ 2 的 way）、self_loops（含 a==a 相邻结点的 way）、
    #   untagged（缺 highway 标签的 way），连同 n_nodes / n_ways 一起返回
    return {'n_nodes': len(osm['nodes']), 'n_ways': len(osm['ways']),
            'dup_nodes': 0, 'dangling': 0, 'short_ways': 0,
            'self_loops': 0, 'untagged': 0}


def build_graph(osm):
    """由 ways 构造有向 CSR 图（单行道只加一个方向，平行边取最小权）。

    返回 {'ids', 'indptr', 'indices', 'weights'}。
    """
    # TODO(缺口2): 结点 id 压成紧凑下标（sorted 唯一 id），逐 way 逐线段：
    #   单行 tags['oneway']=='yes' 只加 u->v，否则双向；平行边取最小权；
    #   最后组装 CSR（indptr 长度 n+1、indices int32、weights float64）
    ids = sorted({n[0] for n in osm['nodes']})
    indptr = np.zeros(len(ids) + 1, dtype=np.int32)
    return {'ids': ids, 'indptr': indptr,
            'indices': np.zeros(0, dtype=np.int32),
            'weights': np.zeros(0, dtype=np.float64)}


def block_count(osm):
    """街区（有界面）数：E − V + C。"""
    # TODO(缺口3): 只取带 highway 标签的 way，把线段按无序对去重成集合，
    #   用并查集求连通分量 C，返回 E - V + C
    return 0


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab15 OSM 式数据处理 ==')
    osm = make_osm_like(7)
    rep = quality_report(osm)
    for k in sorted(rep):
        print('  %-12s %s' % (k, rep[k]))
    g = build_graph(osm)
    print('图：结点 %d，有向边 %d，总长 %.1f m' % (
        len(g['ids']), len(g['indices']),
        float(np.sum(g['weights'])) if len(g['weights']) else 0.0))
    print('街区数 %d' % block_count(osm))


if __name__ == '__main__':
    demo()
