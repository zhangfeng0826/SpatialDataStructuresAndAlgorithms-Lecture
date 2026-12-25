# -*- coding: utf-8 -*-
"""lab15 OSM 式数据处理：造数、质检与建图 —— 教师版完整实现。

教师备注（学生版 lab15.py 中埋设的 3 处陷阱）：

  陷阱 1（_segments 用 list(set(...)) 对线段去重）
      错因：质检要按“实际映射的边”统计度数。同一条街道若被重复映射
            两次，端点度数应算 2；去重后只剩 1，悬空端点会被误判、
            边形的拓扑也会变。正确的做法是不去重（平行边保留），
            只有统计“街区面数”时才按无序对去重。
      正确：直接 return segs。

  陷阱 2（_dup_key 用 round(x, 2) 作为重复结点判据）
      错因：经纬度/米制坐标保留 2 位小数等于把 1 cm 内的点视为同一点，
            相距几毫米的两个不同路口被错误合并，重复结点数虚高。
      正确：round(x, 6) 或直接用原始坐标元组。

  陷阱 3（_geom 用曼哈顿距离 |dx| + |dy|）
      错因：街道长度是欧氏距离。用曼哈顿距离后对角线方向的边长放大约
            1.41 倍，总长与最短路全部偏大。
      正确：math.hypot(dx, dy)。
"""

import math

import numpy as np


def _segments(osm):
    """所有 way 的线段（保留平行边，忽略自环）。"""
    segs = []
    for _wid, nodes, _tags in osm['ways']:
        for a, b in zip(nodes, nodes[1:]):
            if a != b:
                segs.append((a, b))
    return segs


def _dup_key(x, y):
    """重复结点判据。"""
    return (round(float(x), 6), round(float(y), 6))


def _geom(p, q):
    """两点距离（米）。"""
    return math.hypot(float(p[0]) - float(q[0]), float(p[1]) - float(q[1]))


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

    # 缺陷 1：悬空支路（尽头结点度数 1）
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

    # 缺陷 2：同一线段被映射两次（平行边，端点度数应算 2）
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

    # 缺陷 3：两个重复结点（同坐标、不同 id）
    for (j, i) in ((1, 1), (5, 8)):
        _idx, x, y = nodes[grid[(j, i)] - 1]
        nodes.append((nid, x, y))
        ways.append((wid, [grid[(j, i)], nid], {'highway': 'service'}))
        wid += 1
        nid += 1

    # 缺陷 4：近重合结点（相距 4 mm，不是重复）
    x0, y0 = nodes[grid[(2, 6)] - 1][1], nodes[grid[(2, 6)] - 1][2]
    nodes.append((nid, round(x0, 6), round(y0 + 200.0, 6)))
    m1 = nid
    nid += 1
    nodes.append((nid, round(x0, 6), round(y0 + 200.004, 6)))
    m2 = nid
    nid += 1
    ways.append((wid, [grid[(2, 6)], m1, m2], {'highway': 'service'}))
    wid += 1

    # 缺陷 5：自环 way
    ways.append((wid, [grid[(4, 4)], grid[(4, 4)]], {'highway': 'footway'}))
    wid += 1

    # 缺陷 6：缺 highway 标签的 way
    base = nodes[grid[(2, 2)] - 1]
    nodes.append((nid, round(base[1] - 100.0, 6), round(base[2] - 100.0, 6)))
    u1 = nid
    nid += 1
    ways.append((wid, [grid[(2, 2)], u1], {'name': '无名路'}))
    wid += 1

    return {'nodes': nodes, 'ways': ways}


def quality_report(osm):
    """数据质检：返回缺陷计数字典。"""
    nodes = osm['nodes']
    seen = {}
    dup = 0
    for nid, x, y in nodes:
        k = _dup_key(x, y)
        if k in seen:
            dup += 1
        else:
            seen[k] = nid
    segs = _segments(osm)
    deg = {}
    for a, b in segs:
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
    dangling = sum(1 for v in deg.values() if v == 1)
    short_ways = 0
    self_loops = 0
    untagged = 0
    for _wid, seq, tags in osm['ways']:
        if len(seq) <= 2:
            short_ways += 1
        if any(a == b for a, b in zip(seq, seq[1:])):
            self_loops += 1
        if 'highway' not in tags:
            untagged += 1
    return {'n_nodes': len(nodes), 'n_ways': len(osm['ways']),
            'dup_nodes': dup, 'dangling': dangling,
            'short_ways': short_ways, 'self_loops': self_loops,
            'untagged': untagged}


def build_graph(osm):
    """由 ways 构造有向 CSR 图（单行道只加一个方向，平行边取最小权）。

    返回 {'ids', 'indptr', 'indices', 'weights'}。
    """
    pos = {}
    for nid, x, y in osm['nodes']:
        pos[nid] = (float(x), float(y))
    best = {}
    for _wid, seq, tags in osm['ways']:
        oneway = str(tags.get('oneway', 'no')).lower() in ('yes', 'true', '1')
        for a, b in zip(seq, seq[1:]):
            if a == b:
                continue
            w = _geom(pos[a], pos[b])
            pairs = [(a, b)] if oneway else [(a, b), (b, a)]
            for u, v in pairs:
                if (u, v) not in best or w < best[(u, v)]:
                    best[(u, v)] = w
    ids = sorted({k for pair in best for k in pair})
    idx = {v: i for i, v in enumerate(ids)}
    rows = [[] for _ in ids]
    for (u, v), w in best.items():
        rows[idx[u]].append((idx[v], w))
    indptr = [0]
    indices = []
    weights = []
    for r in rows:
        r.sort()
        for v, w in r:
            indices.append(v)
            weights.append(w)
        indptr.append(len(indices))
    return {'ids': ids,
            'indptr': np.array(indptr, dtype=np.int32),
            'indices': np.array(indices, dtype=np.int32),
            'weights': np.array(weights, dtype=np.float64)}


def block_count(osm):
    """街区（有界面）数：E − V + C（仅含 highway 标签的 way、按无序对去重）。"""
    segs = set()
    for _wid, seq, tags in osm['ways']:
        if 'highway' not in tags:
            continue
        for a, b in zip(seq, seq[1:]):
            if a != b:
                segs.add((min(a, b), max(a, b)))
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    verts = set()
    for a, b in segs:
        verts.add(a)
        verts.add(b)
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    comps = len({find(v) for v in verts})
    return len(segs) - len(verts) + comps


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
        len(g['ids']), len(g['indices']), float(np.sum(g['weights']))))
    print('街区数 %d' % block_count(osm))


if __name__ == '__main__':
    demo()
