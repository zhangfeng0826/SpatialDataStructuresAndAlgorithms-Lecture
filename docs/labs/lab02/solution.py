# -*- coding: utf-8 -*-
"""lab02 弧段—结点表与欧拉校验 —— 教师版完整实现。

教师备注（学生版 lab02.py 中埋设的 3 处陷阱）：

  陷阱 1（_node_key 直接用原始坐标做键，没有按 tol 量化）
      错因：网格哈希的格子边长由 tol 决定，键必须量化到格号 round(x/tol)
            才能把相距小于 tol 的两个端点落到同一格附近被检索到。用原始
            坐标做键等于每个点各占一格，0.3 m 的错位端点永远不合并，
            V 偏大、连通分量偏多。
      正确：return (int(round(x / tol)), int(round(y / tol)))。

  陷阱 2（_add_arc 直接把 (a, b) 放进集合，未做方向归一）
      错因：弧段表是无向的。共边的两个多边形对同一条边常常按相反方向
            数字化（一个顺时针、一个逆时针），(a,b) 与 (b,a) 会被当成两条
            弧，E 翻倍，欧拉校验随之失败。
      正确：先归一成 (min, max) 再入集合。

  陷阱 3（_count_faces 把每个环都当成一个面）
      错因：带洞面的内环是洞的边界，不是独立面。按环计数会让 F 多 1，
            V-E+F=1 被破坏。
      正确：按多边形个数计面（外环点数 ≥ 3 的多边形记 1 个面）。
"""

import math


def _node_key(p, tol):
    """把坐标量化成网格键（格号），供近重合点归并检索。"""
    return (int(round(p[0] / tol)), int(round(p[1] / tol)))


def _find_or_add(nodes, grid, p, tol):
    """在 tol 邻域内找已存在的结点，找不到则新建。返回结点索引。"""
    cx, cy = _node_key(p, tol)
    best = -1
    best_d2 = tol * tol
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for idx in grid.get((cx + dx, cy + dy), ()):
                q = nodes[idx]
                d2 = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2
                if d2 <= best_d2:
                    best_d2 = d2
                    best = idx
    if best >= 0:
        return best
    idx = len(nodes)
    nodes.append((float(p[0]), float(p[1])))
    grid.setdefault((cx, cy), []).append(idx)
    return idx


def _add_arc(arcs, a, b):
    """向弧段表加入一条无向弧（结点索引对），方向归一。"""
    if a == b:
        return
    if a > b:
        a, b = b, a
    arcs.add((a, b))


def _count_faces(rings):
    """面数 = 外环点数 ≥ 3 的多边形个数（内环是洞，不算独立面）。"""
    n_face = 0
    for poly in rings:
        if len(poly) > 0 and len(poly[0]) >= 3:
            n_face += 1
    return n_face


def build_topology(rings, tol=0.5):
    """由多边形环集合构建弧段—结点表。

    参数
        rings : list，每个元素是一个多边形，形如 [外环, 内环1, ...]；
                环为 [(x, y), ...]，首尾不重复（隐式闭合）。
                只含 2 个点的“环”视为一条悬挂弧。
        tol   : 结点合并容差（米），小于等于该距离的端点视为同一结点。

    返回 dict：nodes（结点坐标表）、arcs（无向结点对集合）、V、E、F
    """
    nodes = []
    grid = {}
    arcs = set()
    for poly in rings:
        for ring in poly:
            ids = [_find_or_add(nodes, grid, p, tol) for p in ring]
            m = len(ids)
            if m < 2:
                continue
            for k in range(m):
                _add_arc(arcs, ids[k], ids[(k + 1) % m])
    return {
        'nodes': nodes,
        'arcs': arcs,
        'V': len(nodes),
        'E': len(arcs),
        'F': _count_faces(rings),
    }


def euler(topo):
    """欧拉校验值 V - E + F（连通平面图应为 1）。"""
    return topo['V'] - topo['E'] + topo['F']


def _degrees(topo):
    deg = [0] * topo['V']
    for a, b in topo['arcs']:
        deg[a] += 1
        deg[b] += 1
    return deg


def hanging_nodes(topo):
    """返回度数为 1 的结点索引（升序），即悬挂结点。"""
    deg = _degrees(topo)
    return [i for i, d in enumerate(deg) if d == 1]


def components(topo):
    """返回连通分量个数（以弧段为边做广度优先遍历）。"""
    n = topo['V']
    adj = [[] for _ in range(n)]
    for a, b in topo['arcs']:
        adj[a].append(b)
        adj[b].append(a)
    seen = [False] * n
    cnt = 0
    for s in range(n):
        if seen[s]:
            continue
        cnt += 1
        seen[s] = True
        stack = [s]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
    return cnt


# ---------------------------------------------------------------------------
# 演示用的三组手工环
# ---------------------------------------------------------------------------
def demo_rings():
    """返回 [(名称, rings)]，rings 的元素是多边形，多边形是 [外环, 内环...]。"""
    rect = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]]]
    share = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]],
             [[(10.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0)]]]
    hole = [[[(0.0, 0.0), (30.0, 0.0), (30.0, 30.0), (0.0, 30.0)],
             [(10.0, 10.0), (20.0, 10.0), (20.0, 20.0), (10.0, 20.0)]]]
    return [('单环矩形', rect), ('两环共边', share), ('带洞面', hole)]


def demo():
    print('== lab02 弧段—结点表与欧拉校验 ==')
    for name, rings in demo_rings():
        topo = build_topology(rings, 0.5)
        print('%-8s V=%d E=%d F=%d  V-E+F=%d  悬挂=%d 连通分量=%d' % (
            name, topo['V'], topo['E'], topo['F'], euler(topo),
            len(hanging_nodes(topo)), components(topo)))
    # 容差演示：0.3 m 错位端点
    shifted = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]],
               [[(10.3, 0.0), (20.0, 0.0), (20.0, 10.0), (10.3, 10.0)]]]
    for tol in (0.01, 0.5, 5.0):
        t = build_topology(shifted, tol)
        print('tol=%-5g V=%d E=%d F=%d V-E+F=%d 连通分量=%d' % (
            tol, t['V'], t['E'], t['F'], euler(t), components(t)))


if __name__ == '__main__':
    demo()
