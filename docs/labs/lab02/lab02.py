# -*- coding: utf-8 -*-
"""lab02 弧段—结点表与欧拉校验 —— 学生版骨架。

运行： python lab02.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import math


def _node_key(p, tol):
    """把坐标量化成网格键（格号），供近重合点归并检索。"""
    return (p[0], p[1])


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
    """向弧段表加入一条无向弧（结点索引对）。"""
    if a == b:
        return
    arcs.add((a, b))


def _count_faces(rings):
    """统计面数。"""
    n_face = 0
    for poly in rings:
        for ring in poly:
            if len(ring) >= 3:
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
        # TODO(缺口1): 逐环把环上点映射成结点索引，并把相邻点组成弧段入库
        #   提示： ids = [_find_or_add(nodes, grid, p, tol) for p in ring]，
        #          然后对 k 取 ids[k] 与 ids[(k+1) % len(ids)] 调 _add_arc
        pass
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
    # TODO(缺口2): 统计各结点度数，返回度数为 1 的结点索引（升序）
    return []


def components(topo):
    """返回连通分量个数（以弧段为边做广度优先遍历）。"""
    # TODO(缺口3): 用弧段表建立邻接关系，统计连通分量个数
    return 0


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
    shifted = [[[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]],
               [[(10.3, 0.0), (20.0, 0.0), (20.0, 10.0), (10.3, 10.0)]]]
    for tol in (0.01, 0.5, 5.0):
        t = build_topology(shifted, tol)
        print('tol=%-5g V=%d E=%d F=%d V-E+F=%d 连通分量=%d' % (
            tol, t['V'], t['E'], t['F'], euler(t), components(t)))


if __name__ == '__main__':
    demo()
