# -*- coding: utf-8 -*-
"""lab09 k-d 树与 R 树（对暴力解）—— 学生版骨架。

运行： python lab09.py
自测： python check.py
说明： 标有 TODO 的缺口必须由你补齐；此外骨架中还埋有若干净默错误，
       只有自测全部通过才算完成。
"""

import heapq
import math

import numpy as np


def _rect_bounds(rect):
    """把 (xmin, ymin, xmax, ymax) 转成剪枝用的 (x0, x1, y0, y1)。"""
    return (rect[0], rect[1], rect[2], rect[3])


class KDTree(object):
    """交替按 x/y 中位数二分的 k-d 树。"""

    def __init__(self, points):
        self.pts = [(float(p[0]), float(p[1])) for p in points]
        self.n = len(self.pts)
        self.arr = np.array(self.pts, dtype=float) if self.n else np.zeros((0, 2))
        self.root = None
        self.last_visited = 0

    def build(self):
        self.root = self._build(np.arange(self.n), 0)
        return self

    def _build(self, idx, depth):
        # TODO(缺口1): 交替选择 x/y 轴，按该轴中位数把 idx 一分为三
        #   （左子集 / 分裂点 / 右子集），递归建树，结点字典含
        #   {'i': 分裂点索引, 'axis': 轴, 'left': ..., 'right': ...}
        #   提示：np.argpartition(self.arr[idx, axis], k) 做 C 级划分
        return None

    def range_query(self, rect):
        x0, x1, y0, y1 = _rect_bounds(rect)
        out = []
        self.last_visited = 0
        pts = self.pts
        # TODO(缺口2): 从根递归查询，并在分裂平面上做剪枝
        #   命中判据 x0 <= x <= x1 and y0 <= y <= y1；
        #   只有查询矩形的下界 <= 分裂值才进左子树，上界 >= 分裂值才进右子树
        return out

    def knn(self, q, k):
        qx, qy = float(q[0]), float(q[1])
        heap = []
        pts = self.pts
        self.last_visited = 0

        def rec(node):
            if node is None:
                return
            self.last_visited += 1
            i = node['i']
            x, y = pts[i]
            d2 = (x - qx) ** 2 + (y - qy) ** 2
            if len(heap) < k:
                heapq.heappush(heap, (-d2, i))
            elif d2 < -heap[0][0]:
                heapq.heapreplace(heap, (-d2, i))
            axis = node['axis']
            v = x if axis == 0 else y
            qv = qx if axis == 0 else qy
            d = qv - v
            near = node['left'] if d <= 0 else node['right']
            far = node['right'] if d <= 0 else node['left']
            rec(near)
            if len(heap) < k or math.sqrt(d * d) < -heap[0][0]:
                rec(far)

        rec(self.root)
        return [i for _d, i in sorted(heap, key=lambda t: -t[0])]


class RTree(object):
    """静态 R 树：按 x 排序分组做批量装载（STR 的简化版）。"""

    def __init__(self, points):
        self.pts = [(float(p[0]), float(p[1])) for p in points]
        self.n = len(self.pts)
        self.cap = 16
        self.levels = []
        self.last_visited = 0

    def _mbr_of(self, ids):
        xs = [self.pts[i][0] for i in ids]
        ys = [self.pts[i][1] for i in ids]
        return (min(xs), min(ys), max(xs), max(ys))

    def _node_mbr(self, children):
        return children[0]['mbr']

    def bulk_load(self, points, cap=16):
        self.pts = [(float(p[0]), float(p[1])) for p in points]
        self.n = len(self.pts)
        self.cap = int(cap)
        # TODO(缺口3): 叶层按 x 排序后每 cap 个点分一组，逐层向上分组，
        #   每层结点字典含 {'ids': 叶层索引, 'mbr': 最小外接矩形, 'children': 子结点}
        #   提示：结点 MBR 用 _node_mbr(children) 合并
        self.levels = []
        return self

    def range_query(self, rect):
        if not self.levels:
            return []
        x0, x1, y0, y1 = _rect_bounds(rect)
        out = []
        self.last_visited = 0
        stack = list(self.levels[-1])
        while stack:
            node = stack.pop()
            self.last_visited += 1
            m = node['mbr']
            if m[2] < x0 or m[0] > x1 or m[3] < y0 or m[1] > y1:
                continue
            if node['children'] is None:
                for i in node['ids']:
                    x, y = self.pts[i]
                    if x0 <= x <= x1 and y0 <= y <= y1:
                        out.append(i)
            else:
                stack.extend(node['children'])
        return out


# ---------------------------------------------------------------------------
# 演示
# ---------------------------------------------------------------------------
def demo():
    print('== lab09 k-d 树与 R 树 ==')
    rng = np.random.default_rng(2026)
    pts = rng.random((20000, 2))
    kd = KDTree(pts).build()
    got = kd.range_query((0.2, 0.2, 0.4, 0.4))
    brute = [i for i, (x, y) in enumerate(pts.tolist())
             if 0.2 <= x <= 0.4 and 0.2 <= y <= 0.4]
    print('范围查询命中 %d（暴力 %d），访问结点 %d' % (len(got), len(brute), kd.last_visited))
    print('5 近邻索引 %s' % kd.knn((0.5, 0.5), 5))
    rt = RTree(pts).bulk_load(pts.tolist(), 16)
    got2 = rt.range_query((0.2, 0.2, 0.4, 0.4))
    print('R 树范围查询命中 %d（暴力 %d）' % (len(got2), len(brute)))


if __name__ == '__main__':
    demo()
