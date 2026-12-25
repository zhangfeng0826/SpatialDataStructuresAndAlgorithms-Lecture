# -*- coding: utf-8 -*-
"""lab09 k-d 树与 R 树（对暴力解）—— 教师版完整实现。

教师备注（学生版 lab09.py 中埋设的 3 处陷阱）：

  陷阱 1（_rect_bounds 把矩形解包顺序写错）
      错因：入参 rect 的顺序是 (xmin, ymin, xmax, ymax)，剪枝需要
            (x0, x1, y0, y1)。写成 (x0, y0, x1, y1) 后，代码里拿 y 去和
            x 的上下界比较，剪枝条件整体错位，范围查询会漏掉一整片结果。
      正确：return (r[0], r[2], r[1], r[3])。

  陷阱 2（_node_mbr 直接用第一个孩子的 MBR 当父结点 MBR）
      错因：父结点的 MBR 必须是所有孩子 MBR 的并（逐分量取 min/max）。
            只取第一个孩子时父 MBR 偏小，查询时“矩形与父 MBR 不相交”的剪枝
            会误杀，落在其它孩子里的结果全部丢失。
      正确：逐个孩子累计 min/max。

  陷阱 3（knn 的远子树剪枝用开方距离与平方距离比较）
      错因：堆里存的是平方距离 -d2，剪枝阈值必须也是平方距离。写成
            math.sqrt(d*d) < -heap[0][0] 相当于拿 |d| 与 d2 比，量纲不同，
            远子树会被错误剪掉或错误进入，k 近邻结果错乱。
      正确：if d * d < -heap[0][0]: 进入远子树。
"""

import heapq
import math

import numpy as np


def _rect_bounds(rect):
    """把 (xmin, ymin, xmax, ymax) 转成剪枝用的 (x0, x1, y0, y1)。"""
    return (rect[0], rect[2], rect[1], rect[3])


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
        if idx.size == 0:
            return None
        axis = depth % 2
        k = idx.size // 2
        order = np.argpartition(self.arr[idx, axis], k)
        idx = idx[order]
        node = {'i': int(idx[k]), 'axis': axis, 'left': None, 'right': None}
        node['left'] = self._build(idx[:k], depth + 1)
        node['right'] = self._build(idx[k + 1:], depth + 1)
        return node

    def range_query(self, rect):
        x0, x1, y0, y1 = _rect_bounds(rect)
        out = []
        self.last_visited = 0
        pts = self.pts

        def rec(node):
            if node is None:
                return
            self.last_visited += 1
            i = node['i']
            x, y = pts[i]
            if x0 <= x <= x1 and y0 <= y <= y1:
                out.append(i)
            axis = node['axis']
            v = x if axis == 0 else y
            lo, hi = (x0, x1) if axis == 0 else (y0, y1)
            if lo <= v:
                rec(node['left'])
            if v <= hi:
                rec(node['right'])

        rec(self.root)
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
            if len(heap) < k or d * d < -heap[0][0]:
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
        mbrs = [c['mbr'] for c in children]
        x0 = min(m[0] for m in mbrs)
        y0 = min(m[1] for m in mbrs)
        x1 = max(m[2] for m in mbrs)
        y1 = max(m[3] for m in mbrs)
        return (x0, y0, x1, y1)

    def bulk_load(self, points, cap=16):
        self.pts = [(float(p[0]), float(p[1])) for p in points]
        self.n = len(self.pts)
        self.cap = int(cap)
        if self.n == 0:
            self.levels = []
            return self
        order = sorted(range(self.n), key=lambda i: self.pts[i][0])
        level = []
        for s in range(0, self.n, self.cap):
            ids = order[s:s + self.cap]
            level.append({'ids': ids, 'mbr': self._mbr_of(ids), 'children': None})
        self.levels = [level]
        while len(level) > 1:
            nxt = []
            for s in range(0, len(level), self.cap):
                group = level[s:s + self.cap]
                nxt.append({'ids': None, 'mbr': self._node_mbr(group), 'children': group})
            level = nxt
            self.levels.append(level)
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
    nn = kd.knn((0.5, 0.5), 5)
    print('5 近邻索引 %s' % nn)
    rt = RTree(pts).bulk_load(pts.tolist(), 16)
    got2 = rt.range_query((0.2, 0.2, 0.4, 0.4))
    print('R 树范围查询命中 %d（暴力 %d）' % (len(got2), len(brute)))


if __name__ == '__main__':
    demo()
