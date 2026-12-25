# -*- coding: utf-8 -*-
"""lab04 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab04.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import os
import sys
import time

from shapely.geometry import LineString, Point, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab04'


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def to_shapely(g):
    kind, data = g[0], g[1]
    if kind == 'POINT':
        return Point(data)
    if kind == 'LINE':
        return LineString(data)
    if kind == 'POLY':
        return Polygon(data[0], data[1:])
    raise ValueError(kind)


SQ = ('POLY', [[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]])
SQ2 = ('POLY', [[(2.0, 2.0), (6.0, 2.0), (6.0, 6.0), (2.0, 6.0)]])
HOLE = ('POLY', [[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)],
                 [(4.0, 4.0), (6.0, 4.0), (6.0, 6.0), (4.0, 6.0)]])
RING = ('LINE', [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 1.0)])

# 8 组典型几何对（点/线/面各组合）+ 3 组变式
CASES = [
    ('点—点 相同', ('POINT', (2.0, 2.0)), ('POINT', (2.0, 2.0))),
    ('点—线 内部', ('POINT', (2.0, 0.0)), ('LINE', [(0.0, 0.0), (4.0, 0.0)])),
    ('点—面 边界', ('POINT', (0.0, 2.0)), SQ),
    ('点—面 内部', ('POINT', (2.0, 2.0)), SQ),
    ('线—线 交叉', ('LINE', [(0.0, 0.0), (4.0, 4.0)]), ('LINE', [(0.0, 4.0), (4.0, 0.0)])),
    ('线—面 穿越', ('LINE', [(0.0, 2.0), (4.0, 2.0)]), SQ),
    ('面—面 重叠', SQ, SQ2),
    ('面—面 相同', SQ, SQ),
    ('变式 闭合线—面 内含', RING, SQ),
    ('变式 线—线 共线重叠', ('LINE', [(0.0, 0.0), (4.0, 0.0)]), ('LINE', [(2.0, 0.0), (8.0, 0.0)])),
    ('变式 含洞面—面', HOLE, SQ),
]


def _make_item(name, a, b):
    def item(m):
        got = m.relate(a, b)
        got = ''.join(got)
        ref = to_shapely(a).relate(to_shapely(b))
        n_same = sum(1 for i in range(9) if i < len(got) and got[i] == ref[i])
        detail = '实测 %s，Shapely %s，逐格相符 %d/9（需 9/9）' % (got, ref, n_same)
        return got == ref, detail
    return (name, item)


ITEMS = [_make_item(*c) for c in CASES]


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
