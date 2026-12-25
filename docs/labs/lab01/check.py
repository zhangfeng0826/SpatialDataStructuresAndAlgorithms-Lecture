# -*- coding: utf-8 -*-
"""lab01 自动验收脚本。

用法：
    python check.py             # 验收学生版 lab01.py
    python check.py --solution  # 验收教师版 solution.py
"""

import argparse
import importlib.util
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = 'lab01'
TOL_BYTES = 0.15          # 估算与实测的相对偏差上限
TOL_RATIO = 0.40          # 耗时比与理论值的相对偏差上限


def load_module(name):
    path = os.path.join(HERE, name + '.py')
    spec = importlib.util.spec_from_file_location('labmod_' + name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def rel_dev(est, meas):
    return abs(float(est) - float(meas)) / max(abs(float(meas)), 1e-12)


# ---------------------------------------------------------------------------
# 验收项
# ---------------------------------------------------------------------------
def item_layout(m, layout, sizes):
    devs = []
    for n in sizes:
        devs.append(rel_dev(m.estimate_bytes(n, layout), m.measure_bytes(n, layout)))
    worst = max(devs)
    detail = '%s 布局 n=%s，最大相对偏差 %.2e ≤ %.2e' % (
        layout, '/'.join(str(s) for s in sizes), worst, TOL_BYTES)
    return worst <= TOL_BYTES, detail


def item_bench(m):
    r = float(m.bench_ratio(2000))
    theory = 2000.0 / np.log2(2000.0)
    dev = abs(r - theory) / theory
    detail = '实测耗时比 %.1f，理论 n/log2(n)=%.1f，相对偏差 %.3f ≤ %.2f' % (
        r, theory, dev, TOL_RATIO)
    return dev <= TOL_RATIO, detail


ITEMS = [
    ('soa 布局字节估算', lambda m: item_layout(m, 'soa', (1000, 10000))),
    ('aos 布局字节估算', lambda m: item_layout(m, 'aos', (1000, 10000))),
    ('list 布局字节估算', lambda m: item_layout(m, 'list', (1000, 10000))),
    ('csr 布局字节估算', lambda m: item_layout(m, 'csr', (1000, 10000))),
    ('bench_ratio(2000) 复杂度比', item_bench),
    ('n=1e5 规模四布局估算', lambda m: _item_big(m)),
]


def _item_big(m):
    worst = 0.0
    worst_layout = ''
    for layout in ('soa', 'aos', 'list', 'csr'):
        d = rel_dev(m.estimate_bytes(100000, layout), m.measure_bytes(100000, layout))
        if d > worst:
            worst, worst_layout = d, layout
    detail = 'n=1e5 四布局，最大相对偏差 %.2e（%s）≤ %.2e' % (worst, worst_layout, TOL_BYTES)
    return worst <= TOL_BYTES, detail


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
    except Exception as exc:                     # 导入失败也要给出完整报告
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
