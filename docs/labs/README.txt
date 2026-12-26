《空间数据结构与算法》上机实验代码包
=====================================

目录结构（每个实验一个目录）
--------------------------
labs/labNN/
    labNN.py    学生版骨架：可直接运行（python labNN.py 打印演示），
                核心 5~10 行替换为 # TODO(缺口k) 并返回占位值；
                另外埋有 3 处“看起来正确”的故意错误，需要靠自测发现。
    solution.py 教师版完整实现：函数同名，开头 # 教师备注 列出 3 处陷阱的
                位置 / 错因 / 正确写法。

关于 solution.py 是否公布
------------------------
本代码包与讲义一起开源，solution.py **随仓库公开**，不另设“学生版去答案包”。
这样做是有意为之：AI 时代答案无法靠保密保护，实验成绩取决于课堂验收与口头
追问（为什么这样写、换组参数还能不能过、边界情形怎么处理），而不是能否拿到
参考实现。建议的使用方式是：先自己写完并用 check.py 验收，全部通过后再对照
solution.py 看写法差异；直接抄 solution.py 的学生在追问环节会明显暴露。
    check.py    自动验收脚本。

运行环境
--------
需要 Python 3.10 及以上，并安装 numpy、scipy、shapely（个别实验还要 matplotlib）。
建议先建虚拟环境再装依赖：

    python -m venv .venv
    .venv\Scripts\activate            # Windows PowerShell
    pip install numpy scipy shapely matplotlib

之后在每个实验目录下直接运行即可（无需设置 PYTHONHOME 等变量）：

    python check.py --solution        # 验收教师版
    python check.py                   # 验收学生版
    python labNN.py                   # 直接看演示输出

若本机同时装了多个 Python（如 QGIS 自带解释器、Anaconda），请用 venv 或
显式写出解释器全路径，避免装到 A 环境、跑到 B 环境。

版本：Python 3.12 / numpy 2.4 / scipy 1.17 / shapely 2.1（更低版本通常也可）。

验收方式
--------
    python check.py               # 验收学生版 labNN.py（存在缺口时必然有 FAIL，退出码 1）
    python check.py --solution    # 验收教师版 solution.py（应“验收通过”，退出码 0）
    python labNN.py               # 打印演示结果，不抛异常

check.py 逐项打印 [PASS]/[FAIL]、实测值与阈值，末行固定为
    “结果：N/M 通过 —— 验收通过 / 验收不通过”
全部通过退出码 0，否则 1。单次验收均 < 5 s。

数据与随机性
------------
所有测试数据由固定种子 np.random.default_rng(seed) 现场生成，不读写任何
外部数据文件，不联网，除 shapely / scipy 用于“对拍”外不依赖其它库。

实验清单
--------
lab01 内存布局与空间索引基数      lab02 拓扑构建与欧拉公式
lab03 球面距离与点线关系          lab04 DE-9IM 关系判定
lab05 缓冲区与 D-P 化简           lab06 RLE / 四叉树 / 块码压缩
lab07 栅格卷积与连通标记          lab08 矢量栅格互转与边界追踪
lab09 KD 树与 R 树                lab10 IDW / 双线性 / Delaunay
lab11 等值线与云模型统计          lab12 坡度坡向与汇流累积
lab13 CSR 建图与 BFS              lab14 Dijkstra / A* / 服务区
lab15 OSM 式数据质检与建图        lab16 等时圈面积与蒙特卡洛灵敏度
