# 第9章 网络数据结构

**【开篇情境：导航为什么不会“飞下高架”】**

高架桥与地面道路交汇处，两条线在二维平面上完全相交。若只按“几何相交即连通”建图，规划出的路线会从高架直接“落”到地面——现实中不可能发生。要让导航正确，必须在建网时规定**连通性规则**：仅在端点相接处连通、按高程字段分层，或显式建立立交匝道。

这类“几何相交 ≠ 拓扑连通”的判断，是网络数据结构的核心。本章由图论基础（欧拉与七桥问题）出发，讲清图的定义与判定定理，比较邻接矩阵、邻接表与压缩稀疏行三种存储方式，最后落到 GIS 网络数据集的连通性规则、转弯约束与属性建模。

**【本章导读】**

前几章讨论的矢量、栅格与表面数据，关注“地物在哪里”以及“地表是什么形态”。现实中还有大量问题与**连接**和**流动**有关：导航软件如何找到最快路线，排水管网在暴雨时是否溢流，消防车多久能到达现场。解决这类问题，需要将地理空间抽象为**网络**，以图论为数学基础进行空间分析。本章从欧拉对七桥问题的解答出发，建立图的基本概念与判定定理，系统比较邻接矩阵、邻接表与压缩稀疏行三种存储结构，最后讨论 GIS 网络数据集的连通性规则与属性建模，为第十章的网络算法提供数据组织基础。

**【学习目标】**

学完本章后，应能够：
1. **掌握**图论的起源与哥尼斯堡七桥问题的数学抽象过程，能用握手定理与欧拉判定定理判断欧拉通路是否存在；
2. **掌握**图、有向图、无向图、网络、路径、连通图、强连通与生成树等基本概念；
3. **掌握**邻接矩阵、邻接表与压缩稀疏行（CSR）的定义、实现方式与复杂度差异；
4. **能根据**图的稠密程度与操作特点，选择适当的存储结构，并理解临界密度的推导；
5. **理解**完全图、稀疏图与稠密图的定量判别方法及典型应用场景；
6. **理解**邻接表的经典链式结点结构（表头数组 + 邻接链表）与 Python 实现的关系；
7. **理解** GIS 网络数据集的几何结构、连通性规则与网络属性，能辨别“几何相交”与“拓扑连通”；
8. **能用**程序完成欧拉通路判定、三种存储结构转换与网络约束过滤；
9. **能面向工程**从 GIS 路网要素表构建 CSR，完成完整性校验、封路与禁转过滤，并估算大规模路网的内存开销。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 网络是什么？ | 9.1、9.2 | 矢量几何 + 图拓扑；用欧拉判定定理看连通与遍历 |
| 图怎么存最省？ | 9.3 | 邻接矩阵 \(O(V^2)\)、邻接表 \(O(V+E)\)、CSR 最省且缓存友好 |
| 几何相交就连通吗？ | 9.4 | 不一定；靠连通性规则与高程、转弯要素来建模 |

## 9.1 概述

网络是由点、线及其二元关系构成的系统，用于描述资源或物质在空间上的运动。城市道路系统、地下管网、电力网等均可抽象为网络。

网络数据结构的主要用途包括：
- **路径选择**：公共交通线路选择、紧急救援最佳路径规划；
- **流量与负荷分析**：排水系统溢流估计、河流泛滥分析；
- **资源配置**：消防站分布、医疗机构选址与覆盖范围分析。

GIS 中的网络数据集通常由两部分构成：
1. **几何结构**：表示网络的地理分布位置，以矢量数据的点和线表达；
2. **拓扑结构**：表示网络元素之间的连接关系，通常以图（Graph）的形式表达。

即：网络数据集 = 矢量几何 + 图拓扑。网络分析的数学基础是图论。本章讨论图的表示、存储与 GIS 网络建模，具体的遍历、最小生成树与最短路径算法在第十章展开。需要提前建立的一个关键认识是：**几何上相交不等于拓扑上连通**——立交桥上下层道路在二维地图上交叉，在路网中却不能互通；这取决于 9.4 节将要讨论的连通性规则。

![图 9-1 七桥问题的图论抽象与邻接矩阵、邻接表对照](images/ch09_seven_bridges_storage.png)

## 9.2 图的基本概念

### 9.2.1 图的起源：哥尼斯堡七桥问题

1736 年，东普鲁士哥尼斯堡城（今俄罗斯加里宁格勒）的普雷格尔河上有两座岛，河两岸与岛屿之间共建了七座桥。城中流传一个难题：能否从某地出发，恰好经过每一座桥一次，最后回到出发地？

欧拉没有实地走桥，而是作了数学抽象：将河两岸与两座岛共四个区域抽象为四个顶点，七座桥抽象为七条边。他注意到，若一条路径不重复地经过所有边，则对途中任一顶点，每有一条边进入，就必须有一条边离开，因此该顶点的度数（相连边数）必须为偶数；只有起点与终点可以例外。而在七桥抽象图中，四个顶点的度数分别为 5、3、3、3，全部为奇数。欧拉据此断言：这样的路径不存在。

**握手定理与欧拉路径存在性的推导**：对任意无向图 \(G=(V,E)\)，每条边恰有两个端点，在为各顶点度数求和时每条边被计数两次，故

\[
\sum_{v\in V}\deg(v)=2|E|. \tag{9-1}
\]

式 (9-1) 称为握手定理，其直接推论是**奇度顶点个数必为偶数**（偶度项之和为偶，总和为偶，故奇度项之和为偶，项数为偶）。若存在经过每条边恰好一次的欧拉通路，除起点与终点外每顶点“进一次、出一次”，度数贡献为偶数；起点与终点至多多贡献 1，故奇度顶点至多 2 个；若要求回到起点（欧拉回路），则奇度顶点为 0 个。七桥图有 4 个奇度顶点，既不满足欧拉回路（需 0 个），也不满足欧拉通路（需 ≤2 个），故所问路径不存在。

**欧拉通路与回路的判定定理**：设 \(G\) 为非空连通无向图，则
- 奇度顶点为 0 个 \(\Longleftrightarrow\) 存在欧拉回路（可从任意顶点出发并回到该顶点）；
- 奇度顶点恰为 2 个 \(\Longleftrightarrow\) 存在欧拉通路，且必以这两个奇度顶点为起点和终点；
- 奇度顶点超过 2 个 \(\Longleftrightarrow\) 不存在欧拉通路。

上述条件的**充分性**可由 Hierholzer 算法构造性证明：从奇度顶点（或任意顶点）出发沿未用边行走，一旦无路可走便回溯，把回路逐段拼接，最终恰好用尽所有边（见程序 9-1）。对有向图，每条弧贡献一个出度与一个入度，故有向握手定理为

\[
\sum_{v\in V}\deg^{+}(v)=\sum_{v\in V}\deg^{-}(v)=|E|, \tag{9-2}
\]

其中 \(\deg^{+}(v)\)、\(\deg^{-}(v)\) 分别为顶点 \(v\) 的出度与入度。若所有非孤立顶点满足 \(\deg^{+}(v)=\deg^{-}(v)\)，则存在有向欧拉回路；若恰有一个顶点 \(\deg^{+}-\deg^{-}=1\)（起点）和一个顶点 \(\deg^{-}-\deg^{+}=1\)（终点），其余相等，则存在有向欧拉通路。欧拉的这一工作宣告了图论的诞生；在 GIS 中，欧拉判定可用于检查洒水车、垃圾清运和邮递线路能否一次不重复地走遍全部街段。

**Hierholzer 算法的推导**。朴素做法是在路径中反复试错，最坏情形指数级；Hierholzer 的思路是「先走大圈、再嵌入小圈」：从起点出发，每次取一条尚未使用的关联边前进，直到当前顶点再无未用边，此时将该顶点压入输出栈 `path` 并回溯到上一个仍有未用边的顶点继续；因为每个顶点入度与出度配对（或恰有两个奇度端点），回溯点必然存在，最后把 `path` 逆序即得欧拉通路。每条边仅被压栈、弹栈各一次，故时间复杂度 \(\Theta(|E|)\)，空间 \(\Theta(|V|+|E|)\)。

**程序 9-1 欧拉通路判定与 Hierholzer 算法（无向 / 有向）**

```python
# -*- coding: utf-8 -*-
"""程序 9-1 欧拉通路判定与 Hierholzer 算法（无向 / 有向）"""
from collections import defaultdict

def euler_undirected(edges):
    """无向图欧拉通路：返回顶点序列，不存在则返回 None"""
    adj = defaultdict(list)
    deg = defaultdict(int)
    for k, (u, v) in enumerate(edges):
        adj[u].append((v, k))
        adj[v].append((u, k))
        deg[u] += 1
        deg[v] += 1
    verts = [v for v, d in deg.items() if d > 0]
    odd = [v for v in verts if deg[v] % 2 == 1]
    if len(odd) not in (0, 2):
        return None
    start = odd[0] if odd else verts[0]
    used, stack, path = set(), [start], []
    while stack:
        u = stack[-1]
        while adj[u] and adj[u][-1][1] in used:
            adj[u].pop()
        if adj[u]:
            v, k = adj[u].pop()
            used.add(k)
            stack.append(v)
        else:
            path.append(stack.pop())
    return path[::-1] if len(used) == len(edges) else None

def euler_directed(edges):
    """有向图欧拉通路：返回顶点序列，不存在则返回 None"""
    adj = defaultdict(list)
    outdeg, indeg = defaultdict(int), defaultdict(int)
    for u, v in edges:
        adj[u].append(v)
        outdeg[u] += 1
        indeg[v] += 1
    verts = set(outdeg) | set(indeg)
    s0 = [v for v in verts if outdeg[v] - indeg[v] == 1]
    t0 = [v for v in verts if indeg[v] - outdeg[v] == 1]
    if len(s0) > 1 or len(t0) > 1 or bool(s0) != bool(t0):
        return None
    if any(abs(outdeg[v] - indeg[v]) > 1 for v in verts):
        return None
    start = s0[0] if s0 else next(iter(verts))
    stack, path = [start], []
    while stack:
        u = stack[-1]
        if adj[u]:
            stack.append(adj[u].pop())
        else:
            path.append(stack.pop())
    return path[::-1] if len(path) == len(edges) + 1 else None

if __name__ == '__main__':
    # 七桥图：北岸 N、南岸 S、岛 A、岛 B
    seven = [('N', 'A'), ('N', 'A'), ('S', 'A'), ('S', 'A'),
             ('N', 'B'), ('S', 'B'), ('A', 'B')]
    print('七桥图（度数 5,3,3,3）欧拉通路:', euler_undirected(seven))
    print('加建一座 N-B 桥:', ' -> '.join(euler_undirected(seven + [('N', 'B')])))
    de = [('A', 'B'), ('B', 'C'), ('C', 'A'), ('C', 'D'), ('D', 'C')]
    print('有向欧拉回路:', ' -> '.join(euler_directed(de)))
```

逐步骤讲解：
1. **度数统计与必要条件检查**（`euler_undirected`）：邻接表同时记录邻居与边编号 `k`，避免重边被误判为同一条；统计各点度数后检查奇度顶点数是否为 0 或 2，否则直接返回 `None`。
2. **栈回溯构造**（`euler_undirected`）：`stack` 保存当前行走轨迹；当栈顶顶点无未用边时，将其弹出并追加到 `path`，同时用 `used` 集合标记每条边只用一次。
3. **逆序输出与完备性验证**：若 `len(used)==len(edges)`，说明所有边恰用一次，`path[::-1]` 即欧拉通路；否则返回 `None`（对应图不连通的情形）。
4. **有向版**（`euler_directed`）：改用出度、入度差检查起终点，行走时只沿弧的 outward 方向压栈，完备性条件为 `len(path)==len(edges)+1`。
5. **七桥验证**：程序对七桥图返回 `None`；加建一座 \(N\)-\(B\) 桥后奇度顶点减为 \(S\)、\(A\) 两个，输出通路 `A → B → N → B → S → A → N → A → S`，恰好经过 8 条边各一次，与图 9-2 一致。

![图 9-2 欧拉通路存在性判定与 Hierholzer 栈回溯](images/ch09_euler_hierholzer.png)

### 9.2.2 图的定义与分类

图 \(G\) 由非空顶点集合 \(V = \{v_i\}\) 与边集合 \(E = \{e_i\}\) 组成，记作 \(G = (V, E)\)，其中 \(V=\{v_1,v_2,\dots,v_n\}\)，\(E=\{(v_i,v_j)\mid v_i,v_j\in V,\ i\ne j\}\)。

- **无向图**：顶点之间为无序对，称**边（Edge）**，表示双向通行，如 \(E = \{(v_1, v_2)\}\)。
- **有向图**：顶点之间为有序对，称**弧（Arc）**，表示单向通行，如 \(E = \{<v_1, v_2>\}\)，由 \(v_1\) 指向 \(v_2\)。有向顶点 \(v\) 的关联弧分为**出弧**与**入弧**，条数分别为出度 \(\deg^{+}(v)\) 与入度 \(\deg^{-}(v)\)。

**子图、路径与连通性**的形式化定义：
- **子图**：若 \(V'\subseteq V\) 且 \(E'\subseteq E\)，且 \(E'\) 中每条边的端点均在 \(V'\) 中，则 \(G'=(V',E')\) 是 \(G\) 的子图；若 \(V'=V\) 称为生成子图。
- **路径与回路**：顶点序列 \(v_0,v_1,\dots,v_k\) 满足 \((v_{t-1},v_t)\in E\)（有向图须为弧 \(v_{t-1}\to v_t\)）称为路径；顶点互不重复者称**简单路径**；\(v_0=v_k\) 者称**回路（环）**。
- **连通图与连通分量**：无向图中任意两顶点间存在路径则为连通图；非连通图可划分为若干极大连通子图，称连通分量。有向图若忽略弧方向后连通，称**弱连通**；若任意两顶点间互相可达（即互相存在有向路径），称**强连通**，其极大连通子图为**强连通分量**。城市道路网因单行线常为弱连通而非强连通，如图 9-3(b) 所示。

![图 9-3 有向图入度出度与连通分量](images/ch09_directed_connectivity.png)

**网络与路径**：
- **网络**：边或弧带有**权重**（距离、时间、费用等）的图；
- **路径长度**：无权图中为路径所经边数之和，带权图中为边权之和。

![图 9-4 无向图的顶点集合与边集合示意图](images/ch09_s010_image1_png.png)

![图 9-5 无权图中的路径与路径长度](images/ch09_s013_image2_png.png)

![图 9-6 带权网络中的路径长度](images/ch09_s014_image3_png.png)

### 9.2.3 完全图、稀疏图与稠密图

**简单图、自环与重边**：简单图指不含自环且不含重边的图。**自环（Loop）**是两个端点为同一顶点的边；**重边（Multiple Edge）**是连接同一对顶点的多条边。下面的讨论如无特别说明均针对简单图。

**完全图**：任意两个不同顶点之间都有一条边直接相连的无向图称为无向完全图，记作 \(K_n\)；若每对顶点之间都有两条方向相反的弧，则称为有向完全图。

- 无向完全图 \(K_n\)：任意两顶点间恰有一条无向边，故边数等于从 \(n\) 个顶点中取 2 个的组合数

\[
|E|=\binom{n}{2}=\frac{n(n-1)}{2}, \tag{9-3}
\]

每顶点与其余 \(n-1\) 个顶点相连，度为 \(n-1\)；代入式 (9-1) 可反验 \(\sum\deg=n(n-1)=2|E|\)。例如 \(K_3\) 有 3 条边、\(K_4\) 有 6 条边；
- 有向完全图：每对有序顶点 \((v_i,v_j)\ (i\ne j)\) 恰有一条弧，故弧数 \(|E|=n(n-1)\)。

![图 9-7 无向完全图 K3、K4](images/ch09_s025_image10_png.png)

![图 9-8 有向完全图示例](images/ch09_s025_image11_png.png)

**稀疏图与稠密图**：边数远少于完全图的图称为**稀疏图**，边数接近完全图的图称为**稠密图**。定量判别常用两种指标：

1. 经验判据：\(|E| \le |V|\log_2|V|\) 时通常视为稀疏图；
2. 图的密度（无向简单图）：

\[
D = \frac{|E|}{|V|(|V|-1)/2} \tag{9-4}
\]

\(D \ll 1\) 为稀疏图，\(D\) 接近 1 为稠密图。例如 10\,000 个顶点、20\,000 条边的路网，邻接矩阵需 \(10^8\) 个存储单元，而邻接表只需存储约 \(2\times 10^4\) 条边，差距极为显著。

![图 9-9 稀疏图判据与密度公式](images/ch09_s030_image12_png.png)

**存储量的定量比较**：设顶点数为 \(V=n\)、边数为 \(E\)，每个矩阵单元占 \(b\) 字节，邻接表每顶点一个头指针、每条边（无向图计两次）一个含邻接点、权值与指针的结点（设为 \(c\) 字节），则

\[
S_{\text{matrix}}=b\,n^2,\qquad S_{\text{list}}=b\,n+c\,(2E). \tag{9-5}
\]

令 \(S_{\text{list}}<S_{\text{matrix}}\)，解得 \(E<\dfrac{b(n^2-n)}{2c}\)。若 \(b\approx c\)，即密度 \(D<\tfrac12\) 时邻接表更省空间；考虑到链表指针与对象开销通常 \(c>b\)，实际临界密度更低。若按「邻接点、权值、指针各占 1 单元」计 \(c=3b\)，则 \(S_{\text{list}}=n+6E\)，临界为 \(E=(n^2-n)/6,\ D=1/3\)，程序 9-5 将用实验印证这一推导。对 \(n=10\,000,E=20\,000\) 的路网，密度仅 \(D\approx4\times10^{-4}\)，邻接矩阵需 \(10^8\) 个单元而邻接表只需约 \(4\times10^4\) 条边记录，差距达三个数量级。

**选择依据**：稠密图宜用邻接矩阵（空间利用率高、判边 \(O(1)\)，如完全图、Floyd-Warshall）；稀疏图宜用邻接表或压缩稀疏行（空间 \(O(V+E)\)，如道路网、BFS/DFS/Dijkstra/Prim）。完全图常用于测试算法在稠密情形下的最坏时间复杂度，也用于模拟高冗余全连接网络、循环赛等场景；程序 9-5 给出了任意指定顶点数与边数的图生成与存储量实测。

**连通图与生成树**：若图中任意两顶点间均存在路径，则称该图**连通**。连通图的**生成树**是包含全部顶点的一个无环连通子图，恰有 \(V-1\) 条边。**归纳证明**：从仅含 1 个顶点、0 条边的树出发；在已有 \(k\) 个顶点、\(k-1\) 条边的树上添加 1 个新顶点并恰用 1 条边相连，仍连通且无环，得到 \(k+1\) 个顶点、\(k\) 条边的树；由归纳法，任意含 \(V\) 个顶点的树恰有 \(V-1\) 条边。在带权连通图中，边权之和最小的生成树称为**最小生成树（Minimum Spanning Tree, MST）**。

## 9.3 图的存储结构

图的信息包括顶点信息与边的关系。本节依次介绍邻接矩阵、邻接表与压缩稀疏行三种常用结构，并用同一个五顶点无向路网对照它们的编码方式。

### 9.3.1 邻接矩阵

邻接矩阵以一维数组存储顶点，以二维数组存储边的关系，直观体现任意两顶点之间是否连通。

设图 \(G\) 有 \(n\) 个顶点，邻接矩阵 \(A\) 为 \(n \times n\) 方阵。

**无权图**：
\[
A[i][j] = \begin{cases} 1, & (v_i, v_j) \in E(G) \\ 0, & (v_i, v_j) \notin E(G) \end{cases}
\]

**带权图（网络）**：
\[
A[i][j] = \begin{cases} w_{i,j}, & (v_i, v_j) \in E(G) \\ \infty, & (v_i, v_j) \notin E(G),\ i \ne j \\ 0, & i = j \end{cases}
\]

对角线取 0，表示顶点到自身的距离为零；非对角的不连通位置取 \(\infty\)，表示该方向不可达，在最短路径计算中自然被排除。本书统一约定：无向图的邻接矩阵是对称矩阵（\(A[i][j]=A[j][i]\)）；有向图则不一定对称，\(A[i][j]\) 表示弧 \(v_i\to v_j\)；无权边可取权 1，因对角线 0 专表示自身，**遍历邻居与计算度数时须排除 \(i=j\)**。

**程序 9-2 邻接矩阵图**

```python
# -*- coding: utf-8 -*-
"""程序 9-2 邻接矩阵图（支持顶点标签、增删边与结构转换）"""
from math import inf

class AdjacencyMatrixGraph:
    def __init__(self, vertices=(), is_directed=False, weighted=True):
        self.is_directed = is_directed
        self.weighted = weighted
        self.INF = inf
        self.index = {}
        self.labels = []
        self.matrix = []
        for v in vertices:
            self.add_vertex(v)

    def add_vertex(self, v):
        if v in self.index:
            return
        self.index[v] = len(self.labels)
        self.labels.append(v)
        n = len(self.labels)
        for row in self.matrix:
            row.append(self.INF)
        self.matrix.append([0.0 if k == len(self.labels) - 1 else self.INF
                            for k in range(n)])

    def add_edge(self, u, v, weight=1):
        self.add_vertex(u)
        self.add_vertex(v)
        i, j = self.index[u], self.index[v]
        self.matrix[i][j] = weight
        if not self.is_directed:
            self.matrix[j][i] = weight

    def remove_edge(self, u, v):
        i, j = self.index[u], self.index[v]
        self.matrix[i][j] = self.INF
        if not self.is_directed:
            self.matrix[j][i] = self.INF

    def has_edge(self, u, v):
        return self.matrix[self.index[u]][self.index[v]] != self.INF

    def neighbors(self, u):
        i = self.index[u]
        return [(self.labels[j], self.matrix[i][j]) for j in range(len(self.labels))
                if j != i and self.matrix[i][j] != self.INF]

    def degree(self, u):
        return len(self.neighbors(u))

    def to_adjacency_dict(self):
        return {u: dict(self.neighbors(u)) for u in self.labels}

if __name__ == '__main__':
    g = AdjacencyMatrixGraph(['A', 'B', 'C', 'D'])
    for u, v, w in [('A', 'B', 5), ('A', 'C', 2), ('C', 'B', 1), ('B', 'D', 3)]:
        g.add_edge(u, v, w)
    print('A 的邻居:', g.neighbors('A'))
    print('判边 A-B / B-A:', g.has_edge('A', 'B'), g.has_edge('B', 'A'))
    print('各顶点度:', {u: g.degree(u) for u in g.labels})
    g.remove_edge('A', 'B')
    print('删 A-B 后判边:', g.has_edge('A', 'B'), '| 邻接字典:', g.to_adjacency_dict())
```

逐步骤讲解：
1. **顶点索引映射**（`index` / `labels`）：用字典把任意可哈希顶点标签映射到矩阵下标；`add_vertex` 在扩充矩阵时给旧行追加一列并新增一行，初值均为 `INF`，新对角线置 0。
2. **增边与删边**（`add_edge` / `remove_edge`）：写 \(A[u][v]=w\)；无向图同步写 \(A[v][u]=w\)；删边则把对应位置恢复为 `INF`。
3. **判边与邻居**（`has_edge` / `neighbors`）：判边直接查 \(A[u][v]\ne\infty\)，耗时 \(O(1)\)；`neighbors` 扫描第 \(u\) 行并跳过对角线，返回 `(邻居, 权值)` 列表，耗时 \(O(V)\)。
4. **结构转换**（`to_adjacency_dict`）：把矩阵中非 `INF` 且非对角的单元导出为邻接字典，供与程序 9-3 对照。
5. **自验证**：对路网 A-B(5)、A-C(2)、C-B(1)、B-D(3)，输出 `deg(A)=2`、判边 `A-B=True`；删去 A-B 后邻接字典中 A 仅余 C，与定义一致。

**复杂度**：查询边 \(O(1)\)，遍历邻居 \(O(V)\)，增删顶点需矩阵扩容，空间 \(O(V^2)\)。

### 9.3.2 邻接表

邻接表只存储实际存在的边。对每个顶点 \(v_i\)，将所有与 \(v_i\) 直接相连的顶点组织为列表。

**经典链式存储结构**：教材中的邻接表是一种链式存储结构。对图中每个顶点 \(v_i\)，把所有邻接于 \(v_i\) 的顶点 \(v_j\) 链成一个单链表（顶点 \(v_i\) 的邻接表）；再把所有邻接表的表头放入一个一维数组，即构成图的邻接表。

边表结点通常包含两个域：邻接点域 `adjvex`（记录邻接顶点编号）与指针域 `next`（指向下一条邻接边）；若图为网（带权图），还需增加权值域 `weight`。顶点表结点则包含顶点数据与指向其第一条边表结点的头指针。

![图 9-10 邻接表结点结构：邻接点域与指针域](images/ch09_s031_image13_png.png)

![图 9-11 网图的边表结点结构（含权值域）](images/ch09_s031_image14_png.png)

![图 9-12 无向图对应的邻接表](images/ch09_s032_image15_png.png)

**Python 实现方式**：经典链式结构在 Python 中通常用“字典 + 列表”或“字典嵌套字典”表达同样的逻辑，前者对应邻接链表，后者把每个顶点的邻居表升级为哈希映射，使判边与删边降为平均 \(O(1)\)。

**算法步骤**：
1. 初始化邻接表；
2. 遍历每条边 \((u, v, w)\)；
3. 将 \((v, w)\) 加入 \(u\) 的邻接表；
4. 若为无向图，同时将 \((u, w)\) 加入 \(v\) 的邻接表。

**程序 9-3 邻接表图**

```python
# -*- coding: utf-8 -*-
"""程序 9-3 邻接表图（哈希映射实现 O(1) 判边与增删）"""
from collections import defaultdict
from math import inf

class AdjacencyListGraph:
    def __init__(self, is_directed=False, weighted=True):
        self.is_directed = is_directed
        self.weighted = weighted
        self.graph = defaultdict(dict)   # 顶点 -> {邻居: 权值}

    def add_vertex(self, u):
        _ = self.graph[u]

    def add_edge(self, u, v, weight=1):
        self.graph[u][v] = weight
        if not self.is_directed:
            self.graph[v][u] = weight

    def remove_edge(self, u, v):
        self.graph[u].pop(v, None)
        if not self.is_directed:
            self.graph[v].pop(u, None)

    def has_edge(self, u, v):
        return v in self.graph[u]

    def neighbors(self, u):
        return list(self.graph[u].items())

    def degree(self, u):
        return len(self.graph[u])

    def to_adjacency_matrix(self):
        verts = sorted(self.graph)
        idx = {v: i for i, v in enumerate(verts)}
        n = len(verts)
        mat = [[0.0 if i == j else inf for j in range(n)] for i in range(n)]
        for u in verts:
            for v, w in self.graph[u].items():
                mat[idx[u]][idx[v]] = w
        return verts, mat

if __name__ == '__main__':
    g = AdjacencyListGraph()
    for u, v, w in [('A', 'B', 5), ('A', 'C', 2), ('C', 'B', 1), ('B', 'D', 3)]:
        g.add_edge(u, v, w)
    print('A 的邻居:', g.neighbors('A'))
    print('判边 A-B / B-A:', g.has_edge('A', 'B'), g.has_edge('B', 'A'))
    print('各顶点度:', {u: g.degree(u) for u in sorted(g.graph)})
    g.remove_edge('A', 'B')
    verts, mat = g.to_adjacency_matrix()
    print('删 A-B 后邻接矩阵顶点序:', verts)
    for u in verts:
        print(' ', u, [('INF' if x == inf else x) for x in mat[verts.index(u)]])
```

逐步骤讲解：
1. **数据结构**（`defaultdict(dict)`）：外层键为顶点，内层字典为「邻居 → 权值」；既保留邻接表仅存实边的空间优势，又避免经典单链表判边需沿链扫描的 \(O(k)\) 代价。
2. **增边与删边**：`add_edge` 写两个方向的映射（有向图只写一侧）；`remove_edge` 用 `pop(v, None)` 安全删除。
3. **判边与度数**（`has_edge` / `degree`）：判边为平均 \(O(1)\)，度数直接取内层字典长度，遍历邻居为 \(O(k)\)，其中 \(k=\deg(u)\)。
4. **结构转换**（`to_adjacency_matrix`）：按顶点排序建立下标，将实边填入 \(n\times n\) 矩阵、非边填 `INF`、对角填 0；结果与程序 9-2 删边后的矩阵逐项一致。
5. **设计说明**：`is_directed` 与 `weighted` 放在构造函数中，因为它们是图的整体属性，而非单条边的属性，与邻接矩阵类的设计保持一致。

**复杂度**：判边平均 \(O(1)\)（哈希映射）或 \(O(k)\)（链表），遍历邻居 \(O(k)\)，空间 \(O(V+E)\)。若需频繁按边查询，优先采用哈希映射而非列表。

### 9.3.3 同一网络的三种表示对照

为便于对照，取五顶点无向路网 \(V=\{A,B,C,D,E\}\)，边与权值为 \(AB(5), AC(2), BC(1), CD(4), DE(3)\)。表 9-1 给出它在邻接矩阵、邻接表与压缩稀疏行（CSR）中的表示。

**表 9-1 同一路网的三种存储表示**

| 顶点 | 邻接矩阵行（列为 A,B,C,D,E） | 邻接表（邻居, 权值） |
| :---: | :--- | :--- |
| \(A\) | `0, 5, 2, INF, INF` | `(B,5), (C,2)` |
| \(B\) | `5, 0, 1, INF, INF` | `(A,5), (C,1)` |
| \(C\) | `2, 1, 0, 4, INF` | `(A,2), (B,1), (D,4)` |
| \(D\) | `INF, INF, 4, 0, 3` | `(C,4), (E,3)` |
| \(E\) | `INF, INF, INF, 3, 0` | `(D,3)` |

邻接矩阵需 \(5\times5=25\) 个单元；邻接表仅存 \(2|E|=10\) 条边记录；CSR 进一步把邻接表压入三个连续数组，见下节。

### 9.3.4 压缩稀疏行（CSR）

邻接表使用指针与字典对象，在 Python 等语言中每个对象都有额外内存开销。**压缩稀疏行（Compressed Sparse Row, CSR）**是科学计算与大规模图处理中的工业标准格式，用三个连续数组表达同一个稀疏邻接矩阵：

- `values`：按行优先存放所有非零（非 `INF`）边权，共 \(2E\) 项（无向图每条边存两个方向）；
- `col_idx`：与 `values` 等长，第 \(k\) 项给出 `values[k]` 所在列号；
- `row_ptr`：长度为 \(V+1\)，`row_ptr[i]` 是顶点 \(i\) 第一条弧在 `values`/`col_idx` 中的起始下标，故

\[
\deg(v_i)=\operatorname{row\_ptr}[i+1]-\operatorname{row\_ptr}[i],\qquad
\operatorname{row\_ptr}[V]=2E. \tag{9-6}
\]

若权值与列索引均占 \(b\) 字节、行指针占 \(b'\) 字节，则 \(S_{\text{CSR}}=b'\cdot(V+1)+2b\cdot(2E)\)；按「每数值/索引 1 单元」口径即为 \((V+1)+4E\) 单元。由于没有指针与字典开销、内存连续，CSR 的遍历邻居为 \(O(\deg(u))\)，判边可先按行定位再用二分查找 \(O(\log\deg(u))\)，构建为 \(O((V+E)\log E)\)（含排序；若边已按行有序则为 \(O(V+E)\)）。

**程序 9-4 CSR 压缩稀疏行的构建与查询**

```python
# -*- coding: utf-8 -*-
"""程序 9-4 CSR 压缩稀疏行的构建与查询"""
from bisect import bisect_left

class CSRGraph:
    def __init__(self, vertices, edges, is_directed=False):
        self.is_directed = is_directed
        self.index = {v: i for i, v in enumerate(vertices)}
        self.labels = list(vertices)
        arcs = []
        for u, v, w in edges:
            arcs.append((self.index[u], self.index[v], w))
            if not is_directed:
                arcs.append((self.index[v], self.index[u], w))
        arcs.sort(key=lambda t: (t[0], t[1]))       # 行内按列号有序，支持二分判边
        n = len(self.labels)
        deg = [0] * n
        for i, _, _ in arcs:
            deg[i] += 1
        self.row_ptr = [0]
        for d in deg:
            self.row_ptr.append(self.row_ptr[-1] + d)
        cursor = self.row_ptr[:-1]
        self.col_idx = [0] * len(arcs)
        self.values = [0] * len(arcs)
        for i, j, w in arcs:
            k = cursor[i]
            self.col_idx[k], self.values[k] = j, w
            cursor[i] += 1

    def degree(self, u):
        i = self.index[u]
        return self.row_ptr[i + 1] - self.row_ptr[i]

    def neighbors(self, u):
        i, a, b = self.index[u], self.row_ptr[self.index[u]], self.row_ptr[self.index[u] + 1]
        return [(self.labels[self.col_idx[k]], self.values[k]) for k in range(a, b)]

    def has_edge(self, u, v):
        i, j = self.index[u], self.index[v]
        a, b = self.row_ptr[i], self.row_ptr[i + 1]
        k = bisect_left(self.col_idx, j, a, b)
        return k < b and self.col_idx[k] == j

if __name__ == '__main__':
    verts = ['A', 'B', 'C', 'D', 'E']
    edges = [('A', 'B', 5), ('A', 'C', 2), ('B', 'C', 1),
             ('C', 'D', 4), ('D', 'E', 3)]
    csr = CSRGraph(verts, edges)
    print('row_ptr :', csr.row_ptr)
    print('col_idx :', csr.col_idx)
    print('values  :', csr.values)
    print('A 的邻居:', csr.neighbors('A'), '| 度:', csr.degree('A'))
    print('判边 A-B / A-D / D-A:', csr.has_edge('A', 'B'), csr.has_edge('A', 'D'),
          csr.has_edge('D', 'A'))
    print('存储单元数 (V+1)+4E =', (len(verts) + 1) + 4 * len(csr.values) // 2)
```

逐步骤讲解：
1. **展开弧段**（`__init__`）：对每条无向边同时生成 \(u\to v\) 与 \(v\to u\) 两条弧，并转为整数下标；按 `(行号, 列号)` 排序，使同一行内列号有序，为二分判边创造条件。
2. **前缀和生成 `row_ptr`**：先统计每行弧数 `deg`，再逐项累加得 `row_ptr=[0,2,4,7,9,10]`；由式 (9-6) 立即读出 \(\deg(A)=2-0=2\)。
3. **单遍填充**（`cursor`）：以 `row_ptr[:-1]` 为写指针副本，顺序扫描排序后的弧，把列号与权值写入对应位置并推进行指针，整体线性完成。
4. **邻居与判边**（`neighbors` / `has_edge`）：取第 \(i\) 行的切片 `[row_ptr[i], row_ptr[i+1])` 即得全部邻居；判边在该切片上调用 `bisect_left`，无需扫描整行。
5. **对照验证**：程序输出 `col_idx=[1,2,0,2,0,1,3,2,4,3]`、`values=[5,2,5,1,2,1,4,4,3,3]`，与表 9-1 的邻接表逐项吻合；本例 CSR 需 \((5+1)+4\times5=26\) 个单元，比邻接表的 \(5+6\times5=35\) 个单元省 9 个，但与邻接矩阵的 25 个单元接近且略高——CSR 在极稀疏的大规模图上优势才充分显现，见 9.3.5 节的密度实验。

![图 9-13 邻接矩阵、邻接表与 CSR 三数组对照](images/ch09_csr_storage.png)

### 9.3.5 存储结构的定量选择与实测

综合式 (9-5) 与式 (9-6)，按「邻接结点含邻接点、权值、指针 3 单元」的统一口径，三种结构的存储单元数与操作复杂度列于表 9-2。

**表 9-2 三种存储结构的复杂度与临界密度**

| 结构 | 存储单元（无向图） | 判边 \((u,v)\) | 遍历邻居 | 优势区间 |
| :--- | :--- | :---: | :---: | :--- |
| 邻接矩阵 | \(V^2\) | \(O(1)\) | \(O(V)\) | \(D\gtrsim 1/2\) 的稠密图 |
| 邻接表（哈希映射） | \(V+6E\) | 平均 \(O(1)\) | \(O(\deg u)\) | 需频繁增删边的稀疏图 |
| CSR | \((V+1)+4E\) | \(O(\log\deg u)\) | \(O(\deg u)\) | 静态大规模稀疏图 |

由 \(V^2=V+6E\) 得矩阵与邻接表的临界密度 \(D=1/3\)；由 \(V^2=(V+1)+4E\) 得矩阵与 CSR 的临界密度 \(D\approx1/2\)。也就是说，密度低于 \(1/3\) 时链表式与 CSR 均优于矩阵，且 CSR 始终比邻接表省约三分之一的单元；密度超过 \(1/2\) 后矩阵反而最省。

**程序 9-5 三种存储结构的空间单元数与密度对比实验**

```python
# -*- coding: utf-8 -*-
"""程序 9-5 三种存储结构的空间单元数与密度对比实验"""
import random

def build_and_count(n, m, seed=0):
    """生成 n 顶点、m 条无向边的随机稀疏图，统计三种结构的存储单元数"""
    random.seed(seed)
    edges = set()
    while len(edges) < m:
        u, v = random.sample(range(n), 2)
        edges.add((min(u, v), max(u, v)))
    matrix_units = n * n                       # n×n 权值单元
    list_units = n + 6 * len(edges)            # n 个表头 + 2E 个三域结点
    csr_units = (n + 1) + 4 * len(edges)       # n+1 行指针 + 2E 列索引 + 2E 权值
    density = 2 * len(edges) / (n * (n - 1))
    return density, matrix_units, list_units, csr_units

if __name__ == '__main__':
    n = 200
    print('n=%d：密度 D | 邻接矩阵 n² | 邻接表 n+6E | CSR (n+1)+4E | 最省结构' % n)
    for m in [200, 1000, 5000, 6633, 10000, 15000, 19900]:
        d, sm, sl, sc = build_and_count(n, m)
        best = '邻接矩阵' if sm <= min(sl, sc) else ('邻接表' if sl <= sc else 'CSR')
        print('  %.4f | %7d | %7d | %7d | %s' % (d, sm, sl, sc, best))
    print('理论临界: 矩阵=邻接表时 E=(n²-n)/6, D=1/3；矩阵=CSR 时 E≈(n²-n-1)/4, D≈1/2')
```

逐步骤讲解：
1. **随机图生成**（`build_and_count`）：固定顶点数 \(n=200\)，用 `random.sample` 无放回抽取两条不同顶点构成无向边，以集合去重得到指定的边数 \(m\)。
2. **统一口径计数**：矩阵为 \(n^2\)；邻接表为 \(n\) 个表头加 \(2E\) 个三域边表结点即 \(n+6E\)；CSR 为 \(n+1\) 个行指针加 \(2E\) 个列索引与 \(2E\) 个权值即 \((n+1)+4E\)。
3. **密度扫描**：程序从 \(m=200\) 扫至完全图 \(m=19900\)（\(D=1\)），输出各密度下的单元数与最省结构；在 \(D=0.3333\) 处矩阵 40000 与邻接表 39998 几乎相等，与理论临界 \(1/3\) 吻合；在 \(D=0.5025\) 处矩阵 40000 反超 CSR 40201，与临界 \(1/2\) 吻合。
4. **工程结论**：真实城市路网 \(E\approx 2V\)，密度 \(D=O(1/V)\ll1/3\)，故工业界普遍采用邻接表（动态编辑）或 CSR（只读批量计算）；第十章的遍历与最短路算法默认以邻接表为载体，大规模并行计算则可转 CSR。

### 9.3.6 CSR 工程实践：从路网要素到批量计算

9.3.4 节给出了 CSR 的数学定义与最小实现。但在 GIS 生产环境中，工程师拿到的不是抽象的顶点集与边集，而是带稳定编号的结点要素表、带单行线与限速字段的路段要素表、立交桥的 Z 高程与连通性组，以及动辄数十万至数千万条弧的规模。本节按「构建—校验—计算—维护」四个环节，把 CSR 落到可交付的工程实现上。

#### 9.3.6.1 从 GIS 路网要素到 CSR：五步构建流水线

将一份道路要素表打包成 CSR，核心是完成**两次映射**与**一次压实**：外部稳定 ID 到连续整数下标的映射、路段到有向弧的展开，以及按起点行压实进三个连续数组。图 9-14 给出完整流水线。

![图 9-14 从 GIS 路网要素到 CSR 的工程构建流水线](images/ch09_csr_pipeline.png)

**第一步：拓扑化与稳定 ID 映射。** 按 9.4.2 节的连通性规则完成交点打断与结点合并后，为每个图顶点分配连续整数下标 \(0,1,\dots,V-1\)，并保留与业务数据库主键的双向映射：

\[
\operatorname{node\_index}(id_i)=i\in\{0,1,\dots,V-1\},\qquad
S_{\mathrm{CSR}}^{\mathrm{byte}}=b_p(V+1)+(b_c+b_v+b_e)\,m,\quad m=2E_{\mathrm{bi}}+E_{\mathrm{one}}. \tag{9-7}
\]

其中 \(b_p,b_c,b_v,b_e\) 分别为 `row_ptr`、`col_idx`、`values`、属性指针的字宽（字节），\(m\) 为有向弧总数，\(E_{\mathrm{bi}}\) 与 \(E_{\mathrm{one}}\) 分别为双向路段与单行路段数。工程要点有三条：其一，稳定 ID（如 `J01`、OSM 的 `node/123456`、64 位整数）**不直接写入**三数组，否则索引列字宽翻倍且失去随机访问能力，应另存 `node_ids` 数组供结果回写；其二，下标连续是 `row_ptr[i]` 能直接定位第 \(i\) 行的前提，切忌用原始 ID 做下标造成大量空行；其三，下标一旦分配须随版本固化，增量更新时只允许追加，不能重排，否则历史路径结果无法复现。

**第二步：方向展开与阻抗计算。** 双向路段生成 \(u\to v\) 与 \(v\to u\) 两条弧，单行路段只生成一条；转向限制是路口三元关系，不进 CSR 三数组（见 9.3.6.2 节）。若以路段长度 \(L_e\)（米）与限速 \(v_e\)（千米/时）推算自由流通行时间，则弧权为

\[
t_e=\frac{L_e}{v_e/3.6}=\frac{3.6\,L_e}{v_e}. \tag{9-8}
\]

真实系统往往还要叠加实时路况、坡度、车型限行等，因此**CSR 的 `values` 只存一个主阻抗标量**，其余丰富属性按路段或按弧存成独立列式数组，并通过 `arc_road[k]` 记录「第 \(k\) 条弧属于第几条路段」的指针。这一「拓扑三数组 + 属性并行列」的设计，使得更换优化目标（最短距离 / 最快时间 / 最低油耗）时只需替换 `values` 或换一列，无需重建拓扑。

**第三步：行分桶与行内排序。** 把每条弧按起点下标投入第 \(i\) 个桶，再对每个桶内元素按目标列号 `col_idx` 排序。道路网中单个路口的平均出度 \(\bar d=m/V\) 通常只有 2～4，最大出度也很少超过 10，因此行内排序近乎常数时间，整体构建为 \(O(V+m)\)；相比对 \(m\) 条弧做全局 \(O(m\log m)\) 排序，既快又省临时内存。行内有序还带来两个直接收益：判边可在行切片上二分查找，重复弧与自环可在构建时顺带检出。

**第四步：压实与前缀和。** 逐行把桶内弧依次写入 `col_idx`、`values`、`arc_road`，每写完一行令 `row_ptr[i+1]` 等于当前累计弧数，天然形成单调非降的前缀和数组，且 `row_ptr[0]=0`、`row_ptr[V]=m`。

**第五步：完整性校验。** 每次构建后自动检查五项不变量：\(row\_ptr[0]=0\) 且 \(row\_ptr[V]=m\)；`row_ptr` 单调非降；所有 `col_idx` 满足 \(0\le c<V\)；各行内 `col_idx` 非降有序；`arc_road` 与路段表一一对齐且无越界。这五条检查成本仅 \(O(V+m)\)，却能在上线前拦住绝大多数索引错位事故。

**程序 9-6 从 GIS 路网要素线性构建 CSR（稳定 ID 映射、属性列与完整性校验）**

```python
# -*- coding: utf-8 -*-
"""程序 9-6 从 GIS 路网要素线性构建 CSR（稳定 ID 映射、属性列与完整性校验）"""

class RoadNetworkCSR:
    """把道路要素表打包为压缩稀疏行；拓扑三数组与边属性列按弧下标一一对齐"""

    def __init__(self, node_ids, road_rows):
        # node_ids : 稳定结点 ID，如 ['J01', ...]（来自结点要素表）
        # road_rows: [(road_id, from_id, to_id, length_m, speed_kmh, oneway), ...]
        self.node_ids = list(node_ids)
        self.n = len(self.node_ids)
        self.node_index = {jid: i for i, jid in enumerate(self.node_ids)}
        self.road_ids = [r[0] for r in road_rows]

        buckets = [[] for _ in range(self.n)]
        for e_no, (rid, u, v, length_m, speed_kmh, oneway) in enumerate(road_rows):
            i, j = self.node_index[u], self.node_index[v]
            t = length_m / (speed_kmh / 3.6)       # 通行时间（秒）
            buckets[i].append((j, t, e_no))        # 出弧归入起点行桶
            if not oneway:                         # 单行线只生成一条有向弧
                buckets[j].append((i, t, e_no))

        self.row_ptr = [0] * (self.n + 1)
        self.col_idx, self.values, self.arc_road = [], [], []
        for i in range(self.n):
            row = buckets[i]
            row.sort(key=lambda item: item[0])     # 行内按列号有序，支持二分判边
            for j, t, e_no in row:
                self.col_idx.append(j)
                self.values.append(t)
                self.arc_road.append(e_no)         # 弧 -> 路段属性行的指针
            self.row_ptr[i + 1] = len(self.col_idx)
        self.m = len(self.col_idx)

    def out_arcs(self, node_id):
        """返回某结点的全部出弧：(列号, 弧下标, 通行时间, 路段号)"""
        i = self.node_index[node_id]
        return [(self.col_idx[k], k, self.values[k],
                 self.road_ids[self.arc_road[k]])
                for k in range(self.row_ptr[i], self.row_ptr[i + 1])]

    def in_degree(self, node_id):
        """入度需扫描 col_idx 或在建网时另存反向 CSC；此处用于对照"""
        j = self.node_index[node_id]
        return sum(1 for c in self.col_idx if c == j)

    def validate(self):
        """校验 CSR 五项不变量，返回问题列表（空表示通过）"""
        errs = []
        rp, ci, ar = self.row_ptr, self.col_idx, self.arc_road
        if rp[0] != 0 or rp[self.n] != self.m:
            errs.append('row_ptr 端点与弧数不符')
        if any(rp[i + 1] < rp[i] for i in range(self.n)):
            errs.append('row_ptr 非单调非降')
        if any(not (0 <= c < self.n) for c in ci):
            errs.append('col_idx 越界')
        for i in range(self.n):
            seg = ci[rp[i]:rp[i + 1]]
            if any(seg[k] > seg[k + 1] for k in range(len(seg) - 1)):
                errs.append('第 %d 行 col_idx 未有序' % i)
        if len(ar) != self.m or any(not (0 <= e < len(self.road_ids)) for e in ar):
            errs.append('arc_road 与路段表未对齐')
        return errs

    def memory_bytes(self, idx_bytes=4, val_bytes=4):
        """int32 下标 + float32 权值口径的三数组与属性列内存占用"""
        return ((self.n + 1) * idx_bytes +          # row_ptr
                self.m * idx_bytes +                # col_idx
                self.m * val_bytes +                # values（通行时间）
                self.m * idx_bytes)                 # arc_road（弧 -> 路段下标）

if __name__ == '__main__':
    NODES = ['J01', 'J02', 'J03', 'J04', 'J05', 'J06']
    ROADS = [
        ('R1', 'J01', 'J02', 300, 30, False),
        ('R2', 'J01', 'J03', 600, 45, False),
        ('R3', 'J02', 'J03', 200, 20, True),     # 单行 J02 -> J03
        ('R4', 'J03', 'J04', 400, 36, False),
        ('R5', 'J02', 'J05', 600, 40, False),
        ('R6', 'J05', 'J04', 250, 25, True),     # 单行 J05 -> J04
        ('R7', 'J04', 'J06', 420, 35, False),
        ('R8', 'J03', 'J05', 400, 32, False),
    ]
    g = RoadNetworkCSR(NODES, ROADS)
    print('稳定 ID -> 下标:', g.node_index)
    print('row_ptr :', g.row_ptr)
    print('col_idx :', g.col_idx)
    print('values  :', [round(v, 1) for v in g.values])
    print('arc_road:', [g.road_ids[e] for e in g.arc_road])
    print('路段数 E =', len(ROADS), '| 有向弧数 m =', g.m)
    print('J02 出弧:', [(g.node_ids[j], round(t, 1), rid)
                       for j, _, t, rid in g.out_arcs('J02')])
    print('完整性校验:', '通过' if not g.validate() else g.validate())
    print('CSR 紧凑内存:', g.memory_bytes(), 'B；Python 邻接表约:',
          120 * g.n + 96 * g.m, 'B（含对象头与字典开销的粗略估计）')
```

逐步骤讲解：
1. **稳定 ID 映射**（`self.node_index`）：输入结点 ID 列表 `['J01', ..., 'J06']`，建立 `{'J01': 0, ...}`；三数组只存整数下标，外部 ID 留在 `node_ids` 中，输出路径时再反查。
2. **方向与属性展开**（`buckets`）：8 条路段中 `R3`、`R6` 为单行各生成 1 条弧，其余 6 条双向各生成 2 条弧，共 \(m=2\times6+2=14\) 条；每条弧按通行时间记入起点行桶，并携带所属路段编号 `e_no`。例如 `R1` 长 300 m、限速 30 km/h，得 \(t=300/(30/3.6)=36.0\) 秒。
3. **行内排序与压实**：对每个桶按目标列号排序后依次写入三数组并推进 `row_ptr`，得到 `row_ptr=[0,2,5,8,10,13,14]`；由式 (9-6) 可读出 \(J03\) 的出度为 `row_ptr[3]-row_ptr[2]=3`。
4. **弧—路段对齐**（`arc_road`）：`col_idx[5]=3`（\(J03\to J04\)）对应 `arc_road[5]=3`，即 `road_ids[3]='R4'`。这样封路、限速变更都能按路段号精确作用到所有相关弧上。
5. **校验与内存对照**（`validate` / `memory_bytes`）：五项不变量全部通过；本例四数组按 int32/float32 计仅 196 B，而同规模 Python 邻接表连同对象头与字典开销约 2 KB，差距已超过一个数量级。

#### 9.3.6.2 在 CSR 上直接运行 GIS 网络算法

CSR 的价值不止于省内存，更在于**算法的内层循环不需要解引用对象**：给定顶点 \(i\)，其全部出弧就是 `col_idx` 与 `values` 上连续的切片 `[row_ptr[i], row_ptr[i+1])`，一次遍历只触及两块顺序内存，CPU 缓存行命中率高，也便于用 NumPy / C++ / GPU 做向量化或并行化。

- **正向遍历与判边**：`for k in range(row_ptr[i], row_ptr[i+1])` 是 Dijkstra、A*、BFS、连通分量与页面排序的统一骨架；判边 `has_edge(u,v)` 在有序切片上二分，耗时 \(O(\log\deg u)\)。
- **反向视图（CSC）**：把弧按目标列重新分桶即得反向 CSR（Compressed Sparse Column），用于统计入度、逆向可达性与 OD 反查。构造仍只需一趟行扫描、\(O(V+m)\) 时间，无需额外保存正向弧的源结点数组。
- **封路与施工绕行**：按住路段号集合 `blocked` 过滤弧即可，因为 `arc_road[k]` 把弧直接关联到路段；路段一旦被屏蔽，其双向弧同时失效。
- **禁转约束为何必须升为「弧状态」**：这是工程中最容易出错的一点。若仍以「结点」为 Dijkstra 状态，到达同一路口时只保留一个最小距离，就会丢失「我是从哪条路进来的」这一决定能否左转的信息。正确做法是把状态扩展为 \((u,\mathrm{in})\)，其中 \(\mathrm{in}\) 为到达 \(u\) 的入路段；从该状态松弛出弧 `out` 时，先检查禁转三元组 \((\mathrm{in},u,\mathrm{out})\)，再更新距离：

\[
d(v,\mathrm{out})=\min_{(u,\mathrm{in})}\Big\{d(u,\mathrm{in})+t_{\mathrm{out}}\Big\},\qquad
(\mathrm{in},u,\mathrm{out})\notin\mathcal{T},\ \mathrm{out}\notin\mathcal{R}_{\mathrm{block}}. \tag{9-9}
\]

式 (9-9) 与式 (9-7) 是同一约束在最短路递推中的体现；由于通行时间非负，扩展状态图上的 Dijkstra 仍然正确，状态数最多为 \(V+m\)（每个入路段对应一个弧状态），复杂度为 \(O((V+m)\log(V+m))\)。图 9-15 对照展示了正向/反向索引与禁转绕行的结果。

![图 9-15 CSR 正向/反向遍历与弧状态转向过滤](images/ch09_csr_queries.png)

**程序 9-7 CSR 上的弧状态 Dijkstra、反向 CSC 与封路/禁转过滤**

```python
# -*- coding: utf-8 -*-
"""程序 9-7 CSR 上的弧状态 Dijkstra、反向 CSC 与封路/禁转过滤"""
import heapq

NODES = ['J01', 'J02', 'J03', 'J04', 'J05', 'J06']
ROADS = [
    ('R1', 'J01', 'J02', 300, 30, False),
    ('R2', 'J01', 'J03', 600, 45, False),
    ('R3', 'J02', 'J03', 200, 20, True),
    ('R4', 'J03', 'J04', 400, 36, False),
    ('R5', 'J02', 'J05', 600, 40, False),
    ('R6', 'J05', 'J04', 250, 25, True),
    ('R7', 'J04', 'J06', 420, 35, False),
    ('R8', 'J03', 'J05', 400, 32, False),
]

def build_csr(node_ids, road_rows):
    """与程序 9-6 相同的分桶构建，返回供算法直接遍历的三数组与属性映射"""
    n = len(node_ids)
    idx = {v: i for i, v in enumerate(node_ids)}
    road_ids = [r[0] for r in road_rows]
    buckets = [[] for _ in range(n)]
    for e_no, (_, u, v, length_m, speed_kmh, oneway) in enumerate(road_rows):
        i, j = idx[u], idx[v]
        t = length_m / (speed_kmh / 3.6)
        buckets[i].append((j, t, e_no))
        if not oneway:
            buckets[j].append((i, t, e_no))
    row_ptr = [0] * (n + 1)
    col_idx, values, arc_road = [], [], []
    for i in range(n):
        buckets[i].sort(key=lambda r: r[0])
        for j, t, e_no in buckets[i]:
            col_idx.append(j)
            values.append(t)
            arc_road.append(e_no)
        row_ptr[i + 1] = len(col_idx)
    return row_ptr, col_idx, values, arc_road, idx, road_ids

def build_csc(row_ptr, col_idx, values, arc_road, n):
    """由正向 CSR 按行扫描构造反向 CSR（CSC），O(V + m)"""
    buckets = [[] for _ in range(n)]
    for i in range(n):
        for k in range(row_ptr[i], row_ptr[i + 1]):
            buckets[col_idx[k]].append((i, values[k], arc_road[k]))
    rp = [0] * (n + 1)
    ci, va, ar = [], [], []
    for j in range(n):
        buckets[j].sort(key=lambda r: r[0])
        for src, t, e_no in buckets[j]:
            ci.append(src)
            va.append(t)
            ar.append(e_no)
        rp[j + 1] = len(ci)
    return rp, ci, va, ar

def shortest_path(row_ptr, col_idx, values, arc_road, idx, road_ids,
                  src, dst, blocked=(), forbidden_turns=()):
    """弧状态 Dijkstra：状态为 (当前结点, 入路段)，可正确处理禁转约束"""
    blocked = set(blocked)
    forbidden = set(forbidden_turns)          # (入路段, 路口ID, 出路段)
    INF = float('inf')
    start = (idx[src], None)
    dist = {start: 0.0}
    prev = {}
    heap = [(0.0, idx[src], None)]
    while heap:
        d, i, in_road = heapq.heappop(heap)
        if d > dist.get((i, in_road), INF):
            continue
        u = NODES[i]
        if u == dst:
            roads, cur = [], (i, in_road)
            while cur in prev:
                p_i, p_in, rid = prev[cur]
                roads.append(rid)
                cur = (p_i, p_in)
            return d, list(reversed(roads))
        for k in range(row_ptr[i], row_ptr[i + 1]):
            out_road = road_ids[arc_road[k]]
            if out_road in blocked:
                continue
            if in_road is not None and (in_road, u, out_road) in forbidden:
                continue
            j = col_idx[k]
            state = (j, out_road)
            nd = d + values[k]
            if nd < dist.get(state, INF):
                dist[state] = nd
                prev[state] = (i, in_road, out_road)
                heapq.heappush(heap, (nd, j, out_road))
    return None, []

if __name__ == '__main__':
    rp, ci, va, ar, idx, rids = build_csr(NODES, ROADS)
    cases = [
        ('正常最短路', (), ()),
        ('封闭 R4 施工', ('R4',), ()),
        ('J03 禁止 R2 转 R4', (), (('R2', 'J03', 'R4'),)),
    ]
    for title, blocked, turns in cases:
        t, path = shortest_path(rp, ci, va, ar, idx, rids, 'J01', 'J06', blocked, turns)
        print('%s: %.1f s | 路段 %s' % (title, t, ' -> '.join(path)))
    crp, cci, cva, car = build_csc(rp, ci, va, ar, len(NODES))
    print('正向出度:', [rp[i + 1] - rp[i] for i in range(len(NODES))])
    print('反向入度:', [crp[i + 1] - crp[i] for i in range(len(NODES))])
```

逐步骤讲解：
1. **独立构建**（`build_csr`）：为使程序可单独运行，复用程序 9-6 的分桶构建；返回三数组、弧—路段映射 `arc_road`、稳定 ID 下标 `idx` 与路段名表 `road_ids`。
2. **反向 CSC**（`build_csc`）：按行区间 \(k\in[row\_ptr[i],row\_ptr[i+1])\) 扫描，把弧投入目标列 `col_idx[k]` 的桶中，得到正向出度 `[2,3,3,2,3,1]` 与反向入度 `[2,2,4,3,2,1]`；两者总和均为 14，符合有向握手定理式 (9-2)。
3. **弧状态初始化**（`shortest_path`）：起点状态为 `(idx['J01'], None)`，堆元素为 `(距离, 结点下标, 入路段)`；`prev` 以状态为键记录前驱，用于回溯完整路段序列。
4. **两类过滤**：若出弧所属 `out_road` 在 `blocked` 中则跳过（封路）；若 `in_road` 非空且三元组 `(in_road, u, out_road)` 在 `forbidden` 中则跳过（禁转）。注意禁转判断依赖 `in_road`，这正是普通结点状态无法胜任之处。
5. **三种工况对照**：正常时最优为 `R2→R4→R7`（131.2 s）；封闭 `R4` 施工后绕行 `R1→R5→R6→R7`（169.2 s）；仅在 \(J03\) 禁止 `R2→R4` 后，绕行 `R1→R3→R4→R7`（155.2 s）。三种结果互不相同，说明封路与禁转必须分别按路段掩码与转向表处理，不可混为一谈。

与科学计算生态的互操作也十分直接：CSR 三数组正是 `scipy.sparse` 的内部格式，可零拷贝接入稀疏线性代数与图算法库。

```python
import numpy as np
from scipy.sparse import csr_matrix

A = csr_matrix((np.asarray(g.values, dtype=np.float32),
                np.asarray(g.col_idx, dtype=np.int32),
                np.asarray(g.row_ptr, dtype=np.int32)), shape=(g.n, g.n))
deg = np.diff(A.indptr)          # 出度向量，等价于 row_ptr[i+1] - row_ptr[i]
```

#### 9.3.6.3 规模估算、缓存效应与选型边界

把 9.3.5 节的「单元数」口径换算为真实字节，才能真正指导内存预算。以一座中等城市 \(V=10^6\) 个路口、\(E=2.5\times10^6\) 条路段（以双向为主，\(m\approx5\times10^6\) 条有向弧）为例，采用 int32 下标与 float32 通行时间：

**表 9-3 百万级城市路网的 CSR 内存估算（\(V=10^6\)，\(m=5\times10^6\)）**

| 数组 / 结构 | 元素类型 | 长度 | 字节数 | 用途 |
| :--- | :--- | :--- | :--- | :--- |
| `row_ptr` | int32 | \(V+1\) | 4 000 004 B（3.81 MiB） | 每行起止偏移 |
| `col_idx` | int32 | \(m\) | 20 000 000 B（19.07 MiB） | 目标结点下标 |
| `values` | float32 | \(m\) | 20 000 000 B（19.07 MiB） | 主阻抗（如通行时间） |
| `arc_road` | int32 | \(m\) | 20 000 000 B（19.07 MiB） | 弧到路段属性行的指针 |
| **四数组合计** | — | — | **64 000 004 B（61.04 MiB）** | 拓扑 + 弧索引 |
| 路段属性列（长度 float32、限速 uint8、起终点 int32） | 混合 | \(E\) | 约 32 MB | 按路段存，不随弧数翻倍 |
| Python 字典式邻接表（对照） | 对象 | \(m\) | 约 740 MB | 每个弧含元组、数值与对象头 |
| 邻接矩阵 int32（对照） | int32 | \(V^2\) | 约 3.64 TiB | 完全不可行 |

这张表解释了三个工程事实。第一，路网密度 \(D=m/(V(V-1))\approx5\times10^{-6}\)，比 9.3.5 节的临界密度 \(1/3\) 小五个数量级，邻接矩阵从内存上直接出局；而 CSR 四数组加属性列控制在 100 MB 以内，单机内存即可容纳，甚至可整体装入 L3 缓存附近的工作集。第二，Python 中每个 `tuple`、`int`、`float` 与 `dict` 槽都带对象头和对齐填充，同样数据可膨胀十余倍，因此大规模图计算通常用 C++/Rust 实现核心、或用 NumPy 数组承载 CSR，Python 仅作胶水层。第三，缓存局部性带来额外收益：邻接表遍历一条弧要跳转到堆上任意地址的节点对象，而 CSR 的行切片是**两段顺序数组**，Dijkstra 逐条读 `col_idx[k]` 与 `values[k]` 时预取器可连续载入缓存行，实际吞吐常比同复杂度的链式结构快 2～5 倍。

选型边界也要讲清楚：CSR 并非处处替代邻接表。**需要频繁增删边**（如实时封路、临时交通管制写入）时，CSR 每次修改都要移动整行甚至重建，此时前台用邻接表或数据库事务表、后台周期性生成 CSR 快照更合适；而**地块邻接矩阵、OD 起讫点代价矩阵、小尺度路网的全源最短路（Floyd-Warshall）**规模小且偏稠密，仍应直接用稠密矩阵。

#### 9.3.6.4 动态更新与生产环境常见陷阱

现实路网每天都在变化：施工封路、单行调整、新建匝道。CSR 的只读优势与动态需求之间存在张力，工程中通常按表 9-4 选择更新策略。

**表 9-4 CSR 在 GIS 生产环境中的动态更新策略**

| 策略 | 做法 | 更新开销 | 查询开销 | 适用场景 |
| :--- | :--- | :---: | :---: | :--- |
| 全量重建 | 变更累积到批次后重新分桶压实 | \(O(V+m)\)，按批摊薄 | 最优（纯连续数组） | 每日路况快照、离线批量寻路 |
| 双缓冲快照 | 后台构建新 CSR，原子切换读指针 | 构建期间双倍内存 | 最优，读无锁 | 在线服务不中断的版本切换 |
| 墓碑位图 + 追加弧池 | 删边置位、新弧追加到尾部数组 | 单条 \(O(1)\) | 需额外判断位图与尾池 | 分钟级封路、临时管制 |
| 前台邻接表 + 后台 CSR | 写走可编辑表，读走只读快照 | 写入即时生效 | 读最优，存在秒级延迟 | 编辑与查询并发的调度系统 |

工程落地时还需避开表 9-5 所列的典型陷阱，其中「用普通结点状态套禁转」与「稳定 ID 直接当数组下标」最容易在上线后才发现。表中每个例子均给出可直接复核的具体数值或场景。

**表 9-5 CSR 工程常见陷阱、落地案例与对策**

| 陷阱 | 工程落地例子 | 后果 | 工程对策 |
| :--- | :--- | :--- | :--- |
| 稳定 ID 未连续重编号 | 某市导入 OSM 结点后直接用 64 位 OSM 号（最大 \(1.2\times10^{11}\)）作 `row_ptr` 下标，实际路口仅 85 万 | 按 int64 开行指针需约 960 GB；即使改用字典仍有海量空行，遍历空转 | 独立维护 `node_ids` ↔ `node_index` 连续映射并固化版本 |
| 单行线被双向展开 | 程序 9-6 中 `R3: J02→J03`（36 s）误加反向弧，使 `J03→J02` 由不可达变成 36 s 可达 | 导航引导逆行；弧总数由 14 变 15，`arc_road` 中出现与 `oneway=True` 相矛盾的反向弧，对照单行清单即可检出 | 按方向标志只生成一条弧，用有向握手定理核数 |
| 立交桥平面合并结点 | 高架 \(z=8\) 与地面 \(z=0\) 在 \((2,2)\) 投影相交，忽略高程合并为一个顶点 | 程序 9-8 的连通分量由 2 错并为 1，产生 0 秒跨层左转，绕行 1.2 km 的路线被误缩短 | 按 Z 高程或连通性组建键，见 9.4.2 节 |
| 行内未排序却二分判边 | 省去桶内排序，`J03` 出弧 `col_idx` 按文件序写成 `[3,0,4]`（应为 `[0,3,4]`） | 实测 `bisect_left` 查 0 与 3 均返回「无边」，`J03→J01`、`J03→J04` 被漏判 | 构建时保证行内非降有序，并用 `validate()` 校验 |
| 平行弧 / 自环未处理 | 同一对路口间又有主线 `R4`(400 m) 与匝道 `R9`(260 m)；环岛掉头产生 `J03→J03` 自环 | 判边只留单条弧会丢失更短的 260 m 匝道；自环未过滤会造成无意义绕圈 | 平行弧并存，判边返回弧下标列表取最小权；自环按业务过滤 |
| int32 弧下标溢出 | 全国分幅合并后 \(m=2.6\times10^9\)，仍用 int32 存 `row_ptr` 与 `col_idx` | `row_ptr[V]` 回绕为 \(-1\,694\,967\,296\)，行切片越界或空转，大下标结点变负数 | 弧数超 20 亿时 `row_ptr` 升 int64，或按省/市分块建网 |
| 用普通结点状态套禁转 | 程序 9-7 中 `J03` 禁转 `R2→R4`，而到 `J03` 有 `R2`(48 s) 与 `R1→R3`(72 s) 两路 | 结点状态只留 48 s 一条记录并放行 `R4`，错报 131.2 s；弧状态正确绕行 155.2 s | 升为弧状态 \((u,\mathrm{in})\)，按式 (9-9) 递推 |
| 只换 `values` 不换单位 | 夜间批处理把 `values` 从通行时间（36.0 s）换为路段长度（300.0 m），却沿用「最快」标签 | 优化目标静默变为「最短」，结果按秒换算后到达时间预报与计费全错 | 属性列带单位与量纲标签，切换 `values` 时校验与算法期望一致 |

从表 9-5 可见一个分工：前六类与第八类属于**数据构建与元数据问题**，可在建网阶段由 `validate()` 五项不变量、弧数 \(m=2E_{\mathrm{bi}}+E_{\mathrm{one}}\) 与单行清单核对、单位标签检查拦下；第七类属于**算法状态定义问题**，只能在寻路阶段通过弧状态扩展解决。因此生产系统应同时保留「构建期强校验」与「查询期约束感知」两道防线。

综上，CSR 对 GIS 工程师的意义可以概括为：**以连续数组换取内存密度、缓存局部性与批量计算吞吐，以稳定 ID 映射和弧—属性并行列保住业务语义，以弧状态扩展与动态更新策略守住转向约束和现势性**。它既是第 10 章最短路、最近设施查询等算法在大规模路网上的落地载体，也是网络数据集从「可编辑要素」走向「可计算图」的关键一步。

**案例 9-1 用 OpenStreetMap 与 pgRouting 建一张可路由的图**

典型流程是：从 Geofabrik 下载 `*.osm.pbf` → 用 `osm2pgrouting` 导入 PostGIS（生成 `ways` 边表与 `ways_vertices_pgr` 顶点表）→ 调用 `pgr_dijkstra` 求最短路。导入时的几个参数直接决定图的性质：是否在交叉点打断道路、如何处理分层（高架与地面）、以及把 `oneway`、`maxspeed` 读成哪一类边权。

对照 9.3 节：`ways` 表相当于邻接表的边表，`ways_vertices_pgr` 是顶点表；pgRouting 内部再转成 CSR 式连续数组以便批量计算——这正是“数据模型”与“计算模型”分离的实例。

## 9.4 GIS 网络数据集与连通性建模

前几节把网络抽象为纯粹的图 \(G=(V,E)\)。在 GIS 中，顶点与边还对应具体的地理要素，并附带方向与通行约束；若直接把几何线当作图的边，会产生严重错误。本节讨论从矢量几何构建可用网络数据集的关键环节。

### 9.4.1 从矢量几何到网络数据集

一个可分析的 GIS 网络数据集（Network Dataset）由三类要素与两层规则共同构成：
- **几何结构**：**结点（Junction）**对应交叉口、端点、设施点；**边（Edge）**对应路段、管线段；**转弯（Turn）**对应路口处由一条边转入另一条边的转向关系；
- **连通性规则**：决定哪些几何线在哪些位置真正相连，形成 9.2.2 节所说的图拓扑；
- **网络属性**：附着于边或转弯上的阻抗、限制与等级，决定哪些路径可通行及其通行代价。

图 9-16 左侧给出最常见的误判场景：一条 \(z=0\) 的地面道路与一条 \(z=8\) 的高架道路在二维投影上相交于同一点，若仅按平面坐标合并结点，就会错误地允许车辆在立交桥上转弯；右侧给出网络数据集的组成框架。

![图 9-16 GIS 网络数据集：几何、连通性与属性](images/ch09_network_dataset.png)

**几何邻接与拓扑连通的辨析**：两条线在平面上相交只是几何事实；只有在交点处被**打断**生成结点、且该结点按连通性规则被**合并**为同一个图顶点时，才构成拓扑连通。道路数字化中常见的悬挂弧段、过冲（overshoot）与欠冲（undershoot）都会破坏正确连通：过冲会在交叉口附近生成多余结点，欠冲则使本应相连的路段留下小缝隙，须在建网前通过结点匹配容差与拓扑质检修正（与第 2 章 2.3 节的悬挂弧段判定、欧拉公式检验一脉相承）。

### 9.4.2 网络连通性规则

连通性规则定义了两个网络要素在何处、以何种条件共享一个图顶点。表 9-6 列出 GIS 中常见的规则及其适用情形。

**表 9-6 常见网络连通性规则及其 GIS 含义**

| 规则 | 判定方式 | 典型场景与效果 |
| :--- | :--- | :--- |
| 端点连通（End Point） | 仅当两条线的端点重合时合并结点 | 宗地界址线、管线段；线段中间穿过不连通 |
| 任意点连通（Any Vertex） | 在交点或任意顶点处打断并合并 | 一般道路网；需先执行相交打断 |
| Z 高程连通 | 端点平面坐标与高程均相等才合并 | 立交桥、地铁与地面路上下分离 |
| 覆盖 / 跨越（Overpass） | 高层道路覆盖低层道路但不相连 | 高架与地面、地下通道 |
| 连通性组与等级 | 属于同一组且同等级的边才可互通 | 机动车道与非机动车道分离、禁止跨级通行 |

**建网时的结点匹配推导**：设容差为 \(\varepsilon>0\)，对所有候选端点 \(p,q\)，若欧氏距离 \(\|p-q\|\le\varepsilon\) 则归入同一等价类。由于等价关系满足传递性，可用程序 9-8 中的并查集（DSU）在近线性时间内完成合并；而把 \(p=(x,y,z)\) 与 \(q=(x,y,z')\) 判为不同结点的条件则是 \(|z-z'|>0\)（或大于高程容差）。这正是高架桥上下两层保持两个连通分量的数学表达：同一个二维交点 \((2,2)\) 对应 \((2,2,0)\) 与 \((2,2,8)\) 两个不同键。

### 9.4.3 网络属性与转弯约束

仅有连通的图还不足以回答「最快怎么走」，还需在网络上定义属性（表 9-7）。

**表 9-7 网络属性类型及其作用**

| 属性类型 | 英文 | 作用 | 示例 |
| :--- | :--- | :--- | :--- |
| 阻抗 | Cost | 边上可累加的通行代价，最短路优化目标 | 长度、通行时间、油耗、通行费 |
| 限制 | Restriction | 布尔约束，为真时禁止通行 | 单行线逆行、禁行路段、货车限行 |
| 等级 | Hierarchy | 道路重要级别，用于分级寻路与提速 | 高速/主干道/支路 |
| 转弯要素 | Turn Feature | 路口特定转向的阻抗或禁转 | 禁止左转、禁止掉头、转弯耗时 |

单行线由弧的有向性直接表达：若 A→B 单行，则只建弧 \(A\to B\) 而不建 \(B\to A\)。禁转则无法仅靠边的方向表达，需引入**转弯三元组**：车辆由边 \(u\to v\) 转入 \(v\to w\) 对应有序三元组 \((u,v,w)\)，若该三元组出现在 `NO_TURN` 集合中，则该转向被禁止。形式化地，有向网络中的一条可行路径 \(v_0\to v_1\to\cdots\to v_k\) 须同时满足

\[
(v_{t-1},v_t)\in E_{\text{allowed}},\qquad (v_{t-2},v_{t-1},v_t)\notin T_{\text{forbidden}}
\quad (t=1,\dots,k). \tag{9-10}
\]

**程序 9-8 GIS 网络连通性规则（Z 高程）与网络属性（单行、禁转）过滤**

```python
# -*- coding: utf-8 -*-
"""程序 9-8 GIS 网络连通性规则（Z 高程）与网络属性（单行、禁转）过滤"""
from collections import defaultdict

class DSU:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        if self.p[x] != x:
            self.p[x] = self.find(self.p[x])
        return self.p[x]

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb

def components(segments, use_z=True):
    """按端点键合并结点并统计连通分量数；use_z=False 表示忽略高程的二维匹配"""
    dsu = DSU()
    for (x1, y1, z1), (x2, y2, z2) in segments:
        a = (x1, y1, z1) if use_z else (x1, y1)
        b = (x2, y2, z2) if use_z else (x2, y2)
        dsu.union(a, b)
    return len({dsu.find(v) for v in dsu.p})

ARCS = [('A', 'B', 100), ('B', 'C', 120), ('C', 'D', 80),
        ('A', 'C', 150), ('B', 'D', 200)]
NO_TURN = {('B', 'C', 'D')}          # 转弯要素：禁止 B→C→D

def feasible_paths(arcs, no_turn, start, end):
    """枚举有向网络中满足弧方向与禁转约束的简单路径"""
    adj = defaultdict(list)
    for u, v, w in arcs:
        adj[u].append((v, w))
    out = []

    def dfs(u, path, total):
        if u == end:
            out.append((list(path), total))
            return
        for v, w in adj[u]:
            if v in path:
                continue
            if len(path) >= 2 and (path[-2], path[-1], v) in no_turn:
                continue
            dfs(v, path + [v], total + w)

    dfs(start, [start], 0)
    return sorted(out, key=lambda t: t[1])

if __name__ == '__main__':
    overpass = [((0, 2, 0), (2, 2, 0)), ((2, 2, 0), (4, 2, 0)),
                ((2, 0, 8), (2, 2, 8)), ((2, 2, 8), (2, 4, 8))]
    print('立交桥 Z 连通分量数:', components(overpass, use_z=True))
    print('忽略 Z 的二维连通分量数:', components(overpass, use_z=False))
    print('无线制时 A→D 可行路径:', feasible_paths(ARCS, set(), 'A', 'D'))
    print('含禁转 B→C→D 时:', feasible_paths(ARCS, NO_TURN, 'A', 'D'))
    restricted = [a for a in ARCS if (a[0], a[1]) != ('A', 'B')]
    print('封禁 A→B 后:', feasible_paths(restricted, NO_TURN, 'A', 'D'))
```

逐步骤讲解：
1. **并查集与连通分量**（`DSU` / `components`）：`use_z=True` 时以三维坐标作结点键，地面路两段共享 \((2,2,0)\)、高架两段共享 \((2,2,8)\)，得 2 个连通分量；`use_z=False` 时退化为二维键 \((2,2)\)，四个线段被错误合并为 1 个分量。这定量印证了 Z 高程连通规则的必要性。
2. **有向弧与简单路径枚举**（`feasible_paths`）：`ARCS` 中每条三元组为 `(起点, 终点, 阻抗)`，单行线只存一个方向；深度优先枚举不重复顶点的路径并累加阻抗。
3. **禁转过滤**：当路径已有两个以上顶点时，检查连续三元组 `(path[-2], path[-1], v)` 是否属于 `NO_TURN`；属于则跳过该转向，实现式 (9-10)。
4. **结果对照**：无约束时 A→D 有 `A-C-D (230)`、`A-B-C-D (300)`、`A-B-D (300)` 三条路径；设禁转 `(B,C,D)` 后 `A-B-C-D` 被剔除；若再把 A→B 设为限制禁行，仅余 `A-C-D`，且 A 与 D 仍连通——说明网络属性改变的是**可通行子图**，而非几何本身。
5. **与后续算法的衔接**：程序 9-8 只枚举可行路径，不做最优性选择；第十章的 Dijkstra、A* 等算法正是在这类可通行子图上按阻抗求最小代价路径。

### 9.4.4 网络数据集构建流程

综合以上讨论，一个 GIS 网络数据集的构建可按五步完成：

1. **几何准备**：统一坐标系与高程字段，检查线要素的几何合法性，按交点打断生成候选结点；
2. **拓扑质检**：在容差 \(\varepsilon\) 内匹配端点，检查悬挂弧段、过冲、欠冲与重复线，必要时用欧拉公式 \(V-E+F=2\) 作全局一致性辅助检验；
3. **设定连通性规则**：按要素类别指定端点/任意点/Z 高程连通、连通性组与等级，生成图顶点与弧；
4. **赋值网络属性**：为弧填写长度、时间等阻抗与单行等限制，为路口填写转弯要素；
5. **构建与验证**：生成网络拓扑并验证连通性，形成可供第十章遍历与最短路算法直接读取的邻接表或 CSR 结构。

## 常见误区与自检清单

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 认为几何相交即连通 | 立交、跨河桥需按连通性规则与高程分层建模 | 9.4.2 |
| 用邻接矩阵存全国路网 | 稀疏图下 \(O(V^2)\) 的内存无法承受 | 9.3.1 |
| 认为邻接表总是最好 | 频繁判边时 CSR 加二分或哈希更快，且内存连续、缓存友好 | 9.3.4 |
| 忽略单行道与转弯限制 | 它们改变有向性与边权，直接影响路径结果 | 9.4.3 |
| 认为图是静态的 | 封路、时段限行要求动态更新或时间扩展图 | 9.3.6.4 |

## 本章小结

本章把现实网络抽象为图 \(G=(V,E)\)，建立了从矢量几何到图拓扑、再到可通行网络的完整桥梁。欧拉对七桥问题的解答揭示了度数与路径存在性的内在联系：无向握手定理 \(\sum\deg(v)=2|E|\)（式 (9-1)）与有向握手定理 \(\sum\deg^{+}=\sum\deg^{-}=|E|\)（式 (9-2)）给出欧拉通路与回路的判定条件，Hierholzer 算法可在 \(\Theta(|E|)\) 时间内构造该通路。完全图边数由组合数 \(\binom n2\) 给出（式 (9-3)），图密度式 (9-4)、存储量式 (9-5) 与 CSR 空间式 (9-6) 与工程字节估算式 (9-7) 给出存储结构选择的定量依据，可行路径条件式 (9-10) 给出网络约束的形式化表达：稀疏路网选邻接表（动态编辑）或 CSR（大规模只读），稠密图选邻接矩阵（判边 \(O(1)\)），理论临界密度分别为 \(1/3\) 与约 \(1/2\)。面向工程，CSR 须经稳定 ID 映射、方向展开、行分桶压实与五项不变量校验，以「拓扑三数组 + 属性并行列」支撑正向遍历、反向 CSC、封路掩码与弧状态禁转递推（式 (9-9)），在百万结点级路网上把内存控制在百 MB 量级。最后，GIS 网络数据集由几何结构、连通性规则与网络属性共同决定，**几何相交不等于拓扑连通**；单行线与转弯约束把原始图过滤为可通行子图，为第 10 章的最小生成树、遍历与最短路径算法提供了正确的数据组织基础。

## 关键术语与缩略语

**表 9-8 本章关键术语与缩略语（中英对照）**

| 中文术语 | 英文 | 释义 |
| :--- | :--- | :--- |
| 网络 | Network | 边或弧带权的图，描述连接与流动 |
| 图 / 顶点 / 边 | Graph / Vertex / Edge | \(G=(V,E)\)，无向二元关系 |
| 弧 | Arc | 有向图中有方向的边 |
| 度数 / 出度 / 入度 | Degree / Outdegree / Indegree | 与顶点关联的边数 / 出弧数 / 入弧数 |
| 握手定理 | Handshaking Lemma | \(\sum\deg(v)=2|E|\)；有向版出度与入度总和均为 \(|E|\) |
| 欧拉通路 / 回路 | Eulerian Trail / Circuit | 不重复地经过每条边的通路 / 闭合通路 |
| Hierholzer 算法 | Hierholzer's Algorithm | 栈回溯构造欧拉通路，\(\Theta(|E|)\) |
| 连通分量 / 强连通分量 | Connected / Strongly Connected Component | 极大（强）连通子图 |
| 完全图 | Complete Graph \(K_n\) | 任意两顶点间均有边相连 |
| 图密度 | Graph Density | 实际边数与完全图边数之比 |
| 连通图 | Connected Graph | 任意两顶点间存在路径 |
| 生成树 | Spanning Tree | 含全部顶点、无环连通的 \(V-1\) 条边子图 |
| 最小生成树 | Minimum Spanning Tree (MST) | 边权之和最小的生成树 |
| 邻接矩阵 | Adjacency Matrix | \(n\times n\) 的二维边关系数组 |
| 邻接表 | Adjacency List | 表头数组加各顶点的邻接链表 |
| 压缩稀疏行 | Compressed Sparse Row (CSR) | `values`/`col_idx`/`row_ptr` 三数组紧凑格式 |
| 并查集 | Disjoint Set Union (DSU) | 维护等价类，用于连通分量与结点合并 |
| 网络数据集 | Network Dataset | 几何结构 + 连通性规则 + 网络属性的可分析网络 |
| 连通性规则 | Connectivity Rule | 决定哪些要素在哪一点合并为图顶点 |
| 阻抗 / 限制 / 转弯要素 | Cost / Restriction / Turn Feature | 通行代价 / 禁止条件 / 路口转向约束 |

## 本章参考文献

[1] DE BERG M, CHEONG O, VAN KREVELD M, et al. Computational Geometry: Algorithms and Applications[M]. 3rd ed. Berlin: Springer, 2008.

[2] CORMEN T H, LEISERSON C E, RIVEST R L, et al. Introduction to Algorithms[M]. 4th ed. Cambridge, MA: MIT Press, 2022.

[3] 邬伦, 刘瑜, 张晶, 等. 地理信息系统——原理、方法和应用[M]. 北京: 科学出版社, 2001.

[4] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[5] HARARY F. Graph Theory[M]. Reading, MA: Addison-Wesley, 1969.

[6] TARJAN R E. Depth-first search and linear graph algorithms[J]. SIAM Journal on Computing, 1972, 1(2): 146-160.

[7] SHEKHAR S, CHAURASIA S. GIS data structures[M]//SHEKHAR S, VIJAY S, eds. Spatial Databases: With Application to GIS. San Francisco: Morgan Kaufmann, 2002: 31-66.

[8] GOODRICH M T, TAMASSIA R. Algorithm Design and Applications[M]. Hoboken: Wiley, 2014.

## 插图说明

图 9-1、图 9-2、图 9-3、图 9-13、图 9-14、图 9-15、图 9-16 为本书自绘；其余插图整理自原课程积累的教学素材，正式出版前须核实原始来源与版权授权，必要时重绘并标注图源。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【基础】用 Python 字典实现邻接表，存入以下路网数据并输出各顶点的邻居：A 到 B 距离 5，A 到 C 距离 2，C 到 B 距离 1。
2. 【基础】编写函数，将上述邻接表转换为邻接矩阵，不连通位置以 `INF` 填充，对角线以 0 填充。
3. 【进阶】判断下列无向图的欧拉通路存在性，并说明理由：(a) 5 个顶点的完全图 \(K_5\)；(b) 顶点度数依次为 2、4、4、6、4 的连通图；(c) 顶点度数依次为 3、3、2、2、2 的连通图。
4. 【进阶】一个有向图有 6 个顶点、10 条弧，各顶点出度依次为 2、2、1、2、2、1，能否存在有向欧拉回路？若不能，可能有哪些顶点的出入度不配对？
5. 【基础】简述 Z 高程连通规则与「忽略高程的二维端点匹配」在立交桥建模中的差别，并说明为什么几何相交不等于拓扑连通。
6. 【基础】比较邻接矩阵、邻接表与 CSR 在判边、遍历邻居、动态增删方面的差异，各举一个适用场景。
7. 【基础】若图的边数约为顶点数的 2 倍，应选邻接矩阵还是邻接表？若边数接近顶点数的平方，又该如何选？请结合式 (9-5) 与临界密度 \(D=1/3\) 说明。
8. 【基础】生成包含 6 个顶点的无向完全图与有向完全图，分别输出边数，并按 \(V^2\)、\(V+6E\)、\((V+1)+4E\) 计算三种结构所需存储单元。
9. 【进阶】对表 9-1 的五顶点路网，手工写出 `row_ptr`、`col_idx`、`values` 三个 CSR 数组，并说明如何仅用这三个数组求出顶点 \(C\) 的邻居与度数。
10. 【进阶】在程序 9-8 的路网中，若把禁转集合改为空集，同时把弧 `C→D` 设为限制禁行，列举 A 到 D 的全部可行路径并计算各自阻抗；此时 A 与 D 是否仍连通？
11. 【进阶】某城市路网有 \(V=10^5\) 个路口、\(2\times10^5\) 条双向路段与 \(5\times10^4\) 条单行路段。按式 (9-7) 用 int32 下标与 float32 权值估算 `row_ptr`、`col_idx`、`values`、`arc_road` 四数组的字节数，并说明为什么该规模下邻接矩阵不可行。
12. 【挑战】在程序 9-7 的路网中，若把禁转集合改为 \((\mathrm{R2}, J03, \mathrm{R8})\)，求 \(J01\) 到 \(J06\) 的最优路径与耗时；并解释为什么不能只以「当前结点」为状态来实现这一约束。

### 诊断题（找错）

1. 【进阶】某同学用 BFS “按跳数”计算 500 m 步行可达范围，代码在规则方格路网上测试通过，但换成真实路网后把“隔一条主干道的小区”也算进了可达范围。请完成：(a) 指出算法层面的根本原因；(b) 用下面的路网给出一个最小反例，算出错误结果与正确结果（A→B 直连 5000 m，A→C 100 m，C→B 100 m，阈值为 300 m）；(c) 说明修复时为什么必须改用优先队列，而不能只把 `dist[v] = dist[u] + 1` 改成 `+ w`；(d) 指出第二处隐患：`if v not in dist` 在带权情形下意味着什么。

```python
from collections import deque

def reachable_within(adj, src, max_hops):
    """adj[u] = [(v, 距离), ...]；按跳数展开，返回可达点集合"""
    seen = {src}
    q = deque([src])
    hops = {src: 0}
    while q:
        u = q.popleft()
        if hops[u] >= max_hops:
            continue
        for v, w in adj[u]:          # w 取到了，但下面没有用到
            if v not in seen:
                seen.add(v)
                hops[v] = hops[u] + 1
                q.append(v)
    return seen
```

> 提示：BFS 只在“每条边代价相同”时才等价于最短路；请对照 10.2 节 Dijkstra 的 `if d > dist[u]: continue` 与松弛写法，思考把 `du + w` 写进距离表后，为什么还必须允许同一顶点被多次入队。

### 开放设计题

1. 【挑战】◆ 某导航服务要支撑全国路网（约 \(10^{8}\) 条有向弧）的实时路径规划：单次查询 1 秒内返回、支持实时路况与禁行、每天约百万次路况更新。请给出方案并论证：(a) 图存储选邻接表、邻接矩阵还是 CSR，为什么 CSR 与“动态更新”存在冲突，如何折衷（双缓冲、分块重建或分层存储）；(b) 最短路算法选双向 Dijkstra、A\*、ALT 还是 CH，各自的预处理代价与查询代价如何随规模变化；(c) 实时路况（边权动态变化）与预处理（CH 的收缩顺序）如何共存；(d) 给出一个可验收的指标体系（查询时延分位数、预处理时长、更新滞后）与压测方法。

### 上机实验题

1. 【进阶】运行程序 9-7，把 `row_ptr`／`col_idx`／`values` 三个数组打印出来，手工用单行展开公式定位弧 R4 的所有出边，并与邻接表遍历结果逐项核对。
2. 【进阶】在程序 9-8 的路网中，增加一条新的禁转约束，重新求 \(J01\) 到 \(J06\) 的最优路径与耗时；统计禁用前后分别被访问的「结点—入弧」状态数，验证状态空间扩大对性能的影响。
3. 【挑战】把诊断题中的 `reachable_within` 改写为基于 Dijkstra 的等时圈计算，在 5 万条弧的合成路网上比较两种实现的结果差异与耗时；再把路网顶点数增至 50 万，观察 CSR 构建时间与查询时间的比例关系。
