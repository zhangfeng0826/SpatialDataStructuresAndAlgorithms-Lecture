# 第10章 网络算法

**【开篇情境：8 分钟与 3 分钟的区别】**

急救调度要求“救护车 8 分钟内到达”。翻译成算法问题是：以每个站点为源，在路网上做一次**带时间权重的单源最短路**，取所有距离不超过 480 s 的边与结点，围成“等时圈”；再用“最近设施点”为每个需求点分配站点，就能回答“哪个小区目前覆盖不到”。

学区划分、消防站布局、外卖派单，问题形式不同，底座都是本章的几类算法：遍历（是否连通）、最小生成树（以最低成本连通全部）、最短路径（最快到达），以及建立在这一基础上的选址与流量模型。本章的证明（Dijkstra 的贪心正确性、最大流最小割定理）并非装饰——它们决定了算法在什么条件下会给出错误答案。

**【本章导读】**

第九章讨论了网络的图论基础与邻接矩阵、邻接表、压缩稀疏行（CSR）三种存储结构，以及 GIS 网络数据集的连通性与禁转规则。存储只是基础，业务价值在于计算：两点之间是否连通，如何以最低成本连通所有节点，从 A 到 B 怎么走最快。本章按“遍历—最小生成树—最短路径—GIS 网络分析专题”的顺序展开：先讨论 DFS 与 BFS、Prim 与 Kruskal、Dijkstra、A*、Bellman-Ford、SPFA 与 Floyd-Warshall，再以最短路径为底座，讨论服务区、最近设施点、P-中位与最大覆盖选址，以及最大流最小割等 GIS 业务算法。

**【学习目标】**

学完本章后，应能够：
1. **掌握** DFS 与 BFS 的算法步骤、数据结构依赖与适用场景，理解 `visited` 数组的必要性；
2. **掌握**最小生成树的割性质与环性质，能据此证明 Prim 与 Kruskal 算法的正确性；
3. **掌握** Dijkstra 算法的步骤与正确性证明，理解其非负权限制的必要性；
4. **掌握** A* 算法的优先级设计，理解启发函数的可采纳性与一致性条件；
5. **理解** Bellman-Ford 的动态规划思想与负权环检测方法，理解 SPFA 的队列优化原理；
6. **掌握** Floyd-Warshall 的状态转移方程与三重循环顺序，了解重复 Dijkstra 与 Johnson 算法；
7. **了解** DFS/BFS、最小生成树与最短路径在 GIS 中的典型应用及工程优化思路；
8. **能根据**图是否含负权边、单源还是全源、规模大小，选择适当算法；
9. **掌握**服务区边截断与超级源多源 Dijkstra 最近设施点的推导与实现；
10. **理解** P-中位与最大覆盖选址的目标函数、NP-难性、次模贪心近似界与 Teitz–Bart 局部搜索；
11. **理解**最大流最小割定理，能用 Edmonds–Karp 算法求最大流并恢复最小割瓶颈断面。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 能不能走到？ | 10.1 | DFS/BFS；`visited` 防止重复与死循环 |
| 怎样以最低成本连通全部？ | 10.2 | 割性质与环性质 → Prim / Kruskal |
| 怎样最快到达？ | 10.3 | Dijkstra（非负权）、A*（启发式）、Bellman-Ford（负权） |
| 覆盖与选址怎么做？ | 10.4.1、10.4.2 | 多源 Dijkstra 服务区；P-中位与最大覆盖（NP-难，用贪心近似） |
| 容量受限怎么算？ | 10.4.3 | 最大流最小割；Edmonds-Karp |

## 10.1 图的遍历算法

图的遍历指从某一顶点出发，对图中所有顶点访问一次且仅访问一次。它是连通性分析、路径搜索、聚类等的基础。与树不同，图存在环，必须维护 `visited` 数组（初值为 False），顶点一旦被访问即置为 True，否则会陷入死循环。

### 10.1.1 深度优先搜索（DFS）

**基本思想**：从起点出发，优先访问第一个邻接点，再访问该邻接点的第一个邻接点，直至无路可走，然后回溯到上一顶点，寻找未被访问的分支。DFS 依赖**栈**，递归实现即利用函数调用栈。

**算法步骤**：
1. 访问起始顶点 \(v\)，标记 `visited[v] = True`。
2. 查找 \(v\) 的第一个邻接点 \(w\)。
3. 若 \(w\) 存在且未被访问，以 \(w\) 为起点递归执行步骤 1–2。
4. 若 \(w\) 不存在或已被访问，回溯到 \(v\) 的下一个邻接点，继续步骤 3。
5. 若图中仍有未访问顶点，任选其一作为新起点，重复上述过程。

**程序 10-1 递归深度优先搜索**
```python
def dfs(graph, start_node, visited=None):
    if visited is None:
        visited = set()
    visited.add(start_node)
    print(f"访问: {start_node}")
    for neighbor in graph.get(start_node, []):
        if neighbor not in visited:
            dfs(graph, neighbor, visited)
    return visited
```

**工程要点**：递归 DFS 的深度受函数调用栈限制。对于百万级节点的路网，递归可能导致栈溢出，工程实现应改用显式栈：

**程序 10-2 显式栈深度优先搜索**
```python
def dfs_iterative(graph, start_node):
    visited = set()
    stack = [start_node]
    while stack:
        u = stack.pop()
        if u in visited:
            continue
        visited.add(u)
        print(f"访问: {u}")
        for v in graph.get(u, []):
            if v not in visited:
                stack.append(v)
    return visited
```

**遍历树**：遍历过程中由访问方向与实箭头边构成以起点为根的**深度优先搜索树**，虚箭头表示回溯方向，有助于理解递归与回溯过程。

![图 10-1 无向图的深度优先搜索遍历过程](images/ch10_s016_image6_png.png)

![图 10-2 深度优先搜索树与回溯方向](images/ch10_s021_image7_png.png)


**复杂度推导**：采用邻接表时，每个顶点至多入栈/出栈一次（\(O(V)\)），每条边在扫描其起点邻接表时被检查至多两次（无向图），故总时间为 \(O(V+E)\)；显式栈与 visited 集合占 \(O(V)\) 空间。若用邻接矩阵，扫描邻居须遍历整行，时间为 \(O(V^2)\)。

**应用**：连通性检查、拓扑排序、迷宫寻路。

### 10.1.2 广度优先搜索（BFS）

**基本思想**：从起点开始，先访问所有距离为 1 的邻接点，再访问所有距离为 2 的邻接点，逐层扩散。BFS 依赖**队列**（先进先出）。

**算法步骤**：
1. 访问起始顶点 \(v\)，标记 `visited[v] = True`，将 \(v\) 入队。
2. 当队列非空时：
   - 队首元素 \(u\) 出队；
   - 依次考察 \(u\) 的所有邻接点 \(w\)；
   - 若 \(w\) 未被访问，标记 `visited[w] = True`，将 \(w\) 入队。
3. 重复步骤 2，直至队列为空。

**程序 10-3 广度优先搜索**
```python
from collections import deque

def bfs(graph, start_node):
    visited = set([start_node])
    queue = deque([start_node])
    while queue:
        current = queue.popleft()
        print(f"访问: {current}")
        for neighbor in graph.get(current, []):
            if neighbor not in visited:
                visited.add(neighbor)
                queue.append(neighbor)
    return visited
```

![图 10-3 广度优先搜索遍历过程](images/ch10_s025_image9_png.png)

![图 10-4 广度优先搜索树](images/ch10_s030_image10_png.png)

> **术语辨析**：广度优先搜索的英文为 Breadth-First Search，缩写为 **BFS**；**DFS** 是深度优先搜索（Depth-First Search）的缩写，二者不可混用。


**无权图最短路径的正确性推导**：把从起点 \(s\) 出发的 BFS 访问次序按“层”划分，第 \(k\) 层恰为与 \(s\) 的边数距离为 \(k\) 的顶点集合。归纳证明：第 0 层只有 \(s\)，距离为 0；设前 \(k\) 层已正确确定且入队完毕，队列先进先出保证第 \(k\) 层顶点先于第 \(k+1\) 层出队，因此第 \(k\) 层顶点的所有未访问邻接点（距离为 \(k+1\)）被统一发现并置入第 \(k+1\) 层。于是任意顶点首次入队时即获得最少边数距离，且每条边只被检查一次，总时间为 \(O(V+E)\)。

**应用**：无权图最短路径、服务区范围分析、遥感影像区域生长。

**DFS 与 BFS 的选型**：若只需判断连通性或遍历全部顶点，两者皆可；若需求无权图的最短路径或按距离分层扩展，选 BFS；若需回溯、拓扑排序或搜索深度优先的分支，选 DFS。

### 10.1.3 GIS 中的遍历应用

将道路、管线、地块或栅格像元抽象为图后，DFS/BFS 可支撑以下空间分析任务：

**表 10-1 GIS 中 DFS/BFS 的典型应用**

| 应用类别 | 图的抽象方式 | 典型问题 |
| :--- | :--- | :--- |
| 网络连通性检查 | 交叉口为顶点、路段为边 | 两点是否连通、识别孤立路段与灾害中断段、水电气管网完整性检查 |
| 服务范围与可达性 | 加权图上的分层扩展（BFS 思想） | 消防站 5 分钟响应范围、公共交通覆盖、零售店顾客来源区 |
| 生态斑块与土地利用 | 栅格像元或相邻多边形为顶点、邻接关系为边 | 栖息地连通斑块识别、连续土地利用区域合并 |
| 空间聚类与区域划分 | 空间邻接图 | 行政区划合并、选区重划、遥感影像区域生长分割 |
| 空间推理与扩散 | 空间邻接图或网络图 | 相邻地块查询、疾病或信息在空间网络中的传播模拟 |

需注意：带权的“服务范围”扩展已不再是纯 BFS，而应使用 Dijkstra 等按累计代价扩展的算法（见 10.3.1）。

## 10.2 最小生成树算法

最小生成树（MST）用于在连通带权无向图中找出一棵包含全部顶点、边权之和最小的树。构造有 \(n\) 个顶点的无向连通带权图的最小生成树，须满足三个条件：包含全部 \(n\) 个顶点、恰有 \(n-1\) 条边、不含回路。

![图 10-5 生成树与最小生成树](images/ch10_s038_image11_png.png)

**典型 GIS 应用**：① 最低成本管网设计（农村供水、电力、通信线路，边权取长度乘单位造价并考虑地形、道路穿越与用地类型）；② 生态廊道网络（以最小生态代价连接破碎化生境）；③ 路网骨干提取（地图综合时保留主路、应急疏散主通道识别）。MST 求的是“让所有节点连通且总成本最低的全局方案”，而不是“某两点间的最短路径”。

MST 的正确性建立在两条基本性质之上：**割性质**与**环性质**。理解这两条性质，是理解 Prim 与 Kruskal 算法为何正确的前提。

![图 10-6 最小生成树割性质与 Dijkstra 贪心正确性的图示证明](images/ch10_graph_proofs.png)

### 10.2.1 割性质与环性质

**割（Cut）**：将顶点集合 \(V\) 划分为两个非空子集 \(S\) 与 \(V \setminus S\)，这一划分称为一个割，记作 \((S, V \setminus S)\)。若一条边的两个端点分别属于 \(S\) 与 \(V \setminus S\)，则称该边**横跨**该割。

**割性质（Cut Property）**：对任意割 \((S, V \setminus S)\)，横跨该割的权值最小的边，一定属于某一棵最小生成树。

**证明**：设 \(e = (u, v)\) 是横跨割 \((S, V \setminus S)\) 的权值最小的边，其中 \(u \in S\)、\(v \in V \setminus S\)。设 \(T\) 是一棵最小生成树。若 \(e \in T\)，结论已成立。否则，将 \(e\) 加入 \(T\)，由于 \(T\) 是生成树，加入一条非树边必形成唯一回路。该回路从 \(S\) 内部经 \(e\) 到 \(V \setminus S\)，再由回路回到 \(S\)，故回路上必存在另一条横跨该割的边 \(e'\)，且 \(e' \ne e\)。

由 \(e\) 是横跨该割的最小权边，有 \(w(e) \le w(e')\)。从回路中删去 \(e'\)，得到新树 \(T' = T \cup \{e\} \setminus \{e'\}\)。\(T'\) 仍包含全部顶点且连通无环，故是生成树，其权值为：

\[
w(T') = w(T) + w(e) - w(e') \le w(T)
\]

由于 \(T\) 已是最小生成树，\(w(T') \ge w(T)\)，故只能取等号，\(T'\) 也是最小生成树，且包含 \(e\)。割性质得证。

**环性质（Cycle Property）**：对图中任意回路，回路中权值最大的边一定不属于任何一棵最小生成树（若最大权边不唯一，则结论改为“存在某棵最小生成树不包含该边”）。

**证明**：设 \(C\) 是一个回路，\(e = (u, v)\) 是 \(C\) 上权值严格最大的边。反设存在一棵最小生成树 \(T\) 包含 \(e\)。从 \(T\) 中删去 \(e\)，\(T\) 被分成两个连通分量，分别包含 \(u\) 与 \(v\)。由于 \(C\) 是回路，删去 \(e\) 后 \(C\) 上仍存在一条从 \(u\) 到 \(v\) 的路径，该路径必经过某条边 \(e'\)，其两端点分属上述两个分量。将 \(e'\) 加入 \(T \setminus \{e\}\)，得到新树 \(T'\)，其权值为：

\[
w(T') = w(T) - w(e) + w(e') < w(T)
\]

（严格小于是因为 \(e\) 是回路上的严格最大权边，故 \(w(e') < w(e)\)。）这与 \(T\) 是最小生成树矛盾，故 \(e\) 不属于任何最小生成树。环性质得证。

### 10.2.2 Prim 算法

**基本思想**：从任一顶点出发，每次选择连接“已选顶点集合”与“未选顶点集合”的权值最小的边，将其加入树中，直至所有顶点被选入。

**算法步骤**：
1. 任选起点，加入已选集合 \(S\)。
2. 维护候选边集合，记录 \(S\) 到 \(V \setminus S\) 的所有边。
3. 每次取候选边中权值最小者，将其未选端点加入 \(S\)，并更新候选边。
4. 重复直至 \(|S| = V\)。

**正确性证明（基于割性质）**：

Prim 每步选择的边，恰好是横跨当前割 \((S, V \setminus S)\) 的最小权边。由割性质，该边属于某一棵最小生成树。算法共执行 \(V-1\) 步，每步加入一条边，最终得到 \(V-1\) 条边且无环（因为每次加入的边连接 \(S\) 内与 \(S\) 外，不可能形成回路），故结果是一棵生成树。又每一步所选的边都属于某棵最小生成树，最终树的总权值等于最小生成树的权值。因此 Prim 算法正确。

**复杂度推导**：算法共执行 \(V\) 次堆顶弹出（每次 \(O(\log V)\)），每条边至多导致一次入堆/更新（共 \(E\) 次，每次 \(O(\log V)\)），故邻接表加二叉堆的总时间为 \(O((V+E)\log V)\)、空间 \(O(V+E)\)。若用邻接矩阵且每步线性扫描未选顶点的最小权值，\(V\) 次扫描各 \(O(V)\)，总时间 \(O(V^2)\)，在稠密图（\(E\approx V^2\)）上与堆实现同阶但常数更小、更直接高效。

![图 10-7 Prim 算法示例：初始带权图 G](images/ch10_s041_image12_png.png)


**程序 10-4 Prim 最小生成树算法**
```python
import heapq

def prim(graph, start):
    mst = []
    visited = {start}
    edges = [(w, start, v) for v, w in graph[start]]
    heapq.heapify(edges)

    while edges and len(visited) < len(graph):
        w, u, v = heapq.heappop(edges)
        if v in visited:
            continue
        visited.add(v)
        mst.append((u, v, w))
        for nxt, nw in graph[v]:
            if nxt not in visited:
                heapq.heappush(edges, (nw, v, nxt))
    return mst
```

### 10.2.3 Kruskal 算法

**基本思想**：将所有边按权值升序排列，依次考察每条边，若其两端点不属于同一连通分量，则加入树中；否则舍弃。使用并查集判断连通性。

**算法步骤**：
1. 将所有边按权值升序排序。
2. 初始化并查集，每个顶点自成一个集合。
3. 依次取每条边 \((u,v,w)\)，若 \(u\)、\(v\) 不在同一集合，则加入该边并合并两集合。
4. 当加入边数达到 \(V-1\) 时停止。

**正确性证明（基于环性质）**：

Kruskal 按权值升序考察边。当考察边 \(e = (u,v)\) 时：

- 若 \(u\)、\(v\) 已在同一连通分量中，说明当前已选边集中存在一条从 \(u\) 到 \(v\) 的路径，该路径与 \(e\) 构成回路。由于边按升序考察，回路上其余边的权值均不大于 \(w(e)\)。由环性质，\(e\) 不属于任何最小生成树，舍弃是正确的。
- 若 \(u\)、\(v\) 不在同一连通分量中，则将 \(e\) 加入。设 \(S\) 为当前包含 \(u\) 的连通分量的顶点集，则 \(e\) 横跨割 \((S, V\setminus S)\)。已选边中不存在其他横跨该割的边（否则 \(u\)、\(v\) 已连通），而尚未考察的边权值均不小于 \(w(e)\)，故 \(e\) 是横跨该割的权值最小边。由割性质，\(e\) 属于某一棵最小生成树，加入是正确的。

算法最终选出 \(V-1\) 条边且无环，构成生成树；每一步的选择均不违背最小生成树的存在性，故结果是最小生成树。

**复杂度推导**：边排序耗时 \(O(E\log E)\)；每条边至多两次 `find` 与一次 `union`，采用路径压缩与按秩合并时单次均摊耗时 \(O(\alpha(V))\)，其中 \(\alpha\) 为反阿克曼函数（对任意可观测的 \(V\) 有 \(\alpha(V)\le 4\)，可视为常数）。故总复杂度为 \(O(E\log E+E\alpha(V))=O(E\log E)\)，适合稀疏图；相较 Prim 的 \(O((V+E)\log V)\)，当 \(E\ll V^2\) 时排序项占主导，二者同阶而 Kruskal 的常数通常更小。

![图 10-8 Kruskal 算法逐步选边过程示例](images/ch10_s049_image29_png.png)

**程序 10-5 并查集与 Kruskal 最小生成树算法**
```python
class UnionFind:
    def __init__(self, vertices):
        self.parent = {v: v for v in vertices}
        self.rank = {v: 0 for v in vertices}

    def find(self, x):
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False
        if self.rank[rx] < self.rank[ry]:
            rx, ry = ry, rx
        self.parent[ry] = rx
        if self.rank[rx] == self.rank[ry]:
            self.rank[rx] += 1
        return True

def kruskal(vertices, edges):
    uf = UnionFind(vertices)
    mst = []
    for u, v, w in sorted(edges, key=lambda e: e[2]):
        if uf.union(u, v):
            mst.append((u, v, w))
            if len(mst) == len(vertices) - 1:
                break
    return mst
```

**Prim 与 Kruskal 的选型**：稠密图用 Prim，稀疏图用 Kruskal；两者所得最小生成树的总权值相同，但具体边集可能不同。这一差异并不矛盾：最小生成树未必唯一，两条性质保证的是“每一步选择都不排除最优解的存在”，而非“结果唯一”。

## 10.3 最短路径算法

最短路径问题是网络分析中最核心的问题：给定网络与起点、终点，求边权之和最小的路径。边权可表示距离、时间、费用等，因此“最短”是广义的“最优”。

### 10.3.1 Dijkstra 算法

**基本思想**：从起点出发，逐步确定到各顶点的最短距离。维护一个“已确定”集合 \(S\) 与一个“待定”集合 \(V \setminus S\)，每次从待定集合中取出当前距离估计最小的顶点，将其加入 \(S\)，并用它更新邻居的距离估计。

**算法步骤**：
1. 初始化：\(dist[s] = 0\)，其余顶点 \(dist[v] = \infty\)；\(S = \emptyset\)。
2. 从 \(V \setminus S\) 中取出 \(dist\) 最小的顶点 \(u\)，加入 \(S\)。
3. 对 \(u\) 的每个邻居 \(v\)，若 \(dist[u] + w(u,v) < dist[v]\)，则更新 \(dist[v]\)，并记 \(prev[v] = u\)。
4. 重复步骤 2–3，直至终点加入 \(S\) 或 \(V \setminus S\) 为空。
5. 由 \(prev\) 数组回溯得到路径。

**适用条件**：所有边权非负。若存在负权边，Dijkstra 失效，需改用 Bellman-Ford。

![图 10-9 带权交通网络与最短路径示例](images/ch10_s055_image33_png.png)

在 GIS 中，边权除距离外还可表示时间、费用或能耗。按不同权重计算得到的最短路径可能不同，例如“距离最短”与“用时最少”的路线往往不一致。

**复杂度推导**：二叉堆中每个顶点至多被弹出一次（\(V\) 次 `extract-min`，各 \(O(\log V)\)），每条边至多引发一次成功松弛与入堆（至多 \(E\) 次 `decrease-key`/`push`，各 \(O(\log V)\)），故总时间为 \(O((V+E)\log V)\)，邻接表与距离/前驱数组共占 \(O(V+E)\) 空间。使用斐波那契堆可把 `decrease-key` 降为均摊 \(O(1)\)，总时间 \(O(E+V\log V)\)。

**程序 10-6 Dijkstra 最短路径算法**
```python
import heapq

def dijkstra(graph, start, end):
    dist = {v: float('inf') for v in graph}
    prev = {v: None for v in graph}
    dist[start] = 0
    pq = [(0, start)]

    while pq:
        d, u = heapq.heappop(pq)
        if d > dist[u]:
            continue
        if u == end:
            break
        for v, w in graph[u]:
            nd = d + w
            if nd < dist[v]:
                dist[v] = nd
                prev[v] = u
                heapq.heappush(pq, (nd, v))

    path = []
    cur = end
    while cur is not None:
        path.append(cur)
        cur = prev[cur]
    return dist[end], path[::-1]
```

**正确性证明（贪心选择性质）**：

设 \(S\) 为已确定最短距离的顶点集合。算法每步从 \(V \setminus S\) 中取出 \(dist\) 最小的顶点 \(u\) 加入 \(S\)。需证明：此时 \(dist[u]\) 就是 \(s\) 到 \(u\) 的真实最短距离。

用反证法。假设存在某顶点，在被加入 \(S\) 时其 \(dist\) 值不等于真实最短距离，取**第一个**被错误加入的顶点 \(u\)。设 \(s\) 到 \(u\) 的真实最短路径为 \(P\)，其长度为 \(d^*(u) < dist[u]\)。

由于 \(s \in S\)，而 \(u \notin S\)，路径 \(P\) 从 \(S\) 内部出发、终止于 \(S\) 外部，必存在一条边 \((x, y)\) 使得 \(x \in S\)、\(y \notin S\)，且 \(x\) 是 \(P\) 上最后一个属于 \(S\) 的顶点。记 \(P\) 在 \(x\) 处的长度为 \(d^*(x)\)。因为 \(x\) 是在 \(u\) 之前加入 \(S\) 的，按“第一个错误顶点”的假设，\(x\) 加入时其 \(dist[x] = d^*(x)\) 正确。

考虑 \(x\) 被加入 \(S\) 时对邻居 \(y\) 的松弛。由于 \(y\) 是 \(x\) 的邻居，松弛后必有：

\[
dist[y] \le dist[x] + w(x,y) = d^*(x) + w(x,y)
\]

而 \(P\) 是从 \(s\) 经 \(x\) 再到 \(y\) 的最短路径前缀，故：

\[
d^*(x) + w(x,y) = d^*(y)
\]

于是 \(dist[y] \le d^*(y)\)。另一方面，任何 \(dist\) 值都不可能小于真实最短距离，故 \(dist[y] \ge d^*(y)\)。两者结合得 \(dist[y] = d^*(y)\)。

又因为 \(y\) 在 \(P\) 上位于 \(u\) 之前，且边权非负，所以：

\[
d^*(y) \le d^*(u) < dist[u]
\]

而算法本步选择的是 \(V \setminus S\) 中 \(dist\) 最小的顶点 \(u\)，既然 \(y \notin S\) 且 \(dist[y] = d^*(y) < dist[u]\)，那么算法应当选择 \(y\) 而非 \(u\)，与“选择 \(u\)”矛盾。故假设不成立，\(u\) 加入时 \(dist[u]\) 即为真实最短距离。

**非负权限制的必要性**：上述证明中用到 \(d^*(y) \le d^*(u)\)，这一步依赖“路径上后续顶点距离不小于前缀顶点距离”，而该性质仅在所有边权非负时成立。若存在负权边，沿路径前进反而可能使总距离变小，贪心选择的最小 \(dist\) 顶点就可能不是最终最短的，算法失效。

**GIS 中负权边的现实来源**：经典导航以距离、时间、油耗为正成本，负权边较少见，但在特定建模中会出现，例如电动车下坡时的能量回收可折算为负能耗边，或时段性通行奖励可折算为负时间成本。此类模型须改用 Bellman-Ford 或 SPFA，并留意是否出现负权环。


### 10.3.2 A* 算法

**基本思想**：在 Dijkstra 的优先级中引入启发函数 \(h(v)\)，估计从 \(v\) 到终点的剩余代价，使搜索优先朝终点方向扩展。优先级为：

\[
f(v) = g(v) + h(v)
\]

其中 \(g(v)\) 为起点到 \(v\) 的已知代价，\(h(v)\) 为 \(v\) 到终点的估计代价。

**启发函数的两个条件**：

1. **可采纳性（Admissibility）**：对所有顶点 \(v\)，\(h(v) \le d^*(v, t)\)，即启发值不超过 \(v\) 到终点的真实最短距离。
2. **一致性（Consistency，又称单调性）**：对任意边 \((u, v)\)，\(h(u) \le w(u,v) + h(v)\)，且 \(h(t) = 0\)。

**一致性蕴含可采纳性的证明**：设从 \(u\) 到终点 \(t\) 的一条最短路径为 \(u=v_0\to v_1\to\cdots\to v_m=t\)，其长度为 \(d^*(u,t)=\sum_{r=0}^{m-1}w(v_r,v_{r+1})\)。反复使用一致性条件 \(h(v_r)\le w(v_r,v_{r+1})+h(v_{r+1})\) 并裂项相消（望远镜求和）得

\[
h(u)\le \sum_{r=0}^{m-1}w(v_r,v_{r+1})+h(t)=d^*(u,t)+0=d^*(u,t). \tag{10-1}
\]

故一致性必蕴含可采纳性，反之不然。可采纳性足以保证**树搜索**的最优性，一致性则保证**图搜索**（带关闭集）的最优性，且保证每个顶点最多被扩展一次（沿任一路径 \(f(v_{r+1})=g(v_{r+1})+h(v_{r+1})\ge g(v_r)+w(v_r,v_{r+1})+h(v_{r+1})\ge g(v_r)+h(v_r)=f(v_r)\)，即 \(f\) 沿路径非递减）。

**程序 10-7 A* 算法（图搜索版本，带关闭集）**
```python
import heapq

def a_star(graph, start, end, heuristic):
    g = {v: float('inf') for v in graph}
    prev = {v: None for v in graph}
    g[start] = 0
    pq = [(heuristic(start, end), start)]
    closed = set()

    while pq:
        _, u = heapq.heappop(pq)
        if u in closed:
            continue
        if u == end:
            break
        closed.add(u)
        for v, w in graph[u]:
            ng = g[u] + w
            if ng < g[v]:
                g[v] = ng
                prev[v] = u
                heapq.heappush(pq, (ng + heuristic(v, end), v))

    path = []
    cur = end
    while cur is not None:
        path.append(cur)
        cur = prev[cur]
    return g[end], path[::-1]
```

**最优性证明（基于可采纳性，树搜索情形）**：

设最优路径为 \(P^*\)，其长度为 \(C^*\)。设算法返回的路径长度为 \(C\)，需证 \(C = C^*\)。由于任何返回路径都是实际路径，\(C \ge C^*\)，故只需证 \(C \le C^*\)。

在搜索过程中，最优路径 \(P^*\) 上的顶点会依次进入开放集，且对其中任一点 \(n\)，当它首次进入开放集时，其 \(g(n) = g^*(n)\)，由可采纳性 \(h(n) \le d^*(n, t)\)，于是：

\[
f(n) = g^*(n) + h(n) \le g^*(n) + d^*(n, t) = C^*
\]

因此，在算法扩展任何 \(f\) 值大于 \(C^*\) 的顶点之前，最优路径上至少有一个顶点仍在开放集中且 \(f \le C^*\)。当算法选择扩展终点 \(t\) 时，其 \(f(t) = g(t) + h(t) = g(t) \le C^*\)（因 \(h(t)=0\)）。又 \(g(t)\) 是一条实际路径长度，故 \(g(t) \ge C^*\)。两者结合得 \(g(t) = C^*\)。

**一致性对图搜索的作用**：在图搜索中，顶点一旦进入关闭集就不再重新扩展。若启发函数仅可采纳而不一致，可能出现某顶点先以较大的 \(g\) 值被扩展并关闭，之后又发现更小的 \(g\) 值，此时无法再更新，导致结果非最优。一致性条件 \(h(u) \le w(u,v) + h(v)\) 保证沿任一边 \(f\) 值不递减，从而保证顶点第一次被扩展时其 \(g\) 值已是最小。

**启发函数的可采纳性推导**：设路网中任意路段的实际通行时间 \(w(u,v)\ge \frac{\|p_u-p_v\|_2}{v_{\max}}\)（\(v_{\max}\) 为路网最高限速），取 \(h(v)=\frac{\|p_v-p_t\|_2}{v_{\max}}\)。由欧氏距离的三角不等式 \(\|p_u-p_t\|_2\le\|p_u-p_v\|_2+\|p_v-p_t\|_2\) 得

\[
h(u)\le \frac{\|p_u-p_v\|_2}{v_{\max}}+h(v)\le w(u,v)+h(v), \tag{10-2}
\]

故该启发同时满足一致性与可采纳性。类似地，四方向网格取曼哈顿距离 \(|x_u-x_t|+|y_u-y_t|\)、八方向网格取对角线距离（切比雪夫距离或按实际步长加权的八方向距离）均为下界。若将欧氏距离乘以大于 1 的系数（如 1.5），则可能高估剩余代价，破坏可采纳性，不再保证最优。

### 10.3.3 Bellman-Ford 算法

**基本思想**：若图中存在负权边，Dijkstra 的贪心选择会失效，因为绕远路可能总成本更低。Bellman-Ford 采用动态规划思想：对全部边进行 \(V-1\) 轮松弛，每一轮至少能确定一条最短路径的下一段，\(V-1\) 轮后所有单源最短路径均已确定。

**算法步骤**：
1. 初始化 `dist[start] = 0`，其余 `dist[v] = ∞`。
2. 执行 \(V-1\) 轮：每轮遍历所有边 \((u,v,w)\)，若 `dist[u] + w < dist[v]`，则更新 `dist[v]`。
3. **负权环检测**：在 \(V-1\) 轮之后，再遍历一次所有边。若仍存在某条边满足 `dist[u] + w < dist[v]`（且 `dist[u]` 有限），说明存在负权环，最短路径无定义。

**动态规划递推与 \(V-1\) 轮的严格推导**：记 \(d^{(k)}[v]\) 为从起点 \(s\) 到 \(v\)、最多使用 \(k\) 条边的最短路径长度。显然 \(d^{(0)}[s]=0\)、\(d^{(0)}[v\ne s]=\infty\)，且满足递推

\[
d^{(k)}[v]=\min\Bigl(d^{(k-1)}[v],\ \min_{(u,v)\in E}\bigl(d^{(k-1)}[u]+w(u,v)\bigr)\Bigr). \tag{10-3}
\]

式 (10-3) 正是“遍历所有边执行一次松弛”的数学形式（松弛次序只会使收敛更快，不影响 \(k\) 轮后的结果）。归纳可知 \(d^{(k)}[v]\) 等于至多 \(k\) 条边的最短距离。若图中无负权环，最短路径可取下不含环的简单路径，而简单路径至多含 \(V-1\) 条边，故 \(d^{(V-1)}[v]=d^*[v]\) 对所有顶点成立。若第 \(V\) 轮仍能松弛某边，说明存在含 \(V\) 条边却比所有简单路径更短的路径，该路径必有重复顶点，对应一个负权环，可无限绕行缩短距离，最短路径无定义。

**复杂度**：\(O(VE)\)，空间 \(O(V)\)。

**程序 10-8 Bellman-Ford 算法**
```python
def bellman_ford(num_nodes, edges, start):
    dist = {i: float('inf') for i in range(num_nodes)}
    dist[start] = 0

    for _ in range(num_nodes - 1):
        for u, v, w in edges:
            if dist[u] != float('inf') and dist[u] + w < dist[v]:
                dist[v] = dist[u] + w

    for u, v, w in edges:
        if dist[u] != float('inf') and dist[u] + w < dist[v]:
            print("图中存在负权环，最短路径无定义")
            return None

    return dist
```

### 10.3.4 SPFA 算法

**基本思想**：Bellman-Ford 每轮对所有边盲目松弛，但只有“距离刚被缩短”的顶点的出边才可能引发新的松弛。SPFA（Shortest Path Faster Algorithm）用队列维护“距离被更新过、但尚未处理其出边”的顶点，减少无效操作。

**算法步骤**：
1. 初始化 `dist[start] = 0`，其余为 ∞；起点入队，标记在队中。
2. 当队列非空时：
   - 队首 \(u\) 出队，取消在队标记；
   - 对 \(u\) 的每条出边 \((u,v,w)\)，若 `dist[u] + w < dist[v]`，则更新 `dist[v]`；
   - 若 \(v\) 不在队中，入队并标记；同时记录 \(v\) 的入队次数。
3. **负权环判定**：若某顶点入队次数达到 \(V\) 次，说明存在负权环（无负环时，每个顶点最多被松弛 \(V-1\) 次，入队次数不会达到 \(V\)）。

**复杂度**：平均 \(O(kE)\)（\(k\) 为小常数），最坏 \(O(VE)\)。

**程序 10-9 SPFA 队列优化算法**
```python
from collections import deque

def spfa(graph, start):
    dist = {u: float('inf') for u in graph}
    dist[start] = 0
    queue = deque([start])
    in_queue = {u: False for u in graph}
    in_queue[start] = True
    enqueue_count = {u: 0 for u in graph}

    while queue:
        u = queue.popleft()
        in_queue[u] = False
        for v, w in graph[u]:
            if dist[u] + w < dist[v]:
                dist[v] = dist[u] + w
                if not in_queue[v]:
                    queue.append(v)
                    in_queue[v] = True
                    enqueue_count[v] += 1
                    if enqueue_count[v] >= len(graph):
                        return "存在负权环"
    return dist
```

**说明**：`enqueue_count` 记录入队次数，判据为“某顶点入队次数达到顶点数 \(V\)”。无负权环时，任一顶点最多被松弛 \(V-1\) 次，故入队次数不会达到 \(V\)；该判据与“松弛次数达到 \(V\)”在标准 SPFA 中等价，实现时应明确并统一采用其中一种。历史上，队列优化思想可追溯至 Moore（1959）的 Algorithm D；段凡丁（1994）以 SPFA 之名在国内推广，其最坏情形仍为 \(O(VE)\)，在大规模路网中不一定优于堆优化 Dijkstra。

### 10.3.5 Floyd-Warshall 算法

**基本思想**：若需一次性求出所有点对之间的最短路径，逐点运行 Dijkstra 代价过高。Floyd-Warshall 基于动态规划，用三重循环解决全源最短路径问题。

**状态转移**：设 \(D^{(k)}[i][j]\) 为只允许经过前 \(k\) 个顶点作为中转时，\(i\) 到 \(j\) 的最短距离，则：

\[
D^{(k)}[i][j] = \min\left(D^{(k-1)}[i][j],\ D^{(k-1)}[i][k] + D^{(k-1)}[k][j]\right) \tag{10-4}
\]

最终 \(D^{(V-1)}[i][j]\) 即为 \(i\) 到 \(j\) 的最短距离。

**算法步骤**：
1. 初始化 \(n \times n\) 矩阵 \(D\)：\(D[i][i] = 0\)，有直接边则取边权，否则取 ∞。
2. 外层循环 \(k\) 从 0 到 \(n-1\)，作为中转点。
3. 中层 \(i\)、内层 \(j\)：若 \(D[i][k] + D[k][j] < D[i][j]\)，更新 \(D[i][j]\)。

**状态转移的归纳证明**：设允许的中转点取自 \(\{1,\dots,k\}\)。考察 \(i\) 到 \(j\) 的最短路径：若它不经过顶点 \(k\)，则只用 \(\{1,\dots,k-1\}\) 作中转，长度不小于 \(D^{(k-1)}[i][j]\)；若它经过 \(k\)，可将路径拆成 \(i\to k\) 与 \(k\to j\) 两段，两段的中转点均取自 \(\{1,\dots,k-1\}\)（简单最短路径不会两次经过 \(k\)），故长度不小于 \(D^{(k-1)}[i][k]+D^{(k-1)}[k][j]\)。反之这两个候选值都能由相应路径拼接实现，取二者最小即得状态转移式：

\[
D^{(k)}[i][j]=\min\Bigl(D^{(k-1)}[i][j],\ D^{(k-1)}[i][k]+D^{(k-1)}[k][j]\Bigr),\quad D^{(0)}[i][j]=w(i,j).
\]

**\(k\) 必须在最外层**：式 (10-4) 右端只依赖上一阶段 \(k-1\) 的结果，因此必须等所有 \((i,j)\) 在阶段 \(k-1\) 计算完毕，才能进入阶段 \(k\)。若把 \(k\) 放在内层，则同一阶段中先更新的 \(D[i][k]\) 会被后续 \((i,j)\) 立即复用，等价于允许在一条路径中反复绕行同一批中转点，在不满足“每阶段只引入一个新中转点”的前提下破坏状态定义，结果可能错误。

**复杂度**：\(O(V^3)\)，空间 \(O(V^2)\)。适用于顶点数不大（数百至数千）且需全源结果的场景。

**程序 10-10 Floyd-Warshall 全源最短路径算法**
```python
def floyd_warshall(num_nodes, adj_matrix):
    dist = [row[:] for row in adj_matrix]
    for k in range(num_nodes):
        for i in range(num_nodes):
            for j in range(num_nodes):
                if dist[i][k] + dist[k][j] < dist[i][j]:
                    dist[i][j] = dist[i][k] + dist[k][j]
    return dist
```

**负权边与负权环**：Floyd-Warshall 可处理负权边。若最终矩阵中出现 \(D[i][i] < 0\)，说明顶点 \(i\) 处于负权环上。除距离矩阵 \(D\) 外，还可维护前驱（或下一跳）矩阵以回溯具体路径。

![图 10-10 Floyd-Warshall 距离矩阵的迭代更新过程](images/ch10_s117_image45_png.png)


### 10.3.6 其他全源最短路径算法

除 Floyd-Warshall 外，求解所有结点对最短路径（APSP）还有两种常用思路：

1. **重复 Dijkstra 算法**：依次以每个顶点为源点运行一次 Dijkstra，要求图中**无负权边**。使用二叉堆时总复杂度为 \(O(V(V+E)\log V)\)，在稀疏非负权图上通常优于 \(O(V^3)\) 的 Floyd-Warshall。
2. **Johnson 算法（重新赋权）**：先加入一个到所有顶点边权为 0 的虚拟源点 \(q\)，以 \(q\) 为源运行 Bellman-Ford 得到势能 \(h[v]\)（若检测到负权环则终止）。**非负性与保序性推导**：因 \(h[v]\) 是从 \(q\) 出发的最短距离，对任意边 \((u,v)\) 必满足三角不等式 \(h[v]\le h[u]+w(u,v)\)，故重赋权后的边权

\[
w'(u,v)=w(u,v)+h[u]-h[v]\ge 0. \tag{10-5}
\]

对任意从 \(s\) 到 \(t\) 的路径 \(P\)，其重赋权长度裂项相消为

\[
w'(P)=w(P)+h[s]-h[t], \tag{10-6}
\]

常数偏移 \(h[s]-h[t]\) 与路径选择无关，故所有 \(s\to t\) 路径的相对顺序不变，可在新图上安全运行 Dijkstra，最后按 \(d(u,v)=d'(u,v)-h[u]+h[v]\) 还原。总复杂度约为 \(O(V^2E\log V)\)（二叉堆）或 \(O(VE+VE\log V)\)（斐波那契堆），适合含负权边但无负权环的稀疏图。

![图 10-11 Johnson 算法的重新赋权与距离还原](images/ch10_s139_image64_png.png)

**程序 10-11 Johnson 全源最短路径（重赋权 + 逐源 Dijkstra）**

```python
import heapq
import math

def bellman_ford_potential(n, edges):
    """虚拟源点 q 到所有顶点边权为 0，求势能 h[v]；检测到负权环返回 None"""
    h = [0] * n                              # 等价于从 q 出发 h[v]=0 起步
    for _ in range(n - 1):
        changed = False
        for u, v, w in edges:
            if h[u] + w < h[v]:
                h[v] = h[u] + w
                changed = True
        if not changed:
            break
    else:
        for u, v, w in edges:
            if h[u] + w < h[v]:
                return None                  # 存在负权环
    return h

def dijkstra(n, adj, s):
    dist = [math.inf] * n
    dist[s] = 0
    pq = [(0, s)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist[u]:
            continue
        for v, w in adj[u]:
            if dist[u] + w < dist[v]:
                dist[v] = dist[u] + w
                heapq.heappush(pq, (dist[v], v))
    return dist

def johnson_apsp(n, edges):
    """edges: [(u, v, w), ...]；返回 n×n 距离矩阵，含负权环返回 None"""
    h = bellman_ford_potential(n, edges)
    if h is None:
        return None
    adj = [[] for _ in range(n)]
    for u, v, w in edges:
        wp = w + h[u] - h[v]                 # 式 (10-5)：保证 wp ≥ 0
        assert wp >= -1e-9
        adj[u].append((v, wp))
    D = []
    for s in range(n):
        dp = dijkstra(n, adj, s)
        D.append([math.inf if math.isinf(v) else v - h[s] + h[u]
                  for u, v in enumerate(dp)])  # 式 (10-6) 还原：d = d' - h[s] + h[u]
    return D

if __name__ == '__main__':
    edges = [(0, 1, 4), (0, 2, 5), (1, 2, -3), (2, 3, 2)]
    D = johnson_apsp(4, edges)
    for row in D:
        print([round(v, 1) for v in row])
    # 0→1→2→3 = 4-3+2 = 3，为 0 到 3 的最短距离
```

**逐步讲解**：

1. **势能求解**：加入虚拟源点 \(q\) 并以 0 权边连向所有顶点，等价于直接令 \(h[v]=0\) 起步执行 Bellman-Ford 松弛 \(n-1\) 轮；第 \(n\) 轮若仍能松弛，说明存在负权环，算法终止。
2. **重赋权**：由三角不等式 \(h[v]\le h[u]+w(u,v)\) 得 \(w'(u,v)=w(u,v)+h[u]-h[v]\ge0\)（式 (10-5)），于是可在新图上安全使用 Dijkstra。
3. **逐源求解**：以每个顶点 \(s\) 为源在新图上运行 Dijkstra，得 \(d'(s,u)\)；沿任意路径 \(P\) 的常数偏移 \(h[s]-h[t]\) 与路径选择无关（式 (10-6)），故最短路集合完全不变。
4. **距离还原**：按 \(d(s,u)=d'(s,u)-h[s]+h[u]\) 还原为原图距离。上例含负权边 \((1,2,-3)\)，求得 \(d(0,3)=3\)，与 Bellman-Ford 一致；复杂度 \(O(VE+V(V+E)\log V)\)（二叉堆），优于含负权边时直接重复 Bellman-Ford 的 \(O(V^2E)\)。

**表 10-2 全源最短路径（APSP）算法的比较**

| APSP 算法 | 负权边 | 复杂度（二叉堆） | 适用场景 |
| :--- | :--- | :--- | :--- |
| Floyd-Warshall | 支持 | \(O(V^3)\) | 小规模图（如 \(V\le 200\)）、实现简单、可检测负权环 |
| 重复 Dijkstra | 不支持 | \(O(V(V+E)\log V)\) | 无负权边的稀疏图 |
| Johnson | 支持（无负权环） | \(O(V^2E\log V)\) | 含负权边的大规模稀疏图 |

### 10.3.7 工程实践与算法选型

真实导航系统往往在基本算法之上叠加工程优化：**双向 A\\***（从起点与终点同时向对方搜索，在中点相遇）、**分层搜索**（先在主干道/高速层规划，再细化到局部路网，即 CH 等预计算分层思想）与**预计算查表**（将稳定的高速出入口间距离提前算好）。GIS 软件中，ArcGIS Network Analyst 默认使用 Dijkstra 并可选 A\\* 加速，服务区分析按累计成本阈值扩展；QGIS/pgRouting 提供 Dijkstra、A\\*、Bellman-Ford 等路由函数。

**选型原则**：非负权单源用 Dijkstra；有可靠启发信息用 A\\*；含负权边用 Bellman-Ford 或 SPFA；需全源结果时按规模与负权情况在 Floyd-Warshall、重复 Dijkstra、Johnson 之间选择。

### 10.3.8 单源最短路径算法选型

**表 10-3 单源与全源最短路径算法的选型**

| 算法 | 问题类型 | 负权边 | 负权环检测 | 复杂度 | 典型场景 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Dijkstra** | 单源 | 不支持 | — | \(O((V+E)\log V)\) | 非负权路网导航 |
| **A*** | 单源 | 不支持 | — | 最坏同 Dijkstra，实际更少 | 有启发信息的路径规划 |
| **Bellman-Ford** | 单源 | 支持 | 支持 | \(O(VE)\) | 含负权边的网络 |
| **SPFA** | 单源 | 支持 | 支持 | 平均 \(O(kE)\)，最坏 \(O(VE)\) | 稀疏图、负权边 |
| **Floyd-Warshall** | 全源 | 支持 | 支持（\(D[i][i]<0\)） | \(O(V^3)\) | 小规模全源距离矩阵 |

**选型原则**：非负权单源用 Dijkstra；有启发信息用 A*；含负权边用 Bellman-Ford 或 SPFA；需全源结果且顶点数不大用 Floyd-Warshall。

**案例 10-1 生产级路径规划为什么不直接用 Dijkstra**

Dijkstra 每次查询都要在图上展开相当一部分结点；在全国路网（数千万条边）上，单次查询常在几十到几百毫秒。高德、百度、OSRM、GraphHopper 等生产系统的做法是**预处理 + 查询加速**：Contraction Hierarchies（CH）按重要性逐层“收缩”结点并加入捷径边，使查询只需在稀疏的层次图上做双向搜索；ALT 则用少量“地标”结点配合三角不等式给出下界估计，本质上与 10.3.2 节的 A* 启发函数同源。

这提醒我们：教材中的算法是**正确性的基线**，工程系统在其上叠加了预处理与近似。理解基线，才能判断加速为何不破坏最优性——关键在于启发函数可采纳、捷径边保距。

## 10.4 GIS 网络分析专题

10.3 的最短路径给出的是"从一个点到另一个点"的最优路线，而 GIS 中的网络分析更多面向**区域**与**设施**：某医院 15 分钟车程能覆盖哪些街区？新建两处急救站应放在哪里，才能使总出行时间最小或覆盖人口最多？路网某处的通行能力上限是多少？这些问题都以最短路径为底座，但目标函数与求解结构各不相同。本节把它们归为服务区、设施选址与最大流三类，给出可直接落地的算法。

### 10.4.1 服务区（等时圈）与最近设施点

**服务区**（Service Area，又称等时圈 Isochrone）指从出发点到累计通行成本不超过阈值 \(T\) 的全部网络位置。与"画一个半径为 \(r\) 的圆"不同，路网服务区沿边扩展，受道路连通性与单向限制约束，形状通常是不规则的多边形。

设源点 \(s\) 的单源最短距离为 \(d_s(v)\)。顶点 \(v\) 属于服务区当且仅当

\[
d_s(v)\le T.\tag{10-7}
\]

对于一条边 \(e=(u,v)\)，若 \(d_s(u)\le T<d_s(u)+w(u,v)\)，则等时圈边界落在该边内部，交点距 \(u\) 的比例为

\[
\lambda=\frac{T-d_s(u)}{w(u,v)},\qquad p=u+\lambda(v-u),\quad 0\le\lambda<1.\tag{10-8}
\]

把所有被截断的边按式 (10-8) 求交点，再沿可达边的边界追踪闭合，即得连续的服务区多边形。若只关心"哪些节点可达"，一次 Dijkstra 后按式 (10-7) 筛选即可，复杂度与 Dijkstra 相同，为 \(O((V+E)\log V)\)。

**最近设施点**（Closest Facility）问题相反：给定设施集合 \(F\subseteq V\) 与需求点集合 \(D\subseteq V\)，求每个需求点到最近设施的距离与归属。朴素做法是对每个设施各跑一次 Dijkstra，共 \(|F|\) 次；更简洁的办法是引入一个**虚拟超级源** \(s_0\)，连边 \((s_0,f)\) 权为 0（\(f\in F\)），则对任意 \(v\in V\)

\[
d(s_0,v)=\min_{f\in F} d(f,v),\tag{10-9}
\]

一次多源 Dijkstra 即可同时得到全部最近距离，前驱边则指出最近的是哪座设施。初始化时把所有 \(f\in F\) 以距离 0 一并压入优先队列，等价于构造了超级源，无需真的增加节点。

![图 10-12 服务区边截断与最近设施点归属](images/ch10_service_area.png)

### 10.4.2 P-中位与最大覆盖选址

设施选址关心"把 \(p\) 个设施放在哪些候选点"。设候选设施集 \(F\)、需求点集 \(D\)、需求权重 \(w_i>0\)（如人口），需求 \(i\) 到设施集 \(S\) 的距离记为 \(d(i,S)=\min_{f\in S}d(i,f)\)。

**P-中位问题**（\(p\)-Median）最小化加权总出行成本：

\[
\min_{S\subseteq F,\ |S|=p}\ \sum_{i\in D} w_i\, d(i,S).\tag{10-10}
\]

它刻画"总体效率"，例如让全区居民到最近消防站的平均时间最小。**最大覆盖问题**（Maximum Coverage）在给定服务半径（时间阈值）\(T\) 下最大化被覆盖的需求量：

\[
\max_{S\subseteq F,\ |S|=p}\ \sum_{i\in D} w_i\,\mathbf{1}\bigl[d(i,S)\le T\bigr].\tag{10-11}
\]

它刻画"公平与可达底线"，例如保证尽可能多的人口落在 15 分钟急救圈内。二者均为 NP-难的组合优化（可由集合覆盖多项式归约），实际 GIS 软件采用启发式或整数规划求解。这里给出两种最常用、且容易证明近似界的贪心/局部搜索策略：

1. **P-中位的 Teitz–Bart 交换启发式**：先任取 \(p\) 个设施作初始集 \(S\)，然后反复尝试"移出一个已选设施、换入一个未选设施"，若式 (10-10) 严格下降则接受交换，直到一轮内找不到改进。复杂度每轮 \(O(p|F|\cdot|D|)\)，通常用多组随机初值缓解局部最优。
2. **最大覆盖的贪心增量法**：空集起步，每步选使边际覆盖增量 \(\Delta(f\mid S)=\sum_{i\in U(S),\,d(i,f)\le T}w_i\) 最大的候选设施 \(f\)，其中 \(U(S)\) 是当前尚未被覆盖的需求。由于覆盖函数具备**次模性**（Submodularity，增加元素带来的边际收益不增），该贪心策略保证达到最优解的 \(1-1/e\approx63.2\%\) 以上。

**表 10-4 四类 GIS 网络分析问题的比较**

| 问题 | 输入 | 目标 | 典型算法 | 复杂度 |
| :--- | :--- | :--- | :--- | :--- |
| 服务区 | 源点、阈值 \(T\) | 找 \(d_s(v)\le T\) 的区域与边交点 | Dijkstra + 边截断 | \(O((V+E)\log V)\) |
| 最近设施点 | 设施集 \(F\)、需求集 \(D\) | 各需求到最近设施的距离与归属 | 多源 Dijkstra（超级源） | \(O((V+E)\log V)\) |
| P-中位 | 候选集 \(F\)、需求权重、\(p\) | 最小化 \(\sum w_i d(i,S)\) | Teitz–Bart 交换启发式 | 每轮 \(O(p|F||D|)\) |
| 最大覆盖 | 候选集 \(F\)、阈值 \(T\)、\(p\) | 最大化 \(T\) 内覆盖权重 | 次模贪心（\(1-1/e\) 近似） | \(O(p|F||D|)\) |

**程序 10-12 服务区、最近设施点与边交点（共用 Dijkstra）**

```python
import heapq

# 无向带权路网：0,3,5,6 为需求点；1,2,4 为候选设施
EDGES = [
    (0, 1, 4), (0, 2, 6), (1, 2, 3), (1, 3, 7),
    (2, 3, 5), (2, 5, 9), (3, 4, 4), (3, 5, 6),
    (4, 5, 3), (4, 6, 5), (5, 6, 4),
]
FACILITIES = {1, 2, 4}
DEMANDS = {0: 10, 3: 20, 5: 15, 6: 12}
T = 8

def build_adj(n, edges):
    adj = [[] for _ in range(n)]
    for u, v, w in edges:
        adj[u].append((v, w))
        adj[v].append((u, w))
    return adj

def dijkstra(adj, sources):
    """多源 Dijkstra：sources 为 {节点: 初始距离}，返回 (距离, 前驱节点)。"""
    dist = {v: float('inf') for v in range(len(adj))}
    prev = {}
    heap = []
    for s, d0 in sources.items():
        dist[s] = d0
        heapq.heappush(heap, (d0, s))
    while heap:
        d, u = heapq.heappop(heap)
        if d > dist[u]:
            continue
        for v, w in adj[u]:
            nd = d + w
            if nd < dist[v]:
                dist[v] = nd
                prev[v] = u
                heapq.heappush(heap, (nd, v))
    return dist, prev

if __name__ == '__main__':
    adj = build_adj(7, EDGES)
    ds, _ = dijkstra(adj, {0: 0})                    # 服务区：式 (10-7)
    reachable = sorted(v for v, d in ds.items() if d <= T)
    cuts = []
    for u, v, w in EDGES:                            # 边截断：式 (10-8)
        if ds[u] <= T < ds[u] + w:
            cuts.append((u, v, round((T - ds[u]) / w, 3)))
        if ds[v] <= T < ds[v] + w:
            cuts.append((v, u, round((T - ds[v]) / w, 3)))
    print('T =', T, '可达节点:', reachable)
    print('等时圈边交点 (起点, 终点, 比例 λ):', cuts)
    df, pf = dijkstra(adj, {f: 0 for f in FACILITIES})  # 超级源：式 (10-9)
    print('最近设施点 (需求点: 距离 / 归属设施):')
    for i in DEMANDS:
        print(f'  {i}: {df[i]} / {pf[i]}')
```

**逐步讲解**：

1. `dijkstra` 接受任意初始距离字典，因此单源、服务区与多源三种调用共用同一份代码；`if d > dist[u]: continue` 跳过过期堆项，是优先队列实现 Dijkstra 的必要写法。
2. 服务区先筛出 \(d_s(v)\le T\) 的顶点，再逐边检查式 (10-8) 的截断条件。注意必须**双向**检查，因为边是无向的而 \(d_s(u)\)、\(d_s(v)\) 一般不相等；切出的交点序列才是等时圈的多边形顶点。
3. 多源调用把所有设施以距离 0 入队，这正是式 (10-9) 虚拟超级源的等价实现；`prev[i]` 沿前驱回溯到距离为 0 的节点即为最近设施。若设施有差异化的初始成本（如已有站点的排队时间），只需把 0 换成对应初始值。

**程序 10-13 P-中位交换启发式与最大覆盖贪心**

```python
from itertools import combinations

FACILITIES = [1, 2, 4]
DEMANDS = {0: 10, 3: 20, 5: 15, 6: 12}
DIST = {  # 由程序 10-12 的多源结果整理，d(i, f)
    0: {1: 4, 2: 6, 4: 13},
    3: {1: 7, 2: 5, 4: 4},
    5: {1: 11, 2: 9, 4: 3},
    6: {1: 16, 2: 14, 4: 5},
}
T = 8

def p_median_cost(S):
    return sum(w * min(DIST[i][f] for f in S) for i, w in DEMANDS.items())

def p_median_teitz_bart(p, starts=None):
    """式 (10-10)：局部搜索交换，返回 (最优集, 成本)。"""
    starts = starts or [set(c) for c in combinations(FACILITIES, p)]
    best_S, best_c = None, float('inf')
    for S0 in starts:
        S = set(S0)
        while True:
            improved = False
            for out_f in list(S):
                for in_f in set(FACILITIES) - S:
                    cand = (S - {out_f}) | {in_f}
                    c = p_median_cost(cand)
                    if c + 1e-9 < p_median_cost(S):
                        S, improved = cand, True
            if not improved:
                break
        c = p_median_cost(S)
        if c < best_c:
            best_S, best_c = S, c
    return best_S, best_c

def max_coverage(weights, dist, p, T):
    """式 (10-11)：次模贪心，返回 (选中设施, 覆盖权重, 各步边际增益)。"""
    S, covered, gains = [], set(), []
    for _ in range(p):
        best_f, best_gain = None, -1
        for f in FACILITIES:
            if f in S:
                continue
            gain = sum(w for i, w in weights.items()
                       if i not in covered and dist[i][f] <= T)
            if gain > best_gain:
                best_f, best_gain = f, gain
        S.append(best_f)
        gains.append(best_gain)
        covered |= {i for i in weights if dist[i][best_f] <= T}
    return S, sum(weights[i] for i in covered), gains

if __name__ == '__main__':
    S, cost = p_median_teitz_bart(2)
    print('P-中位 (p=2) 最优集:', sorted(S), '加权总成本:', cost)
    best = min((p_median_cost(set(c)), sorted(c))
               for c in combinations(FACILITIES, 2))
    print('穷举校验:', best)
    S2, cov, gains = max_coverage(DEMANDS, DIST, 2, T)
    print('最大覆盖 (p=2, T=%d) 选中:' % T, S2, '覆盖权重:', cov, '边际增益:', gains)
```

**逐步讲解**：

1. `DIST` 由程序 10-12 的多源 Dijkstra 预先算出，体现"最短路径是选址的底座"；实际工程中若候选设施很多，可缓存 \(d(i,f)\) 矩阵避免重复计算。
2. `p_median_teitz_bart` 从所有 \(\binom{|F|}{p}\) 个初始集出发（小规模可穷举起点，大规模则随机取若干起点），每轮遍历全部"换出一个、换入一个"的邻域解，直到局部无改进；由于成本单调下降且解空间有限，必然终止。算例中与穷举结果一致，说明该局部搜索找到了全局最优。
3. `max_coverage` 每步按式 (10-11) 的边际增益 \(\Delta(f\mid S)\) 选择设施，并只把新覆盖的需求计入增益（避免重复计数），这正是次模贪心的标准实现；`gains` 单调不增，直观印证次模性。

![图 10-13 P-中位与最大覆盖的评价视角对比](images/ch10_facility_location.png)

图 10-13 显示，在程序给定的权重与阈值下，两种目标恰好都选中设施 \(\{1,4\}\)，但它们的评价量完全不同：P-中位的加权总成本为 225，最大覆盖在 \(T=8\) 下覆盖权重为 57。若把需求点 6 的权重提高或把 \(T\) 调小，两类问题的解往往分化——这正说明"平均效率"与"底线覆盖"是两种不同的规划价值取向。

### 10.4.3 最大流与最小割

当网络带有**通行容量**时（如道路通行能力、供水管网流量、物流运力），需要回答"从源点 \(s\) 到汇点 \(t\) 最多能输送多少"。设每条有向边 \((u,v)\) 有非负容量 \(c(u,v)\)，流 \(f(u,v)\) 满足容量约束

\[
0\le f(u,v)\le c(u,v),\tag{10-12}
\]

与中间节点的流守恒

\[
\sum_{u:(u,v)\in E} f(u,v)=\sum_{w:(v,w)\in E} f(v,w),\qquad v\ne s,t.\tag{10-13}
\]

把顶点集划分为含 \(s\) 的 \(S\) 与含 \(t\) 的 \(\bar S\)，称跨越割的容量和 \(c(S,\bar S)=\sum_{u\in S,\,v\in\bar S}c(u,v)\) 为一个**割容量**。由于流守恒，任意流值等于跨越任一割的净流量，故 \(|f|\le c(S,\bar S)\)；**最大流最小割定理**进一步断言等号可以同时达到：

\[
\max_{f}|f|=\min_{(S,\bar S)} c(S,\bar S).\tag{10-14}
\]

这一定理不仅给出算法终止判据，也有直接 GIS 意义：最小割的边集正是路网或管网的**瓶颈断面**，加固这些边才能提升整体通行能力。

**Edmonds–Karp 算法**用 BFS 在**残量网络**中寻找最短增广路：残量边 \(r(u,v)=c(u,v)-f(u,v)\)，并在反向保留 \(r(v,u)=f(u,v)\) 以便"退回"已用流量。沿增广路增广 \(\Delta=\min r(u,v)\) 后更新正反向残量；当 BFS 无法到达 \(t\) 时，当前能从 \(s\) 到达的顶点集即构成最小割的 \(S\) 侧。每次增广至少饱和一条割边，增广轮数 \(O(VE)\)，每轮 BFS 为 \(O(E)\)，总复杂度 \(O(VE^2)\)。

**程序 10-14 Edmonds–Karp 最大流与最小割恢复**

```python
from collections import deque

# 经典容量网络：0 为源 s，5 为汇 t
CAP = [
    (0, 1, 16), (0, 2, 13), (1, 2, 10), (2, 1, 4),
    (1, 3, 12), (2, 4, 14), (3, 2, 9), (4, 3, 7),
    (3, 5, 20), (4, 5, 4),
]

def reachable(cap, s, t):
    seen, q = {s}, deque([s])
    while q:
        u = q.popleft()
        for v, c in enumerate(cap[u]):
            if c > 0 and v not in seen:
                seen.add(v)
                q.append(v)
    return t in seen

def edmonds_karp(n, s, t, edges):
    """式 (10-14)：返回 (最大流值, 最小割 S 侧顶点集, 割边)。"""
    cap = [[0] * n for _ in range(n)]
    for u, v, c in edges:
        cap[u][v] += c
    flow = 0
    while True:
        prev = [-1] * n
        prev[s] = s
        q = deque([s])
        while q and prev[t] < 0:
            u = q.popleft()
            for v in range(n):
                if prev[v] < 0 and cap[u][v] > 0:
                    prev[v] = u
                    q.append(v)
        if prev[t] < 0:
            break
        delta = float('inf')
        v = t
        while v != s:
            u = prev[v]
            delta = min(delta, cap[u][v])
            v = u
        v = t
        while v != s:
            u = prev[v]
            cap[u][v] -= delta
            cap[v][u] += delta
            v = u
        flow += delta
    S_side = {v for v in range(n) if v == s or reachable(cap, s, v)}
    cut_edges = [(u, v, c) for u, v, c in edges if u in S_side and v not in S_side]
    return flow, S_side, cut_edges

if __name__ == '__main__':
    f, S_side, cut = edmonds_karp(6, 0, 5, CAP)
    print('最大流:', f)
    print('最小割 S 侧:', sorted(S_side))
    print('最小割边与容量:', cut, '割容量:', sum(c for _, _, c in cut))
```

**逐步讲解**：

1. `cap[u][v]` 同时承载正向剩余容量与反向已用流量（初始反向为 0），因此一次增广只需两句 `cap[u][v] -= delta; cap[v][u] += delta` 即完成残量更新，无需单独维护流矩阵。
2. BFS 按边数最短寻找增广路，这是 Edmonds–Karp 区别于一般 Ford–Fulkerson 的关键：它保证增广轮数为 \(O(VE)\)，不会因不合理选路而长时间不收敛。
3. 算法结束时从 \(s\) 出发在残量网络中仍可达的顶点构成最小割 \(S\) 侧；因 \(t\) 不可达，所有从 \(S\) 到 \(\bar S\) 的原边都已饱和，故其容量和等于最大流值，式 (10-14) 的等号在程序中可直接核验。

![图 10-14 最大流最小割与瓶颈断面](images/ch10_max_flow.png)

## 常见误区与自检清单

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 用 Dijkstra 处理负权边 | 贪心的前提被破坏，须改用 Bellman-Ford 或 SPFA | 10.3.1 |
| 认为 A* 一定比 Dijkstra 快 | 启发函数不可采纳时会失去最优性；\(h\equiv0\) 时即退化为 Dijkstra | 10.3.2 |
| 用 Floyd-Warshall 求单源最短路 | 它是全源算法，代价 \(O(V^3)\)，大图不划算 | 10.3.5 |
| 把最小生成树当成最短路 | MST 保证连通总成本最小，不保证任意两点之间最短 | 10.2 |
| 认为选址问题可用贪心求得最优 | P-中位是 NP-难，贪心有近似比保证但通常不是最优 | 10.4.2 |
| 把最大流理解为“最短路之和” | 流量可以分流与并行，最小割才刻画瓶颈 | 10.4.3 |

## 本章小结

本章按“遍历—最小生成树—最短路径—网络分析专题”组织了网络分析的核心算法。DFS 与 BFS 借助 `visited` 避免环路死循环，邻接表下均为 \(O(V+E)\)；BFS 按层扩散，首次发现即给出无权图最少边数路径。最小生成树以割性质与环性质为理论支柱：Prim 每步选横跨当前割的最小权边（\(O((V+E)\log V)\)），Kruskal 按边权升序并用并查集跳过成环边（\(O(E\log E)\)），二者分别适合稠密与稀疏图。最短路径方面，Dijkstra 的非负权贪心由反证与跨割松弛证明（式见 10.3.1，\(O((V+E)\log V)\)）；A* 以 \(f=g+h\) 引导搜索，一致性经望远镜求和蕴含可采纳性（式 (10-1)），并保证图搜索最优；Bellman-Ford 由动态规划递推式 (10-3) 在 \(V-1\) 轮后收敛并据第 \(V\) 轮可否松弛检测负权环，SPFA 以队列减少无效松弛；全源问题中 Floyd-Warshall 按式 (10-4) 逐步放开中转点（\(k\) 必须在最外层），重复 Dijkstra 适用于非负权稀疏图，Johnson 通过式 (10-5)(10-6) 的势能重赋权将含负权边转化为非负权问题。最后将上述算法用于 GIS 业务：服务区以式 (10-7)(10-8) 筛可达节点并按比例截断边生成等时圈，最近设施点借虚拟超级源由式 (10-9) 一次多源 Dijkstra 求出全部归属；P-中位（式 (10-10)）以 Teitz–Bart 交换最小化加权总成本，最大覆盖（式 (10-11)）借次模贪心获得 \(1-1/e\) 近似；最大流最小割定理（式 (10-14)）与 Edmonds–Karp 算法则揭示路网与管网的瓶颈断面。

## 关键术语与缩略语

| 中文术语 | 英文 | 释义 |
| :--- | :--- | :--- |
| 深度优先搜索 | Depth-First Search (DFS) | 沿一条分支深入再回溯的遍历 |
| 广度优先搜索 | Breadth-First Search (BFS) | 按距离分层扩散的遍历 |
| 最小生成树 | Minimum Spanning Tree (MST) | 含全部顶点且边权和最小的树 |
| 割 / 横跨边 | Cut / Crossing Edge | 顶点集二分及端点分属两侧的边 |
| 割性质 / 环性质 | Cut Property / Cycle Property | MST 正确性的两条基础性质 |
| 并查集 | Union-Find / Disjoint Set Union | 维护连通分量的数据结构 |
| 反阿克曼函数 | Inverse Ackermann Function \(\alpha(V)\) | 并查集均摊复杂度的近常数因子 |
| 松弛 | Relaxation | 用新路径尝试缩短距离估计 |
| 可采纳性 | Admissibility | 启发函数低估真实剩余代价 |
| 一致性 | Consistency / Monotonicity | \(h(u)\le w(u,v)+h(v)\)，蕴含可采纳性 |
| 负权环 | Negative Cycle | 总权为负的回路，使最短路径无定义 |
| 全源最短路径 | All-Pairs Shortest Paths (APSP) | 求任意两点间的最短距离 |
| 势能重新赋权 | Johnson's Reweighting | 用最短路势能消除负权边 |
| 服务区 / 等时圈 | Service Area / Isochrone | 从源点出发累计成本不超过阈值的网络区域 |
| 虚拟超级源 | Super-Source | 以零权边连接全部设施，把多源最短路化为单源问题 |
| P-中位问题 | \(p\)-Median Problem | 选 \(p\) 个设施使加权总出行成本最小 |
| 最大覆盖问题 | Maximum Coverage Problem | 选 \(p\) 个设施使阈值内覆盖的需求权重最大 |
| 次模性 | Submodularity | 边际收益随已选集合增大而不增的性质，保证贪心近似界 |
| 最大流最小割 | Max-Flow Min-Cut | 网络最大流量等于分离源汇的最小割容量 |
| 残量网络 | Residual Network | 由正向剩余容量与反向可退回流量构成的有向网络 |

## 本章参考文献

[1] CORMEN T H, LEISERSON C E, RIVEST R L, et al. Introduction to Algorithms[M]. 4th ed. Cambridge, MA: MIT Press, 2022.

[2] HART P E, NILSSON N J, RAPHAEL B. A formal basis for the heuristic determination of minimum cost paths[J]. IEEE Transactions on Systems Science and Cybernetics, 1968, 4(2): 100-107.

[3] BELLMAN R E. On a routing problem[J]. Quarterly of Applied Mathematics, 1958, 16(1): 87-90.

[4] FLOYD R W. Algorithm 97: Shortest path[J]. Communications of the ACM, 1962, 5(6): 345.

[5] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[6] DIJKSTRA E W. A note on two problems in connexion with graphs[J]. Numerische Mathematik, 1959, 1(1): 269-271.

[7] PRIM R C. Shortest connection networks and some generalizations[J]. Bell System Technical Journal, 1957, 36(6): 1389-1401.

[8] KRUSKAL J B. On the shortest spanning subtree of a graph and the traveling salesman problem[J]. Proceedings of the American Mathematical Society, 1956, 7(1): 48-50.

[9] JOHNSON D B. Efficient algorithms for shortest paths in sparse networks[J]. Journal of the ACM, 1977, 24(1): 1-13.

[10] HAKIMI S L. Optimal locations of switching centers and the absolute centers and medians of a graph[J]. Operations Research, 1964, 12(3): 450-459.

[11] CHURCH R, REVELLE C. The maximal covering location problem[C]//Papers of the Regional Science Association. 1974, 32: 101-118.

[12] EDMONDS J, KARP R M. Theoretical improvements in algorithmic efficiency for network flow problems[J]. Journal of the ACM, 1972, 19(2): 248-264.

## 插图说明

图 10-6、图 10-12～图 10-14 为本书自绘；其余插图整理自课程材料，出版前需核实原始来源与版权授权，必要时重绘并标注图源。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【进阶】证明虚拟超级源以零权边连接全部设施后，一次多源 Dijkstra 的距离标号恰为式 (10-9) 的最近设施距离。
2. 【进阶】说明最大覆盖目标函数为何满足次模性，并据此解释贪心算法 \(1-1/e\) 近似界的来源；比较其与 P-中位目标在规划意义上的差别。
3. 【进阶】由流守恒推导任意可行流值不超过任一 \(s\)-\(t\) 割容量，并说明 Edmonds–Karp 结束时残量网络中 \(s\) 的可达集为何就是最小割的 \(S\) 侧。
4. 【基础】若把多源 Dijkstra 的初始队列改为只压入第一个设施、其余设施按普通顶点处理，得到的距离标号与式 (10-9) 相比会偏大还是偏小？为什么？

### 诊断题（找错）

1. 【进阶】某同学用 A\* 计算“最快的驾车路线”，边权是行驶时间（分钟），启发函数却用“直线距离（米）”直接比较。代码在相距很近的两点间测试正常，但在跨城查询中给出了一条**明显更慢**的路线。请完成：(a) 说明单位不一致为何破坏可采纳性（admissibility）；(b) 用下面的 3 点算例算出它的返回值与最优值（A→B 直连 3 min；A→C 1 min、C→B 1 min；C 位于 A、B 之间、距 B 100 m）；(c) 给出修正后的启发函数，并说明它必须满足的两个条件；(d) 若把 `speed_kmh` 设得过大，会发生什么。

```python
import heapq, math

def astar(adj, src, dst, xy):
    """adj[u] = [(v, 行驶时间 min)]；xy[u] = (x, y)，单位为米"""
    def h(u):
        (x1, y1), (x2, y2) = xy[u], xy[dst]
        return math.hypot(x2 - x1, y2 - y1)          # 单位是米，却当作分钟参与比较

    g = {src: 0.0}
    pq = [(h(src), src)]
    while pq:
        f, u = heapq.heappop(pq)
        if u == dst:
            return g[u]
        for v, w in adj[u]:
            ng = g[u] + w
            if ng < g.get(v, float('inf')):
                g[v] = ng
                heapq.heappush(pq, (ng + h(v), v))
    return float('inf')
```

> 提示：启发函数的量纲必须与边权相同（都以分钟计，即“直线距离 ÷ 该路网可能的最大速度”），且必须满足 \(h(\text{dst})=0\) 与一致性 \(h(u)\le w(u,v)+h(v)\)；先判断本算例中 \(h(C)=100\) 与 C 的真实剩余时间 1 min 的大小关系。

### 开放设计题

1. 【挑战】◆ 某市要划定“15 分钟社区生活圈”：从任意居住用地出发，步行 15 分钟内能否到达社区卫生服务站、菜市场与小学。请给出技术方案并论证：(a) 网络如何建（步道、过街天桥、小区内部道路是否入网，路口转向代价如何设）；(b) 用多源 Dijkstra 还是等时圈插值，阈值是“时间”还是“距离”，为什么；(c) 服务区结果如何从“离散路口”变成“连续面”（泰森多边形、栅格距离场还是缓冲区求并），各自的误差来源是什么；(d) 如何表达结果的不确定性（步行速度差异、路口等待、数据缺失）；(e) 若要把 15 分钟扩展到 30 分钟并与公交网络叠加，模型应如何修改。

### 上机实验题

1. 【基础】用 Python 字典构建一个含 5 个节点的无向图，分别用递归 DFS 与显式栈 DFS 遍历，比较输出顺序与栈深度。
2. 【进阶】在同一张含 20 个节点的随机连通图上，实现 Prim 与 Kruskal，验证输出最小生成树的总权重一致，并对比运行时间。
3. 【进阶】实现 Dijkstra 与 A*，分别使用“恒为 0”和“直线距离除以最大速度”两种启发函数，统计 A* 扩展顶点数，验证所得路径长度相同。
4. 【进阶】构造一个含负权边的图，分别用 Dijkstra 与 Bellman-Ford 求解，观察 Dijkstra 给出错误结果，并解释其贪心失效的原因。
5. 【进阶】实现 SPFA，在含负权环的图上验证其能正确报告负权环，并统计各顶点的入队次数。
6. 【基础】手动推导 Floyd-Warshall 在 \(k=1\) 时的矩阵变化过程，并验证若把 \(k\) 放在内层，结果会出错。
7. 【挑战】对同一张含负权边但无负权环的稀疏图，分别用 Floyd-Warshall 与 Johnson 算法求全源最短路径，验证结果一致并比较运行时间。
8. 【挑战】把诊断题的 A\* 修正为“时间权 + 时间启发”，在 1 万个节点的合成路网上统计扩展顶点数；再把启发函数故意换回“欧氏距离（米）”，重复实验并记录返回路径的时间偏差，量化“不可采纳启发”的代价。
