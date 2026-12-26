# 第6章 空间索引

**【开篇情境：数据库为什么“扫了全表”】**

把 500 万条 POI 导入 PostGIS 后执行“查询这个矩形框内的加油站”，若不建空间索引，执行计划显示 `Seq Scan`——逐行检查，几秒到几十秒；建好 GiST 空间索引后，同一查询常在几十毫秒内返回。

差别源自一个朴素事实：**空间数据没有天然的一维顺序**。按 X 排序，Y 就乱了；按“先 X 后 Y”组合排序，矩形查询只能用到前缀，索引选择性急剧下降。本章因此先讲“过滤—精炼”两阶段思想，再依次剖析 k-d 树、点四叉树与 R 树：它们用不同方式给二维空间“人为制造顺序”，把“扫描全部”变成“只看少数”。

**【本章导读】**

在没有索引的数据库中查找数据，如同在没有目录的字典中逐页翻找。传统关系型数据库以 B 树解决一维数据的快速查找，但在二维乃至多维的地理空间中，B 树难以直接适用。本章讨论空间索引的核心思想——过滤与精炼，介绍二叉查找树作为基础结构，重点剖析面向点数据的 k-d 树、点四叉树，以及面向点、线、面通用对象的 R 树，逐一展开它们的构建、范围查询与最近邻查询算法，最后给出工程选型依据。

**【学习目标】**

学完本章后，应能够：
1. **理解**一维 B 树在多维空间失效的原因，以及“过滤—精炼”两阶段策略的意义；
2. **理解**二叉查找树的退化条件与平衡化动机；
3. **掌握**平衡 k-d 树的构建方法（中位数分割）与矩形、圆形范围查询的剪枝逻辑；
4. **掌握** k-d 树最近邻查询中基于超平面距离的剪枝条件；
5. **理解**点四叉树的构建方式与矩形、圆形范围查询及最近邻查询的象限剪枝条件；
6. **掌握** R 树以 MBR 层次分组的结点结构、插入时的面积增量选择、二次分裂与向上调整 MBR 的完整性要求；
7. **掌握** R 树范围查询与最近邻查询的剪枝条件，了解 R\* 树、Hilbert R 树、STR 批量加载与 GiST 的工程定位；
8. **能根据**数据类型（点、线、面）、更新频率与查询类型，在 k-d 树、四叉树与 R 树之间作出选型；
9. **了解**矢量瓦片（MVT）以瓦片网格、图层与要素包围盒构成的三级索引，以及量化、增量与之字形编码在压缩体积中的作用。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 为什么 B 树不行？ | 6.1.1 | 二维数据没有全序；多维范围查询的选择性骤降 |
| 索引到底怎么工作？ | 6.1.2、6.1.3 | 过滤（包围盒）→ 精炼（精确几何）；并受磁盘 I/O 约束 |
| 点数据用什么结构？ | 6.3、6.4 | k-d 树（中位数分割）与点四叉树；剪枝靠距离下界 |
| 线面数据用什么结构？ | 6.5 | R 树：MBR 层次分组、按面积增量插入、二次分裂 |
| 工程中怎么选？ | 6.6 | 看数据类型、更新频率与查询类型 |
| Web 地图上的矢量数据靠什么索引？ | 6.7 | z/x/y 网格 + 图层 + bbox；量化与增量编码压缩体积 |

## 6.1 空间索引概述

### 6.1.1 一维索引的局限

关系型数据库中的 B 树（或 B+ 树）面向**一维良序数据**设计，其前提是任意两个元素均可比较大小。地理数据具有多维特征（至少包含 X、Y 两个维度），点 \(A(1,10)\) 与点 \(B(10,1)\) 之间不存在自然的全序关系。若强行以组合字段（先 X 后 Y）建立索引，对“查询某矩形范围内所有点”这类多维范围查询，索引的选择性会显著下降。**定量推导**：设 \(n\) 个点均匀分布在边长为 \(L\) 的正方形区域内，查询窗口为 \(W\times H\)，理想的选择率（命中比例）为

\[
\sigma_{\text{opt}}=\frac{WH}{L^2}. \tag{6-1}
\]

若按 X 建立一维索引，查询必须先取出 \(X\in[x_1,x_2]\) 的整条竖带，其宽度为 \(W\)，需扫描的记录比例为 \(\sigma_{x}=W/L\)，随后再按 Y 逐一过滤。二者之比为

\[
\frac{\sigma_{x}}{\sigma_{\text{opt}}}=\frac{L}{H}. \tag{6-2}
\]

当 \(H\ll L\)（狭长矩形查询）时，式 (6-2) 表明一维索引需多读 \(L/H\) 倍的记录，例如 \(H=L/100\) 时多读约 100 倍。这说明按 X 排序后 Y 方向相邻的点在索引中可能相距很远，一维全序无法同时剪枝两个维度。

需注意，本节讨论的 B 树是**多路平衡查找树**（面向磁盘 I/O 优化），与 6.2 节的二叉查找树（BST，每个节点最多两个子节点）并非同一结构；但二者都建立在“按关键码有序比较以剪枝”的思想之上。

### 6.1.2 过滤与精炼

空间索引的通用策略是**过滤与精炼（Filter and Refine）**：

1. **过滤**：以简单的几何形状——通常是**最小外接矩形（MBR）**——概括复杂地理实体。MBR 只需两个坐标即可表示，比较代价极低。若两个 MBR 不相交，则其对应的几何对象必然不相交；若 MBR 相交，则几何对象**可能**相交，需进入精炼阶段。
2. **精炼**：对过滤阶段得到的候选对象，逐一进行精确的几何关系计算。

这一两阶段结构将昂贵的几何运算限制在少量候选对象上，是空间索引提升效率的根本机制。**正确性证明**：记对象 \(G\) 的最小外接矩形为 \(\mathrm{MBR}(G)\)，则 \(G\subseteq\mathrm{MBR}(G)\)。若 \(G_1\cap G_2\ne\varnothing\)，取 \(p\in G_1\cap G_2\)，由 \(p\in \mathrm{MBR}(G_1)\) 且 \(p\in \mathrm{MBR}(G_2)\) 得

\[
G_1\cap G_2\ne\varnothing\ \Longrightarrow\ \mathrm{MBR}(G_1)\cap\mathrm{MBR}(G_2)\ne\varnothing. \tag{6-3}
\]

即 MBR 相交是对象相交的**必要不充分条件**：MBR 不相交时可安全排除（无漏检），MBR 相交时进入精炼阶段作精确判定（无误报）。设候选集大小为 \(C\)、真实命中数为 \(m\)，则过滤率 \(\eta=1-C/n\) 越高，精炼阶段需做的昂贵几何运算越少。

### 6.1.3 磁盘 I/O 的现实约束

内存访问一次约数十纳秒，磁盘访问一次约数毫秒，二者相差数个数量级。对于包含百万条记录的数据表，若逐条读取，I/O 次数与记录数同阶；而树形索引可将检索路径缩短至树高量级。**树高推导**：设索引节点扇出为 \(f\)（一个磁盘页可容纳 \(f\) 个索引项），满树高度为 \(h\) 时可索引约 \(f^h\) 条记录，故

\[
h=\left\lceil\log_f n\right\rceil. \tag{6-4}
\]

例如 \(n=10^6\)、每页 4 KB、每项 40 B 时 \(f\approx 100\)，由式 (6-4) 得 \(h=3\)，即从根节点到叶节点只需约 3 次磁盘 I/O（根节点常驻内存时更少），相较全表扫描的 \(10^6\) 次读取有数量级提升。这是空间索引在工程上不可替代的原因。

![图 6-1 一维索引的多维失效与 k-d 树空间剪枝](images/ch06_kd_pruning.png)

## 6.2 二叉查找树（BST）

### 6.2.1 定义与退化

**定义**：对于树中任意节点，若其左子树不空，则左子树上所有节点的值均**不大于**该节点；若右子树不空，则右子树上所有节点的值均**不小于**该节点；其左、右子树也分别为二叉查找树。采用“不大于/不小于”可妥善处理重复键值。

**理想情况的递推**：若每次分割均使左右子树规模大致为 \(n/2\)，查找的比较次数满足

\[
T(n)=T\!\left(\frac{n}{2}\right)+O(1)=\Theta(\log_2 n). \tag{6-5}
\]

**退化情况**：若按递增顺序依次插入 \(1,2,3,\dots,n\)，每个新节点均成为前一节点的右子节点，树退化为链表，\(T(n)=T(n-1)+O(1)=\Theta(n)\)。

### 6.2.2 平衡化

为避免退化，现代数据库与索引结构采用自平衡机制，如 AVL 树（左右子树高度差不超过 1）或红黑树。**AVL 树高上界的递推推导**：记高度为 \(h\) 的 AVL 树所含节点数的最小值为 \(N(h)\)。由平衡条件，其两棵子树高度至少为 \(h-1\) 与 \(h-2\)，故

\[
N(h)=N(h-1)+N(h-2)+1,\qquad N(1)=1,\ N(2)=2. \tag{6-6}
\]

令 \(F_1=F_2=1\) 为 Fibonacci 数列，由归纳法可得 \(N(h)=F_{h+2}-1\)。又 \(F_{h+2}\ge \varphi^{h}/\sqrt5\)（\(\varphi=(1+\sqrt5)/2\approx1.618\)），于是 \(n\ge N(h)\) 给出

\[
h\le \log_{\varphi}\!\bigl(\sqrt5\,(n+1)\bigr)\approx 1.44\log_2(n+2). \tag{6-7}
\]

式 (6-7) 严格保证了 AVL 树高为 \(O(\log n)\)。BST 本身及平衡化技术是理解 k-d 树等空间索引结构的基础，但 BST 不能直接用于二维点检索。

![图 6-2 树、二叉树与平衡二叉树（AVL）](images/ch06_s011_image3_png.png)

![图 6-3 平衡树与非平衡树示例](images/ch06_s012_image4_png.png)

**空间数据的二叉树结构**：将空间对象按某种一维排序键（如坐标、Morton 码）组织为二叉树，可以支持一维检索，但仍难以直接支持二维区域查询；这正是 k-d 树等空间索引要解决的问题。配套电子资源对应章节另给出 AVL 平衡二叉查找树与空间点二叉树的示例实现。

**程序 6-1 二叉查找树的节点与查找**
```python
class TreeNode:
    def __init__(self, val):
        self.val = val
        self.left = None
        self.right = None

def search_bst(root, target):
    current = root
    while current is not None:
        if target == current.val:
            return True
        elif target < current.val:
            current = current.left
        else:
            current = current.right
    return False
```

## 6.3 k-d 树

k-d 树是 BST 在多维空间的扩展：每一层选择一个维度进行分割，各维度按深度轮流使用。为保证查询效率，建树时取当前维度上的中位数作为分割点，使左右子树规模大致相等，树高维持在 \(O(\log n)\)。

### 6.3.1 平衡 k-d 树的构建

**算法步骤**：
1. 当前深度 `depth` 对应的分割维度 `axis = depth % k`（二维时 `axis = depth % 2`）。
2. 对当前点集按 `axis` 维度排序，取中位数位置的点作为当前节点。
3. 中位数左侧点集递归构建左子树，右侧点集递归构建右子树。

**复杂度推导**：因每层均取中位数，子树规模减半，由式 (6-5) 树高 \(h=\Theta(\log n)\)。若每层都对当前点集排序，第 \(j\) 层共有 \(2^j\) 个规模约为 \(n/2^j\) 的子集，该层排序总代价为 \(2^j\cdot O\!\bigl(\frac{n}{2^j}\log\frac{n}{2^j}\bigr)=O(n(\log n-j))\)；对 \(j=0,\dots,\log n\) 求和得建树总时间

\[
\sum_{j=0}^{\log n}O\bigl(n(\log n-j)\bigr)=O\bigl(n\log^2 n\bigr). \tag{6-8}
\]

若改用线性时间中位数选择（Quickselect，期望 \(O(n)\)）替代全排序，每层代价 \(O(n)\)，总时间可降至 \(O(n\log n)\)。

**程序 6-2 平衡 k-d 树的递归构建**
```python
class KDNode:
    def __init__(self, point, left=None, right=None):
        self.point = point
        self.left = left
        self.right = right

def build_kd_tree(points, depth=0):
    if not points:
        return None
    axis = depth % 2
    points.sort(key=lambda p: p[axis])
    median_idx = len(points) // 2
    return KDNode(
        point=points[median_idx],
        left=build_kd_tree(points[:median_idx], depth + 1),
        right=build_kd_tree(points[median_idx + 1:], depth + 1)
    )
```

### 6.3.2 矩形范围查询

给定查询矩形 \(R = [min_x, max_x] \times [min_y, max_y]\)，从根节点开始递归检索。在每一节点处，根据该节点的分割维度与分割值，判断查询矩形是否**完全位于分割线一侧**。若是，则另一侧子树不可能包含落入矩形的点，可以剪枝；否则需检索两侧。

**剪枝的关键**：在每一节点处必须**独立判断左右两侧是否与查询矩形可能相交**，仅递归可能相交的一侧；若因矩形跨越分割线而两侧均可能相交，才递归两侧。若只在“整体被剪枝”与“两侧全遍历”之间二选一，则只要根节点未被剪枝，整棵树都会被遍历，剪枝机制形同虚设。

**区间相交条件的推导**：左子树位于半平面 \((-\infty,s]\)、右子树位于 \([s,+\infty)\)。一维区间 \([a,b]\) 与 \([c,d]\) 相交的充要条件为 \(a\le d\) 且 \(c\le b\)（即 \(\max(a,c)\le\min(b,d)\)）。取 \([a,b]=[x_{\min},x_{\max}]\)、\(c=-\infty,d=s\) 得左子树需访问当且仅当 \(x_{\min}<s\)；取 \([c,d]=[s,+\infty)\) 得右子树需访问当且仅当 \(x_{\max}\ge s\)。这正是程序 6-3 中两个独立 `if` 的来源。二维矩形查询的平均访问节点数为 \(O(\sqrt n+m)\)（\(m\) 为命中点数）：只有与查询矩形边界相交的分割区域才会导致双侧递归，其规模与边界长度乘 \(\sqrt n\) 同阶。

**程序 6-3 k-d 树矩形范围查询**
```python
def range_query(node, rect, depth=0):
    if node is None:
        return []
    min_x, max_x, min_y, max_y = rect
    axis = depth % 2
    result = []

    # 检查当前节点是否落入查询矩形
    if min_x <= node.point[0] <= max_x and min_y <= node.point[1] <= max_y:
        result.append(node.point)

    # 判断左右子树是否可能与查询矩形相交
    # 左子树在 axis 维上的坐标 < node.point[axis]
    # 右子树在 axis 维上的坐标 >= node.point[axis]
    if axis == 0:
        if min_x < node.point[0]:
            result += range_query(node.left, rect, depth + 1)
        if max_x >= node.point[0]:
            result += range_query(node.right, rect, depth + 1)
    else:
        if min_y < node.point[1]:
            result += range_query(node.left, rect, depth + 1)
        if max_y >= node.point[1]:
            result += range_query(node.right, rect, depth + 1)

    return result
```

### 6.3.3 最近邻查询与超平面剪枝

**剪枝条件推导**：

设当前节点在维度 \(k\) 上以 \(s\) 分割空间，目标点 \(q\) 在该维度上的坐标为 \(q_k\)。目标点到分割超平面的垂直距离为 \(d_{\text{plane}} = |q_k - s|\)。

若当前已知最近距离为 \(r_{\text{best}}\)，考虑分割线另一侧的任意点 \(p\)。由于 \(p\) 位于另一侧，其与 \(q\) 在该维度上的坐标差至少为 \(d_{\text{plane}}\)（当 \(q\) 与 \(p\) 分居分割线两侧时，\(|q_k - p_k| \ge |q_k - s| = d_{\text{plane}}\)）。因此 \(q\) 到 \(p\) 的欧氏距离满足：

\[
d(q, p) \ge |q_k - p_k| \ge d_{\text{plane}}
\]

若 \(d_{\text{plane}} \ge r_{\text{best}}\)，则另一侧不可能存在比当前最近点更近的点，**可以安全剪枝**。**反证法证明**：设另一侧存在 \(p^\*\) 使 \(d(q,p^\*)<r_{\text{best}}\)。因 \(q_k<s\le p^\*_k\)（或 \(p^\*_k\le s<q_k\)），由欧氏距离在每一维上的分量不小于该维坐标差，得

\[
d(q,p^\*)=\sqrt{\sum_{t=1}^{d}(q_t-p^\*_t)^2}\ \ge\ |q_k-p^\*_k|\ \ge\ |q_k-s|=d_{\text{plane}}\ \ge\ r_{\text{best}},
\]

与假设 \(d(q,p^\*)<r_{\text{best}}\) 矛盾，故剪枝不会遗漏真正的最近点。反之，若 \(d_{\text{plane}}<r_{\text{best}}\)，则必须检索另一侧。

**实现要点**：最近邻查询的标准流程是“先深入目标点所在侧的子树，回溯时更新当前最近点，再根据上述条件判断是否检索另一侧”。先访问目标侧可尽早获得较小的 \(r_{\text{best}}\)，从而提高剪枝率。程序 6-4 与程序 6-8 分别给出 k-d 树与点四叉树的最近邻查询实现。

![图 6-4 平衡 k-d 树与点 k-d 树结构](images/ch06_s029_image16_png.png)

**程序 6-4 k-d 树最近邻查询**
```python
import math

def nearest_neighbor(root, target):
    best = [None, float('inf')]

    def search(node, depth):
        if node is None:
            return
        axis = depth % 2

        # 1. 优先深入目标点所在侧
        if target[axis] < node.point[axis]:
            search(node.left, depth + 1)
        else:
            search(node.right, depth + 1)

        # 2. 回溯时更新当前节点
        dist = math.dist(target, node.point)
        if dist < best[1]:
            best[0] = node.point
            best[1] = dist

        # 3. 判断是否需检索另一侧
        plane_dist = abs(target[axis] - node.point[axis])
        if plane_dist < best[1]:
            if target[axis] < node.point[axis]:
                search(node.right, depth + 1)
            else:
                search(node.left, depth + 1)

    search(root, 0)
    return best
```

### 6.3.4 圆形范围查询

圆形范围由圆心 \(p=(x_p,y_p)\) 与半径 \(r\) 定义。与矩形查询类似，在每一节点处根据分割维度 \(axis\) 和分割值 \(s\) 判断：若 \(q_{axis}+r < s\)，则只需检索左子树；若 \(q_{axis}-r > s\)，则只需检索右子树；否则两侧均需检索。若查询圆完全落在以当前节点分割线为中心的“半径条带”内，可对两侧都做剪枝判断。对候选点再用 \((x-x_p)^2+(y-y_p)^2 \le r^2\) 做精确判定（比较平方可避免开方）。

![图 6-5 k-d 树矩形范围查询示例](images/ch06_s033_image17_png.png)

![图 6-6 k-d 树圆形范围查询示例](images/ch06_s036_image18_png.png)

**程序 6-5 k-d 树圆形范围查询与超平面剪枝**

```python
import math

class KDNode:
    def __init__(self, point, axis, left=None, right=None):
        self.point, self.axis, self.left, self.right = point, axis, left, right

def build_kd(points, depth=0):
    if not points:
        return None
    axis = depth % 2
    points = sorted(points, key=lambda p: p[axis])
    mid = len(points) // 2
    return KDNode(points[mid], axis,
                  build_kd(points[:mid], depth + 1),
                  build_kd(points[mid + 1:], depth + 1))

def circle_range_query(node, q, r, out=None):
    """返回所有满足 (x-qx)²+(y-qy)² ≤ r² 的点"""
    if out is None:
        out = []
    if node is None:
        return out
    p = node.point
    dx, dy = p[0] - q[0], p[1] - q[1]
    if dx * dx + dy * dy <= r * r:
        out.append(p)
    # 分割超平面 x=s 或 y=s 到圆心距离为 |q_axis - s|；大于 r 才可剪掉远侧
    dist_to_plane = abs(q[node.axis] - p[node.axis])
    if dist_to_plane <= r:
        circle_range_query(node.left, q, r, out)
        circle_range_query(node.right, q, r, out)
    elif q[node.axis] < p[node.axis]:
        circle_range_query(node.left, q, r, out)
    else:
        circle_range_query(node.right, q, r, out)
    return out

if __name__ == '__main__':
    pts = [(1, 2), (3, 4), (5, 1), (7, 6), (2, 7), (6, 3)]
    print(sorted(circle_range_query(build_kd(pts), (3, 3), 2.5)))
    # [(1, 2), (3, 4)]：分别距圆心 √5 ≈ 2.24 与 1；(5,1) 距 √8 ≈ 2.83 被排除
```

**逐步讲解**：

1. `build_kd` 按深度交替选择分割轴 `axis=depth%2`，取中位数点作根，左右子树递归构造，得到平衡 k-d 树（树高 \(O(\log n)\)）。
2. 到达节点时先按距离公式 \((x-q_x)^2+(y-q_y)^2\le r^2\) 检验节点自身是否落入查询圆，避免开方。
3. 计算查询圆心到当前分割超平面 \(x=s\)（或 \(y=s\)）的距离 \(|q_{\text{axis}}-s|\)：若超过 \(r\)，圆完全位于平面一侧，只需检索同侧子树；否则圆跨越分割线，两侧都必须检索。
4. 与程序 6-3 的矩形查询相比，圆形查询的剪枝条件由"矩形与半平面的相交"简化为一维距离比较 \(|q_{\text{axis}}-s|\le r\)，形式上更简洁；平均复杂度 \(O(\sqrt n+k)\)（\(k\) 为命中点数），最坏 \(O(n)\)。

## 6.4 四叉树

四叉树将空间递归四等分。点四叉树以节点存储的点为分割基准，将后续点按象限分配至四个子节点。

### 6.4.1 点四叉树的构建

**树高的概率与退化推导**：设 \(n\) 个点独立均匀分布于单位正方形。随着插入进行，第 \(t\) 个点把所在区域四等分，其所在子区域包含后续点的期望比例为 \(1/4\)；当某子区域所含点数降为 \(O(1)\) 时停止细分。令深度 \(h\) 满足 \((1/4)^h n\approx 1\)，解得

\[
h\approx \log_4 n=\tfrac12\log_2 n. \tag{6-9}
\]

但若点按同一方向单调插入（如 \(x,y\) 同时严格递减，总落入 NW 象限），每次仅减少一个点，树退化为深度 \(n\) 的链。因此点四叉树**不保证平衡**，而平衡 k-d 树由中位数分割保证了式 (6-5) 的 \(O(\log n)\) 树高。四叉树与第 4 章的**栅格四叉树**思想同源：后者按象限递归合并同值区域，前者按象限递归分配点，二者都是对二维空间的递归四等分。

**程序 6-6 点四叉树的插入**

```python
class QuadNode:
    def __init__(self, point):
        self.point = point
        self.nw = self.ne = self.sw = self.se = None

def insert_quadtree(root, point):
    if root is None:
        return QuadNode(point)
    if point[0] < root.point[0] and point[1] >= root.point[1]:
        root.nw = insert_quadtree(root.nw, point)
    elif point[0] >= root.point[0] and point[1] >= root.point[1]:
        root.ne = insert_quadtree(root.ne, point)
    elif point[0] < root.point[0] and point[1] < root.point[1]:
        root.sw = insert_quadtree(root.sw, point)
    else:
        root.se = insert_quadtree(root.se, point)
    return root
```

![图 6-7 点四叉树结构](images/ch06_s041_image20_png.png)

程序 6-6 至程序 6-8 给出了点四叉树的构建、矩形范围查询与最近邻查询实现。

### 6.4.2 矩形范围查询

在每一节点处，四个象限的范围由该节点的坐标 \((t_x,t_y)\) 确定。矩形 \(R=[x_{\min},x_{\max}]\times[y_{\min},y_{\max}]\) 与象限 \(Q=[a,b]\times[c,d]\) 相交，当且仅当两个坐标轴上的区间同时相交（笛卡尔积性质）：

\[
\max(x_{\min},a)\le\min(x_{\max},b)\quad\text{且}\quad \max(y_{\min},c)\le\min(y_{\max},d). \tag{6-10}
\]

以 NE 象限 \([t_x,+\infty)\times[t_y,+\infty)\) 为例，代入式 (6-10) 得 \(x_{\max}\ge t_x\) **且** \(y_{\max}\ge t_y\)；NW 象限 \((-\infty,t_x)\times[t_y,+\infty)\) 的相交条件是 \(x_{\min}<t_x\) 且 \(y_{\max}\ge t_y\)；SW 与 SE 象限同理。

**程序 6-7 点四叉树矩形范围查询**（注意“当前节点是否命中”与“是否递归检索子象限”是两个独立判断）：

```python
def range_query_quadtree(node, rect):
    if node is None:
        return []
    xmin, xmax, ymin, ymax = rect
    tx, ty = node.point
    found = []
    if xmin <= tx <= xmax and ymin <= ty <= ymax:
        found.append(node.point)
    if xmin < tx and ymax >= ty:            # NW
        found += range_query_quadtree(node.nw, rect)
    if xmax >= tx and ymax >= ty:           # NE
        found += range_query_quadtree(node.ne, rect)
    if xmin < tx and ymin < ty:             # SW
        found += range_query_quadtree(node.sw, rect)
    if xmax >= tx and ymin < ty:            # SE
        found += range_query_quadtree(node.se, rect)
    return found
```

**圆形范围查询**：将圆心 \(p\) 与半径 \(r\) 构成的包围盒 \([x_p-r,x_p+r]\times[y_p-r,y_p+r]\) 与四象限分别判断相交。更紧的剪枝直接利用 6.4.3 导出的点到象限最小距离：仅当 \(d_{\min}(p,Q)\le r\) 时递归；对候选点再以 \((x-x_p)^2+(y-y_p)^2\le r^2\) 判定，避免开方运算。

### 6.4.3 最近邻查询的剪枝

对四叉树的每一子象限，先计算目标点到该象限矩形范围的最小可能距离。**公式推导**：设目标点 \(q=(x,y)\)，象限矩形 \(Q=[x_{\min},x_{\max}]\times[y_{\min},y_{\max}]\)。由于矩形是 x、y 两个区间的笛卡尔积，\(\forall p=(u,v)\in Q\)，欧氏距离满足

\[
d(q,p)^2=(x-u)^2+(y-v)^2=\operatorname{dist}(x,[x_{\min},x_{\max}])^2+\operatorname{dist}(y,[y_{\min},y_{\max}])^2+\text{非负项},
\]

其中一维点到闭区间的距离可统一写为 \(\operatorname{dist}(x,[a,b])=\max(a-x,\,0,\,x-b)\)。故最小可能距离为

\[
d_{\min}(q,Q)=\sqrt{\max(x_{\min}-x,0,x-x_{\max})^2+\max(y_{\min}-y,0,y-y_{\max})^2}. \tag{6-11}
\]

若 \(d_{\min}(q,Q)\ge r_{\text{best}}\)，由 \(d(q,p)\ge d_{\min}(q,Q)\) 可安全剪枝该象限；同时按 \(d_{\min}\) 从小到大排序优先搜索目标点所在象限，以尽早获得较小的当前最佳距离。

**程序 6-8 点四叉树最近邻查询**

```python
import math

def get_min_dist(target, bounds):
    """目标点到矩形区域 [xmin, xmax] x [ymin, ymax] 的最小距离"""
    x, y = target
    xmin, xmax, ymin, ymax = bounds
    dx = max(xmin - x, 0.0, x - xmax)
    dy = max(ymin - y, 0.0, y - ymax)
    return math.hypot(dx, dy)

def nearest_neighbor_quadtree(node, target, best=None):
    if node is None:
        return best
    d = math.dist(target, node.point)
    if best is None or d < best[1]:
        best = (node.point, d)
    tx, ty = node.point
    # 按目标点所在象限优先的顺序遍历四个子象限
    quadrants = [
        ('nw', (-math.inf, tx, ty, math.inf)),
        ('ne', (tx, math.inf, ty, math.inf)),
        ('sw', (-math.inf, tx, -math.inf, ty)),
        ('se', (tx, math.inf, -math.inf, ty)),
    ]
    quadrants.sort(key=lambda item: get_min_dist(target, item[1]))
    for name, bounds in quadrants:
        child = getattr(node, name)
        if child is not None and get_min_dist(target, bounds) < best[1]:
            best = nearest_neighbor_quadtree(child, target, best)
    return best
```

![图 6-8 点四叉树最近邻查询中的象限最小距离剪枝](images/ch06_s048_image21_png.png)

## 6.5 R 树

6.3 节的 k-d 树与 6.4 节的点四叉树都以**点**为索引对象：分割的是点的坐标空间。但 GIS 中大量要素是线（道路、河流）与面（地块、行政区），它们本身占据一段空间范围，无法用单个坐标点代表。若仅取对象的中心点建树，则“查询某矩形内与它相交的所有多边形”会因中心点落在矩形外而漏检。为此，Guttman 于 1984 年提出 **R 树**：以每个对象的**最小外接矩形（MBR）**作为索引键，按 MBR 的层次分组组织成平衡树。R 树是空间数据库中最通用的动态索引，PostGIS 的 GiST 空间索引、Shapely 的 STRtree 均以 R 树思想为基础。

### 6.5.1 结点结构与树高

R 树是一棵多路平衡树，其结点分两类：

- **叶结点**：每一项保存 \((\mathrm{MBR}(O_i),\ \mathrm{OID}_i)\)，即对象的外接矩形与对象标识；若需支持精炼，还可直接附带几何对象或其存储地址。
- **非叶结点**：每一项保存 \((\mathrm{MBR}(C_j),\ \mathrm{ptr}_j)\)，即以子结点为单位的 MBR 与子结点指针。

设每个结点最多容纳 \(M\) 项、除根外至少容纳 \(m\) 项（通常 \(2\le m\le M/2\)），且所有叶结点处于同一深度。于是与式 (6-4) 同理，索引 \(n\) 个对象所需的树高满足

\[
h=\left\lceil\log_m n\right\rceil. \tag{6-12}
\]

例如取 \(m=20\)、\(n=10^6\)，则 \(h\le 5\)，从根到叶仅数次磁盘 I/O。图 6-9 以六个对象为例，展示了对象 MBR、分组 MBR 与树形结构的对应关系。

![图 6-9 R 树的 MBR 层次组织](images/ch06_rtree_structure.png)

### 6.5.2 插入、面积增量与二次分裂

**插入步骤**：

1. **选择子树**：从根向下，在当前结点的所有子项中，选择使父项 MBR **面积增量最小**的那一项继续下行；若增量相同，选原 MBR 面积较小者。定义矩形 \(A\) 吸收矩形 \(E\) 的面积增量为

\[
\operatorname{expand}(A,E)=\operatorname{area}(A\cup E)-\operatorname{area}(A). \tag{6-13}
\]

2. **插入叶项**：到达叶结点后插入新项，并向上逐层更新沿途 MBR。
3. **溢出分裂**：若某结点项数超过 \(M\)，将其分为两组并向上传递新的子项；若根分裂，则创建新根，树高加 1。

**二次分裂（Quadratic Split）的推导**：分裂的目标是让两个新结点的 MBR 尽量小且尽量少重叠。首先选出“最不该放在同一组”的两个种子项 \(E_1,E_2\)，其判据为浪费面积最大：

\[
\operatorname{waste}(E_1,E_2)=\operatorname{area}\bigl(\mathrm{MBR}(E_1,E_2)\bigr)-\operatorname{area}(E_1)-\operatorname{area}(E_2). \tag{6-14}
\]

直观上，若两个矩形的联合外接矩形远大于各自面积之和，说明它们相距较远，适合作为两组的种子。随后其余每一项逐一分配给“面积增量差”更大的那组，直到一组已达 \(M-m+1\) 项（其余必须全部归入另一组，以保证不低于下界 \(m\)）。种子选取需考察 \(O(M^2)\) 对，故二次分裂为 \(O(M^2)\)；线性分裂（Linear Split）只沿最远的两维取极值对作种子，为 \(O(M)\)，速度更快但分组质量略低。

**程序 6-9 R 树的构建、范围查询与最近邻查询**

```python
import heapq
import math

def union_mbr(a, b):
    return (min(a[0], b[0]), min(a[1], b[1]),
            max(a[2], b[2]), max(a[3], b[3]))

def mbr_area(a):
    return max(0.0, a[2] - a[0]) * max(0.0, a[3] - a[1])

def expand_area(a, b):
    return mbr_area(union_mbr(a, b)) - mbr_area(a)

def mbr_intersects(a, b):
    return max(a[0], b[0]) <= min(a[2], b[2]) and max(a[1], b[1]) <= min(a[3], b[3])

def min_dist_point_mbr(q, a):
    dx = max(a[0] - q[0], 0.0, q[0] - a[2])
    dy = max(a[1] - q[1], 0.0, q[1] - a[3])
    return math.hypot(dx, dy)

def geom_mbr(geom):
    """几何对象为坐标点序列（折线或闭合环），返回其 MBR。"""
    xs = [p[0] for p in geom]
    ys = [p[1] for p in geom]
    return (min(xs), min(ys), max(xs), max(ys))

class RNode:
    def __init__(self, leaf=True):
        self.leaf = leaf
        self.items = []       # 叶: (mbr, oid, geom)；非叶: (mbr, child)
        self.mbr = None

class RTree:
    def __init__(self, m=2, M=4):
        self.m, self.M = m, M
        self.root = RNode(leaf=True)

    def _refresh(self, node):
        node.mbr = node.items[0][0]
        for it in node.items[1:]:
            node.mbr = union_mbr(node.mbr, it[0])

    def _choose_child(self, node, mbr):
        return min(node.items, key=lambda it: (expand_area(it[0], mbr), mbr_area(it[0])))[1]

    def _quadratic_split(self, items):
        # 1) 以式 (6-14) 的浪费面积选出两个种子
        seed_i, seed_j, worst = 0, 1, -float('inf')
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                a, b = items[i][0], items[j][0]
                waste = mbr_area(union_mbr(a, b)) - mbr_area(a) - mbr_area(b)
                if waste > worst:
                    seed_i, seed_j, worst = i, j, waste
        g1 = [items[seed_i]]
        g2 = [items[seed_j]]
        left = [it for k, it in enumerate(items) if k not in (seed_i, seed_j)]
        m1, m2 = g1[0][0], g2[0][0]
        limit = len(items) - self.m
        while left:
            if len(g1) >= limit:
                g2.extend(left); break
            if len(g2) >= limit:
                g1.extend(left); break
            # 2) 逐项分配给面积增量差更大的一组
            best_k, to_g1 = 0, True
            best_diff = -float('inf')
            for k, it in enumerate(left):
                d1, d2 = expand_area(m1, it[0]), expand_area(m2, it[0])
                if abs(d1 - d2) > best_diff:
                    best_diff, best_k, to_g1 = abs(d1 - d2), k, (d1 < d2)
            chosen = left.pop(best_k)
            if to_g1:
                g1.append(chosen); m1 = union_mbr(m1, chosen[0])
            else:
                g2.append(chosen); m2 = union_mbr(m2, chosen[0])
        return g1, g2

    def _split_node(self, node):
        g1, g2 = self._quadratic_split(node.items)
        s1, s2 = RNode(node.leaf), RNode(node.leaf)
        s1.items, s2.items = g1, g2
        self._refresh(s1); self._refresh(s2)
        return s1, s2

    def insert(self, oid, geom):
        entry = (geom_mbr(geom), oid, geom)
        path = []                       # 记录 (父结点, 子结点)，用于回溯调整 MBR
        node = self.root
        while not node.leaf:
            child = self._choose_child(node, entry[0])
            path.append((node, child))
            node = child
        node.items.append(entry)
        self._refresh(node)
        while True:
            if len(node.items) <= self.M:
                # 沿插入路径向上逐层刷新祖先项中对应的 MBR（AdjustTree）
                for parent, child in reversed(path):
                    for k, it in enumerate(parent.items):
                        if it[1] is child:
                            parent.items[k] = (child.mbr, child)
                            break
                    self._refresh(parent)
                return
            s1, s2 = self._split_node(node)
            if not path:
                root = RNode(leaf=False)
                root.items = [(s1.mbr, s1), (s2.mbr, s2)]
                self._refresh(root)
                self.root = root
                return
            parent, _ = path.pop()
            parent.items = [it for it in parent.items if it[1] is not node]
            parent.items.extend([(s1.mbr, s1), (s2.mbr, s2)])
            self._refresh(parent)
            node = parent   # 若父结点也溢出，由下一轮循环继续向上分裂

    def range_query(self, qrect):
        """过滤阶段：返回 MBR 与查询矩形相交的候选对象标识。"""
        out = []
        stack = [self.root]
        while stack:
            node = stack.pop()
            if not mbr_intersects(node.mbr, qrect):
                continue
            for it in node.items:
                if node.leaf:
                    if mbr_intersects(it[0], qrect):
                        out.append(it[1])
                elif mbr_intersects(it[0], qrect):
                    stack.append(it[1])
        return out

    def nearest(self, q, k=1):
        """分支限界最近邻：按 d_min 升序扩展，队首 d_min ≥ 第 k 距离时停止。"""
        heap = [(min_dist_point_mbr(q, self.root.mbr), 0, self.root)]
        results, counter = [], 0
        while heap:
            dmin, _, node = heapq.heappop(heap)
            if len(results) >= k and dmin >= results[-1][0]:
                break
            if node.leaf:
                for it in node.items:
                    d = min_dist_point_mbr(q, it[0])
                    results.append((d, it[1], it[2]))
                results.sort(key=lambda t: t[0])
                results = results[:k]
            else:
                for it in node.items:
                    counter += 1
                    heapq.heappush(heap, (min_dist_point_mbr(q, it[0]), counter, it[1]))
        return results

if __name__ == '__main__':
    objs = [
        ('O1', [(1, 1), (4, 1), (4, 3), (1, 3)]),
        ('O2', [(5, 2), (9, 2), (9, 5), (5, 5)]),
        ('O3', [(1, 6), (8, 7)]),
        ('O4', [(12, 3), (16, 3), (16, 6), (12, 6)]),
        ('O5', [(13, 7), (18, 9)]),
        ('O6', [(12, 9), (16, 9), (16, 12), (12, 12)]),
    ]
    tree = RTree(m=2, M=4)
    for oid, geom in objs:
        tree.insert(oid, geom)
    q = (3.0, 2.0, 10.0, 6.0)
    print('范围查询候选:', sorted(tree.range_query(q)))
    print('最近邻:', tree.nearest((6.0, 4.0), k=2))
```

**逐步讲解**：

1. `geom_mbr` 将点、线、面统一转为 \((x_{\min},y_{\min},x_{\max},y_{\max})\) 形式的 MBR；叶项同时保留原始几何 `geom`，供精炼阶段使用。
2. `insert` 沿树下行时以式 (6-13) 的面积增量选择子结点，避免因纳入新对象而使父 MBR 过度膨胀；到达叶后插入新项，随后沿 `path` 自底向上逐层刷新祖先项中对应的 MBR（Guttman 所称的 **AdjustTree**）。这一步不可省略：若只刷新结点自身 MBR 而不更新父项 MBR，父项会落后于子结点的真实范围，范围查询与最近邻剪枝便可能漏检。
3. 结点溢出时 `_quadratic_split` 先按式 (6-14) 选种子，再依据“面积增量差”逐项分配，并用 `limit` 保证两组都不低于下界 \(m\)；若根分裂则长出新根，树高增加，而其余情形下所有叶始终保持同一深度；分裂后父结点中的旧项被两个新子项替代，未分裂时则继续向上刷新祖先项 MBR。
4. `range_query` 用显式栈代替递归，仅在 `mbr_intersects` 为真时下探，对应式 (6-10) 的区间相交条件；注意此处返回的只是**候选集**，精确相交仍需 3.2 节的 DE-9IM 或几何算法判定，这正是 6.1.2 节“过滤—精炼”的落地。
5. `nearest` 以点到 MBR 的最小距离式 (6-11) 作为下界，用最小堆按 `d_min` 升序扩展分支；当队首下界已不小于当前第 \(k\) 近结果的距离时即可终止，从而保证不会漏掉更近的对象。

### 6.5.3 R 树的变体与工程形态

经典 R 树的兄弟结点 MBR 可能重叠，导致一次查询需访问多条路径。工程上发展出若干改进（表 6-1）：

**表 6-1 R 树主要变体与工程实现**

| 变体 / 实现 | 核心改进 | 典型用途 |
| :--- | :--- | :--- |
| **R\* 树** | 分裂时综合权衡面积增量、重叠面积与周长，并引入“强制重插”优化分组 | 面数据多、重叠代价高的空间库 |
| **Hilbert R 树** | 按 Hilbert 空间填充曲线排列 MBR 中心，使空间邻近者落入同一磁盘页 | 静态或低频更新数据的页利用率优化 |
| **STR 批量加载** | 自底向上按空间排序与切块打包结点，不进行逐条插入 | 数据一次性导入时构建高性能静态索引 |
| **GiST / SP-GiST** | 通用可扩展索引框架，R 树是其在几何类型上的一种实现策略 | PostgreSQL / PostGIS 空间索引 |

需准确表述的是：PostGIS 支持 GiST、SP-GiST、BRIN 等多种索引类型，GiST 是其中常用的空间索引实现，其底层并非单一的经典 R 树，而是 R 树思想的扩展框架，因此宜表述为“PostGIS 的 GiST 空间索引以 R 树思想为基础”。Shapely 2.0 提供的 `STRtree` 即采用 STR 批量加载的 R 树，适用于一次建树、多次查询的场景。

![图 6-10 R 树范围查询与最近邻剪枝](images/ch06_rtree_query.png)

**案例 6-1 一条 SQL 里的“过滤—精炼”**

PostGIS 中常见的写法是：

```sql
SELECT * FROM poi
WHERE geom && ST_MakeEnvelope(116.30, 39.90, 116.42, 40.00, 4326)          -- 过滤：只比外接矩形
  AND ST_Intersects(geom, ST_MakeEnvelope(116.30, 39.90, 116.42, 40.00, 4326)); -- 精炼：精确判定
```

`&&` 只比较**外接矩形**，可在索引上完成，代价极低；`ST_Intersects` 才做真正的几何运算。写成两句不是啰嗦，而是把 6.1.2 节的两阶段策略显式交给查询优化器。同理，Shapely 的 `STRtree` 与 GeoPandas 的 `sjoin` 都先在包围盒层面裁剪候选，再逐个精算。

## 6.6 空间索引的工程选型

**表 6-2 三类空间索引的比较**

| 索引类型 | 核心思想 | 适用数据类型 | 动态更新 | 典型场景 |
| :--- | :--- | :--- | :--- | :--- |
| **k-d 树**（6.3 节） | 维度交替分割，中位数平衡 | 点数据 | 较差（平衡重建代价高） | 点云、KNN 检索 |
| **点四叉树**（6.4 节） | 空间递归四等分 | 点、栅格 | 一般（树形依赖分布） | 图像处理、碰撞检测 |
| **R 树**（6.5 节） | MBR 层次分组 | 点、线、面（带范围的对象） | 较好（支持插入/删除） | 空间数据库、GIS 引擎 |

**选型原则**：若数据以点为主且以最近邻查询为主要操作，k-d 树在低维场景下剪枝效率高，但树形依赖静态构建，频繁更新会破坏平衡；若数据为栅格或需要空间递归划分，四叉树结构直观，但点四叉树在最坏情况下可能退化为链；若数据包含线、面等具有空间延展的对象，且需要频繁插入、删除与范围查询，R 树以 MBR 统一索引各类几何，是空间数据库中最通用的选择。静态批量加载场景宜优先采用 STR 等打包算法，而非逐条插入。

## 6.7 延伸：矢量瓦片（MVT）与索引的另一种载体

### 6.7.1 一个“样式改一次、切片全重来”的困境

Web 地图长期采用**栅格切片**：服务端把地图渲染成 \(256\times256\) 的小图，客户端按 z/x/y 拼贴（这与第 4 章 4.7 的金字塔是同一思想，只是层数按缩放级展开）。它简单可靠，但把“数据”提前烧成了“像素”，代价随之而来：

1. **样式与数据耦合**：要把主干道从橙色改成蓝色，必须重切全部瓦片；
2. **多套切片**：同一底图若要做“白天/夜间/高对比”三套样式，就要维护三套切片；
3. **文字与符号糊**：瓦片是位图，高分屏放大后标注边缘发虚，且无法按语言切换地名。

**矢量瓦片（Vector Tile，通行格式为 Mapbox Vector Tile, MVT）** 把切片的单位从“像素”换成“要素”：每个瓦片里存的是经过**裁剪、简化、量化**的几何以及属性字段，客户端用样式表实时渲染。于是“切一次、任意样式”成为可能。

### 6.7.2 MVT 的三层索引

MVT 的体积之所以可控，不只因为压缩，更因为它把第 4 章的“金字塔”与本章的“索引”叠在了一起：

1. **瓦片金字塔（z/x/y）**：全球范围按 Web 墨卡托（3.5.2）切成 \(2^{z}\times2^{z}\) 个瓦片，瓦片编号本身就是一级地址索引。客户端根据视窗与缩放级算出需要哪几个瓦片，直接按 URL 取，不需要任何树结构——这是“**网格索引**”的形态。
2. **图层（layer）**：同一瓦片内按图层分组（如 `roads`、`water`、`poi`），每层独立带 `extent`（默认 4096）与 `version` 字段，因此样式可按图层开关。
3. **要素包围盒（bbox）**：每个要素可带可选的 `bbox`，客户端先比包围盒再解码几何——这正是 6.1.2 的“过滤—精炼”在单个瓦片内的最小化应用。

### 6.7.3 几何编码：量化 + 增量 + 之字形

瓦片内的坐标不再是双精度经纬度，而是**量化到 \(0\sim\text{extent}-1\) 的整数**（默认 4096）。量化误差由此可以直接算出：z=14 时一个瓦片的地面宽度约为 \(40075\ \mathrm{km}/2^{14}\approx2.45\ \mathrm{km}\)，除以 4096 得 **约 0.6 m**。这就是 z=14 矢量瓦片的位置精度上限——**同一块瓦片内**再放大，只是把 0.6 m 的格画得更大，不会变细；要更细必须换到 z=15 的另一套瓦片（步长约 0.30 m）。

几何以“命令流”存储，命令只有三种：`MoveTo`（1，开新环）、`LineTo`（2，连线）、`ClosePath`（7，闭合）。每条命令的整数编码为

\[
\text{CommandInteger}=(\text{count}\ll3)\ |\ \text{command\_id}
\]

参数是**相对上一点的增量**，并用**之字形（zigzag）编码**把有符号整数映射为非负整数：\(n\mapsto(n\ll1)\oplus(n\gg31)\)，即 \(0,-1,1,-2,2,\dots\mapsto0,1,2,3,4,\dots\)。小增量因此只占 1 字节，这是 MVT 体积小的主要原因之一。

以 `extent=4096` 内的三角形 \((0,0)\to(1000,0)\to(1000,1000)\) 为例：

```
[9, 0, 0, 18, 2000, 0, 0, 2000, 15]

9   = (1<<3)|1  → MoveTo  ×1，参数 (0,0)
18  = (2<<3)|2  → LineTo  ×2，参数增量 (1000,0)→(0,1000)，之字形后为 (2000,0),(0,2000)
15  = (1<<3)|7  → ClosePath
```

整条几何一共 9 个 varint：3 个命令整数 + 6 个坐标增量。注意，增量并没有减少**整数的个数**——存三个绝对坐标同样是 6 个整数，真正的差别在**每个整数占几个字节**：绝对坐标 2000、0、2000 各需 2、1、2 字节（varint 按值域取字节数），而此处增量恰好等于坐标本身（从原点出发），仍需 2、1、2 字节，一分未省。增量编码的收益只在“坐标量级远大于相邻点增量”时兑现：同一瓦片内若 \(x\) 取到 \(10^5\) 量级，绝对值为 3 字节，而相邻顶点的增量常只有几十，1 字节即可，字节数可降到三分之一；反过来，若顶点本身就很稀疏、增量与坐标同量级，增量编码甚至更差。这也正是 MVT 规定 extent=4096 的原因：先把坐标量化进 0～4096 的小区间，让增量落在 1～2 字节，要素越多、越密集，收益越明显。

### 6.7.4 与第 3 章、本章前六节的三处呼应

- **简化在切片时发生**：按缩放级选择容差 \(\epsilon\)（3.6.1 的 D-P），z 越小 \(\epsilon\) 越大。这与 4.7 的降采样同理，只是“丢弃”的对象从像元换成了顶点。
- **裁剪就是求交**：要素被瓦片边界裁开（3.3.1），一条跨瓦片的道路在相邻瓦片中各存一段。这与第 2 章“实体型结构重复存储共享边界”是同一类代价，只是这里的重复发生在服务端且可被缓存。
- **索引换了载体**：本章前六节用树（k-d 树、四叉树、R 树）给要素排序；MVT 用**瓦片网格**给要素分组，瓦片内要素数量通常只有 \(10^{3}\sim10^{5}\) 量级，线性扫描即可，故客户端不需要 R 树。但**生成端**仍需 R 树/GiST：要从几百万要素中快速取出“落在这个瓦片里的那些”，正是案例 6-1 的 `&&` + `ST_Intersects`。

**表 6-3 栅格瓦片、矢量瓦片与整份 GeoJSON 的对比**

| 形态 | 单瓦片内容 | 样式灵活度 | 客户端开销 | 更新粒度 | 典型用途 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 栅格瓦片（PNG/WebP） | 已渲染的像素 | 无（改样式须重切） | 极低 | 整瓦片 | 影像底图、晕渲图 |
| **矢量瓦片（MVT）** | 裁剪并量化后的几何 + 属性 | 高（客户端样式表） | 中（需解码与渲染） | 单瓦片 | 路网、POI、行政界线 |
| 整份 GeoJSON | 全部要素的完整坐标 | 高 | 高（一次性解析全量） | 整个文件 | 小范围交换、教学与调试 |

**工程形态**：PostGIS 里一条 SQL 即可产出瓦片——`ST_AsMVTGeom(geom, ST_TileEnvelope(z,x,y), 4096, 64, true)` 负责裁剪、量化与简化，`ST_AsMVT(...)` 负责按图层打包，外层再用 `geom && ST_TileEnvelope(...)` 让 GiST 索引生效。把这条查询放进 HTTP 服务并加缓存，就是一套自建的矢量瓦片服务。

**小结与衔接**：至此，空间索引的三类载体都已出现——**树**（k-d 树、四叉树、R 树）、**网格/瓦片**（MVT 的 z/x/y）、**空间填充曲线**（6.5.3 的 Hilbert 排序）。它们在“把二维邻近变成一维连续”这一目标上等价，差别在于更新的代价与实现的复杂度。下一章转向表面数据结构：那里的索引问题不再是“找到对象”，而是“在一张连续曲面上快速定位一个位置”。

## 常见误区与自检清单

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 认为建了索引就一定走索引 | 选择性低、或查询条件被函数包裹时，优化器可能放弃索引 | 6.1.2 |
| 用 k-d 树索引线、面数据 | k-d 树按点坐标分割；线面须用基于 MBR 的索引（R 树） | 6.3、6.5 |
| 用面要素的中心点建点索引 | 会漏检“穿过查询窗口但中心在窗外”的对象 | 6.5 |
| 认为 R 树插入只是“找到最近的叶子” | 需按面积增量选择子树，分裂后还要向上调整 MBR | 6.5.2 |
| 最近邻查询只比较对象之间的距离 | 应以“点到 MBR 的最小距离”作下界剪枝，才能提前排除整棵子树 | 6.3.3、6.5 |
| 认为索引越多越好 | 索引占空间、拖慢写入；更新频繁的表须权衡 | 6.6 |
| 认为矢量瓦片是一种“压缩格式” | MVT 是索引与编码格式；瓦片内几何已按容差简化并量化，无法还原原始精度 | 6.7.3 |
| 认为矢量瓦片客户端也要建 R 树 | 瓦片内要素量小，线性扫描即可；需要建树的是生成端与瓦片目录 | 6.7.4 |

## 本章小结

本章以「过滤—精炼」为主线建立空间索引的原理与典型结构。一维 B 树按全序组织数据，面对二维矩形查询时选择性仅约 \(\Delta x/L\)（式 (6-1)(6-2)），远劣于面积比；而 MBR 相交作为对象相交的必要不充分条件（式 (6-3)）使过滤阶段可以安全地排除大量候选，配合树高 \(h=\lceil\log_f n\rceil\)（式 (6-4)）将磁盘 I/O 降至个位数。平衡 BST 的查找满足 \(T(n)=T(n/2)+O(1)\)，AVL 由 Fibonacci 递推保证树高不超过 \(1.44\log_2(n+2)\)（式 (6-7)）。平衡 k-d 树以中位数交替分割维持 \(O(\log n)\) 树高，矩形查询由一维区间相交条件独立剪枝两侧（平均 \(O(\sqrt n+m)\)），最近邻查询利用超平面距离下界 \(d(q,p)\ge|q_k-s|\ge r_{\text{best}}\) 安全剪枝。点四叉树按象限递归分配点，均匀分布时深度约 \(\log_4 n\) 但可能退化为链；其矩形查询由式 (6-10) 的积区间相交条件剪枝，最近邻查询由点到矩形最小距离式 (6-11) 剪枝。R 树以 MBR 层次分组统一索引点、线、面，插入时按式 (6-13) 的面积增量选择子树、溢出时按式 (6-14) 的浪费面积作二次分裂，并须沿插入路径向上调整祖先项 MBR 以保证过滤不漏检；其范围查询判断 `MBR ∩ Q`，最近邻查询按点到 MBR 的最小距离作分支限界，平均代价 \(O(\log n+k)\)。最后结合 R\* 树、Hilbert R 树、STR 批量加载与 GiST 的工程形态，给出了 k-d 树、四叉树与 R 树的选型原则。6.7 进一步说明索引还有第三种载体：矢量瓦片（MVT）以 z/x/y 网格承担粗粒度索引、瓦片内以图层与 bbox 承担细粒度过滤，几何经“量化 + 增量 + 之字形”编码后体积大幅压缩；瓦片内要素量小，客户端无需建树，但生成端仍依赖 GiST 与 `&&` 过滤完成“取瓦片内要素”的工作。

## 关键术语与缩略语

| 中文术语 | 英文 | 释义 |
| :--- | :--- | :--- |
| 空间索引 | Spatial Index | 按空间位置组织数据以加速检索的数据结构 |
| 过滤与精炼 | Filter and Refine | 先用近似形状排除、再作精确几何判定的两阶段策略 |
| 最小外接矩形 | Minimum Bounding Rectangle (MBR) | 包围对象的最小轴平行矩形 |
| B 树 / B+ 树 | B-Tree / B+-Tree | 面向磁盘 I/O 的多路平衡查找树 |
| 二叉查找树 | Binary Search Tree (BST) | 左小右大的二叉树 |
| AVL 树 | AVL Tree | 任一节点左右子树高度差不超过 1 的平衡 BST |
| k-d 树 | k-dimensional Tree | 各层轮流沿不同维度以中位数分割的二叉树 |
| 超平面 | Hyperplane | \(d\) 维空间中由一维坐标等于常数定义的 \(d-1\) 维平面 |
| 最近邻查询 | Nearest Neighbor Query (NN) | 查找距目标点最近的点 |
| 点四叉树 | Point Quadtree | 以节点点为基准将空间递归四等分的树 |
| R 树 | R-Tree | 以 MBR 层次分组、支持动态更新的空间索引 |
| 二次分裂 | Quadratic Split | 以浪费面积选种子、按面积增量差分组的 R 树分裂算法 |
| R\* 树 | R\*-Tree | 在分裂与强制重插中兼顾面积、重叠与周长的 R 树变体 |
| 空间填充曲线 | Space-Filling Curve (Hilbert) | 将多维位置映射为一维次序以改善磁盘局部性的曲线 |
| STR 批量加载 | Sort-Tile-Recursive | 自底向上按空间排序切块打包 R 树的静态构建算法 |
| 通用搜索树 | Generalized Search Tree (GiST) | PostGIS 中可扩展的索引框架，支持 R 树类空间索引 |
| 矢量瓦片 | Vector Tile / Mapbox Vector Tile (MVT) | 以 z/x/y 分块存储裁剪、简化并量化后的要素与属性 |
| 瓦片编号 | z/x/y (zoom/x/y) | Web 墨卡托金字塔中的层级与行列号，本身即一级索引 |
| 量化 | Quantization | 把连续坐标映射到 \(0\sim\text{extent}-1\) 整数网格的过程 |
| 之字形编码 | Zigzag Encoding | 把有符号整数映射为非负整数以减少变长编码字节数 |

## 本章参考文献

[1] BENTLEY J L. Multidimensional binary search trees used for associative searching[J]. Communications of the ACM, 1975, 18(9): 509-517.

[2] GUTTMAN A. R-trees: a dynamic index structure for spatial searching[C]//Proceedings of ACM SIGMOD. 1984: 47-57.

[3] BECKMANN N, KRIEGEL H P, SCHNEIDER R, et al. The R\*-tree: an efficient and robust access method for points and rectangles[C]//Proceedings of ACM SIGMOD. 1990: 322-331.

[4] KAMEL I, FALOUTSOS C. Hilbert R-tree: an improved R-tree using fractals[C]//Proceedings of VLDB. 1994: 500-509.

[5] LEUTENEGGER S, EDGINGTON M A, LOPEZ M A. STR: A simple and efficient algorithm for R-tree packing[C]//Proceedings of ICDE. 1997: 497-506.

[6] SAMET H. The Design and Analysis of Spatial Data Structures[M]. Reading, MA: Addison-Wesley, 1990.

[7] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[8] HJALTASON G R, SAMET H. Distance browsing in spatial databases[J]. ACM Transactions on Database Systems, 1999, 24(2): 265-318.

[9] SAMET H. Foundations of Multidimensional and Metric Data Structures[M]. San Francisco: Morgan Kaufmann, 2006.

[10] MAPBOX. Vector Tile Specification, Version 2.1[EB/OL]. https://github.com/mapbox/vector-tile-spec.

[11] POSTGIS DEVELOPMENT TEAM. ST_AsMVT / ST_AsMVTGeom / ST_TileEnvelope[EB/OL]. https://postgis.net/docs/.

## 插图说明

图 6-1、图 6-3、图 6-9、图 6-10 为本书自绘；其余插图整理自课程材料，出版前需核实原始来源与版权授权，必要时重绘并标注图源。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【基础】从一维全序键的角度解释 B 树为何不能直接支持二维矩形范围查询，并说明 MBR 相交作为必要不充分条件的意义。
2. 【进阶】构造一个插入后若不向上刷新父结点 MBR 就会造成范围查询漏检的最小反例，以此说明 AdjustTree 的必要性。
3. 【进阶】比较经典 R 树的二次分裂与 R\* 树分裂在优化目标上的差别，并说明 Hilbert R 树与 STR 批量加载各自适用的数据条件。
4. 【进阶】在 6.7.3 的量化口径下计算：z=10、z=14、z=18 时一个 4096 网格的矢量瓦片的位置精度各是多少米？据此说明“放大到 z=18 后几何仍不够细”是数据本身的限制还是渲染的限制，并给出补救办法。

### 诊断题（找错）

1. 【进阶】下面这段 k-d 树矩形范围查询在大多数测试中结果“看起来对”，但在某些窗口下会漏点。请完成：(a) 用 5 个点构造一个能漏检的最小反例，给出点的坐标、插入顺序、查询窗口与漏掉的点；(b) 指出缺陷所在的那一行；(c) 说明为什么“窗口完全落在分割面一侧”时才允许只走一支；(d) 给出修正后的判断（注意“窗口跨过分割面”与“窗口恰好压在分割面上”两种情形）。

```python
def range_query(node, rect, out):
    """在平衡 k-d 树上做矩形范围查询；node.axis 为 0(x) 或 1(y)"""
    if node is None:
        return
    if rect[0] <= node.point[0] <= rect[2] and rect[1] <= node.point[1] <= rect[3]:
        out.append(node.point)
    a = node.axis
    if rect[a + 2] < node.point[a]:        # 窗口上界小于分割值
        range_query(node.left, rect, out)
    else:
        range_query(node.right, rect, out)
```

> 提示：k-d 树的一侧剪枝依据是“另一侧是否可能与窗口相交”，而不是“哪一侧更近”；先想清楚 \(x\le s\) 与 \(x\ge s\) 两个半空间各自对应哪棵子树。

### 开放设计题

1. 【挑战】◆ 某市要上线“充电站选址辅助”系统：底图含 120 万个建筑面、8 万条道路线、30 万个 POI 点，用户在网页上拖动地图或框选时需在 200 ms 内返回“该范围内所有建筑与道路”，并支持每日约 5000 次要素级编辑。请给出索引方案并论证：(a) 点、线、面是否分别建索引，是否可混用 R 树；(b) 用 PostGIS 的 GiST，还是把数据切片成矢量瓦片（6.7）后由客户端渲染，两者的取舍条件是什么；(c) 面对日均 5000 次编辑，如何处理索引维护与缓存失效；(d) 给出一个可以实测验收的性能指标与压测方法。

### 上机实验题

1. 【基础】随机生成 1000 个二维点，分别用暴力遍历与 k-d 树实现矩形范围查询，统计访问节点数并对比耗时。
2. 【进阶】在 k-d 树最近邻查询中加入计数器，统计剪枝发生的次数，观察数据规模增大时剪枝比例的变化。
3. 【进阶】用四叉树实现一个简单的点集最近邻查询，并与 k-d 树的结果和访问节点数进行对比。思考：在什么数据分布下四叉树的深度会显著增大？
4. 【进阶】用程序 6-9 插入 500 个随机矩形，与暴力遍历比较范围查询的候选数与耗时，统计过滤率 \(\eta\)；随后临时注释掉 `insert` 中向上刷新祖先项 MBR 的 AdjustTree 循环，再运行同样的查询，记录漏检数量，说明该步骤为何不可省略。
5. 【进阶】改变程序 6-9 的扇出上限 \(M\)（取 4、8、16），观察树高与单次查询访问结点数的变化；再将 500 个矩形按中心点的 Hilbert 码排序后依次插入，比较兄弟结点 MBR 的平均重叠面积。
6. 【挑战】用 PostGIS 的 `ST_AsMVTGeom` + `ST_AsMVT` 把一张含 5 万条道路的表切成 z=12～15 的矢量瓦片，记录各级瓦片的字节数与顶点数；再关闭 `ST_AsMVTGeom` 的简化参数（容差置 0）重切一次，比较体积与瓦片内顶点数，量化“按级简化”带来的收益。
