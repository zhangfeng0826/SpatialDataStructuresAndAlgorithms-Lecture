# 第2章 矢量数据结构

**【开篇情境：一条被挪动的界线】**

某县做不动产登记数据整合，作业员把一块宗地的东边界向东挪了 0.5 m。若数据是“各宗地独立存坐标”的实体型结构，相邻宗地不会跟着变，于是两块地之间出现一条宽 0.5 m 的**缝隙**；另一处被向西挪动，则产生**重叠**。单看每块宗地的几何都合法，可是全县面积汇总就是不平，权属纠纷随之而来。

这类问题不是“线画错了”，而是**数据结构没有把相邻关系记录下来**。本章讨论两种组织方式：实体型结构简单直接，但共享边界重复存储、编辑无法自动同步；拓扑型结构显式记录结点—弧段—多边形关系，用几张表回答“谁和谁相邻”，代价是构建与维护更复杂。随后本章把这套思想落到真实文件格式上：WKT、WKB、GeoJSON、Shapefile、Coverage、Geodatabase、TopoJSON。

**【本章导读】**

第一章指出，矢量数据结构以点、线、面描述具有明确边界的地理实体。然而，仅记录几何坐标不足以支撑实际的 GIS 应用：我们不仅需要知道“这栋楼在哪里”，还需要知道“这栋楼属于哪个行政区”“这两条道路是否相交”。这要求矢量数据结构同时表达**空间特征**、**属性特征**以及实体之间的**空间关系（拓扑关系）**。本章系统讲解矢量数据结构的两种基本组织方式——实体型数据结构与拓扑型数据结构，介绍拓扑关系的类型与表达方法，并梳理当前主流的矢量数据格式。

**【学习目标】**

学完本章后，应能够：
1. **掌握**矢量数据结构中点、线、面的坐标表达方式；
2. **理解**实体型数据结构（Spaghetti）的存储模型及其局限；
3. **掌握**拓扑的概念、拓扑属性与非拓扑属性的区分，以及连接性、多边形区域定义、邻接性三种基本拓扑概念；
4. **掌握**拓扑邻接、拓扑关联、拓扑包含三类拓扑关系的含义，能读懂节点—弧段、弧段—节点、弧段—多边形、多边形—弧段四张表；
5. **了解** DIME 的要素组成与历史意义；
6. **理解**拓扑型数据结构与实体型数据结构的适用场景差异；
7. **了解** WKT、WKB、GeoJSON、Shapefile、Coverage、Geodatabase、TopoJSON 等矢量数据格式的基本特征与定位。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 矢量结构“存了什么”？ | 2.1 | 标识码 + 几何 + 属性；几何按点、线、面组织 |
| 不记录拓扑会出什么问题？ | 2.2 | 共享边界重复存储、编辑不同步、拓扑错误查不出 |
| 拓扑关系怎么记？ | 2.3 | 结点—弧段—多边形四张表；连接性、区域定义、邻接性 |
| 这些表怎么落地成文件？ | 2.4 | 实体型（WKT/WKB/GeoJSON/Shapefile）与拓扑型（Coverage/Geodatabase/TopoJSON） |
| 该选哪种格式？ | 2.4、本章小结 | 按“是否频繁做邻接/叠加/网络分析”“是否多人协同编辑”选 |

## 2.1 概述

### 2.1.1 矢量数据结构的定义

**矢量数据结构（Vector Data Structure）**，是指通过记录坐标的方式，以点、线、面等基本要素尽可能精确地表达地理实体的数据组织方式。

在地图抽象中：
- **点（Point）**：由一对 \((X, Y)\) 坐标确定，如城市地标、公交站。
- **线（Line/Polyline）**：由一系列有序的 \((X, Y)\) 坐标串组成，如道路、河流，形式为 \([(X_1,Y_1), (X_2,Y_2), \dots, (X_n,Y_n)]\)。
- **面（Polygon）**：由首尾相连的坐标串组成，形成闭合边界，如行政区、湖泊，形式为 \([(X_1,Y_1), \dots, (X_n,Y_n), (X_1,Y_1)]\)。

需要指出，上述定义中的“精确”是相对于表达尺度而言的。矢量坐标空间被视为连续，因此允许在任意位置定义点、在任意长度上定义线段；但实际精度受数字化设备精度与坐标记录字长的限制。这一认识与第一章所述“尺度依赖性”一致。

### 2.1.2 矢量数据结构的分类

根据是否显式记录空间实体之间的拓扑关系，矢量数据结构主要分为两类：

1. **实体型数据结构（Spaghetti Structure）**：以基本空间对象（点、线、面）为单位独立组织数据，仅记录地理实体的**坐标信息**与**属性信息**，不记录拓扑关系。如同碗中的面条，各要素彼此独立，不记录连接关系。
2. **拓扑型数据结构（Topological Structure）**：以拓扑关系为基础，除坐标与属性外，还显式记录地理实体之间的**拓扑关系**（如邻接、关联、包含）。

两类结构的根本差异不在于“是否存储坐标”，而在于**是否将实体之间的空间关系作为独立的数据内容加以组织**。这一差异决定了二者在空间查询、编辑更新与数据一致性检查中的不同表现，2.3.5 节将对此展开讨论。

## 2.2 实体型数据结构

实体型数据结构是最简单的矢量数据结构，其组织原则可概括为“逢点存点，逢线存线，逢面存面”。每个实体独立存储其几何坐标与属性信息，实体之间不建立显式的空间关系记录。

### 2.2.1 地理实体的特征与存储模型

任何一个地理实体在计算机中通常包含以下几个基本组成部分：
- **标识码（ID）**：按照一定编码规则赋予每个地理实体的唯一标识，用于在几何数据与属性数据之间建立关联。
- **空间特征（Geometry）**：实体的坐标信息以及实体类型（点、线、面）。
- **属性特征（Attributes）**：地理实体的非位置信息，如名称、类别、地址等。

在计算机实现中，通常采用**属性表与几何对象关联**的方式存储：几何对象记录坐标，属性表以标识码为键记录非空间信息，二者通过标识码一一对应。以下以地图上的具体地物为例说明。

**1. 点实体（Point Entity）**

点实体由单独一对 \((X, Y)\) 坐标定位。除坐标外，还需存储类型、制图符号等显示相关参数。

**表 2-1 点实体的存储示例**

| 标识码 | 几何 (Geometry) | 名称 | 类别 | 地址 |
| :--- | :--- | :--- | :--- | :--- |
| 1 | Point(117.081, 36.200) | 泰安市人民政府 | 政府 | … |
| 2 | Point(117.082, 36.179) | 泰安万达广场 | 商业 | … |

**2. 线实体（Line Entity）**

线实体由直线段序列组成。最简单的线实体仅存储起止点坐标；复杂的线实体记录全部折点坐标，曲线由足够短的直线段逼近。

**表 2-2 线实体的存储示例**

| 标识码 | 几何 (Geometry) | 名称 | 类别 |
| :--- | :--- | :--- | :--- |
| 1 | LineString(X1 Y1, X2 Y2, X3 Y3, …) | 东岳大街 | 干道 |
| 2 | LineString(X1 Y1, X2 Y2, X3 Y3, …) | 泮河大街 | 干道 |

**3. 面实体（Polygon Entity）**

面（多边形）数据是描述地理空间信息最重要的一类数据。具有名称与分类属性的实体（如行政区、土地类型）多用多边形表示；具有连续标量属性的现象有时以等值线描述，但等值线本身是线实体。

**表 2-3 面实体的存储示例**

| 标识码 | 几何 (Geometry) | 名称 | 类别 |
| :--- | :--- | :--- | :--- |
| 1 | Polygon((X1 Y1, X2 Y2, X3 Y3, …)) | 虎山公园 | 公园 |
| 2 | Polygon((X1 Y1, X2 Y2, X3 Y3, …)) | 岱庙广场 | 广场 |

在编程实现中，上述几何对象通常封装为独立的类（如 `Point`、`Segment`、`Polygon`），通过面向对象机制管理坐标与属性的关联。配套电子资源中对应章节给出了点、线、面实体的面向对象实现，可与本章几何表达与拓扑编码小节对照阅读。

![图 2-1 矢量数据结构：用点、线、面表达地图实体](images/ch02_s003_image1_png.png)

### 2.2.2 实体型数据结构的局限

实体型数据结构结构简单、实现直接，在要素之间不存在共享边界或连接关系的场景中（如独立分布的点状 POI、互不相邻的孤立地物）具有明显优势。但其局限同样显著：

**（1）共享边界重复存储。** 两个相邻多边形之间的公共边界被分别记录在各自的坐标串中，同一段边界存储两次。这不仅造成存储冗余，更严重的是，当其中一个多边形的边界被编辑修改时，另一个多边形不会自动更新，导致**数据不一致**（产生缝隙或重叠）。

**冗余量的定量推导。** 设一个区域内所有弧段按“是否被两个多边形共享”分为两类：只属于一个多边形的边界（区域外边界与悬挂弧段）总长为 \(L_b\)，被两个相邻多边形共享的公共边界总长为 \(L_s\)。实体型结构按多边形各自记录完整坐标串，共享部分被迫存两遍，所需坐标总长为 \(L_{\text{spaghetti}}=L_b+2L_s\)；拓扑型结构把每条弧段作为独立对象只存一次，所需坐标总长为 \(L_{\text{topo}}=L_b+L_s\)。因此节省的坐标长度为 \(L_s\)，节省率为

\[
\eta=\frac{L_{\text{spaghetti}}-L_{\text{topo}}}{L_{\text{spaghetti}}}
=\frac{L_s}{L_b+2L_s} \tag{2-1}
\]

当区域被细分为许多相邻地块时，\(L_b\)（仅外边界）增长较慢而 \(L_s\) 随内部界线迅速增加，\(\eta\) 趋近于 \(1/2\)，即近一半共享边界坐标可被消除。

**（2）空间关系查询效率低。** 要判断两个多边形是否相邻，或判断某条弧段被哪些多边形共享，必须逐对比较坐标串，计算代价高，且结果依赖于坐标的精确匹配。

**（3）拓扑一致性无法检查。** 由于不记录拓扑关系，悬挂弧段、未闭合多边形、重叠面等拓扑错误无法通过结构本身被发现，只能依赖人工目视或额外的检查程序。

正是这些局限，推动了拓扑型数据结构的产生。

## 2.3 拓扑型数据结构

实体型数据结构无法直接回答“这条路的左侧是哪个区”“这两个地块是否相邻”等问题。解决这类问题，需要在数据组织中显式引入拓扑关系。

### 2.3.1 拓扑的概念与属性

“拓扑（Topology）”一词源于希腊文，意为“位置的研究”或“形状的研究”。拓扑学是几何学的一个分支，研究在拓扑变换（如拉伸、压缩、扭曲，但**不撕裂、不折叠**）下保持不变的几何属性。

- **经典比喻**：设想一块高质量的橡皮，表面画有多边形和一个点。拉伸或压缩橡皮时，多边形的面积发生变化（非拓扑属性），但点依然位于多边形内部（拓扑属性）。
- **常见拓扑属性**：一个点是否位于一个弧段的端点；一个点是否位于一个区域的内部或外部；一个面的连通性；多边形之间的邻接关系等。
- **非拓扑属性**：两点间的距离与方向；弧段的长度；区域的面积与周长等。

理解拓扑属性的关键在于：它们只关心**相对位置关系**，而不关心具体的坐标数值、长度或面积。这种“关系与度量分离”的思想，正是拓扑数据结构能够高效支持邻接查询与一致性检查的根本原因。

### 2.3.2 拓扑元素与基本拓扑概念

在矢量拓扑结构中，基本的拓扑元素包括：
- **结点（Node）**：弧段的端点或连接点，也可表示孤立点。结点是弧段之间的连接枢纽。
- **弧段（Arc/Edge）**：两个结点之间的有序坐标串。弧段不一定是直线，可以是由多个坐标点逼近的曲线段。
- **多边形（Polygon）**：由若干弧段围成的闭合区域。

三种基本的拓扑概念：

1. **连接性（Connectivity）**：表达弧段在结点处的相互联接关系，对应**弧段—结点拓扑（Arc-node topology）**。计算机通过查找弧段端点序列中的共同结点，判断弧段是否连通。连接性是网络分析（第 9、10 章）的基础。
2. **多边形区域定义（Area Definition）**：表达多边形与弧段的组成关系，对应**多边形—弧段拓扑（Polygon-arc topology）**。每个多边形由一组有序的弧段定义，弧段的方向决定了多边形的内部位于其左侧还是右侧。
3. **邻接性（Adjacency）**：表达弧段左右两侧多边形的邻接关系，对应**左—右拓扑（Left-right topology）**。沿弧段方向观察，弧段左侧与右侧分属不同的多边形。若弧段两侧为同一多边形，则说明该弧段并未分隔两个不同区域：当它的两端都连接到结点（即其两侧为同一区域的边界在内部延伸）时称为**桥（Bridge）**；当它至少有一端是只连接一条弧段的**悬挂结点**、弧段伸入区域内部而未形成边界时，称为**悬挂弧段（Dangling Arc）**。悬挂弧段与未闭合多边形是常见的拓扑错误，需要在数据检查中识别。

### 2.3.3 空间数据的拓扑关系类型

GIS 中空间数据的拓扑关系主要分为三类：

1. **拓扑邻接（Adjacency）**：同类元素之间的拓扑关系，如结点与结点相邻、多边形与多边形相邻（共享弧段）。
2. **拓扑关联（Association）**：不同类元素之间的拓扑关系，如结点与弧段的关联（结点是弧段的端点）、多边形与弧段的关联（弧段构成多边形的边界）。
3. **拓扑包含（Containment）**：同类但不同级元素之间的拓扑关系，如一个大多边形包含一个小多边形（岛，即内环），或一条链包含其子链。注意，点与多边形分属不同类元素，点落在面内属于点与面的关联/位置关系，不归入“同类不同级”的拓扑包含。

为完整表达上述关系，拓扑数据结构通常组织以下四张表：
- **结点—弧段表**：记录每个结点所连接的弧段。
- **弧段—结点表**：记录每条弧段的起始结点与终止结点（From-To）。
- **弧段—多边形表**：记录每条弧段左侧与右侧的多边形标识。
- **多边形—弧段表**：记录每个多边形由哪些弧段按何种方向组成（如 `-C1` 表示弧段 C1 反向参与构成）。

这四张表并非彼此独立，而是相互索引：通过弧段—结点表可沿网络追踪路径；通过弧段—多边形表可从弧段定位到相邻面；通过多边形—弧段表可重建面的完整边界。理解表间的引用关系，是读懂后续 DIME 与 Coverage 结构的前提。上述拓扑元素的 Python 编码见程序 2-1，由结点—弧段表重建闭合边界的完整实现见程序 2-3，TopoJSON 的共享弧段编码与解码见 2.4.2 节。

![图 2-2 左—右拓扑、悬挂弧段与桥的判定](images/ch02_topology_leftright.png)

**由多边形—弧段表重建闭合边界：算法推导。** 设多边形 \(P\) 由有向弧段集合 \(A(P)=\{\pm a_1,\pm a_2,\dots,\pm a_m\}\) 组成（负号表示反向使用弧段），每条弧段在弧段—结点表中记录了起点 \(\operatorname{from}(a)\) 与终点 \(\operatorname{to}(a)\)。追踪算法如下：

1. 任取 \(a_1\in A(P)\)，按表规定的方向行进至其终点 \(v\)；
2. 在尚未使用的弧段中，寻找满足 \(\operatorname{from}(a)=v\)（正向接续）或 \(\operatorname{to}(a)=v\)（反向接续）的下一条弧段；若有多个候选，按“使面内部保持在行进方向同一侧”的最小转角规则选择；
3. 重复步骤 2，直至回到起始结点且 \(A(P)\) 中弧段全部用尽，即得到闭合边界环。

**正确性与复杂度**：若 \(P\) 的边界为简单闭曲线，则边界上每个结点的入度与出度均为 1，步骤 2 的后继弧段唯一，算法必然在 \(m\) 步后回到起点并遍历 \(A(P)\) 中全部弧段；反之，若某结点找不到后继弧段（对应式 (2-1) 语境中的悬挂弧段）或出现多于一个合法后继而违反度数条件，即可判定拓扑表存在错误。直接线性查找后继的复杂度为 \(O(m^2)\)，若对每个结点预建关联弧段索引（结点—弧段表），则查找降为 \(O(1)\)，总复杂度为 \(O(m)\)。

**平面图欧拉公式与一致性检验。** 对于连通的平面拓扑图，结点数 \(V\)、弧段数 \(E\) 与面数 \(F\)（含外部面）满足欧拉公式

\[
V-E+F=2 \tag{2-2}
\]

该式为拓扑数据完整性提供了全局检验手段；配合以下局部度数条件，可在不计算任何坐标的情况下发现常见错误：
- **悬挂结点**：仅关联 1 条弧段的结点（\(\deg(v)=1\)），对应悬挂弧段；
- **桥**：弧段—多边形表中左、右多边形标识相同（\(\text{left}(a)=\text{right}(a)\)），说明该弧段未分隔两个不同区域；
- **未闭合多边形**：多边形—弧段表追踪所得首尾结点不一致。

**程序 2-1 拓扑元素与左—右多边形编码**

```python
class Arc:
    """有向弧段：记录左右多边形与起止结点"""
    def __init__(self, arc_id, left_polygon, right_polygon, start_point, end_point):
        self.arc_id = arc_id
        self.left_polygon = left_polygon
        self.right_polygon = right_polygon
        self.start_point = start_point
        self.end_point = end_point

    def topology_error(self):
        """由左右多边形标识直接判定悬挂弧段与桥"""
        if self.left_polygon is None or self.right_polygon is None:
            return 'dangling'                       # 悬挂弧段
        if self.left_polygon == self.right_polygon:
            return 'bridge'                         # 桥
        return None
```

**空间拓扑关系的意义**：
1. 确定地理实体间的相对空间位置，无需依赖具体坐标和距离；
2. 利用拓扑数据可高效开展空间要素查询（邻接、连通、包含）；
3. 可依据拓扑表重建地理实体（由弧段追踪多边形、由结点追踪网络路径）。

### 2.3.4 经典的拓扑数据结构：DIME

**DIME（Dual Independent Map Encoding，对偶独立地图编码法）**是拓扑数据结构发展史上的里程碑，由美国人口普查局在 20 世纪 60 年代后期开发，用于支持人口普查数据的自动化制图与地址匹配。其核心思想是将每条街道线段视为一条弧段，并显式记录该弧段左右两侧的街区（多边形）标识，从而使“地址落在街道哪一侧”这类查询可以直接由数据结构回答，而无需几何计算。

- **基本元素**：连接两个结点的一条线段（弧段）。复杂曲线由一系列逼近曲线的直线段表示。
- **核心文件**：
  1. **结点文件**：存储结点代码及其坐标。
  2. **弧段坐标文件**：存储弧段上的详细坐标点序列。
  3. **弧段文件**：记录弧段号、左/右多边形标识、起点与终点。这是实现拓扑关联与邻接的核心文件。
  4. **多边形文件**：记录多边形代码及组成它的弧段列表、面积、周长等。
- **意义**：DIME 首次在实用的地理数据产品中系统实现了“坐标与拓扑分离”的组织方式，使数据存储的正确性检查（如悬挂弧段检查）成为可能，并为后续的 TIGER 数据库与拓扑型 GIS 数据模型奠定了基础。

需要说明，DIME 是为**街道网络与街区**这一特定应用场景设计的，其“弧段—左右多边形”的表达方式天然适配线性网络与面状单元并存的数据。与 DIME 同期或稍后的经典拓扑数据结构还有 **POLYVRT（多边形转换器）**（将各种来源的地图数据统一转换为以结点—弧段—多边形为核心的多边形拓扑表达）和 **TIGER（地理编码和参照系统的拓扑集成）**（美国人口普查局在 DIME 基础上发展的全国地理数据库，支持地址匹配与普查制图）。三者的共同特点是：**点是相互独立的，点连成线，线构成面**。对于更一般的点、线、面混合数据，后续的 Coverage、Geodatabase 等模型做了进一步扩展。

![图 2-3 DIME 的结点文件、弧段坐标文件、弧段文件与多边形文件](images/ch02_s028_image5_wmf.png)

### 2.3.5 拓扑数据结构的优缺点

**优点**：
1. 空间关系的表达不依赖于具体坐标数值，邻接、连通等查询可直接通过拓扑表完成，效率高。
2. 共享边界只存储一次，消除了实体型结构中的坐标冗余，编辑时一处修改即可同步更新相关多边形。
3. 便于检查数据输入过程中的拓扑错误（如悬挂弧段、未闭合多边形、重叠面），有利于保证数据质量。
4. 为网络分析（最短路径、连通性分析）和叠加分析提供了结构基础。

**缺点**：
1. 拓扑关系的建立需要额外的计算过程（结点匹配、弧段组织、多边形构建），构建成本较高，尤其在数据频繁编辑时维护代价明显。
2. 数据结构本身较为复杂，不如实体型结构直观，对初学者而言理解门槛较高。
3. 对于要素之间不存在共享边界或连接关系的简单场景，拓扑结构带来的收益有限，反而增加了不必要的复杂性。

**适用场景**：当应用涉及复杂的空间查询与分析（如邻接查询、面与边界关系判断、叠加分析、网络分析）时，应采用拓扑型数据结构；当数据以独立点状要素为主，或要素之间不存在拓扑关联时，实体型结构即可满足需求且更为轻便。当前主流 GIS 软件（如 ArcGIS 的 Geodatabase）采取的策略是：以非拓扑方式存储几何，同时允许用户**按需定义拓扑规则**，在需要时创建拓扑并验证，从而在灵活性与数据质量之间取得平衡。

## 2.4 拓展：矢量数据格式

理论上的数据结构最终需要落实为计算机文件或数据库中的具体编码。为使不同格式之间的差异能够逐项对照，本节固定使用同一个三地块示例，先介绍实体型格式，再介绍拓扑型格式，并给出每种格式的可运行解析或验证程序。

**统一示例：三个相邻地块。** 设矩形研究区域 \(R=[0,6]\times[0,4]\) 被分割为地块 \(A\)、\(B\)、\(C\)，共包含 8 个结点 \(n_1\sim n_8\) 与 10 条弧段 \(a_1\sim a_{10}\)。为避免坐标与拓扑混淆，约定弧段方向使地块始终位于其左侧，外部面编号为 0。三个地块的面积均为 8，外框周长为 20；内部共享边为 \(a_8\)（长 2）、\(a_9\)（长 2）、\(a_{10}\)（长 4），故 \(L_s=8\)、\(L_b=20\)。由式 (2-1)，实体型结构需存储坐标总长 \(L_b+2L_s=36\)，拓扑型结构只需 \(L_b+L_s=28\)，节省率 \(\eta=8/36\approx22.2\%\)。这一组数字将在 WKT、Coverage、Geodatabase 与 TopoJSON 中反复出现，便于对照它们各自如何处理同一份几何。

**表 2-4 统一示例的三地块几何与拓扑要素**

| 地块 | 边界顶点（逆时针） | 面积 | 组成弧段（正向=内部在左） | 邻接面 |
| :--- | :--- | :--- | :--- | :--- |
| \(A\) | \((0,0),(2,0),(2,2),(2,4),(0,4),(0,0)\) | 8 | \(a_1,a_8,a_9,a_6,a_7\) | \(B,C\) |
| \(B\) | \((2,2),(6,2),(6,4),(2,4),(2,2)\) | 8 | \(a_4,a_5,-a_9,a_{10}\) | \(A,C\) |
| \(C\) | \((2,0),(6,0),(6,2),(2,2),(2,0)\) | 8 | \(a_2,a_3,-a_{10},-a_8\) | \(A,B\) |

注：\(n_1=(0,0),n_2=(2,0),n_3=(6,0),n_4=(6,2),n_5=(6,4),n_6=(2,4),n_7=(0,4),n_8=(2,2)\)；\(a_1: n_1 \to n_2\)、\(a_2: n_2 \to n_3\)、\(a_3: n_3 \to n_4\)、\(a_4: n_4 \to n_5\)、\(a_5: n_5 \to n_6\)、\(a_6: n_6 \to n_7\)、\(a_7: n_7 \to n_1\)、\(a_8: n_2 \to n_8\)、\(a_9: n_8 \to n_6\)、\(a_{10}: n_8 \to n_4\)。

### 2.4.1 实体型（非拓扑）数据存储格式

#### 1. WKT (Well-known Text)

**（1）语法规则。** WKT 是开放地理空间联盟（OGC）《简单要素访问》（Simple Feature Access）标准定义的文本编码，用关键字加圆括号描述几何对象。其核心语法可用如下简化的巴科斯—诺尔范式（BNF）表示，其中 `<coord>` 为两个或更多以空格分隔的数值：

```text
<geometry>   ::= <point> | <linestring> | <polygon> | <multipoint>
               | <multilinestring> | <multipolygon> | <geometrycollection>
<point>      ::= "POINT" <dim>? ( "EMPTY" | "(" <coord> ")" )
<linestring> ::= "LINESTRING" <dim>? ( "EMPTY" | "(" <coord> ("," <coord>)* ")" )
<ring>       ::= "(" <coord> ("," <coord>)* ")"        # 首末坐标必须相同
<polygon>    ::= "POLYGON" <dim>? ( "EMPTY" | "(" <ring> ("," <ring>)* ")" )
<dim>        ::= "Z" | "M" | "ZM"
```

三条容易忽略的规则是：第一，**同一坐标对内用空格分隔 \(x\ y\)，不同坐标对之间用逗号分隔**，不可在 \(x\) 与 \(y\) 之间写逗号；第二，**面的每一个环必须闭合**，即首点与末点坐标完全相同，且第一个环为外环（外壳），其余各环为内环（洞）；第三，维度后缀 `Z` 表示高程、`M` 表示测度（如里程、时间）、`ZM` 表示两者兼具，坐标维数相应变为 3 或 4。

WKT 支持点、线、面及其复合类型，完整类型与写法示例见表 2-5。

**表 2-5 WKT 主要几何类型与书写示例**

| 类型关键字 | 示例 | 说明 |
| :--- | :--- | :--- |
| `POINT` | `POINT (0 0)` / `POINT EMPTY` | 单个坐标对，可为空几何 |
| `LINESTRING` | `LINESTRING (0 0, 0 1, 1 2)` | 有序坐标串，允许自交 |
| `POLYGON` | `POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0), (1 1, 1 2, 2 2, 2 1, 1 1))` | 外环 + 内环（洞） |
| `MULTIPOINT` | `MULTIPOINT ((0 0), (1 1))` | 多个点 |
| `MULTILINESTRING` | `MULTILINESTRING ((0 0, 1 1), (2 2, 3 3))` | 多条线 |
| `MULTIPOLYGON` | `MULTIPOLYGON (((0 0, 1 0, 1 1, 0 1, 0 0)))` | 多个面，注意三层括号 |
| `GEOMETRYCOLLECTION` | `GEOMETRYCOLLECTION (POINT (3 4), LINESTRING (2 3, 3 4))` | 混合几何 |
| 维度后缀 | `POINT Z (1 2 3)` / `POINT ZM (1 2 3 100)` | 三维坐标 / 带测度 |

**（2）用 WKT 表达统一示例。** 按表 2-4 的逆时针顶点序列直接写出三个面的 WKT：

**表 2-6 统一示例的 WKT 表达**

| 地块 | WKT 字符串 | 顶点数（不含闭合末点） |
| :--- | :--- | :--- |
| \(A\) | `POLYGON ((0 0, 2 0, 2 2, 2 4, 0 4, 0 0))` | 5 |
| \(B\) | `POLYGON ((2 2, 6 2, 6 4, 2 4, 2 2))` | 4 |
| \(C\) | `POLYGON ((2 0, 6 0, 6 2, 2 2, 2 0))` | 4 |

注意 \(A\) 的东边界上多了一个共线点 \((2,2)\)：在实体型表达中，它是三条内部弧段的交汇结点，但 WKT 并不区分「数字化时多采的共线点」与「拓扑结点」，只是把它作为普通顶点写进坐标串；而这条边上的 \((2,2)\to(2,4)\) 又同时出现在 \(B\) 的边界中（以相反方向），\((2,2)\to(6,2)\) 同时出现在 \(C\) 的边界中。共享边界的坐标因此被重复书写，正是 2.2 节所述实体型冗余的具体体现。

![图 2-4 WKT 几何表达、带洞多边形与环方向约定](images/ch02_wkt_geometry.png)

**（3）环方向与坐标参照的易错点。** OGC WKT 本身只要求环闭合，并不强制规定外环方向；但不同下游规范的方向约定相反：GeoJSON（RFC 7946）遵循右手定则，要求**外环逆时针、内环顺时针**；Shapefile 规范则要求**外环顺时针、内环逆时针**（与第 1 章一致）。若数据在这几种格式间转换而不做环方向校正，常被误判为「面翻转」或「补集多边形」。此外，标准 WKT 不携带空间参照信息，只有扩展形式 EWKT 才允许在前面加 `SRID=4326;` 之类的前缀；WKT 也不记录任何属性字段。

**（4）程序实现与逐步讲解。** 下面给出一个仅依赖 Python 标准库的 WKT 词法—语法解析器，支持 `POINT`、`LINESTRING`、`POLYGON`、`MULTIPOLYGON`、`EMPTY` 与 `Z/M/ZM` 后缀，并用鞋带公式计算面积、用单位边集合统计共享边界。

**程序 2-2 WKT 解析、环闭合检验与面积/共享边冗余统计**

```python
# -*- coding: utf-8 -*-
"""程序 2-2 WKT 解析、环闭合检验与面积/共享边冗余统计"""
import re

def tokenize(wkt):
    return re.findall(r'[A-Za-z]+|[(),]|-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?', wkt)

class WKTParser:
    def __init__(self, text):
        self.t = tokenize(text)
        self.i = 0

    def peek(self):
        return self.t[self.i] if self.i < len(self.t) else None

    def take(self, s=None):
        tok = self.peek()
        if s is not None and tok != s:
            raise ValueError('期望 %s，实际 %s' % (s, tok))
        self.i += 1
        return tok

    def coord(self, dim):
        return tuple(float(self.take()) for _ in range(dim))

    def coord_list(self, dim):
        self.take('(')
        pts = [self.coord(dim)]
        while self.peek() == ',':
            self.take(',')
            pts.append(self.coord(dim))
        self.take(')')
        return pts

    def rings(self, dim):
        self.take('(')
        rs = [self.coord_list(dim)]
        while self.peek() == ',':
            self.take(',')
            rs.append(self.coord_list(dim))
        self.take(')')
        return rs

    def parse(self):
        raw = self.take().upper()
        m = re.fullmatch(r'(MULTI)?(POINT|LINESTRING|POLYGON)(ZM|Z|M)?', raw)
        if not m:
            raise ValueError('未支持的几何类型: ' + raw)
        multi, base, dimtag = m.groups()
        dim = {'Z': 3, 'M': 3, 'ZM': 4}.get(dimtag, 2)
        gtype = (multi or '') + base
        if self.peek() == 'EMPTY':
            self.take()
            return (gtype, None, dim)
        if gtype == 'POLYGON':
            return (gtype, [self.rings(dim)], dim)
        if gtype == 'MULTIPOLYGON':
            self.take('(')
            polys = [self.rings(dim)]
            while self.peek() == ',':
                self.take(',')
                polys.append(self.rings(dim))
            self.take(')')
            return (gtype, polys, dim)
        if gtype == 'LINESTRING':
            return (gtype, self.coord_list(dim), dim)
        if gtype == 'POINT':
            self.take('(')
            p = self.coord(dim)
            self.take(')')
            return (gtype, p, dim)
        raise ValueError('未支持的几何类型: ' + gtype)

def shoelace(ring):
    """鞋带公式：返回带符号面积（逆时针为正）"""
    return 0.5 * sum(ring[k][0] * ring[k + 1][1] - ring[k + 1][0] * ring[k][1]
                     for k in range(len(ring) - 1))

WKT = {
    'A': 'POLYGON ((0 0, 2 0, 2 2, 2 4, 0 4, 0 0))',
    'B': 'POLYGON ((2 2, 6 2, 6 4, 2 4, 2 2))',
    'C': 'POLYGON ((2 0, 6 0, 6 2, 2 2, 2 0))',
}

if __name__ == '__main__':
    arcs = {}
    for name, text in WKT.items():
        gtype, polys, dim = WKTParser(text).parse()
        ring = polys[0][0]
        assert ring[0] == ring[-1], name + ' 的环未闭合'
        assert gtype == 'POLYGON' and dim == 2
        area = abs(shoelace(ring))
        # 将环拆为单位边，用于统计共享边
        edges = set()
        for u, v in zip(ring, ring[1:]):
            edges.add(tuple(sorted((u, v))))
        arcs[name] = edges
        print('%s: %s，顶点 %d 个，面积 %.1f' % (name, gtype, len(ring) - 1, area))
    shared = arcs['A'] & arcs['B'] | arcs['A'] & arcs['C'] | arcs['B'] & arcs['C']
    all_edges = arcs['A'] | arcs['B'] | arcs['C']
    elen = lambda e: abs(e[0][0] - e[1][0]) + abs(e[0][1] - e[1][1])
    ls = sum(elen(e) for e in shared)
    lb = sum(elen(e) for e in all_edges - shared)
    print('共享单位边:', sorted(shared))
    print('共享边总长 Ls = %.1f，独立外边界长 Lb = %.1f，节省率 = %.1f%%' % (
        ls, lb, 100 * ls / (lb + 2 * ls)))
    print('带洞示例: POLYGON Z ((0 0 1, 4 0 1, 4 4 1, 0 4 1, 0 0 1),'
          ' (1 1 1, 1 2 1, 2 2 1, 2 1 1, 1 1 1))')
```

逐步骤讲解：

1. **词法切分**（`tokenize`）：用正则表达式把输入切为关键字、括号、逗号和数值记号，使坐标解析与空白字符无关。例如 `POLYGON ((0 0, 2 0, ...))` 被切为 `['POLYGON','(','(','0','0',',','2','0',...)]`。
2. **递归下降解析**（`WKTParser`）：`parse` 先用正则拆出几何类型与维度后缀，再按 `POLYGON → rings → coord_list → coord` 的层次逐级消耗记号；`MULTIPOLYGON` 比 `POLYGON` 多一层外括号，故先 `take('(')` 再循环读取若干个 `rings`。遇到 `EMPTY` 直接返回空几何。
3. **环闭合检验**：调用方检查 `ring[0] == ring[-1]`；若首末点不等，说明 WKT 违反规范，不能在 GIS 中构成合法面。
4. **面积与边集合**（`shoelace`）：对闭合环应用鞋带公式 \(\frac12\sum_{k}(x_k y_{k+1}-x_{k+1}y_k)\)，取绝对值得到面积；同时把环拆为无向单位边，三个面的边集合两两求交即得到共享边。
5. **冗余核算**：程序算得 \(L_s=8\)、\(L_b=20\)，代入式 (2-1) 得节省率 \(8/(20+16)=22.2\%\)，与节首的理论值一致；这也说明 WKT 虽便于人眼阅读与调试，却不适合作为大规模矢量数据的存储与传输格式。

#### 2. WKB (Well-known Binary)

WKB 是 WKT 的二进制对应形式，以连续字节流编码几何类型、坐标维度与坐标值，解决 WKT 文本冗余的问题，便于传输和在数据库中存储。它采用小端/大端字节序标记（1 字节）+ 几何类型码（4 字节整数）+ 坐标数据。以 `LINESTRING(0 0, 1 1, 2 1)` 为例（小端）：

```text
01                - byteOrder = wkbNDR（小端）
02000000          - wkbType = 2（LineString）
03000000          - numPoints = 3
0000000000000000  - x(0.0)      0000000000000000  - y(0.0)
000000000000F03F  - x(1.0)      000000000000F03F  - y(1.0)
0000000000000040  - x(2.0)      000000000000F03F  - y(1.0)
```

常见几何类型码为：`wkbPoint=1, wkbLineString=2, wkbPolygon=3, wkbMultiPoint=4, wkbMultiLineString=5, wkbMultiPolygon=6, wkbGeometryCollection=7`。扩展形式 EWKB 在类型码高位加入 Z、M 与 SRID 标志。

#### 3. GeoJSON

GeoJSON 基于 JSON 的要素编码格式，轻量、易读，便于 JavaScript 等脚本语言处理与 Web 端交互。GeoJSON 以要素集合（`FeatureCollection`）为单位组织数据，每个 `Feature` 含 `geometry`（可用 WKT 的同类几何结构以 JSON 数组表示）与 `properties`（属性）；它不内建拓扑关系，相邻要素的共享边界会被重复表示。以统一示例中的地块 \(B\) 为例，其几何片段为：

```json
{"type": "Polygon",
 "coordinates": [[[2, 2], [6, 2], [6, 4], [2, 4], [2, 2]]]}
```

按 RFC 7946，GeoJSON 的坐标顺序为 `[经度, 纬度]`，外环逆时针、内环顺时针；三地块合写为 `FeatureCollection` 时，\(a_9\) 与 \(a_{10}\) 两条共享边界各被写入两次。

![图 2-5 GeoJSON 要素结构示例](images/ch02_s042_image9_png.png)

#### 4. Shapefile

Shapefile 是 ESRI 公司的经典矢量格式，属于**非拓扑实体型数据结构**。它实际上是一个文件集合，而非单一文件：`.shp` 存储几何（直接存取、变长记录，每条记录描述一个 shape），`.shx` 存储几何要素的索引，`.dbf` 存储 dBASE 属性表，`.prj` 存储投影信息。几何与属性之间通过不重复的记录顺序代码建立一一对应关系。Shapefile 的一个已知局限是：同一文件只能存储单一几何类型（点、线或面之一），且不支持拓扑关系与空值。

![图 2-6 Shapefile 的主文件、索引文件与属性文件](images/ch02_s044_image13_png.png)

![图 2-7 Shapefile 主文件的变长记录结构](images/ch02_s045_image16_png.png)

![图 2-8 Shapefile 中的点、线、多边形实体](images/ch02_s047_image18_png.png)

![图 2-9 dBASE 属性表与几何记录的对应关系](images/ch02_s048_image21_png.png)

需要指出，Shapefile 虽然包含索引文件 `.shx`，但该索引仅用于快速定位记录在 `.shp` 中的偏移量，**并非空间索引**，也不表达要素间的拓扑关系。这一点常被初学者混淆。

**案例 2-1 Shapefile 的 2 GB 上限与“分幅”传统**

Shapefile 由 `.shp`（几何）、`.shx`（索引）、`.dbf`（属性）等文件组成，其内部偏移量用 32 位整数记录，因此单文件存在约 2 GB 的容量上限，属性字段名也被限制在 10 个字符以内。全国范围的高精度地块数据很容易触顶，行业里因此长期沿用“按县或按图幅分幅存储”的做法，代价是**跨幅查询与接边检查都要额外处理**。

这也是 GeoPackage（基于 SQLite 的单文件容器）与 PostGIS（数据库）逐步替代 Shapefile 的现实原因：没有 2 GB 限制、支持长字段名与空间索引，还能承载拓扑与版本。阅读格式文档时，“容量与精度限制”往往比字段名更值得记。

### 2.4.2 拓扑型数据存储格式

#### 1. Coverage

**（1）以文件夹为单位的强制拓扑。** Coverage 是 ESRI ArcInfo Workstation 的原生数据格式，一个 Coverage 就是一个以图层命名的文件夹，几何坐标与拓扑关系以二进制 `.adf` 文件存储，属性则放在 INFO 表中，两者通过内部顺序号关联。其核心设计是**强制存储拓扑关系**：只要数据存在，弧段—结点、弧段—左右多边形、多边形—弧段表就必须完整且一致，不存在「暂时没有拓扑」的状态。

**表 2-7 Coverage 工作空间的主要文件及作用**

| 文件 / 表 | 作用 | 对应 2.3 节的拓扑内容 |
| :--- | :--- | :--- |
| `arc.adf` | 弧段坐标串与弧段—结点、左—右多边形关系 | 弧段坐标、弧段—结点表、弧段—多边形表 |
| `arx.adf` | 弧段坐标的索引，加速按弧号取坐标 | 坐标访问加速 |
| `pal.adf` | 多边形—弧段列表（带符号弧号序列） | 多边形—弧段表，拓扑关键 |
| `lab.adf` | 面标注点（label point）坐标 | 面与标注点关联 |
| `bnd.adf` / `prj.adf` | 覆盖范围 / 投影与坐标信息 | 坐标参照 |
| `AAT` | 弧段属性表（Arc Attribute Table，INFO 表） | `FNODE#`, `TNODE#`, `LPOLY#`, `RPOLY#`, `LENGTH` |
| `PAT` | 点/面属性表（Polygon/Point Attribute Table，INFO 表） | `AREA`, `PERIMETER`, 用户属性与标注点坐标 |

注：内部编号 `ARC#`、`NODE#`、`POLY#` 由系统维护，唯一且不可编辑；`ARC-ID`、`POLY-ID` 为用户自定义外部标识，允许为 0 或负数。

**（2）统一示例的 Coverage 逻辑表。** 把表 2-4 的 8 个结点、10 条弧段按 Coverage 的字段填入，得到表 2-8 与表 2-9。这里约定左、右多边形字段取地块名，外部面记作 0；沿弧段方向，地块始终在弧段左侧，因此外边界弧段 \(a_1\sim a_7\) 均为「左=面、右=0」。

**表 2-8 统一示例的 Coverage 结点表（`lab.adf` 逻辑视图）与弧段表（`arc.adf` / `AAT` 逻辑视图）**

| NODE# | X | Y |  | ARC# | FROM-NODE | TO-NODE | LEFT-POLY | RIGHT-POLY | 坐标点数 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 0 | 0 |  | \(a_1\) | 1 | 2 | \(A\) | 0 | 2 |
| 2 | 2 | 0 |  | \(a_2\) | 2 | 3 | \(C\) | 0 | 2 |
| 3 | 6 | 0 |  | \(a_3\) | 3 | 4 | \(C\) | 0 | 2 |
| 4 | 6 | 2 |  | \(a_4\) | 4 | 5 | \(B\) | 0 | 2 |
| 5 | 6 | 4 |  | \(a_5\) | 5 | 6 | \(B\) | 0 | 2 |
| 6 | 2 | 4 |  | \(a_6\) | 6 | 7 | \(A\) | 0 | 2 |
| 7 | 0 | 4 |  | \(a_7\) | 7 | 1 | \(A\) | 0 | 2 |
| 8 | 2 | 2 |  | \(a_8\) | 2 | 8 | \(A\) | \(C\) | 2 |
|  |  |  |  | \(a_9\) | 8 | 6 | \(A\) | \(B\) | 2 |
|  |  |  |  | \(a_{10}\) | 8 | 4 | \(B\) | \(C\) | 2 |

**表 2-9 统一示例的 Coverage 多边形—弧段表（`pal.adf` 逻辑视图）与面属性表（`PAT` 逻辑视图）**

| POLY# | 弧段序列（负号=反向） | LANDUSE-ID | AREA | PERIMETER | LABEL-X | LABEL-Y |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| 0（外部面） | — | 0 | -24.0 | 20.0 | — | — |
| 1（\(A\)） | \(a_1,a_8,a_9,a_6,a_7\) | 101 | 8.0 | 12.0 | 0.8 | 2.0 |
| 2（\(B\)） | \(a_4,a_5,-a_9,a_{10}\) | 102 | 8.0 | 12.0 | 4.0 | 3.0 |
| 3（\(C\)） | \(a_2,a_3,-a_{10},-a_8\) | 103 | 8.0 | 12.0 | 4.0 | 1.0 |

注：Coverage 的 `PAT` 中记录 0 专指外部面，按 ArcInfo 惯例其 `AREA` 记为整个外边界面积的负值（本例为 \(-24.0\)），便于与合法面区分。表中面积、周长、标注点由 `CLEAN` / `BUILD` 自动计算，无需手工录入。

![图 2-10 Coverage 工作空间与三地块拓扑编码](images/ch02_coverage_tables.png)

**（3）拓扑构建流程逐步讲解。** Coverage 的拓扑不是手工填表，而是由 `CLEAN` / `BUILD` 命令从原始坐标自动生成：

1. **结点匹配**：按给定容差（fuzzy tolerance）把落在容差范围内的端点合并为同一 `NODE#`，避免浮点误差导致的「假悬挂弧段」。
2. **弧段求交与打断**：对所有线段求交，在交点处切分弧段，保证除端点外弧段互不相交，从而形成平面图（满足 2.3.3 节的欧拉公式条件）。
3. **生成左—右关系**：沿每条弧段从 `FROM-NODE` 走向 `TO-NODE`，按叉积判定哪一侧属于哪个面标注点，写入 `LPOLY#` 与 `RPOLY#`；只关联一条弧段的结点即悬挂结点，左右相同的弧段即桥。
4. **构建 PAL 与 PAT**：由左右多边形表反推每个面的有向弧段环（面在弧段左侧故取正向或反向），沿环追踪并计算 `AREA`、`PERIMETER`，写入 `pal.adf` 与 `PAT`。
5. **编辑后重建**：移动 \(a_8\) 的坐标后，\(A\)、\(C\) 的边界同步改变；但新增交点或改变邻接关系时须重新执行 `CLEAN` / `BUILD`，否则拓扑表会与坐标不一致。这正是「结构内建」的代价：质量有强约束，频繁编辑的维护成本却较高。

**（4）程序实现与逐步讲解。** 下面用 Python 复现 Coverage 的四张逻辑表，并演示 2.3.3 节所述的边界追踪、邻接查询与欧拉检验如何直接由拓扑表完成。

**程序 2-3 Coverage 拓扑表构建、边界追踪与邻接查询**

```python
# -*- coding: utf-8 -*-
"""程序 2-3 Coverage 拓扑表构建、边界追踪与邻接查询"""
def shoelace(ring):
    return 0.5 * sum(ring[k][0] * ring[k + 1][1] - ring[k + 1][0] * ring[k][1]
                     for k in range(len(ring) - 1))

# 结点表 lab.adf（逻辑视图）：编号 -> 坐标
NODES = {1: (0, 0), 2: (2, 0), 3: (6, 0), 4: (6, 2),
         5: (6, 4), 6: (2, 4), 7: (0, 4), 8: (2, 2)}
# 弧段—结点与左—右多边形表 arc.adf / AAT：弧号 -> (起点, 终点, 左面, 右面)
ARCS = {1: (1, 2, 'A', 0), 2: (2, 3, 'C', 0), 3: (3, 4, 'C', 0),
        4: (4, 5, 'B', 0), 5: (5, 6, 'B', 0), 6: (6, 7, 'A', 0),
        7: (7, 1, 'A', 0), 8: (2, 8, 'A', 'C'), 9: (8, 6, 'A', 'B'),
        10: (8, 4, 'B', 'C')}
POLYS = ['A', 'B', 'C']

def pal_table():
    """由左—右多边形表推导多边形—弧段表 PAL（面在弧段左侧，故取正向）"""
    pal = {p: [] for p in POLYS}
    for a, (_, _, lp, rp) in ARCS.items():
        if lp in pal:
            pal[lp].append(a)
        if rp in pal:
            pal[rp].append(-a)
    return pal

def trace_ring(pal_ring):
    """按 2.3.3 节的后继规则，把带符号弧段序列追踪为闭合坐标环"""
    def endpoint(signed):
        a, s = abs(signed), 1 if signed > 0 else -1
        f, t = ARCS[a][0], ARCS[a][1]
        return (NODES[f], NODES[t]) if s > 0 else (NODES[t], NODES[f])

    order = [pal_ring[0]]
    used = {pal_ring[0]}
    while True:
        cur = endpoint(order[-1])[1]
        nxt = None
        for s in pal_ring:
            if s not in used and endpoint(s)[0] == cur:
                nxt = s
                break
        if nxt is None:
            raise ValueError('边界未闭合，当前结点 %s' % (cur,))
        order.append(nxt)
        used.add(nxt)
        if len(used) == len(pal_ring):
            break
    ring = [endpoint(order[0])[0]]
    ring += [endpoint(s)[1] for s in order]
    return ring

def neighbors(p):
    """由弧段—多边形表直接回答邻接查询，无需坐标运算"""
    return sorted({side for _, (_, _, lp, rp) in ARCS.items()
                   for side in (lp, rp) if side != 0 and side != p and p in (lp, rp)})

if __name__ == '__main__':
    pal = pal_table()
    print('PAL（多边形—弧段表）:', pal)
    for p in POLYS:
        ring = trace_ring(pal[p])
        print('%s: 边界闭合=%s, 面积=%.1f, 周长=%.1f, 邻接面=%s' % (
            p, ring[0] == ring[-1], abs(shoelace(ring)),
            sum(abs(ring[k + 1][0] - ring[k][0]) + abs(ring[k + 1][1] - ring[k][1])
                for k in range(len(ring) - 1)), neighbors(p)))
    V, E, F = len(NODES), len(ARCS), len(POLYS) + 1
    print('欧拉检验 V - E + F = %d - %d + %d = %d' % (V, E, F, V - E + F))
    print('外部面 PAT 记录 0 的面积 = -%.1f（外边界总面积取负）' % (6 * 4))
```

逐步骤讲解：

1. **数据组织**：`NODES` 对应 `lab.adf`，`ARCS` 以「弧号 → (起点, 终点, 左面, 右面)」同时表达弧段—结点表和弧段—多边形表；外部面以 0 表示。
2. **反推 PAL**（`pal_table`）：遍历 `ARCS`，若左面是某个地块，就以正弧号加入该地块的弧段序列（面在左侧）；若右面是地块，则以负弧号加入（需反向使用）。例如 \(a_9\) 左 \(A\) 右 \(B\)，故 \(A\) 记 `+9`、\(B\) 记 `-9`；结果与表 2-9 完全一致。
3. **边界追踪**（`trace_ring`）：从第一条有向弧出发走到其终点，在未用弧段中查找「起点等于当前终点」的下一条；若找不到则报告边界未闭合。对 \(A\) 而言追踪顺序为 \(a_1\to a_8\to a_9\to a_6\to a_7\)，首尾结点均为 \(n_1\)。
4. **邻接查询**（`neighbors`）：只查 `ARCS` 的左右多边形字段，剔除 0 与自身，完全不做坐标运算。例如 \(A\) 经 \(a_9\) 与 \(B\) 相邻、经 \(a_8\) 与 \(C\) 相邻，\(B\) 与 \(C\) 经 \(a_{10}\) 相邻——三个地块两两通过共享弧段相连，而程序不需要知道任何坐标。真正只能由拓扑表而不能由"实体边界"直接读出的是**共点**：\(n_8\) 是 \(a_8,a_9,a_{10}\) 的交汇点，\(A,B,C\) 三面在此共点；这类"点接触"不记在弧段—多边形表里，须靠结点—面表（弧段的起点、终点字段）单独表达。也就是说，拓扑结构把「边邻接」压进弧段—多边形表，把「共点」留给结点—面表，两种关系各归其位，不必反复做坐标运算。
5. **全局检验**：由鞋带公式得三地块面积均为 8.0、周长均为 12.0；\(V-E+F=8-10+4=2\)，与式 (2-2) 相符，说明这套 Coverage 表在拓扑上自洽。

#### 2. Geodatabase

**（1）面向对象模型与要素类模式。** Geodatabase 是 Coverage 的后续演进，采用面向对象模型，把要素类（FeatureClass）、要素数据集（FeatureDataset）、拓扑、关系类、栅格数据集等统一存入关系数据库。按存储实现可分为文件地理数据库（File Geodatabase，一个 `.gdb` 文件夹）、个人地理数据库（Personal Geodatabase，`.mdb`）与企业级地理数据库（基于 PostgreSQL、Oracle 等数据库管理系统）。一个要素类对应数据库中的一个表，每条记录是一个要素，几何存入 `SHAPE` 字段，其余列为业务属性（表 2-10）。

**表 2-10 要素类 `LandParcel` 的字段定义示例**

| 字段名 | 数据类型 | 含义 | 是否系统维护 |
| :--- | :--- | :--- | :--- |
| `OBJECTID` | Object ID | 记录唯一标识 | 是 |
| `SHAPE` | Geometry (Polygon) | 面几何，每个要素独立存储坐标串 | 是 |
| `SHAPE_Length` | Double | 周长，几何更新时自动重算 | 是 |
| `SHAPE_Area` | Double | 面积，几何更新时自动重算 | 是 |
| `PARCEL_ID` | Text (20) | 地块编号，如 A、B、C | 否 |
| `LANDUSE` | Short Integer | 土地利用分类码 | 否 |
| `OWNER` | Text (60) | 权属人 | 否 |

关键在于：**Geodatabase 的几何存储方式与 Coverage 不同，它不强制把共享边界抽成一条弧段**。三个地块各自保存完整的闭合坐标环，这与 Shapefile、GeoJSON 一样属于简单要素存储；拓扑关系则作为独立的「拓扑对象」附加在要素数据集上，由用户按需要创建和验证。因此它被称为**规则驱动（按需定义拓扑）**。

![图 2-11 Geodatabase 拓扑规则驱动与脏区示意](images/ch02_geodb_topology.png)

**（2）拓扑规则与脏区验证。** 用户在要素数据集上建立拓扑时，选择若干拓扑规则，随后执行「验证（Validate）」。验证器只检查被编辑过、位于脏区（dirty area）内的要素，把违规位置记为错误要素或错误标注，待修正后重新验证。常用规则列于表 2-11。

**表 2-11 Geodatabase 常用拓扑规则及其几何含义**

| 规则名称 | 约束含义 | 典型用途 |
| :--- | :--- | :--- |
| `Must Not Have Gaps` | 同一要素类的面之间不得有未覆盖的缝隙 | 行政区划、地籍宗地无缝拼接 |
| `Must Not Overlap` | 同一要素类的面之间不得相互重叠 | 土地利用分类面互斥 |
| `Must Not Have Invalid Geometry` | 面环必须合法闭合、不得自交 | 数据入库前基本质检 |
| `Must Be Covered By Boundary Of` | 本类要素的边界须被另一类要素的边界覆盖 | 宗地边界与道路边界对齐 |
| `Boundary Must Be Covered By Boundary Of` | 面的边界必须完全由另一类线的边界构成 | 行政界线与河网/道路网一致 |

对「无缝隙、不重叠」两条规则，可用面积条件给出精确表述。设 \(R^\circ\) 为研究区域内部，\(P_1,\dots,P_n\) 为同一要素类中的 \(n\) 个面，则合法覆盖要求

\[
\mathrm{area}\left(R^\circ - \bigcup_{i=1}^{n} P_i\right)=0,\qquad
\mathrm{area}(P_i \cap P_j)=0\quad (i\ne j) \tag{2-3}
\]

第一式排除缝隙（存在未被任何面覆盖的内部区域），第二式排除重叠（存在被两个或更多面同时覆盖的区域）。两式的左边均可由多边形叠加运算（第 5、6 章）精确求出；程序 2-4 针对本节的轴对齐矩形地块，用坐标网格剖分给出等价且更直观的检验。

**（3）程序实现与逐步讲解。** 以统一示例为初始正确状态，模拟两种常见编辑错误：把 \(C\) 的上边界从 \(y=2.0\) 拖到 \(y=1.8\)（缝隙），或抬到 \(y=2.3\)（重叠）。

**程序 2-4 Geodatabase 按需拓扑规则验证（无缝隙、不重叠）与脏区定位**

```python
# -*- coding: utf-8 -*-
"""程序 2-4 Geodatabase 按需拓扑规则验证（无缝隙、不重叠）与脏区定位"""
BOUNDS = (0.0, 0.0, 6.0, 4.0)          # 研究区域外框
OK = {'A': (0, 0, 2, 4), 'B': (2, 2, 6, 4), 'C': (2, 0, 6, 2)}
GAP = dict(OK, C=(2, 0, 6, 1.8))       # 误把 C 上界由 2.0 拖到 1.8
OVERLAP = dict(OK, C=(2, 0, 6, 2.3))   # 误把 C 上界由 2.0 拖到 2.3

def validate(faces, bounds=BOUNDS, eps=1e-9):
    """对轴对齐矩形要素类执行 Must Not Have Gaps / Must Not Overlap"""
    rects = [bounds] + list(faces.values())
    xs = sorted({v for r in rects for v in (r[0], r[2])})
    ys = sorted({v for r in rects for v in (r[1], r[3])})
    gaps, overlaps = [], []
    for i in range(len(xs) - 1):
        for j in range(len(ys) - 1):
            c = (xs[i], ys[j], xs[i + 1], ys[j + 1])
            xm, ym = (c[0] + c[2]) / 2, (c[1] + c[3]) / 2
            cnt = sum(1 for x0, y0, x1, y1 in faces.values()
                      if x0 < xm < x1 and y0 < ym < y1)
            if cnt == 0:
                gaps.append(c)
            elif cnt > 1:
                overlaps.append(c)
    area = lambda c: (c[2] - c[0]) * (c[3] - c[1])
    bad = gaps + overlaps
    dirty = (min(c[0] for c in bad), min(c[1] for c in bad),
             max(c[2] for c in bad), max(c[3] for c in bad)) if bad else None
    touched = sorted(k for k, r in faces.items() for c in bad
                     if r[0] <= c[2] + eps and r[2] >= c[0] - eps
                     and r[1] <= c[3] + eps and r[3] >= c[1] - eps)
    return gaps, overlaps, dirty, touched

if __name__ == '__main__':
    for label, faces in [('初始正确', OK), ('缝隙编辑', GAP), ('重叠编辑', OVERLAP)]:
        gaps, overlaps, dirty, touched = validate(faces)
        ag, ao = sum((c[2] - c[0]) * (c[3] - c[1]) for c in gaps), \
                 sum((c[2] - c[0]) * (c[3] - c[1]) for c in overlaps)
        rules = []
        if ag > 1e-9:
            rules.append('Must Not Have Gaps(%.2f)' % ag)
        if ao > 1e-9:
            rules.append('Must Not Overlap(%.2f)' % ao)
        print('%s: %s | 脏区=%s | 涉及要素=%s' % (
            label, '、'.join(rules) if rules else '验证通过',
            '[%.2f,%.2f]-[%.2f,%.2f]' % dirty if dirty else '无', touched))
```

逐步骤讲解：

1. **几何状态**（`OK` / `GAP` / `OVERLAP`）：每个面以独立矩形 \((x_{\min},y_{\min},x_{\max},y_{\max})\) 存储，体现 Geodatabase「简单要素存储 + 附加规则」的组织方式；后两种状态只改动 `C` 的上界，对应一次顶点拖拽编辑。
2. **剖分坐标网格**（`validate`）：把所有面的 \(x\)、\(y\) 边界值与研究区域外框合并、排序，得到网格线 `xs`、`ys`。由于所有面均为轴对齐矩形，每个网格单元内部要么完全属于某个面，要么完全不属于，故只需按单元中心点 \((\bar x,\bar y)\) 数一数被几个面包含，即可精确判定覆盖次数。
3. **规则判定**：覆盖次数为 0 的单元是缝隙（违反 `Must Not Have Gaps`），大于 1 的单元是重叠（违反 `Must Not Overlap`）；把所有违规单元的坐标求和即得错误面积，与式 (2-3) 的两个积分条件完全对应。
4. **脏区与涉及要素**：取全部违规单元的外包矩形作为脏区，并筛选与该矩形相交或接触的要素作为需重验对象。缝隙情形下 \(A\) 的东边界在 \(y\in[1.8,2.0]\) 一段悬空，故 \(A,B,C\) 均需重验；这与 ArcGIS 脏区以受影响要素的范围更新一致。
5. **验证结果对照**（表 2-12）：三种状态的规则命中、错误面积与脏区如下。可以看到 Geodatabase 允许错误暂时存在（编辑不中断），再由验证器定位、修正、重验；而 Coverage 则在结构层面不允许左右多边形表出现不一致。

**表 2-12 统一示例三种编辑状态下的拓扑验证结果**

| 编辑状态 | 命中的拓扑规则 | 错误面积 | 脏区范围 | 脏区相邻要素 |
| :--- | :--- | :---: | :--- | :--- |
| 初始正确 | 无（验证通过） | 0.00 | 无 | 无 |
| \(C\) 上界降至 1.8 | `Must Not Have Gaps` | 0.80 | \([2,1.8]\times[6,2]\) | \(A,B,C\) |
| \(C\) 上界抬至 2.3 | `Must Not Overlap` | 1.20 | \([2,2]\times[6,2.3]\) | \(A,B,C\) |

注：一般曲线边界的多边形不适用矩形网格剖分，须改用多边形叠加求交与线段匹配（见第 5、6 章）；本程序针对轴对齐矩形保持精确，用于阐明规则验证的机制。

#### 3. TopoJSON

**（1）三步编码原理。** TopoJSON 是 GeoJSON 的扩展格式，由 Mike Bostock 提出，目标是在 Web 传输中消除相邻几何的坐标冗余、并保持简化后共享边界的一致性。其编码分三步：

1. **共享弧段抽取**：把全部几何的边界分解为不可再分的弧段（arc），每段由有序坐标点构成；每个多边形不再直接写坐标串，而是写弧段索引数组，负索引表示反向遍历该弧。
2. **量化与增量编码**：用 `transform.scale` 与 `transform.translate` 把浮点坐标映射为整数 \(q_x=\mathrm{round}((x-t_x)/s_x)\)、\(q_y=\mathrm{round}((y-t_y)/s_y)\)，再对每条弧只存首点绝对量化坐标和后续各点相对前一点的差值 \((\Delta q_x,\Delta q_y)\)。小整数与大量零差值显著缩短文本长度。
3. **多对象组织**：`objects` 下可放多个命名几何集合（如 `parcels`、`roads`），共用同一套 `arcs`，因而多图层之间的公共边界也无需重复。

**（2）统一示例的完整 TopoJSON。** 按图 2-12 把三地块边界抽为 7 条弧段，取 `scale=[0.001,0.001]`、`translate=[0,0]`，得到如下可直接解析的 TopoJSON：

```json
{
  "type": "Topology",
  "transform": {"scale": [0.001, 0.001], "translate": [0, 0]},
  "objects": {"parcels": {"type": "GeometryCollection", "geometries": [
    {"type": "Polygon", "id": "A", "arcs": [[0, 1, 2, 3]]},
    {"type": "Polygon", "id": "B", "arcs": [[4, 5, -3]]},
    {"type": "Polygon", "id": "C", "arcs": [[6, -5, -2]]}
  ]}},
  "arcs": [
    [[0, 0], [2000, 0]],
    [[2000, 0], [0, 2000]],
    [[2000, 2000], [0, 2000]],
    [[2000, 4000], [-2000, 0], [0, -4000]],
    [[2000, 2000], [4000, 0]],
    [[6000, 2000], [0, 2000], [-4000, 0]],
    [[2000, 0], [4000, 0], [0, 2000]]
  ]
}
```

反向引用采用 JavaScript 按位取反约定 `~i = -(i+1)`：例如 `~2 = -3` 表示将 `arc2` 倒序使用，`~4 = -5` 表示将 `arc4` 倒序使用，`~1 = -2` 表示将 `arc1` 倒序使用。由于标准 JSON 不含按位取反运算符，实际的 TopoJSON 文件中直接写等价的负整数 `-3`、`-5`、`-2`；本书为强调“第 \(i\) 条弧反向”的语义，在讲解与 Python 示例中使用 `~i` 记号。以 \(B\) 为例，沿 `[4, 5, -3]`（即 `[4, 5, ~2]`）行进得到 \((2,2)\to(6,2)\to(6,4)\to(2,4)\to(2,2)\)，恰为表 2-4 中 \(B\) 的逆时针外环；\(C\) 沿 `[6, -5, -2]` 同理闭合。

**表 2-13 统一示例七条弧段的坐标、量化坐标与增量编码（`scale=0.001`）**

| 弧号 | 实际坐标序列 | 量化坐标序列 | 增量编码 | 共享情况 |
| :---: | :--- | :--- | :--- | :--- |
| `arc0` | \((0,0)\to(2,0)\) | `(0,0),(2000,0)` | `[[0,0],[2000,0]]` | \(A\) 独享 |
| `arc1` | \((2,0)\to(2,2)\) | `(2000,0),(2000,2000)` | `[[2000,0],[0,2000]]` | \(A/C\) 共享 |
| `arc2` | \((2,2)\to(2,4)\) | `(2000,2000),(2000,4000)` | `[[2000,2000],[0,2000]]` | \(A/B\) 共享 |
| `arc3` | \((2,4)\to(0,4)\to(0,0)\) | `(2000,4000),(0,4000),(0,0)` | `[[2000,4000],[-2000,0],[0,-4000]]` | \(A\) 独享 |
| `arc4` | \((2,2)\to(6,2)\) | `(2000,2000),(6000,2000)` | `[[2000,2000],[4000,0]]` | \(B/C\) 共享 |
| `arc5` | \((6,2)\to(6,4)\to(2,4)\) | `(6000,2000),(6000,4000),(2000,4000)` | `[[6000,2000],[0,2000],[-4000,0]]` | \(B\) 独享 |
| `arc6` | \((2,0)\to(6,0)\to(6,2)\) | `(2000,0),(6000,0),(6000,2000)` | `[[2000,0],[4000,0],[0,2000]]` | \(C\) 独享 |

![图 2-12 TopoJSON 共享弧段、反向引用与增量编码](images/ch02_topojson_arcs.png)

**（3）压缩率分析。** 设每个面平均有 \(m\) 个顶点，共有 \(n\) 个面，共享弧段上的顶点被 \(k\) 个面引用（通常 \(k=2\)），共享顶点总数为 \(V_{\text{shared}}\)。GeoJSON 需重复书写所有面的坐标；TopoJSON 只需每个共享顶点存一次，但增加了弧段索引与元数据开销。若记单个坐标对的存储代价为 \(c_p\)、单个弧段索引代价为 \(c_i\)（显然 \(c_i\ll c_p\)），则近似有

\[
S_{\mathrm{geo}}\approx c_p N_{\mathrm{coord}}+c_a N_{\mathrm{attr}},\qquad
S_{\mathrm{topo}}\approx c_p\left(N_{\mathrm{coord}}-(k-1)V_{\mathrm{shared}}\right)+c_i N_{\mathrm{ref}}+S_{\mathrm{meta}} \tag{2-4}
\]

其中 \(N_{\mathrm{coord}}\) 为各面坐标总数，\(N_{\mathrm{ref}}\) 为弧段引用次数，\(S_{\mathrm{meta}}\) 为 `transform`、`objects` 等固定开销。由式 (2-4) 可见：**要素少、共享边短时，\(S_{\mathrm{meta}}\) 可能超过节省量，TopoJSON 反而更大**；只有当共享顶点规模足够大时，\((k-1)c_pV_{\mathrm{shared}}\) 才占主导。这一点在程序 2-5 的实测中得到了印证。

**（4）程序实现与逐步讲解。** 下面给出 TopoJSON 解码器，验证三地块解码后与原始坐标一致，实测体积对照，并演示「共享弧段抽稀一次、相邻两面同步更新」。

**程序 2-5 TopoJSON 解码、等价 GeoJSON 比对与共享弧段抽稀一致性**

```python
# -*- coding: utf-8 -*-
"""程序 2-5 TopoJSON 解码、等价 GeoJSON 比对与共享弧段抽稀一致性"""
import json

ORIG = {  # 统一示例三地块的原始环（与 WKT / Coverage 一致）
    'A': [(0, 0), (2, 0), (2, 2), (2, 4), (0, 4), (0, 0)],
    'B': [(2, 2), (6, 2), (6, 4), (2, 4), (2, 2)],
    'C': [(2, 0), (6, 0), (6, 2), (2, 2), (2, 0)],
}

TOPO = {
    'type': 'Topology',
    'transform': {'scale': [0.001, 0.001], 'translate': [0, 0]},
    'objects': {'parcels': {'type': 'GeometryCollection', 'geometries': [
        {'type': 'Polygon', 'id': 'A', 'arcs': [[0, 1, 2, 3]]},
        {'type': 'Polygon', 'id': 'B', 'arcs': [[4, 5, ~2]]},     # ~2 = -3，JSON 中写 -3
        {'type': 'Polygon', 'id': 'C', 'arcs': [[6, ~4, ~1]]},   # ~4 = -5, ~1 = -2
    ]}},
    'arcs': [
        [[0, 0], [2000, 0]],                     # arc0: (0,0)->(2,0)        A 独享
        [[2000, 0], [0, 2000]],                  # arc1: (2,0)->(2,2)        A/C 共享
        [[2000, 2000], [0, 2000]],               # arc2: (2,2)->(2,4)        A/B 共享
        [[2000, 4000], [-2000, 0], [0, -4000]],  # arc3: (2,4)->(0,4)->(0,0)  A 独享
        [[2000, 2000], [4000, 0]],               # arc4: (2,2)->(6,2)        B/C 共享
        [[6000, 2000], [0, 2000], [-4000, 0]],   # arc5: (6,2)->(6,4)->(2,4)  B 独享
        [[2000, 0], [4000, 0], [0, 2000]],       # arc6: (2,0)->(6,0)->(6,2)  C 独享
    ],
}

def decode_arcs(topo):
    sx, sy = topo['transform']['scale']
    tx, ty = topo['transform']['translate']
    out = []
    for delta in topo['arcs']:
        q = [tuple(delta[0])]
        for dx, dy in delta[1:]:
            q.append((q[-1][0] + dx, q[-1][1] + dy))
        out.append([(qx * sx + tx, qy * sy + ty) for qx, qy in q])
    return out

def arc_ref(arcs, idx):
    return list(reversed(arcs[~idx])) if idx < 0 else list(arcs[idx])

def decode_polygons(topo):
    arcs = decode_arcs(topo)
    res = {}
    for g in topo['objects']['parcels']['geometries']:
        for ring_idx in g['arcs']:
            ring = []
            for i in ring_idx:
                pts = arc_ref(arcs, i)
                ring += pts if not ring else pts[1:]
            res[g['id']] = ring
    return res

def grid_compare(k=6):
    """k×k 相邻格网：对比 TopoJSON 与等价 GeoJSON 的紧凑字节数"""
    v = {(i, j): i * (k + 1) + j for i in range(k + 1) for j in range(k)}
    h = {(i, j): (k + 1) * k + i * k + j for i in range(k) for j in range(k + 1)}
    arcs, geos = [], []
    for i in range(k + 1):
        for j in range(k):
            arcs.append([[i * 1000, j * 1000], [0, 1000]])      # 竖弧向上
    for i in range(k):
        for j in range(k + 1):
            arcs.append([[i * 1000, j * 1000], [1000, 0]])      # 横弧向右
    for i in range(k):
        for j in range(k):
            geos.append({'type': 'Polygon', 'id': 'g%d_%d' % (i, j),
                         'arcs': [[v[(i, j)], h[(i, j + 1)], ~v[(i + 1, j)], ~h[(i, j)]]]})
    topo = {'type': 'Topology',
            'transform': {'scale': [0.001, 0.001], 'translate': [0, 0]},
            'objects': {'grid': {'type': 'GeometryCollection', 'geometries': geos}},
            'arcs': arcs}
    feats = []
    for i in range(k):
        for j in range(k):
            ring = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1], [i, j]]
            feats.append({'type': 'Feature', 'properties': {'id': 'g%d_%d' % (i, j)},
                          'geometry': {'type': 'Polygon', 'coordinates': [ring]}})
    geo = {'type': 'FeatureCollection', 'features': feats}
    bt = len(json.dumps(topo, separators=(',', ':')).encode('utf-8'))
    bg = len(json.dumps(geo, separators=(',', ':')).encode('utf-8'))
    print('%d×%d 格网: TopoJSON %d B, GeoJSON %d B, 压缩 %.1f%%' % (
        k, k, bt, bg, 100 * (1 - bt / bg)))
    return bt, bg

if __name__ == '__main__':
    rings = decode_polygons(TOPO)
    for k, r in rings.items():
        assert r == ORIG[k], k + ' 解码坐标与原始环不一致'
        print('%s: 弧段环解码与原始坐标一致，顶点 %d 个' % (k, len(r) - 1))
    geo = {'type': 'FeatureCollection', 'features': [
        {'type': 'Feature', 'properties': {'id': k},
         'geometry': {'type': 'Polygon', 'coordinates': [r]}}
        for k, r in ORIG.items()]}
    bt = len(json.dumps(TOPO, separators=(',', ':')).encode('utf-8'))
    bg = len(json.dumps(geo, separators=(',', ':')).encode('utf-8'))
    print('TopoJSON %d B, 等价 GeoJSON %d B, 压缩 %.1f%%' % (bt, bg, 100 * (1 - bt / bg)))
    # 若数字化时在共享弧段 arc4 上多采一个共线点 (4,2)，B、C 会同时引用它
    TOPO['arcs'][4] = [[2000, 2000], [2000, 0], [2000, 0]]
    r1 = decode_polygons(TOPO)
    print('多采共线点后顶点数 B=%d, C=%d（两面同步增加）' % (len(r1['B']) - 1, len(r1['C']) - 1))
    # 对 arc4 做一次抽稀，B、C 的公共边界同步简化且保持一致
    TOPO['arcs'][4] = [[2000, 2000], [4000, 0]]
    r2 = decode_polygons(TOPO)
    sb = {tuple(sorted(e)) for e in zip(r2['B'], r2['B'][1:])
          if set(e) == {(2.0, 2.0), (6.0, 2.0)}}
    sc = {tuple(sorted(e)) for e in zip(r2['C'], r2['C'][1:])
          if set(e) == {(2.0, 2.0), (6.0, 2.0)}}
    print('抽稀后共享边仍一致:', sb == sc and len(sb) == 1)
    grid_compare()
```

逐步骤讲解：

1. **弧度还原**（`decode_arcs`）：按 TopoJSON 规范，每条弧的第一个增量是绝对量化坐标，其后各点是相对上一点的差，故用累加恢复量化坐标序列，再乘 `scale` 加 `translate` 得实际坐标。例如 `arc1` 的 `[[2000,0],[0,2000]]` 还原为 `(2000,0),(2000,2000)`，反变换后为 \((2,0),(2,2)\)。
2. **弧段引用**（`arc_ref`）：非负索引直接取正向弧；负索引 `i` 用 `~i` 得真实弧号并倒序返回，如 `~2` 即 `~(-3)=2` 且反转 `arc2`。
3. **环拼接**（`decode_polygons`）：依次拼接所引用弧段的坐标，跳过后续弧段的第一个点（与上一段末点重合），得到闭合环；程序断言三个面均与表 2-4 的原始坐标完全一致。
4. **体积实测**：在本示例的三地块小数据中，紧凑 JSON 下 TopoJSON 为 468 字节、等价 GeoJSON 为 410 字节，TopoJSON 反而大 14.1%，正是式 (2-4) 中 \(S_{\mathrm{meta}}\) 占主导所致；把示例扩大到 \(6\times6=36\) 个相邻格网后，TopoJSON 为 4005 字节、GeoJSON 为 4505 字节，节省 11.1%，已转为净收益。真实地图的共享边界通常含大量顶点且属性字段更多，节省更为明显。
5. **共享边一致性演示**：先给 `arc4` 人为插入一个共线点 \((4,2)\)，解码后 \(B\)、\(C\) 的顶点数同步由 4 增至 5；再对 `arc4` 抽稀回两端点，\(B\)、\(C\) 的公共边界同时恢复为单条 \((2,2)\to(6,2)\) 边且逐点一致。这正是 TopoJSON 相对 GeoJSON 的核心优势：共享边界只需简化一次，不会因单独简化两个面而裂开或重叠。

**（5）编码层拓扑与 GIS 分析拓扑的区别。** TopoJSON 的弧段索引只记录了「哪些几何共用哪条弧」这一编码层信息，其目的是压缩与保持简化/投影后的边界一致性。它**不记录**弧段左右多边形的完整语义、结点—弧段连接关系、面包含层次等，也不提供拓扑规则验证；若要开展第 2.3 节所述的邻接分析或 Coverage 式质检，仍需解码后重建拓扑表。概括地说：Coverage 是**结构内建的完整拓扑**，Geodatabase 是**规则驱动的可选拓扑**，TopoJSON 则是**面向传输的编码层拓扑**。

#### 4. 三种拓扑策略的比较

**表 2-14 Coverage、Geodatabase 与 TopoJSON 的拓扑策略对比**

| 比较维度 | Coverage | Geodatabase | TopoJSON |
| :--- | :--- | :--- | :--- |
| 定位 | 专业 GIS 的拓扑数据模型 | 面向对象地理数据库模型 | Web 矢量传输编码格式 |
| 几何存储 | 弧段坐标只存一次，强制共享 | 要素独立存坐标，按需建拓扑 | 共享弧段只存一次，量化增量编码 |
| 拓扑内容 | 结点—弧段、左右多边形、PAL 完整内建 | 用户选定的拓扑规则 + 验证结果 | 弧段索引与反向引用（编码层） |
| 编辑与校验 | 编辑后须 `CLEAN` / `BUILD`，不允许不一致长期存在 | 允许暂存错误，验证生成错误要素与脏区后修正 | 解码后在前端渲染，不做 GIS 质检 |
| 冗余与体积 | 低（共享边一次存储），格式不公开 | 较高（共享边重复存储），依赖数据库 | 低（量化 + 增量 + 弧段共享） |
| 典型场景 | 80—90 年代制图、地籍与网络分析 | 现代 GIS 数据管理、数据质量控制 | Web 地图发布、边界简化保持一致性 |

## 常见误区与自检清单

**格式选型速查**

| 场景 | 建议格式 | 理由 |
| :--- | :--- | :--- |
| 与 Web 前端交换少量数据 | GeoJSON | 文本可读、生态支持好；体积大，不适合大数据 |
| 桌面软件间交换、需广泛兼容 | Shapefile | 兼容性最好；有 2 GB 与字段名限制，注意分幅 |
| 单机管理大量图层与属性 | GeoPackage | 单文件、无 2 GB 限制、支持索引 |
| 多人协同、需空间 SQL 与拓扑 | PostGIS | 事务、并发、空间索引与拓扑扩展齐全 |
| 压缩传输相邻面数据 | TopoJSON | 共享弧段只存一次，相邻越密节省越明显 |

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 认为拓扑结构“只是省存储” | 省存储只是副产品，核心价值是邻接查询与一致性检查 | 2.2.2、2.3.5 |
| 把“洞”与“岛”混为一谈 | 洞是面内部的空区域（内环）；岛是面内部独立的同类面 | 1.2.2 |
| 认为环的走向可以随便写 | 走向决定面内与面外，且不同格式约定相反（Shapefile 外顺内逆、GeoJSON 外逆内顺） | 1.2.2、2.4 |
| 认为 GeoJSON 适合存全国数据 | 文本冗余大、无索引、坐标重复；大数据宜用 GeoPackage、PostGIS 或 TopoJSON | 2.4 |
| 编辑共享边界后不做拓扑检查 | 实体型结构不会自动同步，必须检查缝隙与重叠 | 2.2.2 |
| 把 DIME 当“过时格式”跳过 | 它是拓扑思想的原型，理解它才能读懂 Coverage 与 TopoJSON | 2.3.4 |

## 本章小结

1. 矢量数据结构通过坐标记录点、线、面；按是否显式存储拓扑关系，分为实体型（Spaghetti）与拓扑型两类。
2. 实体型结构按要素独立存储坐标与属性，简单直观，但共享边界重复存储（冗余量 \(L_s\)、节省率 \(\eta=L_s/(L_b+2L_s)\)），且无法检查拓扑一致性。
3. 拓扑属性在拉伸、压缩等拓扑变换下保持不变，与距离、面积等非拓扑属性相分离；基本拓扑元素为结点、弧段、多边形，对应连接性、区域定义与邻接性三种概念。
4. 结点—弧段、弧段—结点、弧段—多边形、多边形—弧段四张表相互索引，支撑路径追踪、邻接查询与由弧段重建闭合边界（建索引后复杂度 \(O(m)\)）；欧拉公式与度数条件可在无坐标运算下检验拓扑错误。
5. DIME 首次在实用数据产品中实现坐标与拓扑分离，POLYVRT 与 TIGER 延续了结点—弧段—多边形的组织思想；Coverage 强制内建拓扑，Geodatabase 转为按需定义拓扑规则，TopoJSON 则是面向压缩的编码层拓扑。
6. WKT/WKB、GeoJSON、Shapefile 属于常见非拓扑格式；WKT 以文本逐面书写坐标，共享边重复，且须留意环方向与 SRID 约定；Shapefile 的 `.shx` 只是记录偏移索引，并非空间索引。
7. Coverage 强制内建弧段—左右多边形与 PAL 表，Geodatabase 以要素类加拓扑规则实现按需验证与脏区管理，TopoJSON 则以共享弧段和量化增量编码实现 Web 传输压缩与简化一致性，三者的“拓扑”分属结构层、规则层与编码层。

## 关键术语与缩略语

**表 2-15 本章关键术语与缩略语（中英对照）**

| 中文 | 英文 / 缩写 | 简要释义 |
| :--- | :--- | :--- |
| 矢量数据结构 | vector data structure | 以坐标串表达点、线、面的数据组织方式 |
| 实体型结构 | Spaghetti structure | 要素独立存储、不显式记录拓扑关系 |
| 拓扑型结构 | topological structure | 显式记录邻接、关联、包含关系 |
| 拓扑属性 | topological property | 在拓扑变换下保持不变的关系属性 |
| 结点 / 弧段 / 多边形 | node / arc / polygon | 拓扑型矢量数据的三类基本元素 |
| 悬挂弧段 | dangling arc | 至少一端仅连一条弧段、伸入区域内部的弧段 |
| 桥 | bridge | 两侧属于同一多边形的弧段 |
| 左—右拓扑 | left-right topology | 沿弧段方向记录左右两侧多边形的编码 |
| 对偶独立地图编码 | DIME | 美国人口普查局提出的经典拓扑编码方法 |
| POLYVRT / TIGER | — | 多边形转换器 / 拓扑集成地理编码参照系统 |
| 规范文本 / 规范二进制 | WKT / WKB | OGC 几何文本与二进制编码 |
| WKT / WKB | — | OGC 规范文本 / 规范二进制几何编码 |
| WKT / WKB | — | OGC 规范文本 / 规范二进制几何编码 |
| WKT / WKB | — | OGC 规范文本 / 规范二进制几何编码 |
| GeoJSON / TopoJSON | — | 基于 JSON 的矢量格式 / 共享弧段压缩扩展 |
| Coverage / Geodatabase | — | 强制内建拓扑 / 规则驱动按需拓扑 |
| Coverage / Geodatabase | — | 强制内建拓扑 / 规则驱动按需拓扑 |
| Coverage / Geodatabase | — | 强制内建拓扑 / 规则驱动按需拓扑 |
| Shapefile | — | ESRI 的经典非拓扑矢量文件格式 |

## 本章参考文献

[1] 邬伦, 刘瑜, 张晶, 等. 地理信息系统——原理、方法和应用[M]. 北京: 科学出版社, 2001.

[2] 汤国安, 杨昕. ArcGIS 地理信息系统空间分析实验教程[M]. 2版. 北京: 科学出版社, 2012.

[3] DE BERG M, CHEONG O, VAN KREVELD M, et al. Computational Geometry: Algorithms and Applications[M]. 3rd ed. Berlin: Springer, 2008.

[4] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[5] CORBETT J P. Topological Principles in Cartography[R]. Technical Paper No. 48. Washington, DC: U.S. Bureau of the Census, 1979.

[6] PEUCKER T K, CHRISMAN N. Cartographic data structures[J]. The American Cartographer, 1975, 2(1): 55-69.

[7] WHITE M S. Technical Requirements and Standards for a Multipurpose Geographic Data System[J]. The American Cartographer, 1984, 11(1): 15-26.

[8] MARX R W. The TIGER System: Automating the Geographic Structure of the United States Census[J]. Government Publications Review, 1986, 13: 181-201.

[9] ESRI. ArcGIS Shapefile Technical Description: An ESRI White Paper[R]. Redlands: Environmental Systems Research Institute, 1998.

[10] BUTLER H, DALY M, DOYLE A, et al. GeoJSON: Format for Encoding Data for a Specific Geographic Location: RFC 7946[S]. Reston: Internet Engineering Task Force, 2016.

[11] BOSTOCK M. TopoJSON Specification[EB/OL]. https://github.com/topojson/topojson-specification.

## 插图说明

图 2-2、图 2-4、图 2-10、图 2-11、图 2-12 为本书自绘；其余插图引自原课程积累的教学素材，正式出版前须核实各图版权或改绘为原创示意图。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【基础】简述实体型数据结构与拓扑型数据结构的主要区别。实体型结构的“共享边界重复存储”会导致哪些具体问题？
2. 【基础】在一个包含三个相邻多边形的拓扑数据集中，如何通过“弧段—多边形表”判断多边形 A 和多边形 B 是否相邻？如果某条弧段的左右多边形标识相同，这条弧段在拓扑上意味着什么？
3. 【基础】简述 Shapefile 格式由哪些文件组成，各自的作用是什么。`.shx` 文件是空间索引吗？为什么？
4. 【基础】DIME 是为解决什么具体应用问题而设计的？它的“左右多边形”字段使哪类查询可以直接完成，而不需要几何计算？
5. 【进阶】比较 Coverage 与 Geodatabase 在拓扑处理策略上的差异。Geodatabase 的“按需定义拓扑规则”相比 Coverage 的“强制拓扑”，在哪些场景下更有优势？
6. 【进阶】TopoJSON 通过共享弧段减少了文件体积，但它所编码的“拓扑”与本章 2.3 节所讲的 GIS 拓扑数据结构是一回事吗？请说明理由。
7. 【进阶】设某行政区划图层中共享边界总长 \(L_s=120\) km、只属于单个面的边界总长 \(L_b=80\) km，分别计算实体型与拓扑型结构所需存储的坐标总长及节省率 \(\eta\)。
8. 【进阶】一个连通的平面拓扑图有 10 个结点、15 条弧段，若要满足欧拉公式，应有多少个面（含外部面）？若数据中存在 1 条悬挂弧段，欧拉公式是否仍然适用？请说明理由。
9. 【基础】对统一示例的三个地块 A、B、C，写出它们在 GeoJSON 中的三个外环坐标串，指出哪些坐标对被重复书写，并与 WKT 表达对照。
10. 【进阶】在程序 2-5 的 TopoJSON 中，若把 B 的弧段引用 `[4, 5, -3]`（即 `arc2` 反向）误写为 `[4, 5, 2]`，解码得到的 B 边界会发生什么变化？请结合 `~i = -(i+1)` 说明理由。

### 诊断题（找错）

1. 【进阶】某同学用“弧段—结点 + 左右多边形”组织两块相邻地块 A、B（A 在左、B 在右），得到下面的弧段表与多边形表。请找出**三处**不一致，逐处说明它破坏了哪条拓扑约束、会在下游引发什么后果，并给出修正：

| 弧段 | 起点 → 终点 | 左多边形 | 右多边形 |
| :--- | :--- | :-: | :-: |
| \(a_1\) | \(n_1\to n_2\) | A | 0 |
| \(a_2\) | \(n_2\to n_3\) | B | 0 |
| \(a_3\) | \(n_5\to n_4\) | A | 0 |
| \(a_4\) | \(n_5\to n_6\) | B | 0 |
| \(a_5\) | \(n_1\to n_4\) | A | 0 |
| \(a_6\) | \(n_2\to n_5\) | A | B |
| \(a_7\) | \(n_3\to n_6\) | B | 0 |
| \(a_8\) | \(n_6\to n_7\) | 0 | 0 |

| 多边形 | 弧段序列（正号表示按弧段原方向、负号表示反向） |
| :--- | :--- |
| A | \(+5,\ +1,\ -6,\ -3\) |
| B | \(+2,\ +7,\ -4,\ -6\) |

> 提示：按三条约束逐条核对——① 每条弧段的左、右多边形不得相同，且除最外边界外都不得为 0；② 结点度数应满足 \(d(n)\ge 2\)（否则为悬挂弧段或伪结点）；③ 每个多边形的弧段序列必须首尾相接（前一弧段的终点等于下一弧段的起点）。最后用 \(V-E+F\) 检验一致性，并说明它能否发现“悬挂弧段”这一类错误。

### 开放设计题

1. 【挑战】◆ 某省要维护“省市县三级行政区划边界”的年度更新，共享边界必须严格一致（不能出现缝隙与重叠），且每年约 200 处县级界线调整。请给出数据结构与流程设计并论证：(a) 选实体型（Shapefile/GeoJSON 各自独立存面）、Coverage 式强拓扑、Geodatabase 式按需拓扑规则，还是 TopoJSON 式共享弧段；(b) 一次“把某段界线向北平移 50 m”的操作，在上述四种方案中分别要改哪些数据、会不会产生缝隙；(c) 精度与容差取多少，如何用附录 B.3 的检查项做入库前的自动化质控；(d) 历史版本如何保存，才能既支持回溯又不让共享弧段失去一致性。

### 上机实验题

1. 【进阶】按程序 2-4 的思路，把 2.4 节三地块的 GeoJSON 坐标串解码为点线面几何，并与对应的 WKT 文本逐项比对，验证共享边界坐标是否一致。
2. 【进阶】取程序 2-5 的 TopoJSON，把弧段引用中的某个索引改为其反向形式（如 \(i\mapsto\sim i\)），重新解码并观察地块边界与面积的变化，结合 \(\sim i=-(i+1)\) 说明原因。
3. 【挑战】用 Python 由“弧段表 + 结点表”重建多边形，并实现三项自动检查：左右多边形是否互补、结点度数是否为 1（悬挂弧段）、环是否闭合；再用 \(V-E+F\) 检验一致性。最后故意把某条弧段的方向写反，观察哪几项检查会报警。
