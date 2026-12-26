# 第7章 表面数据结构

**【开篇情境：同一批散点，三种“地表”】**

工程测量给出一片区域上万个散点高程。施工方要算挖填方量，规划方要出等高线图，水文模型要一份规则格网 DEM。同一批散点，三种下游用途对应三种表面结构：TIN（三角面片，便于算体积、保留特征线）、等值线（便于制图与阅读）、规则格网（便于坡度与水文分析）。

它们之间靠“内插”与“剖分”连接：怎样从散点估计任意位置的高程（IDW、样条、克里金），怎样把散点连成“形状最好”的三角网（Delaunay 及其约束形式），怎样从格网或三角网追踪等值线（Marching Squares）。本章的难点不在公式，而在**为什么这样构造**：为什么空外接圆性质能避免狭长三角形？为什么克里金要解一个带约束的线性方程组？

**【本章导读】**

前几章处理的点、线、面多为离散地理实体，而地表高程、温度、降水等现象在空间上连续变化。为在计算机中表达这类连续现象，需要表面数据结构。本章讨论三种主流表达方式：规则格网（DEM）、不规则三角网（TIN）与等值线，介绍从离散采样点生成这些结构的关键算法——空间内插、Delaunay 三角剖分与等值线追踪，并进一步讲解 TIN 的点—边—三角形三表拓扑结构及其与 Voronoi 图的对偶关系。

**【学习目标】**

学完本章后，应能够：
1. **理解**等值线、规则格网、TIN 三种表面表达方式的特征与适用场景，了解混合数据结构与多尺度地形建模趋势；
2. **掌握**双线性多项式内插、二元样条（双三次）内插与移动拟合法的基本思想；
3. **掌握**反距离加权（IDW）的权重公式、参数 \(p\) 与 \(s\) 的作用，理解其“牛眼”效应的成因；
4. **了解**普通克里金的基本思想、半变异函数（块金、变程、基台）与矩阵方程形式，以及简单/通用克里金的区别与数据精度评价方法；
5. **掌握** Delaunay 三角剖分的两条基本性质及其等价关系，理解 Lawson 逐点插入与 Bowyer-Watson 增量算法的流程与复杂度；
6. **掌握** Guibas–Stolfi 分治算法的下公切线、拉链缝合与半边结构，理解约束 Delaunay 三角剖分（CDT）的核心思路与关键谓词；
7. **掌握** TIN 点表、边表、三角形表的组织方式与存储量估算，能完成邻接查询，并理解其与半边结构的分工；
8. **理解** Voronoi 单元定义与垂直平分线方程推导，掌握由 Delaunay 外心对偶构造 Voronoi 图的步骤与无界单元的处理；
9. **掌握** Marching Squares 的单元状态编码与线性插值求交方法，理解鞍点歧义的处理；
10. **了解**基于 TIN 的等值线提取与拓扑拼接流程；
11. **了解**点云/LiDAR 的数据形态、地面滤波的必要性与“点云→格网”的三条路径，能区分 DEM、DSM 与 CHM。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 三种表面表达怎么选？ | 7.1 | 等值线宜制图，格网宜运算，TIN 宜变分辨率 |
| 散点怎么变成格网？ | 7.2 | 整体、分块、逐点内插；IDW 与克里金的差别在“是否建模空间相关” |
| 散点怎么连成三角网？ | 7.3 | Delaunay 的空外接圆等价于最大最小角；增量、分治、约束三种实现 |
| TIN 怎么存、怎么查邻接？ | 7.3.4 | 点—边—三角形三表；与半边结构分工 |
| 等值线怎么追踪？ | 7.4 | Marching Squares 的 16 种状态与鞍点消歧 |
| 点云怎么变成 DEM？ | 7.5 | 先地面滤波，再按格内统计、三角剖分或体素抽稀内插；DEM≠DSM |

## 7.1 概述

表面可抽象为某种属性在二维区域上的连续分布。常见表达方式有三种：

1. **等值线（Contour）**：将属性值相同的点连成线。直观，适合制图，但不便于直接进行三维分析。
2. **规则格网（Grid / DEM）**：将区域划分为规则网格，每格存储一个属性值。结构简单，利于矩阵运算，但存在数据冗余。
3. **不规则三角网（TIN）**：将离散采样点连成三角面。分辨率可变，能保留地形特征线，但数据结构与算法较复杂。

**三者的定量比较**：设研究区面积为 \(A\)，规则格网的像元边长为 \(a\)，则格网存储量为 \(A/a^2\) 个像元；TIN 的存储量取决于采样点数 \(N\) 与三角形数（约为 \(2N\)），与地形复杂度相关而非与面积直接相关。在地形平缓区域，TIN 可用较少节点达到与密格网相当的精度；在地形破碎区域，TIN 的节点数可能超过等效格网。因此，TIN 的优势在于**变分辨率**：平坦处节点稀疏，特征处节点密集，而格网的分辨率在全图统一。

**表 7-1 三种表面表达方式的比较**

| 表达方式 | 数据组织 | 主要优点 | 主要局限 |
| :--- | :--- | :--- | :--- |
| 等值线 | 等高线坐标串 | 直观、适合制图与人文阅读 | 不便于直接作坡度、水文等三维分析 |
| 规则格网（DEM） | 二维高程矩阵 | 结构简单、矩阵运算高效 | 全图统一分辨率，平坦区冗余大 |
| 不规则三角网（TIN） | 点—边—三角形拓扑 | 变分辨率、可保留特征线 | 数据结构与算法较复杂 |

三者在精度、存储量、分析便利性上各有取舍，实际应用中常根据数据来源与分析目的选用，或相互转换。

![图 7-1 等值线表面表达](images/ch07_s005_image4_jpeg.jpeg)

![图 7-2 规则格网（Grid）表面表达](images/ch07_s008_image8_png.png)

![图 7-3 不规则三角网（TIN）表达与三角形拓扑关系文件](images/ch07_s012_image14_emf.png)

## 7.2 规则格网生成算法（空间内插）

将离散采样点推求为连续网格，其理论基础是**空间相关性**：距离越近的样本，属性值越相似。

### 7.2.1 数据取样与整体内插

建立 DEM 的第一步是取样，常见方式包括等值线取样、随机取样（特征点）与规则网格取样。

整体内插法用一个覆盖全区域的高次多项式拟合所有采样点，通过最小二乘法求解系数。但在地形起伏复杂的区域，低次多项式难以拟合；强行提高次数又会在边缘产生剧烈震荡（**龙格现象**）。因此，整体内插在现代 GIS 工程中已很少单独使用，通常采用分块内插或逐点内插。

**龙格现象的定量说明**：取经典 Runge 函数 \(f(x)=\dfrac{1}{1+25x^2}\)（\(x\in[-1,1]\)），在等距节点上作 \(n\) 次多项式插值。插值误差满足

\[
\|f-p_n\|_\infty\le (1+\Lambda_n)\,\inf_{q\in\mathcal P_n}\|f-q\|_\infty,\qquad
\Lambda_n=\max_{x\in[-1,1]}\sum_{k=0}^{n}|\ell_k(x)| \tag{7-1}
\]

其中 \(\ell_k\) 为 Lagrange 基函数，\(\Lambda_n\) 称 Lebesgue 常数。等距节点时 \(\Lambda_n\sim \dfrac{2^{n+1}}{e n\ln n}\) 随 \(n\) 指数增长，导致边缘误差反而发散（Runge, 1901）；而改用 Chebyshev 节点 \(x_k=\cos\frac{(2k+1)\pi}{2n+2}\) 可使 \(\Lambda_n=O(\ln n)\)，误差一致收敛。这说明：提高全局多项式次数并不总能提高精度，局部内插（分块或逐点）比全局高次多项式更稳健。

![图 7-4 整体内插示意：高次多项式在边缘易震荡](images/ch07_s021_image17_png.png)

### 7.2.2 分块内插：双线性多项式内插

在规则分布的采样点中，取待插点周围最近的四个点构成矩形单元，用双线性多项式曲面逼近四角高程。

设四角高程为 \(z_1, z_2, z_3, z_4\)，模型为：

\[
z(x,y) = a_0 + a_1 x + a_2 y + a_3 xy
\]

**系数求解的推导**：将四个角点坐标代入模型，得到 \(4 \times 4\) 线性方程组：

\[
\begin{bmatrix}
1 & x_1 & y_1 & x_1 y_1 \\
1 & x_2 & y_2 & x_2 y_2 \\
1 & x_3 & y_3 & x_3 y_3 \\
1 & x_4 & y_4 & x_4 y_4
\end{bmatrix}
\begin{bmatrix}
a_0 \\ a_1 \\ a_2 \\ a_3
\end{bmatrix}
=
\begin{bmatrix}
z_1 \\ z_2 \\ z_3 \\ z_4
\end{bmatrix}
\]

**显式求解**：设矩形四角为 \((x_0,y_0)\)、\((x_0+\Delta x,y_0)\)、\((x_0,y_0+\Delta y)\)、\((x_0+\Delta x,y_0+\Delta y)\)，对应高程 \(z_1,z_2,z_3,z_4\)。将四角代入 \(z=a_0+a_1x+a_2y+a_3xy\) 逐次相减：

\[
a_0=z_1-a_1x_0-a_2y_0+a_3x_0y_0,\quad
a_1=\frac{z_2-z_1}{\Delta x},\quad
a_2=\frac{z_3-z_1}{\Delta y},\quad
a_3=\frac{z_4-z_3-z_2+z_1}{\Delta x\,\Delta y}. \tag{7-2}
\]

由式 (7-2) 可见系数矩阵的行列式为 \(\Delta x^2\Delta y^2\ne 0\)（矩形时唯一解）；当四点接近共线即 \(\Delta x\Delta y\to0\) 时 \(a_3\) 发散，矩阵接近奇异。

**归一化形式的等价推导**：设矩形左下角为 \((x_0, y_0)\)，边长为 \(\Delta x, \Delta y\)，归一化坐标 \(u = (x - x_0)/\Delta x\)，\(v = (y - y_0)/\Delta y\)，则 \(u, v \in [0,1]\)。在归一化坐标下，四角分别为 \((0,0)\)、\((1,0)\)、\((0,1)\)、\((1,1)\)。将这四个坐标代入双线性模型，可解得：

\[
z(u,v) = (1-u)(1-v)z_1 + u(1-v)z_2 + (1-u)v z_3 + uv z_4
\]

**等价性验证**：将 \(u=0, v=0\) 代入，得 \(z = z_1\)；\(u=1, v=0\) 得 \(z_2\)；\(u=0, v=1\) 得 \(z_3\)；\(u=1, v=1\) 得 \(z_4\)。四个角点条件均满足，而双线性函数由四角值唯一确定，故归一化形式与原模型等价。归一化形式无需解方程组，直接代入即可，是工程中的标准做法。

**几何意义**：归一化形式等价于先在 \(X\) 方向做两次线性插值（得到下边与上边的插值点），再在 \(Y\) 方向做一次线性插值。这正是“双线性”名称的来源。

**算法步骤**：
1. 定位包含待插点的网格单元，获取四角坐标与高程。
2. 计算归一化比例 \(u = (x - x_{\min})/\Delta x\)，\(v = (y - y_{\min})/\Delta y\)。
3. 代入归一化公式计算 \(z\)。

**程序 7-1 双线性内插**

```python
def bilinear_interpolation(z1, z2, z3, z4, u, v):
    """四角顺序：z1 左下, z2 右下, z3 左上, z4 右上；u,v ∈ [0,1]"""
    return ((1 - u) * (1 - v) * z1 + u * (1 - v) * z2 +
            (1 - u) * v * z3 + u * v * z4)

if __name__ == '__main__':
    assert bilinear_interpolation(10, 20, 30, 40, 0.5, 0.5) == 25.0
```

### 7.2.3 分块内插：二元样条函数（双三次多项式）

双线性内插在分块边界处仅保证函数值连续，一阶导数一般不连续。为使曲面更光滑，**二元样条函数内插法**在每个正方形分块单元上拟合双三次多项式：

\[
z(x,y)=\sum_{i=0}^{3}\sum_{j=0}^{3} a_{ij} x^i y^j
\]

共 16 个待定系数。**Hermite 基函数推导**：先在一维区间 \([0,1]\) 上，由端点值 \(z(0),z(1)\) 与端点导数 \(z'(0),z'(1)\) 四个条件唯一确定三次多项式

\[
z(u)=h_{00}(u)z(0)+h_{10}(u)z'(0)+h_{01}(u)z(1)+h_{11}(u)z'(1), \tag{7-3}
\]

其中 \(h_{00}=2u^3-3u^2+1\)、\(h_{10}=u^3-2u^2+u\)、\(h_{01}=-2u^3+3u^2\)、\(h_{11}=u^3-u^2\)，满足 \(h_{ij}^{(m)}(0/1)\) 的 Kronecker 条件。沿 \(u,v\) 两方向作张量积，即 \(z(u,v)=\mathbf h(u)^{\mathsf T}\mathbf M\,\mathbf h(v)\)，其中 \(\mathbf M\) 由 4 个角点函数值 \(z\)、一阶偏导 \(z_u,z_v\) 与二阶混合偏导 \(z_{uv}\)（共 \(4\times4=16\) 个约束）组成。相邻分块在公共边共享边上的 \(z\) 与法向导数，故整体达到 \(C^1\) 连续——这正是双线性内插（仅 \(C^0\)）所不具备的。其特点是分段函数、每次仅用局部邻域数据，曲面光滑但计算量高于双线性内插。

**程序 7-2 双三次 Hermite 张量积内插**

```python
import numpy as np

def hermite_basis(u):
    """式 (7-3) 的四个 Hermite 基函数 h00, h10, h01, h11"""
    return np.array([2*u**3 - 3*u**2 + 1, u**3 - 2*u**2 + u,
                     -2*u**3 + 3*u**2, u**3 - u**2])

def grid_derivatives(Z):
    """用全局中心差分估计每个格网点的 u、v 方向偏导，保证相邻块导数一致"""
    rows, cols = Z.shape
    zu = np.zeros_like(Z, dtype=float)
    zv = np.zeros_like(Z, dtype=float)
    for j in range(rows):
        for i in range(cols):
            zu[j, i] = ((Z[j, i+1] - Z[j, i-1]) / 2 if 0 < i < cols - 1
                        else (Z[j, 1] - Z[j, 0] if i == 0 else Z[j, -1] - Z[j, -2]))
            zv[j, i] = ((Z[j+1, i] - Z[j-1, i]) / 2 if 0 < j < rows - 1
                        else (Z[1, i] - Z[0, i] if j == 0 else Z[-1, i] - Z[-2, i]))
    return zu, zv

def bicubic_interp(Z, u, v):
    """Z: 4×4 格网高程（u 沿列、v 沿行），u,v ∈ [0,1]"""
    Z = np.asarray(Z, dtype=float)
    zu, zv = grid_derivatives(Z)
    h = hermite_basis(u)
    # 沿 u 方向对四行分别做 Hermite，得到四个值与四个 v 向偏导端点
    vals = [float(h @ [Z[j, 0], zu[j, 0], Z[j, 3], zu[j, 3]]) for j in range(4)]
    dvs = [float(h @ [zv[j, 0], 0.0, zv[j, 3], 0.0]) for j in range(4)]
    return float(hermite_basis(v) @ [vals[0], dvs[0], vals[3], dvs[3]])

if __name__ == '__main__':
    Z = np.array([[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5], [3, 4, 5, 6]])
    print('四角:', bicubic_interp(Z, 0, 0), bicubic_interp(Z, 1, 0),
          bicubic_interp(Z, 0, 1), bicubic_interp(Z, 1, 1))
    print('中心:', bicubic_interp(Z, 0.5, 0.5))
```

**逐步讲解**：

1. `hermite_basis(u)` 按式 (7-3) 给出四个基函数 \(h_{00},h_{10},h_{01},h_{11}\)，满足端点值与端点导数的 Kronecker 条件，故任意三次多项式可由四个边界条件唯一确定。
2. `grid_derivatives` 对 4×4 格网的所有角点用**全局中心差分**估计 \(z_u,z_v\)，边界处用单侧差分。因为同一格网点只算一次导数并被左右/上下相邻块共同使用，公共边上的一阶导数必然一致（\(C^1\) 连续）。
3. 先沿 \(u\) 方向对四行分别插值，得到 4 个关于 \(v\) 的函数值 `vals` 与 4 个 \(v\) 向偏导端点 `dvs`；这相当于把 \(\mathbf h(u)\) 作用于张量积系数矩阵的列。
4. 再沿 \(v\) 方向以 `vals[0], vals[3]` 为端点值、`dvs[0], dvs[3]` 为端点导数作第二次 Hermite 插值，即完成 \(z(u,v)=\mathbf h(u)^{\mathsf T}\mathbf C\,\mathbf h(v)\)。严格构造需 16 个边界条件，包含四角混合偏导 \(z_{uv}\)；本程序将其近似为 0（也可由二阶差分估计），对平缓地形足够精确。

### 7.2.4 逐点内插：移动拟合法

**移动拟合法**以每个待定点 \(P(x_p,y_p)\) 为局部坐标原点，在搜索圆内取 \(n\) 个采样点，用二次多项式拟合邻域地表：

\[
z = a x^2 + b y^2 + c xy + d x + e y + f
\]

其中 6 个系数至少需要 6 个采样点；当搜索圆内点数 \(n>6\) 时，用最小二乘法求解系数。**正规方程推导**：记设计矩阵 \(\mathbf X\in\mathbb R^{n\times6}\) 的第 \(k\) 行为 \([x_k^2,y_k^2,x_ky_k,x_k,y_k,1]\)，参数 \(\boldsymbol\alpha=(a,b,c,d,e,f)^{\mathsf T}\)，观测 \(\mathbf z=(z_1,\dots,z_n)^{\mathsf T}\)。最小化加权残差平方和

\[
S(\boldsymbol\alpha)=\sum_{k=1}^{n} w_k\bigl(z_k-\mathbf x_k^{\mathsf T}\boldsymbol\alpha\bigr)^2
=\|\mathbf W^{1/2}(\mathbf z-\mathbf X\boldsymbol\alpha)\|^2,
\]

令梯度 \(\nabla_{\boldsymbol\alpha}S=2\mathbf X^{\mathsf T}\mathbf W(\mathbf X\boldsymbol\alpha-\mathbf z)=\mathbf 0\)，得正规方程

\[
\left(\mathbf X^{\mathsf T}\mathbf W\mathbf X\right)\boldsymbol\alpha=\mathbf X^{\mathsf T}\mathbf W\mathbf z. \tag{7-4}
\]

解出后代入待插点局部原点 \((0,0)\) 得 \(z_P=f\)。搜索圆半径过小会导致点数不足（矩阵奇异），过大则平滑过度，通常取平均采样点间距的 2–3 倍。当取一次多项式且仅用最近若干点加权平均时，即退化为下面的加权平均法（IDW）。

**程序 7-3 移动拟合法（加权最小二乘二次曲面）**

```python
import numpy as np

def moving_fit(xp, yp, samples, radius, weights=None):
    """
    samples: [(x, y, z), ...]；以 (xp,yp) 为局部原点，在 radius 内拟合二次曲面
    返回待插点高程 z_P = f（局部原点处的常数项）
    """
    pts = []
    for x, y, z in samples:
        dx, dy = x - xp, y - yp
        dist = np.hypot(dx, dy)
        if dist <= radius:
            w = 1.0 if weights is None else weights(dist)
            pts.append((dx, dy, z, w))
    if len(pts) < 6:
        raise ValueError('搜索圆内采样点少于 6 个，正规方程奇异')
    X = np.array([[dx*dx, dy*dy, dx*dy, dx, dy, 1.0] for dx, dy, _, _ in pts])
    z = np.array([v for _, _, v, _ in pts])
    W = np.diag([w for _, _, _, w in pts])
    alpha = np.linalg.solve(X.T @ W @ X, X.T @ W @ z)   # 式 (7-4)
    return float(alpha[5])                              # 局部原点 (0,0) 处 z = f

if __name__ == '__main__':
    samples = [(i*0.3, j*0.3, (i*0.3)**2 + 2*(j*0.3)**2)
               for i in range(-4, 5) for j in range(-4, 5)]
    print('z(0,0) =', round(moving_fit(0, 0, samples, 1.5), 6))
    print('z(0.3,0.6) =', round(moving_fit(0.3, 0.6, samples, 1.5), 6))
```

**逐步讲解**：

1. 把待插点 \((x_p,y_p)\) 作为局部坐标原点，对采样点作平移 \((dx,dy)=(x-x_p,\ y-y_p)\)，于是待插值直接等于常数项 \(f\)，免去代入原点时的计算与舍入误差。
2. 按搜索半径 `radius` 筛选邻域点；若不足 6 个，6 个系数 \(a,\dots,f\) 无法唯一确定，应扩大半径或改用低阶模型。
3. 逐点构造设计矩阵行 \([dx^2,dy^2,dx\,dy,dx,dy,1]\) 与权重矩阵 \(W=\operatorname{diag}(w_k)\)，其中权重常取 \(w_k=1/d_k^2\)，使远处点影响更小。
4. 解式 (7-4) 的正规方程 \((\mathbf X^{\mathsf T}\mathbf W\mathbf X)\boldsymbol\alpha=\mathbf X^{\mathsf T}\mathbf W\mathbf z\)，取 \(\alpha_5=f\) 返回。上例采样自真曲面 \(z=x^2+2y^2\)，在任意待插点都能精确复现真值。

### 7.2.5 逐点内插：反距离加权法（IDW）

当采样点不规则分布时，分块法不适用。IDW 的基本思想是：待插点的值受周围样本影响，距离越近权重越大。

基础权重为 \(1/d_i\)。若待插点与某样本重合（\(d_i = 0\)），会出现除零。为此引入平滑参数 \(s\) 与距离衰减指数 \(p\)：

\[
z = \frac{\sum_{i=1}^{N} \left(\frac{1}{d_i + s}\right)^{p} z_i}{\sum_{i=1}^{N} \left(\frac{1}{d_i + s}\right)^{p}}
\]

其中 \(N\) 为参与计算的样本数，\(p\) 通常取 2。

**权重的性质**：

1. **归一化**：分母为所有权重之和，保证输出是样本值的加权平均，结果落在样本值的最大值与最小值之间。
2. **距离衰减**：\(p\) 越大，近处样本的权重优势越明显，插值结果越“贴近”最近样本；\(p\) 越小，远处样本的影响越大，结果越平滑。
3. **平滑参数 \(s\)**：\(s > 0\) 时，即使 \(d_i = 0\)，权重也为有限值 \(1/s^p\)，避免除零；同时 \(s\) 使近处样本的权重不至于过度集中，起到平滑作用。

**归一化与凸包性证明**：令 \(w_i=(d_i+s)^{-p}>0\)，则 \(\sum w_i>0\) 且 \(\sum (w_i/\sum w_j)=1\)。由于权重全正且和为 1，插值结果是样本值的凸组合：

\[
\min_{1\le i\le N} z_i\ \le\ z\ \le\ \max_{1\le i\le N} z_i. \tag{7-5}
\]

式 (7-5) 表明 IDW 不会产生超出样本范围的极值（不同于高次多项式内插）。

**“牛眼”效应的定量推导**：设待插点趋近某一样本 \(z_0\)，\(d_0\to0\)，暂取 \(s=0\)。记权重总和 \(W=\sum_i w_i\)，由 \(z=\sum_i w_i z_i/W\) 与 \(\sum_i w_i=W\) 得 \(z-z_0=\sum_i \frac{w_i}{W}(z_i-z_0)\)；把 \(i=0\) 项留在分子、对分子分母同除以 \(w_0\)，得

\[
z-z_0=\frac{\sum_{j\ne0}\frac{w_j}{w_0}(z_j-z_0)}{1+\sum_{j\ne0}\frac{w_j}{w_0}}
=\frac{\sum_{j\ne0}\left(\frac{d_0}{d_j}\right)^{p}(z_j-z_0)}{1+\sum_{j\ne0}\left(\frac{d_0}{d_j}\right)^{p}}. \tag{7-6}
\]

由式 (7-6)，\(d_0\) 增大时 \(z-z_0\) 以 \(d_0^{p}\) 的速度偏离样本值：\(p\) 越大，曲面在样本点附近越“平顶”而在稍远处迅速滑向邻点，形成以样本为中心的环状陡变（牛眼）。增大 \(s\) 则把 \(d_0/d_j\) 替换为 \((d_0+s)/(d_j+s)\)，削弱近点权重集中度，使曲面平滑。这是 IDW 的固有缺陷：它假设属性值在样本点处精确已知，且随距离各向同性地单调衰减，不区分方向。缓解方法是减小 \(p\)、增大 \(s\)，或改用克里金等考虑空间结构的方法。

**算法步骤**：
1. 设定搜索半径 \(R\) 或最大邻居数 \(K\)。
2. 计算待插点到选中样本的距离 \(d_i\)。
3. 按公式计算权重并归一化加权。

**程序 7-4 反距离加权（IDW）内插**
```python
import numpy as np

def idw_interpolation(sample_points, sample_values, tx, ty, power=2, smooth=0.1):
    sample_points = np.array(sample_points)
    sample_values = np.array(sample_values)
    distances = np.sqrt((sample_points[:, 0] - tx)**2 +
                        (sample_points[:, 1] - ty)**2)
    weights = 1.0 / np.power(distances + smooth, power)
    return np.sum(weights * sample_values) / np.sum(weights)
```

### 7.2.6 逐点内插：普通克里金

克里金法源于南非矿业工程师 D. G. Krige 对金矿品位的估计实践，后由 Matheron 发展为地统计学方法。其核心是**最优线性无偏估计（BLUE）**：在无偏性约束下，使估计误差方差最小。

**半变异函数**用于度量空间相关性随距离的变化：

\[
\gamma(h) = \frac{1}{2N(h)} \sum_{i=1}^{N(h)} [Z(x_i) - Z(x_i + h)]^2
\]

其中 \(N(h)\) 为相距 \(h\) 的样本对数量。实际计算中通常以球状模型等理论模型拟合经验半变异函数。

**半变异函数与协方差的关系**：在二阶平稳假设下，协方差 \(C(h)=\operatorname{Cov}(Z(x),Z(x+h))\) 与半变异函数满足

\[
\gamma(h)=\frac{1}{2}\mathrm{E}\bigl[(Z(x)-Z(x+h))^2\bigr]=C(0)-C(h). \tag{7-7}
\]

**无偏性约束的推导**：设估计值为 \(\hat{Z} = \sum W_i Z_i\)。无偏性要求 \(E[\hat{Z}] = E[Z]\)，即 \(\sum W_i E[Z_i] = E[Z]\)。若属性在各处期望相同（平稳假设），则 \(E[Z_i] = E[Z]\)，代入得 \(\sum W_i = 1\)。这就是拉格朗日约束的来源。

**矩阵方程的完整推导**：记 \(\gamma_{ij}=\gamma(|x_i-x_j|)\)、\(\gamma_{i0}=\gamma(|x_i-x_0|)\)（\(x_0\) 为待插点）。估计误差的方差利用 \(\sum W_i=1\) 可化为半变异函数形式：

\[
\sigma^2=\operatorname{Var}\!\left(\sum_i W_i Z_i-Z_0\right)
=\sum_i\sum_j W_iW_jC(x_i-x_j)-2\sum_i W_iC(x_i-x_0)+C(0)
\]
\[
=-\sum_i\sum_j W_iW_j\gamma_{ij}+2\sum_i W_i\gamma_{i0}. \tag{7-8}
\]

构造拉格朗日函数 \(L=\sigma^2+2\lambda\left(\sum W_i-1\right)\)，对每个 \(W_k\) 求偏导并令其为零：

\[
\frac{\partial L}{\partial W_k}=-2\sum_j W_j\gamma_{kj}+2\gamma_{k0}+2\lambda=0
\quad\Longrightarrow\quad
\sum_j W_j\gamma_{kj}+\lambda=\gamma_{k0},\quad k=1,\dots,N. \tag{7-9}
\]

将式 (7-9) 与无偏约束 \(\sum_j W_j=1\) 联立，即得矩阵方程：

\[
\begin{bmatrix}
\gamma_{11} & \cdots & \gamma_{1N} & 1 \\
\vdots & \ddots & \vdots & \vdots \\
\gamma_{N1} & \cdots & \gamma_{NN} & 1 \\
1 & \cdots & 1 & 0
\end{bmatrix}
\begin{bmatrix}
W_1 \\ \vdots \\ W_N \\ \lambda
\end{bmatrix}
=
\begin{bmatrix}
\gamma_{10} \\ \vdots \\ \gamma_{N0} \\ 1
\end{bmatrix}
\]

**算法步骤**：
1. 计算样本点两两之间的半变异值，构建矩阵 \(A\)（最后一行/列补 1，右下角补 0）。
2. 计算待插点与各样本点的半变异值，构建向量 \(B\)（末尾补 1）。
3. 解方程组 \(A \cdot W = B\)。
4. 以权重 \(W\) 加权求和。

**程序 7-5 普通克里金内插（球状半变异模型）**

```python
import numpy as np

def ordinary_kriging(sample_pts, sample_vals, target_pt, nugget, sill, rang):
    N = len(sample_pts)
    A = np.ones((N + 1, N + 1))
    A[N, N] = 0
    B = np.ones(N + 1)

    def gamma(h):
        if h == 0:
            return nugget
        if h >= rang:
            return nugget + sill
        return nugget + sill * (1.5 * (h / rang) - 0.5 * (h / rang) ** 3)

    for i in range(N):
        B[i] = gamma(np.linalg.norm(np.array(sample_pts[i]) - np.array(target_pt)))
        for j in range(N):
            A[i, j] = gamma(np.linalg.norm(np.array(sample_pts[i]) - np.array(sample_pts[j])))

    try:
        weights_lambda = np.linalg.solve(A, B)
    except np.linalg.LinAlgError:
        return None

    return np.sum(weights_lambda[:N] * np.array(sample_vals))
```

**半变异函数模型的三要素**：经验半变异图通常需拟合理论模型（球状、指数、高斯等），拟合参数包括**块金（Nugget）** \(C_0\)（\(h=0\) 处的半变异，反映测量误差与微尺度变异）、**基台（Sill）** \(C_0+C\)（随距离增大达到的稳定值，反映总空间变异）与**变程（Range）** \(a\)（空间相关性的作用距离，超过该距离样本间不再相关）。球状模型为 \(\gamma(h)=C_0+C\left[\frac{3h}{2a}-\frac{1}{2}\left(\frac{h}{a}\right)^3\right]\)（\(h<a\)），\(\gamma(h)=C_0+C\)（\(h\ge a\)）。在 \(h=a\) 处两种表达式均取值 \(C_0+C\)，且一阶导数均为 \(0\)，故球状模型在变程处连续且光滑衔接平台。

![图 7-5 半变异图与块金、基台、变程三要素](images/ch07_s049_image39_png.png)

**克里金方法的分类**：普通克里金假设局部均值恒定（无漂移），以 \(\sum W_i=1\) 为无偏约束；**简单克里金**已知全局均值，不要求权重和为 1，使用整个数据集；**通用克里金**允许存在趋势漂移，在多项式漂移模型下作无偏估计。

**工程要点**：矩阵求解复杂度为 \(O(N^3)\)。当 \(N\) 较大时计算代价迅速上升，实际 GIS 软件中通常设置搜索圆（如半径 1000 m、最多 20 个点）进行局部克里金，而非全局求解。

**表 7-2 常用空间内插方法的比较**

| 方法 | 数学本质 | 是否过样本点 | 主要优点 | 主要局限 |
| :--- | :--- | :--- | :--- | :--- |
| 双线性 | 局部双线性多项式 | 是（格网角点） | 快速、稳定 | 仅 \(C^0\)，边界导数不连续 |
| 双三次样条 | 局部双三次 Hermite | 是 | \(C^1\) 光滑 | 计算量大，需导数边界条件 |
| 移动拟合 | 局部最小二乘二次曲面 | 一般否 | 可抑噪、贴合局部趋势 | 半径选择敏感 |
| IDW | 距离幂次加权平均 | 是（\(s=0\) 时） | 简单直观 | 牛眼效应，各向同性 |
| 普通克里金 | BLUE（最小方差无偏） | 一般否（\(C_0>0\) 时） | 计入空间相关结构，给出估计方差 | 需拟合半变异函数，\(O(N^3)\) |

配套电子资源对应章节另提供 IDW、克里金、趋势面、薄板样条、自然邻域、局部回归与高斯过程等多种内插的扩展实现。

### 7.2.7 数据精度分析

内插完成后，通常在研究区内随机选取 \(n\) 个未参与内插的检验点，比较其实测高程 \(z_i\) 与内插高程 \(z_i'\)，计算误差 \(\Delta z_i = z_i - z_i'\) 及**中误差（RMSE）**：

\[
\text{RMSE} = \sqrt{\frac{1}{n}\sum_{i=1}^{n} (z_i - z_i')^2}
\]

若把 \(\Delta z_i\) 视为随机变量，其均方误差可分解为系统偏差与随机方差之和：

\[
\mathrm{RMSE}^2=\mathrm{E}[(\Delta z-\bar{\Delta z})^2]+(\bar{\Delta z})^2,
\qquad \bar{\Delta z}=\frac1n\sum_{i=1}^n\Delta z_i. \tag{7-10}
\]

式 (7-10) 说明 RMSE 同时反映内插方法的**偏差**（系统性偏高或偏低）与**方差**（离散波动）；还可根据需要计算平均误差、平均绝对误差与最大误差，用以比较不同内插方法与参数（如 IDW 的 \(p\)、\(s\)，克里金模型参数）的精度。

**案例 7-1 三种内插在行业里的分工**

- **IDW**：最快、最直观，适合“先出一张看着合理的面”。缺点是牛眼效应与各向同性，多用于展示型制图或对极值不敏感的场景。
- **克里金**：需先估计半变异函数（块金、基台、变程），代价是 \(O(N^3)\) 的方程组求解。矿业品位估算、土壤重金属与地下水污染制图偏爱它，因为除估值外还能给出**估计方差**，直接支撑“哪里需要补采样”的决策。
- **TIN / 三角面线性内插**：定义在三角面上，天然支持体积计算、坡度剖面与三维可视化。

选型可以先问三个问题：要不要误差估计？数据是否各向异性？下游是量算还是制图？答案基本决定了方法。

## 7.3 不规则三角网（TIN）生成算法

TIN 通常要求满足 **Delaunay 剖分**的两条性质：
1. **空外接圆性质**：任一三角形的外接圆内不含其他点。
2. **最大化最小角性质**：在所有可能三角剖分中，Delaunay 剖分使最小角最大化，从而避免狭长三角形。

**两条性质的等价关系**：这两条性质在一般位置（无四点共圆）下等价。证明思路如下：

- 由空外接圆性质推出最大化最小角：设某三角剖分满足空外接圆性质，若存在一条边不满足局部 Delaunay 条件（即两相邻三角形的外接圆包含对方顶点），则翻转该边可增大最小角。反复翻转至满足空外接圆条件时，最小角达到最大。
- 由最大化最小角性质推出空外接圆：若某三角剖分不满足空外接圆性质，则存在一条边，其两相邻三角形的外接圆包含对方顶点。翻转该边后，最小角增大，与原剖分已最大化最小角矛盾。

这一等价性说明：Delaunay 剖分既可以从“外接圆不含点”来构造，也可以从“最小角最大”来理解，二者是同一几何性质的两个侧面。

**外接圆圆心与 InCircle 行列式的推导**：设三角形三顶点 \(A(x_a,y_a),B(x_b,y_b),C(x_c,y_c)\)，外接圆方程为 \(x^2+y^2+Dx+Ey+F=0\)。将三点代入并两两相减消去 \(F\)，得关于 \(D,E\) 的二元线性方程组

\[
\begin{cases}
2(x_b-x_a)D+2(y_b-y_a)E=(x_a^2+y_a^2)-(x_b^2+y_b^2),\\
2(x_c-x_a)D+2(y_c-y_a)E=(x_a^2+y_a^2)-(x_c^2+y_c^2),
\end{cases} \tag{7-11}
\]

解出后圆心为 \(O(-D/2,-E/2)\)，半径 \(R^2=(x_a+D/2)^2+(y_a+E/2)^2\)。于是点 \(P\) 在圆内当且仅当 \((x_P-x_O)^2+(y_P-y_O)^2-R^2<0\)。将该判定展开为齐次形式，即得到计算几何中常用的 \(4\times4\) 行列式谓词

\[
\operatorname{InCircle}(A,B,C,P)=
\det\begin{bmatrix}
x_a-x_p & y_a-y_p & (x_a-x_p)^2+(y_a-y_p)^2\\
x_b-x_p & y_b-y_p & (x_b-x_p)^2+(y_b-y_p)^2\\
x_c-x_p & y_c-y_p & (x_c-x_p)^2+(y_c-y_p)^2
\end{bmatrix}. \tag{7-12}
\]

当 \(A,B,C\) 按逆时针排列时，式 (7-12) 为正表示 \(P\) 在外接圆内、为负表示在圆外；用行列式直接判定可避免先求圆心带来的浮点误差放大。

![图 7-6 Delaunay 空外接圆性质与 Lawson 边翻转](images/ch07_delaunay_flip.png)

### 7.3.1 Bowyer-Watson 增量算法

每插入一个点，找出所有外接圆包含该点的三角形（“坏三角形”）并删除，形成一个多边形空洞，再将新点与空洞边界相连，生成新三角形。

**点是否在三角形内的判定**：Lawson 逐点插入算法需要先定位包含待插点的三角形，常用两种方法：①**重心坐标法**，计算 \(PBC, APC, ABP\) 三个子三角形面积并与 \(ABC\) 总面积比较，若三者之和等于总面积则 \(P\) 在三角形内（含边界）；②**同侧法**，检查 \(P\) 是否位于三条有向边的同一侧（叉积同号）。

![图 7-7 Lawson 逐点插入与 Bowyer-Watson 两种增量算法的流程对比](images/ch07_s075_image50_png.png)

![图 7-8 Bowyer-Watson 算法中空洞的意义](images/ch07_s076_image51_png.png)

**算法步骤**：
1. 构造包含所有点的超级三角形，加入三角形列表。
2. 依次取每个点 \(P\)：
   - 找出所有外接圆包含 \(P\) 的三角形。
   - 统计这些坏三角形的边，只属于一个坏三角形的边即为空洞边界边。
   - 删除坏三角形。
   - 将 \(P\) 与每条边界边相连，生成新三角形。
3. 删除所有包含超级三角形顶点的三角形。

**“边界边”判定的证明**：设坏三角形集合为 \(B\)。对 \(B\) 中任意一条边 \(e\)：

- 若 \(e\) 同时属于 \(B\) 中两个三角形，则这两个三角形在 \(e\) 两侧相邻，删除它们后 \(e\) 消失，\(e\) 不是空洞边界。
- 若 \(e\) 只属于 \(B\) 中一个三角形，则 \(e\) 的另一侧要么是未被删除的三角形（属于最终三角网），要么是超级三角形的边界。无论哪种，删除坏三角形后 \(e\) 仍然存在，构成空洞的边界。

因此，“在 \(B\) 中只出现一次”是边为空洞边界的充要条件。这一判定用哈希表统计每条边在 \(B\) 中的出现次数即可实现，复杂度与坏三角形数成正比。

**复杂度分析**：设最终三角网的三角形数为 \(T\)，凸包边界点数为 \(h\)。由平面图欧拉公式 \(V-E+F=2\)（\(V=N\)，\(F=T+1\) 含外部面，\(3T=2E-h\)）消去 \(E\) 得

\[
T=2N-2-h\approx 2N. \tag{7-13}
\]

式 (7-13) 说明三角形数与点数同阶，为复杂度估计提供依据。每插入一个点，需检查当前所有三角形是否包含该点，最坏情况为 \(O(N)\)；插入 \(N\) 个点的总复杂度为 \(O(N^2)\)。实际中，若使用空间索引（如第 6 章的 k-d 树或四叉树）加速“找坏三角形”的过程，可将平均复杂度降至 \(O(N \log N)\)。

**程序 7-6 Bowyer-Watson Delaunay 三角剖分**
```python
import numpy as np

class Triangle:
    def __init__(self, p1, p2, p3):
        self.p1, self.p2, self.p3 = p1, p2, p3
        self.cx, self.cy, self.r_sq = self._calc_circumcircle()

    def _calc_circumcircle(self):
        ax, ay = self.p1; bx, by = self.p2; cx, cy = self.p3
        d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
        if abs(d) < 1e-9:
            return 0, 0, float('inf')
        ux = ((ax**2 + ay**2) * (by - cy) + (bx**2 + by**2) * (cy - ay) +
              (cx**2 + cy**2) * (ay - by)) / d
        uy = ((ax**2 + ay**2) * (cx - bx) + (bx**2 + by**2) * (ax - cx) +
              (cx**2 + cy**2) * (bx - ax)) / d
        return ux, uy, (ax - ux)**2 + (ay - uy)**2

    def in_circumcircle(self, p):
        return (p[0] - self.cx)**2 + (p[1] - self.cy)**2 < self.r_sq

def bowyer_watson(points):
    min_x = min(p[0] for p in points) - 10
    min_y = min(p[1] for p in points) - 10
    max_x = max(p[0] for p in points) + 10
    max_y = max(p[1] for p in points) + 10
    super_tri = Triangle((min_x, min_y), (max_x, min_y),
                         ((min_x + max_x) / 2, max_y + 10))
    triangles = [super_tri]

    for p in points:
        bad_tris = [t for t in triangles if t.in_circumcircle(p)]
        edges = {}
        for t in bad_tris:
            for e in [(t.p1, t.p2), (t.p2, t.p3), (t.p3, t.p1)]:
                key = tuple(sorted(e))
                edges[key] = edges.get(key, 0) + 1
        for t in bad_tris:
            triangles.remove(t)
        for e, count in edges.items():
            if count == 1:
                triangles.append(Triangle(e[0], e[1], p))

    final_tris = []
    super_vertices = {super_tri.p1, super_tri.p2, super_tri.p3}
    for t in triangles:
        if not ({t.p1, t.p2, t.p3} & super_vertices):
            final_tris.append(t)
    return final_tris
```

### 7.3.2 分治算法

7.3.1 节的增量算法每插入一个点都要搜索被破坏的三角形，最坏情况下需 \(O(n^2)\) 次外接圆判定。分治算法（Guibas–Stolfi 算法）换一种组织方式：先把点集按横坐标递归地对半切分，分别在左右子集中建好 Delaunay 三角网，再自下而上把两个子网「拉链」式缝合。由于合并只在两子网的**凸包相向一侧**进行，且每条旧边至多被删去一次，合并可达线性时间，从而把总复杂度稳定在 \(O(n\log n)\)。

#### 7.3.2.1 分治框架与递归基

记点集上的字典序为 \((x_i,y_i)\prec(x_j,y_j)\iff(x_i<x_j)\ \text{或}\ (x_i=x_j\ \text{且}\ y_i<y_j)\)。将点按 \(\prec\) 排序后从中点一分为二，则左子集 \(L\) 中任一点都严格小于右子集 \(R\) 中任一点，**即使出现相同横坐标也不会相交**，这是分治正确性的前提。递归基为：

- \(|S|=1\)：无边；
- \(|S|=2\)：连接两点成一条边，返回两个方向的半边句柄；
- \(|S|=3\)：若不共线，连成逆时针三角形；若共线，连成一条折线路径。

每一层递归除返回三角剖分本身外，还返回一对**凸包句柄** \((le,re)\)：\(le\) 是从最小点出发沿凸包逆时针的下一条边，\(re\) 是从最大点出发沿凸包顺时针的上一条边。合并时正是从这两个句柄出发，沿两侧凸包「旋转」寻找下公切线。

#### 7.3.2.2 半边结构与基本操作

若直接用「三角形列表」表示剖分，合并中删除一条旧边需重建多个三角形的邻接关系，难以做到线性。Guibas–Stolfi 采用**半边（quad-edge）结构**：每条无向边对应 4 条有向半边，编号为 \(e=4k+r\ (r=0,1,2,3)\)，其中 \(r=0,2\) 是原图的两个方向，\(r=1,3\) 是对偶图的两个方向。三条基本代数操作为

\[
\operatorname{Rot}(e)=(e\ \&\ \sim 3)\mid((e+1)\ \&\ 3),\qquad \operatorname{Sym}(e)=e\oplus 2,\qquad \operatorname{Rot}^{-1}(e)=(e\ \&\ \sim 3)\mid((e+3)\ \&\ 3).
\]

在此基础上定义表 7-3 所示的遍历与修改操作，它们均可由 \(O(1)\) 次数组读写完成。

**表 7-3 半边结构的基本操作**

| 操作 | 几何含义 | 实现方式 |
| :--- | :--- | :--- |
| \(\operatorname{Onext}(e)\) | 绕 \(e\) 起点逆时针的下一条半边 | `nxt[e]` |
| \(\operatorname{Oprev}(e)\) | 绕 \(e\) 起点顺时针的下一条半边 | `Rot(Onext(Rot(e)))` |
| \(\operatorname{Lnext}(e)\) | 沿 \(e\) 左侧面的边界下一条半边 | `Rot(Onext(Rot⁻¹(e)))` |
| \(\operatorname{Rprev}(e)\) | 绕 \(e\) 终点逆时针的上一条半边 | `Onext(Sym(e))` |
| \(\operatorname{Splice}(a,b)\) | 交换两条半边环在 \(a,b\) 处的连接 | 交换 `nxt[a],nxt[b]` 及其 Rot 对应项 |
| \(\operatorname{Connect}(a,b)\) | 从 \(a\) 终点向 \(b\) 起点添加新边 | `make_edge` 后两次 `Splice` |
| \(\operatorname{Delete}(e)\) | 从剖分中摘除边 \(e\) 并回收空间 | 两次 `Splice` 后移入 `free` 表 |

`Splice` 之所以只交换 4 个指针，是因为它同时保持了「绕同一顶点的 \(\operatorname{Onext}\) 环」与「对偶顶点处的环」这两个不变量；`Connect` 把新边插入两个面的边界环，而 `Delete` 是它的逆操作。删除的四条半边放入 `free` 表复用，因此任一时刻在存边数不超过 \(3n-6+h\)，空间为 \(O(n)\)。

![图 7-9 Guibas–Stolfi 半边（quad-edge）结构](images/ch07_quad_edge.png)

#### 7.3.2.3 下公切线与初始基边

合并的第一步是求左右凸包的**下公切线**：一条同时支撑两凸包、且使全部点都落在其上方（右侧）的直线。仍用 7.3 节给出的叉积定侧谓词

\[
\operatorname{orient}(A,B,C)=\operatorname{sgn}\bigl((x_B-x_A)(y_C-y_A)-(y_B-y_A)(x_C-x_A)\bigr), \tag{7-14}
\]

并约定：对有向半边 \(e\)（起点 \(u=\operatorname{org}(e)\)，终点 \(v=\operatorname{dest}(e)\)），点 \(x\) 位于 \(e\) **右侧**当且仅当 \(\operatorname{orient}(x,v,u)>0\)，记为 \(\operatorname{right\_of}(x,e)\)；位于 \(e\) **左侧**当且仅当 \(\operatorname{orient}(x,u,v)>0\)，记为 \(\operatorname{left\_of}(x,e)\)。

从 \(L\) 的最大点句柄 \(ldi\) 与 \(R\) 的最小点句柄 \(rdi\) 出发，反复执行：若 \(rdi\) 的起点在 \(ldi\) 左侧，令 \(ldi\gets\operatorname{Lnext}(ldi)\)；否则若 \(ldi\) 的起点在 \(rdi\) 右侧，令 \(rdi\gets\operatorname{Rprev}(rdi)\)；两者都不满足时停止。**单调性证明**：沿 \(L\) 的下凸包链从左向右推进时，射线与下方支撑线的斜率单调递增；沿 \(R\) 的下凸包链推进时同理。因此两侧句柄各自只沿凸包走一圈且互不回退，总步数不超过 \(|CH(L)|+|CH(R)|\)，耗时 \(O(n)\)。

停止时 \(ldi\)、\(rdi\) 的起点即为下公切线的两个端点 \(l\)（左）与 \(r\)（右）。用

\[
basel=\operatorname{Connect}(\operatorname{Sym}(rdi),\,ldi)
\]

添加跨边 \(r\to l\)（方向**自右向左**）。注意此方向下「右侧」恰好是「上方」，与后续候选点的有效性与之吻合。

#### 7.3.2.4 拉链缝合：删边准则与选边准则

以 \(basel\) 为当前基边，设 \(l=\operatorname{dest}(basel)\)、\(r=\operatorname{org}(basel)\)。左右候选半边定义为

\[
lcand=\operatorname{Onext}(\operatorname{Sym}(basel)),\qquad rcand=\operatorname{Oprev}(basel),
\]

其终点分别为左候选点 \(lc\) 与右候选点 \(rc\)。称候选**有效**，当且仅当其终点严格位于 \(basel\) 右侧（上方）。外接圆判定沿用 7.3 节推导的 InCircle 行列式谓词（式 (7-12)）；在整数坐标下可展开为无开方的三阶行列式 \(\operatorname{incircle}(a,b,c,d)\)，约定 \(a,b,c\) 逆时针时返回正值表示 \(d\) 在圆内、负值表示在圆外。

**删边准则（圆束论证）**：设左候选为 \(lc\)，绕 \(l\) 逆时针的下一条半边终点为 \(lc'\)。若

\[
\operatorname{incircle}(l,\,r,\,lc,\,lc')>0,
\]

即 \(lc'\) 落在过 \(l,r,lc\) 的圆内，则旧边 \(l\,lc\) 不可能是最终 Delaunay 剖分的一条边：过 \(l,lc\) 的全部圆构成以 \(l\,lc\) 中垂线为圆心轨迹的圆束，其中任意两圆仅在 \(l,lc\) 两点相交，\(r\) 与 \(lc'\) 分居弦 \(l\,lc\) 的两侧。由圆束的单调性，任何过 \(l,lc\) 的圆都无法同时把 \(r\) 与 \(lc'\) 排除在外，故不存在过 \(l,lc\) 的空外接圆。于是可安全执行 `Delete(lcand)`，并把候选推进到下一个半边。右侧候选完全对称：若 \(\operatorname{incircle}(l,r,rc,rc')>0\)，则删除旧边 \(r\,rc\)。

**选边准则**：若左右候选均有效，考察

\[
\operatorname{incircle}(lc,\,l,\,r,\,rc)>0. \tag{7-15}
\]

三角形 \(lc,l,r\) 为逆时针，式 (7-15) 为真表示右候选 \(rc\) 落在三角形 \((l,r,lc)\) 的外接圆内；此时若连接 \(lc\)，新三角形 \((l,r,lc)\) 将违反空外接圆性质，故必须选择 \(rc\)，执行 \(basel\gets\operatorname{Connect}(rcand,\operatorname{Sym}(basel))\)，新建跨边 \(rc\to l\)。反之选择 \(lc\)，执行 \(basel\gets\operatorname{Connect}(\operatorname{Sym}(basel),\operatorname{Sym}(lcand))\)，新建跨边 \(r\to lc\)。若只剩一侧候选有效，则直接选该侧。

**正确性不变量**：归纳可证，每一轮开始时 (1) \(basel\) 是 \(DT(L\cup R)\) 的一条边；(2) 已删除的旧边均不属于 \(DT(L\cup R)\)；(3) 已加入的跨边互不交叉且把两子网缝合为一个平面剖分；(4) 新生成的三角形满足空外接圆性质。当左右两侧都不再存在有效候选时，\(basel\) 恰为上公切线，缝合结束，所有剩余的内部边都是 Delaunay 边。

![图 7-10 分治合并：下公切线、拉链缝合与旧边删除](images/ch07_divide_merge.png)

以 \(L=\{(0,1),(2,0),(3,6)\}\)、\(R=\{(4,5),(5,5),(6,2)\}\) 为例，按字典序编号 \(p_0,\dots,p_5\)，其合并过程如表 7-4 所示；注意第 2 轮在连接 \(p_0p_3\) 的同时删除了与它相交的左子网旧边 \(p_1p_2\)，这正是增量算法所不具备的「局部换边」动作。

**表 7-4 六点示例的拉链缝合逐步追踪**

| 轮次 | 当前基边 \(r\to l\) | 左候选 \(lc\) | 右候选 \(rc\) | 删除的旧边 | 选取与新跨边 |
| :---: | :--- | :---: | :---: | :--- | :--- |
| 初始 | \(p_5\to p_1\)（下公切线） | — | — | — | 加入 \(p_5p_1\) |
| 1 | \(p_5\to p_1\) | \(p_2\) | \(p_3\) | 无 | 右：\(p_3\to p_1\) |
| 2 | \(p_3\to p_1\) | \(p_0\) | 无 | \(p_1p_2\) | 左：\(p_3\to p_0\) |
| 3 | \(p_3\to p_0\) | \(p_2\) | 无 | 无 | 左：\(p_3\to p_2\) |
| 4 | \(p_3\to p_2\) | 无 | \(p_4\) | 无 | 右：\(p_4\to p_2\)（上公切线） |
| 5 | \(p_4\to p_2\) | 无 | 无 | — | 终止，得 5 个三角形 |

**复杂度推导**：合并中每删除一条旧边，该边此后不再出现，故删除总数不超过子网边数 \(3m\)；每新增一条跨边就产生一个缝合三角形，跨边数不超过两子网凸包相向链的边长之和。加上公切线搜索的 \(O(m)\)，规模为 \(m\) 的合并总耗时为 \(\Theta(m)\)。于是分治递推式为

\[
T(n)=2T\!\left(\frac n2\right)+\Theta(n)=\Theta(n\log n). \tag{7-16}
\]

加上排序的 \(O(n\log n)\)，全算法确定性最坏时间为 \(O(n\log n)\)，空间为 \(O(n)\)。式 (7-16) 由主定理（\(a=2,b=2,f(n)=\Theta(n)\)，\(\log_b a=1\)，属第二种情形）直接得到。

**程序 7-7 Guibas–Stolfi 分治 Delaunay 三角剖分**

```python
import random

def orient(a, b, c):
    """叉积符号：1 为逆时针，-1 为顺时针，0 为共线"""
    d = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return (d > 0) - (d < 0)

def incircle(a, b, c, d):
    """a,b,c 逆时针：d 在外接圆内为 1，共圆为 0，圆外为 -1"""
    adx, ady = a[0] - d[0], a[1] - d[1]
    bdx, bdy = b[0] - d[0], b[1] - d[1]
    cdx, cdy = c[0] - d[0], c[1] - d[1]
    det = ((adx * adx + ady * ady) * (bdx * cdy - cdx * bdy)
           + (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy)
           + (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady))
    return (det > 0) - (det < 0)

class QuadEdge:
    """半边结构：半边 e = 4k + r，nxt[e] = Onext(e)，org[e] 为起点"""

    def __init__(self, pts):
        self.pts = pts
        self.nxt, self.org, self.alive, self.free = [], [], [], []

    @staticmethod
    def rot(e):
        return (e & ~3) | ((e + 1) & 3)

    @staticmethod
    def sym(e):
        return e ^ 2

    @staticmethod
    def rot_inv(e):
        return (e & ~3) | ((e + 3) & 3)

    def onext(self, e):
        return self.nxt[e]

    def oprev(self, e):
        return self.rot(self.nxt[self.rot(e)])

    def lnext(self, e):
        return self.rot(self.nxt[self.rot_inv(e)])

    def rprev(self, e):
        return self.nxt[self.sym(e)]

    def dest(self, e):
        return self.org[e ^ 2]

    def make_edge(self, a, b):
        if self.free:
            q = self.free.pop()
            self.nxt[q:q + 4] = [q, q + 3, q + 2, q + 1]
            self.org[q:q + 4] = [a, -1, b, -1]
            self.alive[q:q + 4] = [True] * 4
            return q
        q = len(self.nxt)
        self.nxt += [q, q + 3, q + 2, q + 1]
        self.org += [a, -1, b, -1]
        self.alive += [True] * 4
        return q

    def splice(self, a, b):
        alpha, beta = self.rot(self.nxt[a]), self.rot(self.nxt[b])
        self.nxt[a], self.nxt[b] = self.nxt[b], self.nxt[a]
        self.nxt[alpha], self.nxt[beta] = self.nxt[beta], self.nxt[alpha]

    def connect(self, a, b):
        """从 a 的终点连到 b 的起点，插入 a 左侧与 b 左侧两面"""
        e = self.make_edge(self.dest(a), self.org[b])
        self.splice(e, self.lnext(a))
        self.splice(self.sym(e), b)
        return e

    def delete(self, e):
        self.splice(e, self.oprev(e))
        self.splice(self.sym(e), self.oprev(self.sym(e)))
        for k in range(4):
            self.alive[(e & ~3) + k] = False
        self.free.append(e & ~3)

    def triangles(self):
        """枚举三边有界面，输出逆时针索引三元组"""
        out = set()
        for e in range(0, len(self.nxt), 2):
            if not self.alive[e]:
                continue
            a, b = self.org[e], self.dest(e)
            f = self.lnext(e)
            c = self.dest(f)
            if self.dest(self.lnext(f)) == a and orient(self.pts[a], self.pts[b], self.pts[c]) > 0:
                t = (a, b, c)
                k = min(range(3), key=lambda i: t[i])
                out.add(t[k:] + t[:k])
        return sorted(out)

def right_of(qe, x, e):
    p = qe.pts
    return orient(p[x], p[qe.dest(e)], p[qe.org[e]]) > 0

def left_of(qe, x, e):
    p = qe.pts
    return orient(p[x], p[qe.org[e]], p[qe.dest(e)]) > 0

def base_case(qe, s):
    """递归基：两点连边、三点成三角形（或共线路径），返回 (le, re)"""
    p = qe.pts
    a = qe.make_edge(s[0], s[1])
    if len(s) == 2:
        return a, qe.sym(a)
    b = qe.make_edge(s[1], s[2])
    qe.splice(qe.sym(a), b)
    o = orient(p[s[0]], p[s[1]], p[s[2]])
    if o > 0:
        qe.connect(b, a)
        return a, qe.sym(b)
    if o < 0:
        c = qe.connect(b, a)
        return qe.sym(c), c
    return a, qe.sym(b)

def merge(qe, ldo, ldi, rdi, rdo):
    """合并左右两个 Delaunay 子网，返回父问题的凸包句柄"""
    p = qe.pts
    # 步骤 1：沿两侧凸包寻找下公切线
    while True:
        if left_of(qe, qe.org[rdi], ldi):
            ldi = qe.lnext(ldi)
        elif right_of(qe, qe.org[ldi], rdi):
            rdi = qe.rprev(rdi)
        else:
            break
    basel = qe.connect(qe.sym(rdi), ldi)
    if qe.org[ldi] == qe.org[ldo]:
        ldo = qe.sym(basel)
    if qe.org[rdi] == qe.org[rdo]:
        rdo = basel

    # 步骤 2：拉链缝合，直到上公切线
    while True:
        lcand = qe.onext(qe.sym(basel))
        if right_of(qe, qe.dest(lcand), basel):
            while incircle(p[qe.dest(basel)], p[qe.org[basel]], p[qe.dest(lcand)],
                           p[qe.dest(qe.onext(lcand))]) > 0:
                t = qe.onext(lcand)
                qe.delete(lcand)
                lcand = t
        rcand = qe.oprev(basel)
        if right_of(qe, qe.dest(rcand), basel):
            while incircle(p[qe.dest(basel)], p[qe.org[basel]], p[qe.dest(rcand)],
                           p[qe.dest(qe.oprev(rcand))]) > 0:
                t = qe.oprev(rcand)
                qe.delete(rcand)
                rcand = t
        lvalid = right_of(qe, qe.dest(lcand), basel)
        rvalid = right_of(qe, qe.dest(rcand), basel)
        if not lvalid and not rvalid:
            break
        if not lvalid or (rvalid and incircle(p[qe.dest(lcand)], p[qe.org[lcand]],
                                              p[qe.org[rcand]], p[qe.dest(rcand)]) > 0):
            basel = qe.connect(rcand, qe.sym(basel))
        else:
            basel = qe.connect(qe.sym(basel), qe.sym(lcand))
    return ldo, rdo

def build(qe, s):
    """递归建网，s 为已按字典序排序的点索引表"""
    if len(s) <= 3:
        return base_case(qe, s)
    mid = len(s) // 2
    ldo, ldi = build(qe, s[:mid])
    rdi, rdo = build(qe, s[mid:])
    return merge(qe, ldo, ldi, rdi, rdo)

def delaunay_divide_conquer(points):
    pts = sorted(set(points))
    if len(pts) < 3:
        return []
    qe = QuadEdge(pts)
    build(qe, list(range(len(pts))))
    return qe.triangles()

if __name__ == '__main__':
    pts = sorted(set([(0, 0), (4, 0), (4, 4), (0, 4), (2, 1), (1, 3), (3, 2)]))
    tris = delaunay_divide_conquer(pts)
    ok = all(incircle(pts[a], pts[b], pts[c], pts[k]) <= 0
             for (a, b, c) in tris for k in range(len(pts)) if k not in (a, b, c))
    print('七点三角形数:', len(tris), '满足空外接圆:', ok)
    random.seed(7)
    errs = 0
    for _ in range(100):
        n = random.randint(4, 30)
        sample = sorted(set(random.sample(
            [(random.randint(0, 900), random.randint(0, 900)) for _ in range(n * 3)], n)))
        t = delaunay_divide_conquer(sample)
        for (a, b, c) in t:
            for k in range(len(sample)):
                if k not in (a, b, c) and incircle(sample[a], sample[b], sample[c], sample[k]) > 0:
                    errs += 1
    print('100 组随机点空外接圆违例数:', errs)
```

**逐步讲解（对应程序 7-7 的四个阶段）**：

1. **几何谓词**（`orient`、`incircle`）：二者只用加减乘与符号判断，不含开方与三角函数。整数坐标下结果为精确整数，避免浮点数在共圆点附近误判；这也是式 (7-12) 行列式形式相对「先算圆心、再算距离」的数值优势。
2. **半边维护**（`QuadEdge`）：`make_edge` 初始化一个四面体半边组 `[q,q+3,q+2,q+1]`，使 `Onext` 在两端各自构成单边环；`splice(a,b)` 同时交换 `nxt[a],nxt[b]` 与 `nxt[Rot(nxt[a])],nxt[Rot(nxt[b])]`，从而保证原图与对偶图的环结构一致；`connect` 与 `delete` 都只调用两次 `splice`，因此合并中的每一次改边都是 \(O(1)\)。
3. **递归与下公切线**（`build`、`merge` 前段）：递归返回句柄 `(ldo,ldi)` 与 `(rdi,rdo)`；`merge` 中先按 7.3.2.3 节的单调推进找到下公切线，再用 `connect(sym(rdi),ldi)` 添加第一条跨边，并同步更新被替换的凸包句柄。
4. **候选失效检查**（`merge` 中 `lcand` 与 `rcand` 段）：先取绕基边两端的第一个候选；若下一候选落入当前圆内，则按圆束论证删除当前候选边并把指针前移。右侧的 `Oprev` 是左侧 `Onext` 的镜像。
5. **跨边选取与终止**（`merge` 末段）：依据式 (7-15) 决定连接左候选还是右候选，将新跨边赋给 `basel` 进入下一轮；两侧候选都无效即到达上公切线，`break` 返回父问题句柄。
6. **有界面提取**（`triangles`）：遍历所有尚存的原图半边 \(e\)，若绕 \(e\) 左侧面走三步 `Lnext` 恰好回到起点且三点逆时针，即得到一个三角形面；按最小顶点索引旋转后放入集合去重。
7. **自验证**（`__main__`）：先用与程序 7-6 相同的 7 个点为输入，检查全部三角形满足空外接圆性质；再以固定种子生成 100 组随机整数点重复检验，违例数应为 0。整数坐标保证判定无舍入误差。

与 7.3.1 节对照可见：Bowyer-Watson 逐个插入点、用「坏三角形空洞」重建局部三角网，代码短但最坏 \(O(n^2)\)；分治法自底向上合并、在缝合时主动删去不再合法的旧边，换取确定性的 \(O(n\log n)\)。两者都是教材与工程实践中常用的 TIN 构建方法。

### 7.3.3 约束 Delaunay 三角剖分（CDT）

实际地形中存在悬崖、河流等断裂线，三角形不应穿越这些线。CDT 要求将这些线作为三角网的边。

**算法步骤**：
1. 构建标准 Delaunay 三角网。
2. 对每条约束边 \(E = (A,B)\)：
   - 找出所有与 \(E\) 相交的三角形边。
   - 删除这些相交边所在的三角形，形成空洞。
   - 将 \(E\) 连入空洞，将空洞分为两侧多边形，分别重新三角化。
   - 对受影响区域执行**受限 Lawson 翻转**：仅当翻转不破坏已有约束边时，才允许翻转以恢复 Delaunay 性质。

**受限翻转的判定**：标准 Lawson 翻转要求翻转一条边后，新边满足局部 Delaunay 条件（即两相邻三角形的外接圆互不包含对方顶点）。在 CDT 中，额外增加一条限制：若待翻转的边是约束边，则禁止翻转。这一限制保证约束边始终保留在三角网中。翻转的传播过程是局部的：每次翻转只影响两个相邻三角形，新产生的边可能需要进一步检查，形成波浪式传播，直至所有非约束边满足局部 Delaunay 条件。

CDT 的工程实现涉及大量边界情形（约束边经过已有点、约束边相互交叉、空洞边界退化等）。

**程序 7-8 约束 Delaunay：交叉边翻转强制约束边**

```python
def cross(a, b, p):
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])

def seg_cross_strict(a, b, c, d, eps=1e-10):
    """两线段在内部严格相交（不含端点接触）"""
    c1, c2 = cross(a, b, c), cross(a, b, d)
    c3, c4 = cross(c, d, a), cross(c, d, b)
    return c1 * c2 < -eps and c3 * c4 < -eps

def circumcircle_contains(a, b, c, p, eps=1e-10):
    """行列式判定 p 是否严格位于三角形 abc 外接圆内"""
    if cross(a, b, c) < 0:
        b, c = c, b
    ax, ay = a[0] - p[0], a[1] - p[1]
    bx, by = b[0] - p[0], b[1] - p[1]
    cx, cy = c[0] - p[0], c[1] - p[1]
    det = ((ax*ax + ay*ay) * (bx*cy - by*cx)
           - (bx*bx + by*by) * (ax*cy - ay*cx)
           + (cx*cx + cy*cy) * (ax*by - ay*bx))
    return det > eps

def edges_of(tris):
    """返回 {边: [包含该边的三角形下标, ...]}"""
    m = {}
    for t, (a, b, c) in enumerate(tris):
        for u, v in ((a, b), (b, c), (c, a)):
            m.setdefault(tuple(sorted((u, v))), []).append(t)
    return m

def constrained_delaunay_flip(pts, tris, constraints, max_iter=500):
    """
    在已有 Delaunay 三角网中逐条插入约束边：
    若约束边与某条非约束边相交，则翻转该相交边所在的凸四边形对角线，
    直到约束边成为三角网的边；随后执行受限 Lawson 翻转恢复局部 Delaunay 性质。
    """
    tris = [tuple(t) for t in tris]
    constraints = set(tuple(sorted(e)) for e in constraints)

    for ci, cj in constraints:
        a, b = pts[ci], pts[cj]
        # 步骤 1：用对角线翻转消除一切与约束边交叉的非约束边
        for _ in range(max_iter):
            emap = edges_of(tris)
            crossing = [e for e, owners in emap.items()
                        if e not in constraints and len(owners) == 2
                        and seg_cross_strict(a, b, pts[e[0]], pts[e[1]])]
            if not crossing:
                break
            e = crossing[0]
            t1, t2 = emap[e]
            p, q = e
            opp1 = next(v for v in tris[t1] if v not in e)
            opp2 = next(v for v in tris[t2] if v not in e)
            new_e = tuple(sorted((opp1, opp2)))
            # 凸四边形条件 + 新边不穿越已有其他约束边
            if seg_cross_strict(pts[p], pts[q], pts[opp1], pts[opp2]) and \
               not any(seg_cross_strict(pts[opp1], pts[opp2], pts[u], pts[v])
                       for (u, v) in constraints if (u, v) != (ci, cj)):
                rest = [t for k, t in enumerate(tris) if k not in (t1, t2)]
                rest.append((opp1, p, opp2))
                rest.append((opp1, opp2, q))
                tris = rest
            else:
                break

    # 步骤 2：受限 Lawson 翻转——禁止翻约束边，恢复空外接圆性质
    for _ in range(max_iter):
        emap = edges_of(tris)
        flipped = False
        for e, owners in emap.items():
            if e in constraints or len(owners) != 2:
                continue
            t1, t2 = owners
            p, q = e
            opp1 = next(v for v in tris[t1] if v not in e)
            opp2 = next(v for v in tris[t2] if v not in e)
            if circumcircle_contains(pts[tris[t1][0]], pts[tris[t1][1]],
                                     pts[tris[t1][2]], pts[opp2]):
                rest = [t for k, t in enumerate(tris) if k not in (t1, t2)]
                rest.append((opp1, p, opp2))
                rest.append((opp1, opp2, q))
                tris = rest
                flipped = True
                break
        if not flipped:
            break
    return tris

if __name__ == '__main__':
    pts = [(0, 0), (4, 0), (4, 4), (0, 4), (2, 1)]
    init = [(0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]
    cons = [(0, 2)]                       # 强制加入对角线 (0,2)
    out = constrained_delaunay_flip(pts, init, cons)
    print('约束边已保留:', (0, 2) in edges_of(out))
    print('三角形数:', len(out))
```

**逐步讲解**：

1. 从标准 Delaunay 三角网 `tris` 出发，先登记所有约束边 `constraints`。若约束边已是现有边则无需改动；否则它必然穿越若干条非约束边。
2. **交叉边翻转**：取与当前约束边严格相交的一条非约束边 \(e=(p,q)\)，它恰为两个相邻三角形所共享；这两个三角形构成四边形 \((p,\text{opp}_1,q,\text{opp}_2)\)。当两条对角线严格相交（四边形为凸）且新对角线不与已有约束边交叉时，翻转 \(e\) 为 \((\text{opp}_1,\text{opp}_2)\)，交叉边减少一条。反复执行，直到约束边不再与任何非约束边相交——此时它必已成为三角网的一条边。
3. **受限 Lawson 翻转**：插入约束边后，其邻域可能违反空外接圆性质。遍历所有非约束边，若对侧顶点落入相邻三角形外接圆则翻转；`if e in constraints` 直接跳过约束边，这就保证约束边全程不被破坏。迭代传播至稳定即得到约束 Delaunay 三角剖分。
4. 该实现针对一般位置（无四点共圆、无约束边过已有顶点）。工程完整版还需处理约束边经过已有点（先切分成子段）、约束边互相交叉（先求交点拆分）、共圆退化等情形，生产环境常采用 CGAL、Triangle 等成熟库。

### 7.3.4 TIN 的数据结构：点—边—三角形三表

7.3.1～7.3.3 节关注的是“如何由离散点**生成**三角网”；生成之后，TIN 还要支撑坡度计算、等值线追踪、地形剖面与邻接查询，这就需要在内存中保存三角形之间的**拓扑邻接关系**。若仅把每个三角形的三个顶点坐标依次存入一个列表，不仅同一顶点坐标被重复存储多次，而且回答“与三角形 \(T\) 共边的邻居是谁”必须扫描全部三角形，代价为 \(O(N)\)。

**三张表的组织**（见图 7-11）：

1. **点表 \(P\)**：按点编号存储 \((x_i,y_i,z_i)\)，每点只存一次；
2. **边表 \(E\)**：每条边存储 `(起点编号, 终点编号, 左三角形编号, 右三角形编号)`，边界边的一侧记为 `-1`；
3. **三角形表 \(T\)**：每个三角形存储 `(顶点1, 顶点2, 顶点3, 邻接三角形1, 邻接三角形2, 邻接三角形3)`，其中三个邻接三角形分别与对边 `(顶点2,顶点3)`、`(顶点3,顶点1)`、`(顶点1,顶点2)` 对应，顶点按逆时针排列，边界外侧记为 `-1`。

![图 7-11 TIN 的点—边—三角形拓扑结构](images/ch07_tin_topology.png)

**存储量的定量推导**：设点数为 \(N\)、边数为 \(E\)、三角形数为 \(T\)。由 7.3.1 节式 (7-13) 及平面图的欧拉公式可得 \(T=2N-2-h\)、\(E=3N-3-h\)（\(h\) 为凸包上点数），故 \(E\approx3N\)、\(T\approx2N\)。若点坐标用 8 字节双精度实数、表内编号用 4 字节整数，则三表总字节数约为

\[
S_{\mathrm{TIN}}\approx 24N+16E+24T\approx 120N\ \text{B}. \tag{7-17}
\]

以 \(N=10^5\) 为例，三表合计约 12 MB；而若按“每个三角形独立存三份坐标”的朴素列表，需 \(3T\times24\approx144N\) B（约 14.4 MB），既更占空间，又完全没有邻接信息。因此三表结构以整数编号代替重复坐标，是**省空间且带拓扑**的双赢设计。时间上，由边表或三角形表查询邻接三角形均为 \(O(1)\)；若要由点编号查其关联的全部三角形，可另建“点→三角形”哈希索引，平均 \(O(1)\)。

**与 7.3.2 节半边结构的关系**：Guibas–Stolfi 的 quad-edge 是**构建算法运行期**使用的动态拓扑结构，便于边翻转与合并；三角网构建完成后，可导出为上述紧凑三表，供**存储与后续分析**使用。两者表达的是同一拓扑，只是面向不同阶段。

**程序 7-9 由三角形列表构建 TIN 三表与邻接查询**

```python
from collections import defaultdict

def build_tin_tables(pts, tris):
    """pts: {点编号: (x, y, z)}；tris: [(a, b, c), ...]，顶点逆时针。返回 (P, E, T)。"""
    edge_tris = defaultdict(list)
    for ti, (a, b, c) in enumerate(tris):
        for u, v in ((a, b), (b, c), (c, a)):
            edge_tris[tuple(sorted((u, v)))].append(ti)

    edges = {}
    edge_lr = {}
    for (u, v), owners in edge_tris.items():
        eid = len(edges)
        left = owners[0]
        right = owners[1] if len(owners) > 1 else -1
        edges[eid] = (u, v, left, right)
        edge_lr[(u, v)] = (left, right)

    tables_t = []
    for ti, (a, b, c) in enumerate(tris):
        adj = []
        for u, v in ((b, c), (c, a), (a, b)):
            left, right = edge_lr[tuple(sorted((u, v)))]
            adj.append(right if left == ti else left)
        tables_t.append((a, b, c, tuple(adj)))
    return pts, edges, tables_t

def edge_neighbors(edges, eid):
    u, v, left, right = edges[eid]
    return (None if left < 0 else left), (None if right < 0 else right)

def vertex_triangles(tris_table, pid):
    """返回所有含点 pid 的三角形编号。"""
    return [ti for ti, (a, b, c, _) in enumerate(tris_table) if pid in (a, b, c)]

if __name__ == '__main__':
    pts = {'P1': (0, 0, 100), 'P2': (4, 1, 118), 'P3': (8, 0, 105),
           'P4': (1, 5, 140), 'P5': (6, 5, 132)}
    tris = [('P1', 'P2', 'P4'), ('P2', 'P5', 'P4'), ('P2', 'P3', 'P5')]
    P, E, T = build_tin_tables(pts, tris)
    print('边表:', E)
    print('三角形表（含三邻接）:', T)
    print('含 P2 的三角形:', vertex_triangles(T, 'P2'))
```

**逐步讲解**：

1. `edge_tris` 以无序边 `(min(u,v), max(u,v))` 为键，收集每条边所属的三角形下标；内部边恰被两个三角形共享，边界边只出现一次。
2. 遍历 `edge_tris` 为每条边分配编号，写入起点、终点与左右三角形编号（缺失一侧为 `-1`），形成边表 `E`。
3. 构建三角形表时，对三条对边分别查出其两个归属三角形，取“不是当前三角形 \(t_i\)”的那个作为对应邻接三角形，从而得到 `adj` 三元组。
4. `edge_neighbors` 与 `vertex_triangles` 分别演示了基于边表的 \(O(1)\) 邻接查询和基于点—三角形关联的遍历查询；后者在等值线拓扑拼接与 TIN 上的路径搜索中直接用到。

### 7.3.5 Voronoi 图与 Delaunay 对偶

与 TIN 互为“孪生”的另一种表面／划分结构是 **Voronoi 图**（又称泰森多边形）。给定平面上的采样点集 \(S=\{\mathbf{s}_1,\dots,\mathbf{s}_N\}\)，点 \(\mathbf{s}_i\) 的 Voronoi 单元定义为所有到 \(\mathbf{s}_i\) 不比到其他采样点更远的位置集合：

\[
V_i=\bigl\{\mathbf{x}\in\mathbb{R}^2\ \big|\ \|\mathbf{x}-\mathbf{s}_i\|\le\|\mathbf{x}-\mathbf{s}_j\|,\ \forall j\bigr\}. \tag{7-18}
\]

**Voronoi 边的直线方程推导**：\(V_i\) 与 \(V_j\) 的公共边界由等距条件 \(\|\mathbf{x}-\mathbf{s}_i\|^2=\|\mathbf{x}-\mathbf{s}_j\|^2\) 给出。将两边展开并消去 \(\|\mathbf{x}\|^2\)，得

\[
2(\mathbf{s}_j-\mathbf{s}_i)\cdot\mathbf{x}=\|\mathbf{s}_j\|^2-\|\mathbf{s}_i\|^2. \tag{7-19}
\]

这是一条直线：其法向量为 \(\mathbf{s}_j-\mathbf{s}_i\)，故该边**垂直于** Delaunay 边 \(\mathbf{s}_i\mathbf{s}_j\)；将中点 \(\tfrac12(\mathbf{s}_i+\mathbf{s}_j)\) 代入式 (7-19) 两边恰好相等，故该边**过 Delaunay 边的中点**。这从代数上证明了 Voronoi 边就是对应 Delaunay 边的垂直平分线（的一段）。

**对偶关系的三条性质**（见图 7-12）：

1. **顶点对偶**：一般位置（无四点共圆）下，每个 Voronoi 顶点是三个相邻采样点所构成 Delaunay 三角形的外接圆圆心，度为 3；若存在四点共圆，则多个三角形共享同一外心，Voronoi 顶点度大于 3。
2. **边对偶**：每条 Voronoi 边与一条 Delaunay 边一一对应，且互相垂直。
3. **单元对偶**：Voronoi 单元的顶点数等于对应采样点在 Delaunay 三角网中的度数；凸包上的采样点对应**无界单元**，工程上须沿无界边补射线并以研究区矩形裁剪。

![图 7-12 Voronoi 图与 Delaunay 三角剖分的对偶关系](images/ch07_voronoi_dual.png)

**由 Delaunay 对偶构造 Voronoi 的步骤**：

1. 对采样点集建立 Delaunay 三角网（7.3.1 或 7.3.2 节），得到三角形表；
2. 利用 7.3 节式 (7-11) 的外接圆圆心推导，计算每个三角形的外心 \(\mathbf{c}_t\)；
3. 对每个采样点 \(\mathbf{s}_i\)，找出所有含它的三角形，把对应外心按绕 \(\mathbf{s}_i\) 的**极角**排序，依次连接即得 \(V_i\) 的边界；凸包点的无界单元需补充向外的射线并裁剪至研究区范围。

由于 Delaunay 剖分可在 \(O(N\log N)\) 内完成，外心计算为 \(O(N)\)，各点邻接外心排序总计 \(O(N\log N)\)，故对偶构造的总时间为 \(O(N\log N)\)，空间 \(O(N)\)。

**程序 7-10 由 Delaunay 三角网构造 Voronoi 单元（内部点）**

```python
import math

def circumcenter(a, b, c):
    """由式 (7-11) 的解法计算三角形外心；三点共线返回 None。"""
    ax, ay = a[0], a[1]
    bx, by = b[0] - ax, b[1] - ay
    cx, cy = c[0] - ax, c[1] - ay
    d = 2.0 * (bx * cy - by * cx)
    if abs(d) < 1e-12:
        return None
    b2, c2 = bx * bx + by * by, cx * cx + cy * cy
    ux = (cy * b2 - by * c2) / d
    uy = (bx * c2 - cx * b2) / d
    return (ax + ux, ay + uy)

def point_in_convex_poly(q, poly):
    """逆时针凸多边形内含边界判定。"""
    signs = []
    for k in range(len(poly)):
        a, b = poly[k], poly[(k + 1) % len(poly)]
        cr = (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])
        signs.append(cr >= -1e-9)
    return all(signs) or not any(signs)

def voronoi_cells(pts, tris):
    """对内部采样点返回 {点编号: 按逆时针排列的 Voronoi 单元顶点}。"""
    centers = [circumcenter(pts[a], pts[b], pts[c]) for a, b, c in tris]
    cells = {}
    for i, (px, py) in enumerate(pts):
        inc = [t for t, (a, b, c) in enumerate(tris)
               if i in (a, b, c) and centers[t] is not None]
        inc.sort(key=lambda t: math.atan2(centers[t][1] - py, centers[t][0] - px))
        cells[i] = [centers[t] for t in inc]
    return cells

def nearest_by_voronoi(cells, q):
    for i, poly in cells.items():
        if len(poly) >= 3 and point_in_convex_poly(q, poly):
            return i
    return None

if __name__ == '__main__':
    # 环形 6 点 + 中心点 6：中心点为内部采样点，其单元闭合
    pts = [(70, 290), (170, 265), (265, 292), (105, 165),
           (205, 150), (300, 180), (180, 215)]
    tris = [(6, 0, 1), (6, 1, 2), (6, 2, 5),
            (6, 5, 4), (6, 4, 3), (6, 3, 0)]
    cells = voronoi_cells(pts, tris)
    print('中心点 6 的 Voronoi 单元顶点数:', len(cells[6]))
    # 验证：中心附近 100 个查询点的最近点应恒为 6
    bad = 0
    for k in range(100):
        q = (180 + 12 * math.cos(k), 215 + 12 * math.sin(k))
        brute = min(range(len(pts)), key=lambda i: math.dist(q, pts[i]))
        if nearest_by_voronoi(cells, q) != brute:
            bad += 1
    print('100 个查询点与暴力法不一致数:', bad)
```

**逐步讲解**：

1. `circumcenter` 把 7.3 节式 (7-11) 的二元方程组写成以 \(a\) 为原点的相对坐标形式，避免大坐标相减带来的精度损失；行列式为零（三点共线）时返回 `None`。
2. `voronoi_cells` 对每个点 \(i\) 收集所有含它的三角形外心；按 `atan2` 极角排序，即得到绕 \(\mathbf{s}_i\) 逆时针排列的单元顶点序列（图 7-12 中的橙色虚线）。
3. `point_in_convex_poly` 用叉积同号法判断查询点是否落在凸单元内（与 3.2.4 节的同侧法一致），从而把“找最近采样点”转化为“定位所属 Voronoi 单元”，单次查询可在空间索引加速下快速完成。
4. 本程序给出**内部采样点**的完整单元。对凸包上的点，含它的外心序列只是单元的有界部分，须沿两端垂直平分线向外补射线并与研究区矩形求交（可复用 3.3.1 节的多边形求交）；这正是 GIS 中“泰森多边形裁剪到行政区边界”的实际步骤。

## 7.4 等值线生成算法

### 7.4.1 基于 DEM 的等值线生成：Marching Squares

Marching Squares 逐一遍历网格的 \(2 \times 2\) 单元，根据四角高程与阈值的大小关系确定单元状态，再按查找表确定等值线穿过哪两条边，最后线性插值求交点并连接。

**状态编码**：设四角为左下 \(v_{00}\)、右下 \(v_{10}\)、右上 \(v_{11}\)、左上 \(v_{01}\)，按位编码：

- 位 0（值 1）：左下
- 位 1（值 2）：右下
- 位 2（值 4）：右上
- 位 3（值 8）：左上

若某角高程 \(\ge\) 阈值，则该位为 1，否则为 0。

**边编号**：0 为底边（左下—右下），1 为右边（右下—右上），2 为顶边（左上—右上），3 为左边（左下—左上）。

**查找表**（16 种状态，状态 5 与 10 为鞍点歧义态，此处先给出默认连接，运行时须按中心值消歧）：

```python
lookup = {
    0: [], 1: [(3, 0)], 2: [(0, 1)], 3: [(3, 1)], 4: [(1, 2)],
    5: [(3, 0), (1, 2)], 6: [(0, 2)], 7: [(3, 2)], 8: [(2, 3)],
    9: [(0, 2)], 10: [(3, 0), (1, 2)], 11: [(1, 2)],
    12: [(1, 3)], 13: [(0, 1)], 14: [(3, 0)], 15: []
}
```

**鞍点判定的推导**：状态 5（左下与右上在内，\(0101_2\)）与状态 10（右下与左上在内，\(1010_2\)）对应四角中两两对角的“高—低”交替分布，此时等值线在单元内有两种互为补集的连接方式，取决于单元中心值 \(v_c\) 与阈值 \(T\) 的大小（\(v_c\) 可取四角平均，即双线性插值在中心处的值）。若状态 5 的 \(v_c\ge T\)，中心偏向“内部”，两个高角连通，等值线应围绕两个低角连接为 `[(0,1),(2,3)]`；否则两个高角分离，连接为 `[(3,0),(1,2)]`。状态 10 与之相反：\(v_c\ge T\) 时取 `[(3,0),(1,2)]`，否则取 `[(0,1),(2,3)]`。这一判定的实质是用中心值消除对角分布带来的二义性，保证相邻单元的等值线不交叉、拓扑一致。

![图 7-13 Marching Squares 的 16 种单元状态与查找表](images/ch07_s101_image58_png.png)

![图 7-14 鞍点（状态 5 与 10）的二义性与中心值消歧](images/ch07_s103_image60_png.png)

**线性插值推导**：设边的参数方程为 \(p(t)=(1-t)p_1+t p_2\)，高程沿边线性变化 \(z(t)=(1-t)z_1+t z_2=z_1+t(z_2-z_1)\)。令 \(z(t)=T\) 解得

\[
t=\frac{T-z_1}{z_2-z_1},\qquad
p=p_1+\frac{T-z_1}{z_2-z_1}(p_2-p_1),\qquad 0\le t\le1. \tag{7-20}
\]

当 \(z_1=z_2\) 时边两端同侧、不与等值线相交；式 (7-20) 也说明鞍点消歧所用的中心值 \(v_c=(v_{00}+v_{10}+v_{11}+v_{01})/4\) 正是双线性插值在单元中心 \((u,v)=(1/2,1/2)\) 处的取值。

**程序 7-11 Marching Squares 等值线提取（含鞍点消歧）**
```python
def marching_squares(grid, threshold):
    rows, cols = grid.shape
    segments = []
    lookup = {
        0: [], 1: [(3, 0)], 2: [(0, 1)], 3: [(3, 1)], 4: [(1, 2)],
        5: [(3, 0), (1, 2)], 6: [(0, 2)], 7: [(3, 2)], 8: [(2, 3)],
        9: [(0, 2)], 10: [(3, 0), (1, 2)], 11: [(1, 2)],
        12: [(1, 3)], 13: [(0, 1)], 14: [(3, 0)], 15: []
    }

    for r in range(rows - 1):
        for c in range(cols - 1):
            v00, v10 = grid[r, c], grid[r, c+1]
            v01, v11 = grid[r+1, c], grid[r+1, c+1]

            code = 0
            if v00 >= threshold: code |= 1
            if v10 >= threshold: code |= 2
            if v11 >= threshold: code |= 4
            if v01 >= threshold: code |= 8

            if code in (5, 10):
                center = (v00 + v10 + v11 + v01) / 4.0
                if (code == 5 and center >= threshold) or (code == 10 and center < threshold):
                    edge_pairs = [(0, 1), (2, 3)]
                else:
                    edge_pairs = [(3, 0), (1, 2)]
            else:
                edge_pairs = lookup[code]

            if not edge_pairs:
                continue

            intersections = {}
            for edge_pair in edge_pairs:
                for edge in edge_pair:
                    if edge in intersections:
                        continue
                    if edge == 0:
                        t = (threshold - v00) / (v10 - v00) if v10 != v00 else 0
                        intersections[0] = (c + t, r)
                    elif edge == 1:
                        t = (threshold - v10) / (v11 - v10) if v11 != v10 else 0
                        intersections[1] = (c + 1, r + t)
                    elif edge == 2:
                        t = (threshold - v01) / (v11 - v01) if v11 != v01 else 0
                        intersections[2] = (c + t, r + 1)
                    elif edge == 3:
                        t = (threshold - v00) / (v01 - v00) if v01 != v00 else 0
                        intersections[3] = (c, r + t)

            for edge_pair in edge_pairs:
                segments.append((intersections[edge_pair[0]],
                                 intersections[edge_pair[1]]))
    return segments
```

### 7.4.2 基于 TIN 的等值线生成

1. 遍历每个三角形，检查三条边两端高程是否跨越阈值 \(T\)，对跨越的边线性插值求交点。每个三角形通常产生两个交点，连成一条线段。
2. 拓扑追踪：将各线段端点按坐标（四舍五入到适当精度）建立索引，从任一线段出发，沿端点重合关系依次连接，直至闭合或到达边界，形成完整等值线。
3. 平滑：对折线采用 B 样条、Chaikin 或 Catmull-Rom 等方法平滑，减弱三角形直边带来的锯齿感。

**拓扑拼接的复杂度**：设线段数为 \(S\)。若对每条线段线性搜索下一条，复杂度为 \(O(S^2)\)；若用哈希表按端点坐标（经量化或容差归并）索引，每次查找平均为 \(O(1)\)，总复杂度为 \(O(S)\)，是工程中的标准做法。

**程序 7-12 基于 TIN 与哈希索引的等值线提取**

```python
from collections import defaultdict

def generate_contour_from_tin(tin_triangles, contour_level, tol=6):
    """tin_triangles: [(p1, p2, p3), ...]，每点含 x, y, z；返回折线列表"""
    segments = []
    for tri in tin_triangles:
        edges = [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])]
        intersections = []
        for p_start, p_end in edges:
            z1, z2 = p_start.z, p_end.z
            if (z1 - contour_level) * (z2 - contour_level) > 0 or z1 == z2:
                continue
            t = (contour_level - z1) / (z2 - z1)         # 式 (7-20)
            intersections.append((p_start.x + t * (p_end.x - p_start.x),
                                  p_start.y + t * (p_end.y - p_start.y)))
        if len(intersections) == 2:
            segments.append((intersections[0], intersections[1]))

    def key(p):
        return (round(p[0], tol), round(p[1], tol))

    # 以量化端点建立邻接表，把逐段线性搜索 O(S^2) 降为 O(S)
    adj = defaultdict(list)
    for idx, (a, b) in enumerate(segments):
        adj[key(a)].append((idx, b))
        adj[key(b)].append((idx, a))
    used, contours = [False] * len(segments), []
    for idx, (a, b) in enumerate(segments):
        if used[idx]:
            continue
        used[idx] = True
        line, head, cur = [a, b], key(a), key(b)
        while cur != head:
            nxt = next(((j, q) for j, q in adj[cur] if not used[j]), None)
            if nxt is None:
                break
            j, q = nxt
            used[j] = True
            line.append(q)
            cur = key(q)
        contours.append(line)
    return contours
```

**等值线后处理**：生成后的等值线通常还需做平滑与质量控制。平滑可采用 Douglas-Peucker 变体、B 样条、Chaikin 或 Catmull-Rom 方法减弱锯齿；质量控制包括闭合等高线检测（正确闭合盆地与山顶）、密集区等高线冲突消解与 DEM 伪影消除。不同软件（ArcGIS、QGIS、Surfer、GDAL）在鞍点消歧、线段追踪与平滑策略上各有实现差异。程序 7-11 与程序 7-12 给出了规则格网与 TIN 等值线提取的实现。

![图 7-15 基于 TIN 的等值线生成步骤](images/ch07_s117_image66_png.png)

## 7.5 延伸：点云与 LiDAR 表面建模

### 7.5.1 当采样点从“一万个”变成“十亿个”

7.2 与 7.3 讨论的散点内插与三角剖分，默认样本量在 \(10^{2}\sim10^{4}\) 量级——工程测量给一片区域测上万个高程点，这已足够用 Bowyer-Watson 增量算法在秒级完成剖分。机载激光雷达（Light Detection and Ranging, LiDAR）改变了这个前提：一个县级区域按 4～20 点/\(\mathrm{m^2}\) 的点密度采集，点数可达 \(10^{9}\) 量级，且每个点不只是 \((x,y,z)\)，还带有强度、回波次序与分类码。

| 主要存储形态 | 组织方式 | 与本书其他章节的关系 |
| :--- | :--- | :--- |
| LAS / LAZ | 二进制点记录 + 分类码（ASPRS 约定：2 地面、6 建筑、9 水体等），LAZ 为无损压缩版 | 与第 4 章的压缩动机一致；按块存储便于分块读取 |
| 文本点表（XYZ/CSV） | 每行一个点，便于教学与小数据交换 | 与本节的算例一致，便于直接读入 NumPy |
| 分块 + 八叉树 | 空间分块索引，块内再建八叉树或 k-d 树 | 与 6.3 的 k-d 树、6.4 的四叉树同源（八叉树是其三维推广） |

点云与 7.1 的三种表面结构并不是同类东西：它不是“表面”，而是**表面的采样**，必须经过滤波与内插才能变成 DEM 或 TIN。这也意味着，点云处理最先遇到的不是“怎么内插”，而是“**哪些点才该参与内插**”。

### 7.5.2 地面滤波：内插之前必须完成的一步

机载 LiDAR 的第一回波大量打在树冠、屋顶与电线上。若直接把这些点整体内插，得到的是**数字表面模型（Digital Surface Model, DSM）**——包含建筑与植被高度的“地表皮”，而不是**数字高程模型（DEM）**。两者之差即**冠层高度模型（Canopy Height Model, CHM）**，用于估算树高与生物量。

因此必须先做**地面滤波（ground filtering）**，把“裸露地表”的点挑出来。其判据与 7.2 的内插完全无关，而是一个几何形态判据：**地面点是局部最低包络的一部分**。常用做法有三类：

1. **形态学开运算**：先用 \(w\times w\) 窗口取最小值（腐蚀），再取最大值（膨胀）。窗口 \(w\) 必须大于最大非地面地物的水平尺度——若研究区有 60 m 宽的建筑群，\(w\) 至少要取 60 m 以上，否则屋顶会被“保留”为地面。这是 4.10 的邻域运算在点云上的直接应用，代价是对陡崖、路堤会产生“削平”误差。
2. **渐进式形态学滤波（PMF）**：窗口由小到大逐级开运算，每级用坡度阈值判断哪些点仍可能是地面，兼顾了“大建筑”与“陡地形”两种尺度。
3. **布料模拟滤波（CSF）**：把点云上下翻转，假设一张布料在重力作用下落到翻转后的表面上，布料与点的贴合程度决定地面点。它对参数不敏感，工程上使用较多。

**逻辑要点**：滤波与内插的次序不可交换。先内插后滤波，等于要求算法从一张已含树冠的曲面上“猜”出地面；先滤波后内插，才是“从地面点重建地面”。这一条在工程事故中并不罕见：用 DSM 直接算坡度与汇流，会把屋顶边缘算成陡崖（第 8 章），进而把雨水“导流”到建筑周围。

### 7.5.3 点云到格网：三条路径与一条密度判据

**路径一：格内统计。** 直接按格网分箱，每格取最低点、均值或中值。取最低点会因个别噪声低点而系统性低估；取均值会被树冠与屋顶拉高；中值较稳健，但在稀疏处退化为单点值。这是最快的一类方法，适合快速出图。

**路径二：先三角剖分再内插。** 对地面点做 Delaunay 剖分（7.3），再在每个格网中心所在的三角形内按平面或曲面内插（7.2.2 的分块内插）。它保留了原始的采样结构，且能自然暴露“空洞”——没有被任何三角形覆盖的格网说明该处没有数据，应当留空而不是插值填补。

**路径三：体素化与抽稀。** 把空间划分为边长为 \(v\) 的立方体（体素），每个体素保留一个代表点（最低点或质心），据此把点数降到原来的 \(1/10\sim1/100\)，再走前两条路径。体素的层级组织就是八叉树，深度约 \(O(\log_8 N)\)；这与 4.3 的四叉树、6.3 的 k-d 树是同一思想在不同维度上的推广。

**一条密度判据**：设点密度为 \(d\)（点/\(\mathrm{m^2}\)）、目标格网边长为 \(\Delta x\)，则每格平均落入 \(\bar n=d\,\Delta x^{2}\) 个点。若点位可近似看作泊松过程，空格比例约为 \(e^{-\bar n}\)；要让空格不超过 2%，需 \(\bar n\gtrsim4\)，即

\[
\Delta x \lesssim \frac{2}{\sqrt{d}}. \tag{7-21}
\]

代入 \(d=1\) 点/\(\mathrm{m^2}\) 得 \(\Delta x\lesssim2\ \mathrm{m}\)：**1 m 格网配 1 点/\(\mathrm{m^2}\) 的点云，平均每格只有 1 个点，空格率约 \(e^{-1}\approx37\%\)**；把格网放宽到 2 m 才降到 2% 左右。真实点云很少严格均匀，植被与建筑遮挡处甚至成片无点，所以工程上常把格网取到 \(1/\sqrt{d}\) 附近或更粗，再用邻域填补，而不追求“一个点一个格”。

### 7.5.4 精度：点云误差不等于 DEM 误差

机载 LiDAR 的单点高程精度通常为 \(10\sim15\ \mathrm{cm}\)（\(1\sigma\)），但这不意味着生成的 DEM 也有同样精度：

1. **滤波误差**：漏掉的地面点（把低矮植被当地面）会使高程偏低，误删的地面点（陡坡处）会使高程偏高；这类误差是**系统性**的，不随点数增加而减小。
2. **内插误差**：与局部地形起伏和点间距成正比；
3. **分辨率效应**：格网越粗，坡度越平滑；这一点与附录 B.4 的讨论完全一致。

**表 7-5 DEM、DSM 与 CHM 的对比**

| 产品 | 由哪些点生成 | 表达对象 | 典型用途 | 常见误用 |
| :--- | :--- | :--- | :--- | :--- |
| DEM（数字高程模型） | 仅地面点 | 裸露地表高程 | 坡度、汇流、淹没、选址 | 用 DSM 代替 DEM 做水文分析 |
| DSM（数字表面模型） | 全部首回波点 | 地表最上层（含建筑、植被） | 城市三维、通视、日照 | 把 DSM 当 DEM 计算土方量 |
| CHM（冠层高度模型） | DSM − DEM | 植被冠层高度 | 树高、生物量、郁闭度 | 忽略 DEM 与 DSM 的格网对齐误差 |

**工程形态**：完整流程通常由 PDAL（`pdal pipeline` 组织读入、滤波、抽稀、内插为栅格）、LAStools（`lasground`、`las2dem`）、CloudCompare（CSF 插件）或 R 的 `lidR` 完成。无论用哪套工具，流程次序都是“**去噪 → 分类/滤波 → 抽稀 → 内插 → 精度评定**”，最后一步的评定方法见附录 B.2。

**小结与衔接**：点云把 7.2 与 7.3 的前提（样本少、都是地表点）同时打破，因此多出“滤波”这一前置步骤；一旦得到地面点，后续便是熟悉的内插与剖分，以及第 8 章基于 DEM 的地形分析。第 8 章的坡度、坡向与汇流结果对 DEM 的误差极为敏感，其定量关系放在附录 B.4 讨论。

## 常见误区与自检清单

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 认为 IDW 的 \(p\) 越大越好 | \(p\) 过大会加剧牛眼效应，并对噪声更敏感 | 7.2.5 |
| 把克里金的“无偏”理解为“无误差” | 无偏指估计的期望等于真值；单点仍可能有偏差，方差才是误差度量 | 7.2.6 |
| 认为 Delaunay 一定没有狭长三角形 | 它最大化最小角，但点集本身分布不好时仍会出现瘦三角形 | 7.3 |
| 把 TIN 当作“更精确的 DEM” | 精度取决于采样点的质量与分布，而非结构本身 | 7.1、7.3.4 |
| Marching Squares 遇到鞍点随便连 | 鞍点两种连法都合法，需一致的消歧规则，否则等值线交叉 | 7.4.1 |
| 认为等值线可直接用于体积计算 | 等值线只是线要素，量算需重建面或改用格网、TIN | 7.4 |
| 把 DSM 当 DEM 用 | DSM 含建筑与树冠；坡度、汇流、淹没必须用地面点生成的 DEM | 7.5.2 |
| 认为点云越密、DEM 就越准 | 密度只解决“有没有值”，滤波误差是系统性误差，与点数无关 | 7.5.4 |
| 先内插再滤波 | 次序不可交换：必须先从点云中滤出地面点，再内插 | 7.5.2 |

## 本章小结

- **DEM（规则格网）**：适合大范围水文分析、可视域分析，结构简单、计算高效。
- **TIN（不规则三角网）**：适合工程测量、高精度局部建模，能保留地形特征线。
- **等值线**：适合二维制图与直观可视化表达。

三者的生成分别依赖空间内插、Delaunay 三角剖分与等值线追踪算法。选择何种表面结构，取决于数据来源、精度要求与后续分析类型。现代 GIS 还发展出 **TIN + DEM 混合数据结构**与**多尺度地形建模框架**：平坦区域使用规则格网以提高矩阵运算效率，地形特征区域使用 TIN 以保留特征线与变分辨率表达，并结合 LOD（层次细节）按视距动态调度不同分辨率的地形模型。

7.5 补充了当代最主要的表面数据来源：机载 LiDAR 点云。它以百万级乃至十亿级的采样量打破前述算法“样本点少且都在地表”的隐含前提，因此在内插之前必须做地面滤波；点云到格网的三条路径分别是格内统计、先剖分后内插、体素抽稀，而格网边长的下限由点密度按式 (7-21) 决定。DEM 与 DSM 的差别不在格式而在“参与内插的点集”，把二者混用会在第 8 章的水文与坡度分析中被放大为方向性错误。

![图 7-16 多尺度地形建模框架](images/ch07_s131_image75_png.png)

## 关键术语与缩略语

| 中文术语 | 英文 | 释义 |
| :--- | :--- | :--- |
| 数字高程模型 | Digital Elevation Model (DEM) | 规则格网存储的高程表面 |
| 不规则三角网 | Triangulated Irregular Network (TIN) | 由不规则点连成的三角面网 |
| 空间内插 | Spatial Interpolation | 由离散采样点估计连续场的值 |
| 龙格现象 | Runge Phenomenon | 等距节点高次多项式插值在边缘震荡发散 |
| 双线性内插 | Bilinear Interpolation | 双线性多项式拟合矩形四角 |
| 反距离加权 | Inverse Distance Weighting (IDW) | 以距离幂次倒数加权平均 |
| 最优线性无偏估计 | Best Linear Unbiased Estimator (BLUE) | 无偏且方差最小的线性估计 |
| 半变异函数 | Semivariogram | 度量属性差异随距离增长的函数 |
| 块金 / 基台 / 变程 | Nugget / Sill / Range | 半变异模型的微尺度变异、总变异与相关距离 |
| 德劳内三角剖分 | Delaunay Triangulation | 满足空外接圆与最大最小角的三角剖分 |
| 空外接圆性质 | Empty Circumcircle Property | 任一三角形外接圆内不含其他点 |
| 扩展有限单元法 / 约束剖分 | Constrained Delaunay Triangulation (CDT) | 强制保留特征线为三角网边的剖分 |
| 三表结构 | Point–Edge–Triangle Tables | 以点表、边表、三角形表表达 TIN 的几何与邻接拓扑 |
| 沃罗诺伊图 / 泰森多边形 | Voronoi Diagram / Thiessen Polygon | 由最近采样点划分平面的对偶图 |
| 移动方格法 | Marching Squares | 按 2×2 单元状态编码追踪等值线 |
| 鞍点歧义 | Saddle Ambiguity | 对角高低交替时等值线的两种连接方式 |
| 中误差 | Root Mean Square Error (RMSE) | 检验点误差平方和均值的平方根 |
| 点云 | Point Cloud | 由大量三维采样点构成的表面采样集合 |
| 激光雷达 | Light Detection and Ranging (LiDAR) | 以激光测距获取地表三维点云的技术 |
| 数字表面模型 | Digital Surface Model (DSM) | 含建筑与植被顶面的最高表面高程模型 |
| 冠层高度模型 | Canopy Height Model (CHM) | DSM 与 DEM 之差，表达植被冠层高度 |
| 地面滤波 | Ground Filtering | 从点云中分离裸露地面点的过程 |
| 八叉树 | Octree | 三维空间递归八等分的层次索引结构，四叉树的三维推广 |
| 体素 | Voxel | 三维空间中的规则立方体单元 |

## 本章参考文献

[1] VORONOI G F. Nouvelles applications des paramètres continus à la théorie des formes quadratiques[J]. Journal für die reine und angewandte Mathematik, 1908, 134: 198-287.

[2] PEUCKER T K, DOUGLAS D H, ANDERS R L. An examination of the use of simple statistics to measure the generalization of terrain surfaces[C]//Proceedings of the 8th International Symposium on Computer-Assisted Cartography (Auto-Carto 8). 1978: 359-368.

[3] LAWSON C L. Software for C¹ surface interpolation[M]//RICE J R, ed. Mathematical Software III. New York: Academic Press, 1977: 161-194.

[4] GUIBAS L J, STOLFI J. Primitives for the manipulation of general subdivisions and the computation of Voronoi diagrams[J]. ACM Transactions on Graphics, 1985, 4(2): 74-123.

[5] DE BERG M, CHEONG O, VAN KREVELD M, et al. Computational Geometry: Algorithms and Applications[M]. 3rd ed. Berlin: Springer, 2008.

[6] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[7] 汤国安, 杨昕. ArcGIS 地理信息系统空间分析实验教程[M]. 2版. 北京: 科学出版社, 2012.

[8] 邬伦, 刘瑜, 张晶, 等. 地理信息系统——原理、方法和应用[M]. 北京: 科学出版社, 2001.

[9] WATSON D F. Computing the Delaunay tessellation with application to Voronoi polytopes[J]. The Computer Journal, 1981, 24(2): 167-172.

[10] BOWYER A. Computing Dirichlet tessellations[J]. The Computer Journal, 1981, 24(2): 162-166.

[11] OKABE A, BOOTS B, SUGIHARA K, et al. Spatial Tessellations: Concepts and Applications of Voronoi Diagrams[M]. 2nd ed. Chichester: Wiley, 2000.

[12] AMERICAN SOCIETY FOR PHOTOGRAMMETRY AND REMOTE SENSING. LAS Specification 1.4 — R15[S]. Bethesda: ASPRS, 2019.

[13] ZHANG W, QI J, WAN P, et al. An easy-to-use airborne LiDAR data filtering method based on cloth simulation[J]. Remote Sensing, 2016, 8(6): 501.

[14] PDAL CONTRIBUTORS. PDAL: Point Data Abstraction Library[EB/OL]. https://pdal.io/.

## 插图说明

图 7-4、图 7-6、图 7-9、图 7-10、图 7-11、图 7-12 为本书自绘；其余插图整理自课程材料，出版前需核实原始来源与版权授权，必要时重绘并标注图源。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【进阶】由 Delaunay 空圆性质推导 Voronoi 顶点与 Delaunay 三角形外心的一一对应关系，并说明无界 Voronoi 单元如何产生。
2. 【进阶】按式 (7-17) 比较 TIN 点—边—三角形三表结构与朴素三角形坐标列表的存储量，并解释边界边为何用 -1 表示邻接缺失。
3. 【进阶】解释 Marching Squares 中状态 5 与 10 的鞍点二义性，以及为何中心值消歧等价于双线性插值在单元中心取值。
4. 【基础】按式 (7-21) 计算：点密度分别为 1、4、16 点/\(\mathrm{m^2}\) 的机载点云，能支撑的最细格网边长各是多少？若业务要求 0.5 m 格网，需要多高的点密度？
5. 【进阶】说明 DEM、DSM 与 CHM 在“参与内插的点集”上的差别，并解释为什么把 DSM 当作 DEM 计算汇流会把雨水“导流”到建筑周围。

### 诊断题（找错）

1. 【进阶】下面这段 IDW 实现被用来把散点高程插值到 \(100\times100\) 格网，运行时偶发崩溃。请完成：(a) 指出崩溃的触发条件，并说明为什么这个条件在实际数据中几乎必然出现；(b) 说明它还缺了 7.2.5 节中的哪个参数，缺了会导致什么现象；(c) 给出两种修复方案（精确过点 / 引入平滑参数），并说明两者对“牛眼”效应的影响；(d) 若要求“不改变原样点的值”，应选哪种修复。

```python
import math

def idw(px, py, pts, values, p=2.0):
    """把 (px, py) 处的高程按距离幂次反比加权求得"""
    wsum = 0.0
    wvsum = 0.0
    for (x, y), v in zip(pts, values):
        d = math.hypot(px - x, py - y)
        w = 1.0 / d ** p          # 距离越近权重越大
        wsum += w
        wvsum += w * v
    return wvsum / wsum
```

> 提示：格网中心坐标与样点坐标“恰好相等”并不是罕见事件——把样点取在整米坐标上、再用整米格网覆盖，重合是必然的；再对照 7.2.5 节权重公式中的平滑参数 \(s\)。

### 开放设计题

1. 【挑战】◆ 某县要用机载 LiDAR 点云（平均 8 点/\(\mathrm{m^2}\)，含 30 万栋建筑与大面积果园）生产 1 m 分辨率 DEM，并用于山洪淹没模拟。业务要求：(a) 平坦农田区高程中误差不超过 0.15 m；(b) 建筑与果园不得残留为“假地形”；(c) 河道内不得出现因滤波造成的断流（即河床不能被抬高）。请给出完整技术方案并论证：地面滤波方法选哪一种、窗口或阈值如何定；格网取多大、依据是式 (7-21) 还是别的判据；内插用格内统计还是先剖分后内插，为什么；空洞如何填补；“滤波是否削平了河床”用什么指标检验；最后给出与附录 B.2 一致的精度评定方案（检验点如何布设、报告哪些指标）。

### 上机实验题

1. 【进阶】使用 IDW 将 50 个随机点的高程插值为 \(100 \times 100\) 网格，用 `matplotlib` 绘制热力图。分别取 \(p=1\)、\(p=2\)、\(p=4\)，观察平滑程度与“牛眼”效应的变化；再取 \(s=0.01\) 与 \(s=1\)，观察平滑参数的影响。
2. 【进阶】实现 Bowyer-Watson 算法，对不少于 20 个点生成 Delaunay 三角网并可视化。统计每个点的外接圆判定次数，并与 \(O(N^2)\) 的理论上界对照。
3. 【进阶】实现 Marching Squares，对生成的网格提取阈值为 50 的等值线，并处理鞍点状态 5 与 10。构造一个中心值不同的 \(2 \times 2\) 单元，验证鞍点判定确实改变了连接方式。
4. 【进阶】思考：在 TIN 等值线提取中，若两条线段端点坐标因浮点误差未能精确匹配，会导致什么问题？应如何设计容差？哈希索引与线性搜索的复杂度差异在多大线段数时开始显著？
5. 【进阶】用程序 7-6 生成不少于 30 个随机点的 Delaunay 三角网，再调用程序 7-9 构建三表。验证每条边的左右三角形与三角形表的邻接项完全一致，并统计三表实际字节数，与式 (7-17) 的估算比较。
6. 【挑战】基于程序 7-10，对内部采样点构造 Voronoi 单元：先验证每个三角形外心到其三个顶点距离相等，再随机生成 200 个查询点，比较“Voronoi 单元定位”与暴力最近点查询的结果。进一步思考：凸包上的采样点为什么给出无界单元，如何裁剪到给定的研究区矩形？
7. 【挑战】用公开的小样本 LAS 点云（或自行合成：地面平面 + 若干立方体“建筑”）实现“格内最低点”与“三角剖分后内插”两条 DEM 生成路径，比较两者在建筑边缘的高程差；再用形态学开运算做一次地面滤波，观察建筑是否被滤除、房屋边缘是否被“拉低”。

需要说明：Delaunay 两条性质的等价性证明在一般位置（无四点共圆）下成立；若存在四点共圆，Delaunay 剖分不唯一，但空外接圆性质与最大化最小角性质仍可同时满足（此时最小角相同的剖分可能有多组）。
