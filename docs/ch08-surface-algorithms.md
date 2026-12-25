# 第8章 表面算法

**【开篇情境：一场暴雨后的三个问题】**

暴雨过后，三个部门几乎同时提出需求：水利部门问“这场雨会汇到哪里、哪个断面会超警”；自然资源部门问“哪些坡耕地坡度超过 25°、需要退耕”；应急部门问“从瞭望塔能否看到这个村的进水口”。三者分别对应本章的流向与汇流累积、坡度坡向、通视分析——而它们的输入是同一份 DEM。

本章因此不是零散算法的堆砌，而是把 DEM 当作一个“可运算的表面”：先用 \(3\times3\) 窗口求一、二阶导数（坡度、坡向、曲率、谷脊），再沿表面做几何量算（曲面面积、剖面、通视、淹没），最后建立水流的方向场并做拓扑递推（填洼 → 流向 → 汇流累积 → 河网与流域）。

**【本章导读】**

第七章讨论了如何通过空间内插与三角剖分在计算机中构建数字高程模型（DEM）或不规则三角网（TIN）。存储地形只是第一步。实际的 GIS 应用需要从高程矩阵中提取有意义的地形特征：哪里坡缓适合修路，哪里是阴坡，水库蓄水会淹没哪些区域，山顶能否看到山脚的目标，某一河段汇聚了多大范围的来水。本章讨论基于 DEM 的核心表面算法，包括坡度、坡向、曲面面积、地表粗糙度、高程变异、谷脊特征、地形剖面、通视、淹没、流向分析，以及由流向延伸出的填洼、汇流累积、河网提取与流域划分。

**【学习目标】**

学完本章后，应能够：
1. **掌握** Horn 算法计算坡度与坡向的公式与实现，理解 `atan2` 在坡向计算中的必要性；
2. **掌握**基于海伦公式的曲面面积计算与对角中点法粗糙度计算；
3. **理解**平均高程、相对高程与高程变异的定义与计算；
4. **掌握**基于 3×3 窗口的谷脊概略判定方法，了解拟合曲面法的基本思路；
5. **掌握**地形剖面线的等间距采样与双线性插值方法；
6. **理解**通视分析的视线高度判定条件；
7. **掌握**连通性淹没分析的 BFS 扩散逻辑，理解其相对于简单阈值法的必要性；
8. **掌握** D8 流向算法的坡度比较与编码规则，了解 D∞ 与 MFD 的基本思想；
9. **掌握**优先泛洪填洼、按高程降序拓扑递推汇流累积量、水量守恒校验、阈值河网提取与反向漫水划分流域的完整流程。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 坡度、坡向怎么算？ | 8.2 | \(3\times3\) 加权差分（Horn）；坡向要区分上坡与下坡 |
| 表面上的几何量怎么算？ | 8.3～8.5 | 曲面面积 = 投影面积 ÷ \(\cos S\)；粗糙度与高程变异 |
| 地形特征线怎么提取？ | 8.6、8.7 | 二阶导数判谷脊；剖面沿视线采样 |
| 能不能看见？会不会淹？ | 8.8、8.9 | 视线遮挡判定；水位面与地形求交 |
| 水往哪里流？ | 8.10、8.11 | D8/D∞/MFD；填洼后按拓扑序递推汇流累积 |

## 8.1 概述

表面算法针对连续分布现象（如地形高程）进行空间分析，其核心数据基础是规则格网 DEM，即一个二维高程矩阵。本章内容可分为三组：

- **基础地形特征**：坡度、坡向、曲面面积、地表粗糙度；
- **宏观地形特征**：高程变异、谷脊特征；
- **应用分析**：地形剖面、通视分析、淹没分析、流向分析。

第七章解决“如何构建表面”，本章解决“如何从表面中提取信息”。两者的数据基础一致，但目标不同。

## 8.2 坡度和坡向算法

**坡度（Slope）** 表示地表的倾斜程度，是高程变化率的量度；**坡向（Aspect）** 表示高程变化率最大的方向，即坡面朝向。二者直接影响光照、水分分布、土壤侵蚀与工程选址。

### 8.2.1 拟合曲面法（Horn 算法）

计算局部坡度最经典的做法是对 \(3 \times 3\) 窗口拟合平面 \(z = ax + by + c\)。ArcGIS 采用的 Horn（1981）算法以加权差分计算 \(X\)、\(Y\) 方向的高程变化率。

**邻域编号约定**：设 \(3 \times 3\) 窗口按行优先编号为 \(z_1\) 到 \(z_9\)：

\[
\begin{matrix}
z_1 & z_2 & z_3 \\
z_4 & z_5 & z_6 \\
z_7 & z_8 & z_9
\end{matrix}
\]

其中 \(z_5\) 为中心像元，\(z_1\) 左上、\(z_3\) 右上、\(z_7\) 左下、\(z_9\) 右下。

**坐标与符号约定**：约定列号向东递增、行号向南递增（即窗口上排为北、下排为南）。定义 \(\varphi_x=\partial z/\partial x\) 为**向东**的高程变化率（向东上坡为正），\(\varphi_y=\partial z/\partial Y_{\text{北}}\) 为**向北**的高程变化率（向北上坡为正）。

**Horn 差分公式**（东减西、北减南）：

\[
\varphi_x = \frac{(z_3 + 2z_6 + z_9) - (z_1 + 2z_4 + z_7)}{8\Delta x}
\]
\[
\varphi_y = \frac{(z_1 + 2z_2 + z_3) - (z_7 + 2z_8 + z_9)}{8\Delta y}
\]

对应卷积核为 \(w_x=\begin{bmatrix}-1&0&1\\-2&0&2\\-1&0&1\end{bmatrix}\)、\(w_y=\begin{bmatrix}1&2&1\\0&0&0\\-1&-2&-1\end{bmatrix}\)，直接邻域（上下左右）权重为 2，对角像元权重为 1。

**Horn 权重的推导（加权最小二乘平面拟合）**：以中心像元为局部原点，令窗口内 9 个位置的相对坐标为 \((x_t,y_t)\in\{-1,0,1\}^2\)，拟合平面 \(z=ax+by+c\)，最小化加权残差平方和

\[
J(a,b,c)=\sum_{t=1}^{9}w_t\bigl(z_t-a x_t-b y_t-c\bigr)^2.
\]

取 Horn 权重矩阵 \(W=\begin{bmatrix}1&2&1\\2&0&2\\1&2&1\end{bmatrix}\)（中心权重不影响梯度估计）。由对称性 \(\sum w_t x_t y_t=\sum w_t x_t=\sum w_t y_t=0\)，正规方程完全解耦：

\[
a=\frac{\sum w_t x_t z_t}{\sum w_t x_t^2},\qquad b=\frac{\sum w_t y_t z_t}{\sum w_t y_t^2}. \tag{8-1}
\]

其中分母 \(\sum w_t x_t^2=4\times1\times1^2+2\times2\times1^2=4+4=8\)，分子 \(\sum w_t x_t z_t=(z_3+2z_6+z_9)-(z_1+2z_4+z_7)\)。将局部坐标乘回实地像元边长 \(\Delta x,\Delta y\)，便得 \(\varphi_x=a/\Delta x\)、\(\varphi_y=b/\Delta y\)，即 Horn 差分公式。这解释了为何分母恰为 \(8\Delta x\) 而非普通最小二乘的 \(6\Delta x\)：直接邻域被赋予 2 倍权重，相当于对角方向的 45° 观测受更多重视。

![图 8-1 Horn 加权差分与坡度、坡向的几何推导](images/ch08_horn_slope.png)

> **符号一致性提示**：部分早期课件给出的 Horn 卷积核 \(w_y=\begin{bmatrix}-1&-2&-1\\0&0&0\\1&2&1\end{bmatrix}\) 为“下减上”（向南为正），而坡向算例（如 \(\varphi_x=0,\varphi_y=1\) 判为“正北上坡”）按“向北为正”解释，二者相差一个负号。本教材统一采用**向北为正**的 \(\varphi_y\) 定义；若采用“下减上”核，则须将后续公式中的 \(\varphi_y\) 换为 \(-\varphi_y\)。

**其他两种 3×3 差分方法**（思想一致，邻接像元数与权重不同）：
- **二阶差分法（Fleming & Hoffer 1979；Ritter 1987）**：\(\varphi_x=(z_6-z_4)/(2\Delta x)\)、\(\varphi_y=(z_2-z_8)/(2\Delta y)\)，仅用四个直接邻域像元，权重相同；
- **Sharpnack & Akin 算法（ERDAS Imagine 采用）**：八个邻域像元权重均为 1，\(\varphi_x=\left[(z_3+z_6+z_9)-(z_1+z_4+z_7)\right]/(6\Delta x)\)，\(\varphi_y=\left[(z_1+z_2+z_3)-(z_7+z_8+z_9)\right]/(6\Delta y)\)。

此外还有**空间矢量分析法**，通过中心像元与相邻像元构成的空间矢量法向量计算平均坡度，此处不再展开。

**坡度公式的推导**：局部切平面 \(z=\varphi_x x+\varphi_y y+c\) 的法矢量为 \(\mathbf n=(-\varphi_x,-\varphi_y,1)\)，竖直向上单位矢量为 \(\mathbf k=(0,0,1)\)。坡度角 \(S\) 即法矢量与竖直方向的夹角：

\[
\cos S=\frac{\mathbf n\cdot\mathbf k}{\|\mathbf n\|\,\|\mathbf k\|}
=\frac{1}{\sqrt{1+\varphi_x^2+\varphi_y^2}}
\quad\Longrightarrow\quad
\tan S=\sqrt{\varphi_x^2+\varphi_y^2}, \tag{8-2}
\]

故 \(S_{\text{rad}} = \arctan\left(\sqrt{\varphi_x^2+\varphi_y^2}\right)\)。工程中可转为角度 \(S_{\text{deg}} = S_{\text{rad}} \times 180/\pi\)，或百分比坡度 \(S_{\text{pct}} = \tan S \times 100\%=\sqrt{\varphi_x^2 + \varphi_y^2}\times100\%\)。

**坡向**：坡向表示坡面朝向，通常分为东、南、西、北、东北、西北、东南、西南 8 类，再加平地共 9 类。计算时不能用 `atan(y/x)`，因为它无法区分第一、三象限，且 \(x=0\) 时会除零；应使用 `atan2`，它根据两个参数的符号返回 \((-\pi,\pi]\) 范围内的角度。

**坐标方位转换的推导**：设 \(\alpha=\operatorname{atan2}(\varphi_y,\varphi_x)\) 为梯度（**上坡方向**）从正东逆时针量取的角度；从正北顺时针量取时，方位角等于 \(90^\circ-\alpha\)（取模 \(360^\circ\)）：

\[
A_{\text{up}} = \left(90^\circ - \frac{180^\circ}{\pi}\operatorname{atan2}(\varphi_y, \varphi_x)\right) \bmod 360^\circ
\]

该式给出的是**上坡（梯度）方向**。而 ArcGIS 等 GIS 软件所称的**坡向（Aspect）**是坡面**下坡朝向**，与梯度方向相差 \(180^\circ\)；利用恒等式 \(\operatorname{atan2}(-y,-x)=\bigl(\operatorname{atan2}(y,x)\pm180^\circ\bigr)\bmod360^\circ\) 可合并写为：

\[
A_{\text{down}} = (A_{\text{up}} + 180^\circ) \bmod 360^\circ
= \left(\frac{180^\circ}{\pi}\operatorname{atan2}(-\varphi_x, -\varphi_y)\right) \bmod 360^\circ
\]

例如：\(\varphi_x=1,\varphi_y=0\)（向东上坡），\(A_{\text{up}}=90^\circ\)（东），\(A_{\text{down}}=270^\circ\)（西，坡面向西倾斜）；\(\varphi_x=0,\varphi_y=1\)（向北上坡），\(A_{\text{up}}=0^\circ\)（北），\(A_{\text{down}}=180^\circ\)（南）。阅读教材或代码时务必先确认所采用的是“上坡梯度方向”还是“下坡坡面朝向”。

**算法步骤**：
1. 遍历 DEM 内部像元（忽略边缘一行一列）。
2. 提取 \(3 \times 3\) 窗口的 9 个高程值。
3. 按 Horn 公式计算 \(\varphi_x\)、\(\varphi_y\)。
4. 计算坡度与坡向；若 \(\varphi_x = \varphi_y = 0\)，标记为平地，坡向无定义。

**程序 8-1 Horn 算法计算坡度与坡向**
```python
import numpy as np
import math

def calculate_slope_aspect(dem, cell_size):
    rows, cols = dem.shape
    slope_deg = np.zeros((rows, cols))
    aspect_deg = np.full((rows, cols), -1.0)

    wx = np.array([[-1, 0, 1], [-2, 0, 2], [-1, 0, 1]])
    wy = np.array([[1, 2, 1], [0, 0, 0], [-1, -2, -1]])  # 北向为正

    for i in range(1, rows - 1):
        for j in range(1, cols - 1):
            window = dem[i-1:i+2, j-1:j+2]
            dz_dx = np.sum(window * wx) / (8.0 * cell_size)
            dz_dy = np.sum(window * wy) / (8.0 * cell_size)

            slope_rad = math.atan(math.sqrt(dz_dx**2 + dz_dy**2))
            slope_deg[i, j] = math.degrees(slope_rad)

            if dz_dx == 0 and dz_dy == 0:
                aspect_deg[i, j] = -1
            else:
                # 下坡坡面朝向（从北顺时针）；若需上坡梯度方向用 atan2(dz_dx, dz_dy)
                aspect_rad = math.atan2(-dz_dx, -dz_dy)
                aspect_deg[i, j] = (math.degrees(aspect_rad) + 360) % 360
    return slope_deg, aspect_deg
```

代码中的 `wx`、`wy` 与正文“东向/北向为正”的 Horn 公式一致；`atan2(-dz_dx, -dz_dy)` 给出从正北顺时针计量的下坡坡面朝向，而 `atan2(dz_dx, dz_dy)` 给出上坡梯度方向。程序 8-1 直接以卷积核 `wx`、`wy` 与窗口逐点相乘求和实现式 (8-1)，未调用任何滤波函数，因此核内权重与分母中的 8 必须与正文严格对应；若改用 `scipy.ndimage.sobel` 等现成算子，须先核对其是否已含归一化系数与正负号约定。

![图 8-2 坡度与坡向的几何定义](images/ch08_s009_image4_png.png)

![图 8-3 坡向 9 类分级与阴坡、阳坡](images/ch08_s011_image8_png.png)

## 8.3 曲面面积算法

平面投影面积只是像元面积 \(\Delta x \times \Delta y\) 的累加，而真实地表起伏使曲面面积大于投影面积。曲面面积在土壤流失估算、植被覆盖量计算中具有意义。

**法矢量法（方法一）**：将每个格网单元四条边的中点构造两个空间矢量 \(\mathbf u=(\Delta x,0,\Delta x\,\varphi_x)\)、\(\mathbf v=(0,\Delta y,\Delta y\,\varphi_y)\)，二者叉积

\[
\mathbf u\times\mathbf v=(-\Delta x\Delta y\,\varphi_x,\,-\Delta x\Delta y\,\varphi_y,\,\Delta x\Delta y),
\qquad \|\mathbf u\times\mathbf v\|=\Delta x\Delta y\sqrt{1+\varphi_x^2+\varphi_y^2}.
\]

由式 (8-2) 得 \(\sqrt{1+\varphi_x^2+\varphi_y^2}=1/\cos S\)，故单元曲面面积

\[
S_{\text{surf}}=\Delta x\Delta y\sqrt{1+\varphi_x^2+\varphi_y^2}=\frac{\Delta x\Delta y}{\cos S_{\text{rad}}} \tag{8-3}
\]

即曲面面积等于水平投影面积除以坡度余弦；坡度越陡，同面积投影对应的实际地表面积越大。

**海伦公式法（方法二）**：将每个格网单元沿对角线分为两个三角形。三角形三边长由三维空间中的勾股定理计算，含高差项。设三边为 \(D_1, D_2, D_3\)，半周长 \(P = (D_1+D_2+D_3)/2\)，则：

\[
S_{\triangle} = \sqrt{P(P-D_1)(P-D_2)(P-D_3)}
\]

像元曲面面积为两个三角形面积之和 \(S = S_{\triangle 1} + S_{\triangle 2}\)。**海伦公式的来由**：设三角形三边向量为 \(\mathbf p,\mathbf q\)，第三边 \(\mathbf r=\mathbf q-\mathbf p\)，则面积 \(S_\triangle=\frac12\|\mathbf p\times\mathbf q\|\)。由 \(\|\mathbf p\times\mathbf q\|^2=\|\mathbf p\|^2\|\mathbf q\|^2-(\mathbf p\cdot\mathbf q)^2\) 与余弦定理 \(\cos\theta=\frac{D_1^2+D_2^2-D_3^2}{2D_1D_2}\) 消去夹角，再作代数因式分解即得

\[
S_\triangle=\tfrac12 D_1D_2\sin\theta
=\sqrt{P(P-D_1)(P-D_2)(P-D_3)},\qquad P=\tfrac12(D_1+D_2+D_3). \tag{8-4}
\]

式 (8-4) 与法矢量法在平面逼近意义下一致，但无需先求坡度。

**程序 8-2 海伦公式计算像元曲面面积**（四角按 \(z_0\) 左下、\(z_1\) 右下、\(z_2\) 右上、\(z_3\) 左上排列）：
```python
import math

def surface_area_heron(z0, z1, z2, z3, cell_size):
    d1 = math.sqrt(cell_size**2 + cell_size**2 + (z2 - z0)**2)  # 对角线 z0-z2
    d2 = math.sqrt(cell_size**2 + (z1 - z0)**2)                  # 边 z0-z1
    d3 = math.sqrt(cell_size**2 + (z2 - z1)**2)                  # 边 z1-z2

    p1 = (d1 + d2 + d3) / 2.0
    area1 = math.sqrt(p1 * (p1 - d1) * (p1 - d2) * (p1 - d3))

    d4 = math.sqrt(cell_size**2 + (z3 - z0)**2)                  # 边 z0-z3
    d5 = math.sqrt(cell_size**2 + (z2 - z3)**2)                  # 边 z3-z2

    p2 = (d1 + d4 + d5) / 2.0
    area2 = math.sqrt(p2 * (p2 - d1) * (p2 - d4) * (p2 - d5))

    return area1 + area2
```

三角形 2 由 \(z_0\)、\(z_2\)、\(z_3\) 构成，三边为 \(d_1\)、\(d_4\)、\(d_5\)，半周长为 \(p_2\)，四个因子均应以 \(p_2\) 为基准，不可误写为 \(p_1\)。配套电子资源对应章节另提供法矢量法与海伦公式法两种曲面面积实现，正文程序 8-2 给出其中一种。

## 8.4 地表粗糙度算法

粗糙度反映地表的起伏与侵蚀程度。曲面面积与投影面积之比是一种定义，但计算量大且受坡度单一因素影响。工程上常采用**对角中点法**：

\[
R_{i,j} = \frac{1}{2}\left|z_{i+1,j+1} + z_{i,j} - z_{i,j+1} - z_{i+1,j}\right|
\]

**代数推导**：两条对角线中点的高程分别为 \(m_1=\frac12(z_{i,j}+z_{i+1,j+1})\) 与 \(m_2=\frac12(z_{i,j+1}+z_{i+1,j})\)，故

\[
R_{i,j}=|m_1-m_2|=\frac{1}{2}\left|z_{i+1,j+1} + z_{i,j} - z_{i,j+1} - z_{i+1,j}\right|. \tag{8-5}
\]

进一步，若把四角高程写成双线性形式 \(z=a+bx+cy+dxy\)（角点取 \(x,y\in\{-1,1\}\)），两条对角线中点高程分别为 \(a+d\) 与 \(a-d\)，于是 \(R=|d|\)：粗糙度恰等于双线性曲面中刻画“扭曲/鞍形”的交叉项系数绝对值。若四角共面（\(d=0\)），两条对角线中点高程相等，差值为 0，地表平滑；差值越大，粗糙度越高。配套电子资源对应章节另给出该对角中点法的参考实现。

![图 8-4 地表粗糙度与对角中点法](images/ch08_s036_image47_png.png)

## 8.5 高程分析和高程变异算法

高程分析描述局部地形的高低起伏特征，包括平均高程、相对高程与高程变异。

**指标定义**（以像元四角点为例，\(n=4\)；若以 \(3 \times 3\) 窗口计，则 \(n=9\)，公式中的 4 相应替换）：

1. **平均高程**：
\[
\bar{Z} = \frac{1}{n}\sum_{k=1}^{n} Z_k
\]

2. **相对高程**：窗口内各点高程与全区最低点之差的平均值：
\[
D_s = \frac{1}{n}\sum_{k=1}^{n}(Z_k - Z_{\min})
\]
该值越大，表明该处距区域最低点越高。

3. **高程变异**：窗口内高程标准差与平均高程之比：
\[
V = \frac{\sqrt{\frac{1}{n}\sum_{k=1}^{n}(Z_k - \bar{Z})^2}}{\bar{Z}}
\]
该值越大，局部地形越破碎。当 \(\bar{Z}\) 接近 0 或为负时，该比值失去物理意义，实现中应作保护。

**程序 8-3 窗口高程分析**
```python
import numpy as np

def elevation_analysis(dem, window_size=3):
    rows, cols = dem.shape
    mean_elev = np.zeros((rows, cols))
    relative_elev = np.zeros((rows, cols))
    elevation_variation = np.zeros((rows, cols))
    min_z = np.min(dem)
    pad = window_size // 2

    for i in range(pad, rows - pad):
        for j in range(pad, cols - pad):
            window = dem[i-pad:i+pad+1, j-pad:j+pad+1]
            mean_z = np.mean(window)
            mean_elev[i, j] = mean_z
            relative_elev[i, j] = np.mean(window - min_z)
            if mean_z > 1e-6:
                elevation_variation[i, j] = np.std(window) / mean_z
    return mean_elev, relative_elev, elevation_variation
```

高程变异 \(V=\sigma/\bar Z\) 即统计学中的**变异系数（Coefficient of Variation）**，以均值归一化后无量纲，便于比较不同海拔区域的局部破碎程度。判断条件采用小阈值而非 `!= 0`，避免平均高程为极小正数时比值异常放大。

## 8.6 谷脊特征分析算法

沟谷与山脊是地表形态的骨架。沟谷为地势相对低洼的点集，山脊为地势相对凸起的点集。提取这些特征线对水文模拟、水土保持与交通选线具有意义。

### 8.6.1 基于 3×3 窗口的概略判定

取中心像元与四个方向（水平、垂直、两条对角）的两端点比较：

- 中心点同时大于四个方向的两端点，判为脊点；
- 中心点同时小于四个方向的两端点，判为谷点；
- 其余判为其他（鞍点、坡面或平地）。

这一规则较严格，只能提取最典型的脊谷点。实际地形中，平缓谷底可能形成断断续续的点，难以连成线，需借助拟合曲面法或水文方法。

**程序 8-4 基于 3×3 窗口的谷脊概略判定**
```python
import numpy as np

def valley_ridge_analysis(dem):
    rows, cols = dem.shape
    features = np.zeros((rows, cols), dtype=int)  # 1 脊, -1 谷, 0 其他

    for i in range(1, rows - 1):
        for j in range(1, cols - 1):
            z = dem[i, j]
            n = dem[i-1:i+2, j-1:j+2]
            pairs = [
                (n[0, 1], n[2, 1]),
                (n[1, 0], n[1, 2]),
                (n[0, 0], n[2, 2]),
                (n[0, 2], n[2, 0]),
            ]
            if all(z > p1 and z > p2 for p1, p2 in pairs):
                features[i, j] = 1
            elif all(z < p1 and z < p2 for p1, p2 in pairs):
                features[i, j] = -1
    return features
```

采用三值编码（脊 1、谷 −1、其他 0），避免将绝大多数坡面误归为“鞍点”。

### 8.6.2 拟合曲面法

概略判定只能得到离散脊谷点。精确提取需对局部窗口拟合二次曲面：

\[
z = ax^2 + by^2 + cxy + dx + ey + f
\]

令一阶偏导为零：

\[
2ax + cy + d = 0, \quad 2by + cx + e = 0
\]

由二元函数极值的必要条件 \(\nabla z=\mathbf0\)，写成矩阵形式 \(\begin{bmatrix}2a&c\\c&2b\end{bmatrix}\begin{bmatrix}x^\*\\y^\*\end{bmatrix}=\begin{bmatrix}-d\\-e\end{bmatrix}\)，当行列式 \(4ab-c^2\ne0\) 时由克拉默法则唯一解出极值点坐标。

进一步，由 Hessian 矩阵

\[
H = \begin{bmatrix} 2a & c \\ c & 2b \end{bmatrix}
\]

的特征值 \(\lambda_{1,2}=(a+b)\pm\sqrt{(a-b)^2+c^2}\) 判定极值类型：两特征值同为正则为极小值（谷），同为负则为极大值（脊），异号则为鞍点。等价地可用主子式判别：\(\det H=4ab-c^2>0\) 且 \(a>0\) 为谷，\(\det H>0\) 且 \(a<0\) 为脊，\(\det H<0\) 为鞍点。仅看“各方向二阶导数是否大于 0”在 \(c\ne0\)（坐标轴非主轴方向）时并不充分，应以 Hessian 特征值或 \(4ab-c^2\) 为准。

**程序 8-5 3×3 窗口二次曲面拟合与 Hessian 谷脊判别**

```python
import numpy as np

def fit_quadratic_3x3(window):
    """window: 3×3 高程数组，中心为原点拟合 z = ax²+by²+cxy+dx+ey+f"""
    X, Z = [], []
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            x, y = dj, -di                     # 右为 +x，上为 +y
            X.append([x*x, y*y, x*y, x, y, 1.0])
            Z.append(window[di + 1, dj + 1])
    X, Z = np.array(X), np.array(Z)
    return np.linalg.lstsq(X, Z, rcond=None)[0]   # 最小二乘解 (a,b,c,d,e,f)

def classify_valley_ridge(window):
    a, b, c, d, e, f = fit_quadratic_3x3(window)
    det = 4 * a * b - c * c                   # det H
    if det > 1e-10 and a > 0:
        return '谷 (局部极小)', 2 * a, c
    if det > 1e-10 and a < 0:
        return '脊 (局部极大)', 2 * a, c
    return '鞍点或平坦', 2 * a, c

if __name__ == '__main__':
    w = np.array([[3, 2, 3], [2, 1, 2], [3, 2, 3]])   # 中心为谷底
    print(classify_valley_ridge(w)[0])
    print(classify_valley_ridge(-w)[0])
```

**逐步讲解**：

1. 以 3×3 窗口中心为局部坐标原点，为 9 个像元构造设计矩阵行 \([x^2,y^2,xy,x,y,1]\)；`np.linalg.lstsq` 解最小二乘问题，得到二次曲面系数 \((a,b,c,d,e,f)\)，与程序 7-A2 的移动拟合同源。
2. 按正文一阶必要条件解 \(\begin{bmatrix}2a&c\\c&2b\end{bmatrix}[x^*,y^*]^{\mathsf T}=[-d,-e]^{\mathsf T}\)，在 \(4ab-c^2\ne0\) 时得驻点；本例驻点即为中心 \((0,0)\)。
3. 计算 Hessian 矩阵 \(H=\begin{bmatrix}2a&c\\c&2b\end{bmatrix}\) 的行列式 \(\det H=4ab-c^2\)：\(\det H>0\) 且 \(a>0\) 为谷（极小）；\(\det H>0\) 且 \(a<0\) 为脊（极大）；\(\det H<0\) 为鞍点。
4. 也可直接看特征值 \(\lambda_{1,2}=(a+b)\pm\sqrt{(a-b)^2+c^2}\)：同正为谷、同负为脊、异号为鞍点。上例中中心低于四周判为"谷"，高程取反后判为"脊"，验证判别逻辑。

### 8.6.3 谷脊属性

- **谷（脊）长度**：谷（脊）线延伸长度的累加；
- **谷（脊）密度**：谷（脊）长度与地表单元面积之比；
- **沟谷深度**：地表单元中谷点与最近脊点之间的平均高差（脊点高于谷点，取正值）：

\[
VH = \frac{1}{n}\sum_{i=1}^{n}(Z_{ri} - Z_{vi})
\]

其中 \(Z_{ri}\) 为与谷点 \(v_i\) 最近的脊点高程，\(Z_{vi}\) 为谷点高程。

## 8.7 地形剖面线算法

地形剖面线是连接地表两点的直线，用于展示沿途地形起伏，是公路选线、通视分析的基础。

**方法与采样间距推导**：设起终点水平距离 \(D=\sqrt{(x_2-x_1)^2+(y_2-y_1)^2}\)，等间距采样 \(N\) 点，则采样步长 \(\Delta s=D/(N-1)\)，第 \(k\) 个采样点为

\[
(x_k,y_k)=\left(x_1+\frac{k\,\Delta s}{D}(x_2-x_1),\; y_1+\frac{k\,\Delta s}{D}(y_2-y_1)\right),\quad k=0,\dots,N-1. \tag{8-6}
\]

对每个采样点用第 7 章式 (7-2) 的双线性内插求高程。由 Taylor 展开，光滑地表上线性插值的截断误差为 \(O(\Delta s^2)\)，故采样密度需足够高以避免遗漏局部起伏；与 Bresenham 网格交点追踪法相比，该方法无需处理逐格交点。

![图 8-5 地形剖面线的采样与高程提取](images/ch08_s053_image68_png.png)

设起点 \((x_1, y_1)\)、终点 \((x_2, y_2)\)，在两点间生成 \(N\) 个等间距点，对每个点 \((x, y)\)：

1. 由坐标求浮点行列号 \(r = y\)、\(c = x\)（约定行对应 \(y\)、列对应 \(x\)、原点在左上）；
2. 取整得到所在单元左上角 \((r_0, c_0)\)，并计算小数偏移 \(\Delta y = r - r_0\)、\(\Delta x = c - c_0\)；
3. 用四角高程作双线性插值。

**程序 8-6 等间距采样与双线性插值提取剖面**
```python
import numpy as np
import math

def extract_profile(dem, start_xy, end_xy, num_samples=100):
    x1, y1 = start_xy
    x2, y2 = end_xy
    xs = np.linspace(x1, x2, num_samples)
    ys = np.linspace(y1, y2, num_samples)

    profile = []
    for x, y in zip(xs, ys):
        r = math.floor(y)
        c = math.floor(x)
        r = max(0, min(r, dem.shape[0] - 2))
        c = max(0, min(c, dem.shape[1] - 2))

        dy = y - r
        dx = x - c
        z = (dem[r, c]     * (1 - dx) * (1 - dy) +
             dem[r, c + 1] * dx       * (1 - dy) +
             dem[r + 1, c] * (1 - dx) * dy       +
             dem[r + 1, c + 1] * dx   * dy)
        profile.append(z)
    return profile
```

取整用 `math.floor` 而非 `int`：`int` 对负数是向零取整，会与 `floor` 产生不一致，而双线性插值要求左上角为向下取整的行列号。

## 8.8 DEM 通视分析算法

通视分析（Line of Sight）判断两点之间是否可见，常用于雷达站选址、瞭望塔布设与景观分析。

**算法步骤**：
1. 在观察点 \(A\) 与目标点 \(B\) 之间提取地形剖面（可复用 8.7 的剖面提取函数）。
2. 设 \(A\)、\(B\) 高程为 \(Z_A\)、\(Z_B\)，两点水平距离为 \(D\)。
3. 对剖面上每个中间采样点 \(i\)，设其距 \(A\) 的水平距离为 \(d_i\)。视线在 \((A,Z_A)\) 与 \((B,Z_B)\) 之间沿水平距离线性变化，由两点式直线方程得

\[
H_i = Z_A + \frac{Z_B - Z_A}{D} d_i. \tag{8-7}
\]

4. 若存在任一中间点满足 \(Z_i > H_i\)，则视线被遮挡，不可通视；否则可通视。

**程序 8-7 通视判定**
```python
def is_visible(profile, d_list, Z_A, Z_B, D):
    for Z_i, d_i in zip(profile[1:-1], d_list[1:-1]):
        H_i = Z_A + (Z_B - Z_A) / D * d_i
        if Z_i > H_i:
            return False
    return True
```

剖面两端点本身不参与遮挡判断，故取 `[1:-1]`。**地球曲率与折光改正的推导**：设地球半径 \(R\)，水平距离 \(d\) 处地表相对切平面的下沉量 \(h_{\text{curv}}\) 由直角三角形勾股定理 \((R+h_{\text{curv}})^2=R^2+d^2\) 得

\[
h_{\text{curv}}=\sqrt{R^2+d^2}-R=\frac{d^2}{\sqrt{R^2+d^2}+R}\approx\frac{d^2}{2R}\quad(d\ll R). \tag{8-8}
\]

大气折射使视线向下弯曲，等效于把地球半径放大为 \(R/(1-k)\)（\(k\approx0.13\) 为折光系数），故净改正量为

\[
h_{\text{corr}}=h_{\text{curv}}-h_{\text{refr}}\approx\frac{(1-k)d^2}{2R}. \tag{8-9}
\]

长距离通视时应把式 (8-9) 加到视线高度上，或等效地把各点高程减去 \(h_{\text{corr}}\)。本章模型为平地假设下的简化，配套电子资源对应章节另给出含地球曲率与大气折射修正的可见性分析扩展实现。

![图 8-6 DEM 通视分析：视线与地形剖面](images/ch08_s067_image82_png.png)

## 8.9 淹没分析算法

淹没分析模拟水位上升淹没地表的过程，用于洪水风险图编制、水库蓄水预测与海平面上升评估。按对水文过程的抽象程度，可分为两类基本方法。

**1. 简单阈值法**：遍历 DEM，若像元高程 \(Z <\) 水位 \(W\)，标记为淹没。该方法不考虑连通性，会把内陆盆地误判为受淹区域。

**2. 连通性淹没算法**：以河流、海洋等为种子点，用 BFS 向邻域扩散。仅当邻域高程低于水位且未被标记时才扩展。该方法符合水流连通的物理过程。

**算法步骤**：
1. 将高程低于水位的种子点入队并标记为淹没。
2. 从队列取出像元，检查其邻域。
3. 若邻域像元未标记、高程低于水位且在边界内，则标记并入队。
4. 队列为空时结束，返回淹没区域。

**程序 8-8 连通性淹没分析（BFS）**
```python
import numpy as np
from collections import deque

def flood_inundation(dem, water_level, seed_points):
    rows, cols = dem.shape
    inundated = np.zeros((rows, cols), dtype=bool)
    queue = deque()

    for r, c in seed_points:
        if dem[r, c] < water_level:
            inundated[r, c] = True
            queue.append((r, c))

    directions = [(0, 1), (1, 0), (0, -1), (-1, 0)]

    while queue:
        r, c = queue.popleft()
        for dr, dc in directions:
            nr, nc = r + dr, c + dc
            if (0 <= nr < rows and 0 <= nc < cols and
                    not inundated[nr, nc] and dem[nr, nc] < water_level):
                inundated[nr, nc] = True
                queue.append((nr, nc))
    return inundated
```

**算法正确性与复杂度**：BFS 从种子出发，仅沿着高程 \(<W\) 的四邻域边扩展，最终标记的像元集合恰为 DEM 中满足 \(Z<W\) 且与某个种子处于同一**四连通分量**的像元集合。每个像元至多入队、出队一次，每条邻接边至多检查两次，故时间复杂度为 \(O(mn)\)、空间复杂度为 \(O(mn)\)。这正避免了简单阈值法把与水体不连通的内陆洼地误判为淹没区。

种子点若高程不低于水位，不会被标记，这在物理上是合理的（种子本身未被淹）。因此**种子点需选在确实与水体连通的低洼处或边界水体上**，否则淹没区域将为空或仅覆盖孤立洼地。邻域可采用四邻域或八邻域，四邻域更保守，八邻域扩散更快，选用取决于对连通性的定义。程序 8-8 实现了连通性淹没，配套电子资源对应章节另提供简单阈值法作对照。

**模型局限性**：上述淹没算法未考虑地表渗透、蒸发与河道水力传播等水文过程；静态 DEM 无法反映地面沉降等动态变化；通常也不考虑建筑物等障碍物的阻挡，实际应用中需结合高精度 DEM 与水利模型使用。

![图 8-7 DEM 淹没分析效果](images/ch08_s071_image85_png.png)

![图 8-8 淹没分析的局限性](images/ch08_s077_image90_png.png)

## 8.10 流向分析算法

流向分析确定每个像元水流离开的方向，是汇流累积量计算、流域划分与土壤侵蚀评估的基础。

### 8.10.1 D8 算法（单流向）

**算法步骤**：
1. 对每个内部像元，计算其与 8 个邻域的高差。
2. 计算各方向坡度 \(S = \Delta Z / d\)，其中上下左右 \(d=1\)，对角线 \(d=\sqrt{2}\)。
3. 取坡度最大的方向（须 \(S > 0\)）作为流向。
4. 以 2 的幂次编码方向：1、2、4、8、16、32、64、128。

**表 8-1 D8 流向的 2 的幂次编码（ArcGIS 约定）**

| 东 | 东北 | 北 | 西北 | 西 | 西南 | 南 | 东南 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 |

**编码的意义**：采用 2 的幂次编码便于位运算：如 `flow_dir & 16` 可判断是否含向西成分；多流向场景下，若向北与东北各分配 50%，可编码为 \(4+2=6\)（而 \(64+128=192\) 表示南与东南的合成方向）。这种编码还便于与多流向算法的流量分配权重结合及伪彩色可视化。

![图 8-9 D8 流向的 8 方向编码（1–128 二进制权值）](images/ch08_s091_image93_png.png)

**程序 8-9 D8 单流向算法**
```python
import numpy as np
import math

def d8_flow_direction(dem):
    rows, cols = dem.shape
    flow_dir = np.zeros((rows, cols), dtype=np.uint8)

    dirs = [(0, 1, 1), (-1, 1, 2), (-1, 0, 4), (-1, -1, 8),
            (0, -1, 16), (1, -1, 32), (1, 0, 64), (1, 1, 128)]

    for i in range(1, rows - 1):
        for j in range(1, cols - 1):
            max_slope = 0
            best_dir = 0
            for di, dj, code in dirs:
                dz = dem[i, j] - dem[i + di, j + dj]
                dist = math.sqrt(2) if di != 0 and dj != 0 else 1.0
                slope = dz / dist
                if slope > max_slope:
                    max_slope = slope
                    best_dir = code
            flow_dir[i, j] = best_dir
    return flow_dir
```

8 方向编码最大为 128，`uint8` 可容纳；若扩展为更多方向，需改用更大整数类型。

### 8.10.2 D∞ 与 MFD 算法

- **D∞（Tarboton, 1997）**：将中心像元与相邻两个 8 邻域像元构成的 8 个三角形面分别视为局部倾斜平面。设三角形三个顶点高程为 \(z_0,z_1,z_2\)，在该平面上高程为线性函数 \(z(x,y)=a x+b y+c\)，梯度 \((a,b)\) 由三点唯一确定，最陡下降方向为 \(-(\nabla z)\) 在水平面的投影。若该投影落在两邻边方向夹角内，则按夹角比例 \(w_1=1-\theta/\beta,\ w_2=\theta/\beta\)（\(\beta\) 为两方向夹角、\(\theta\) 为投影方向与其中一边的夹角）把流量分配给这两个相邻方向。因此 D∞ 的方向可落在两格点方向之间，不再是离散的 8 个方向之一。部分教材采用“按三角形两边坡度比例分配”的简化实现，属于教学简化，严格实现应以 Tarboton 原文为准。
- **MFD（Freeman, 1991）**：计算所有下坡方向，按坡度幂次权重分配：

\[
f_i = \frac{S_i^{x}}{\sum_{j\in\text{下坡}} S_j^{x}},\qquad \sum_i f_i=1, \tag{8-10}
\]

其中 \(S_i=\Delta Z_i/d_i>0\) 为第 \(i\) 方向坡度，\(x\) 为集中指数（通常取 1–10）。**极限性质推导**：设最大坡度方向为 \(S_{\max}\)，任一下坡方向 \(S_j\le S_{\max}\)，则权重比

\[
\frac{f_j}{f_{\max}}=\left(\frac{S_j}{S_{\max}}\right)^{x}\xrightarrow[x\to\infty]{}0\quad(S_j<S_{\max}),
\]

故 \(f_{\max}\to1\)，即 \(x\) 充分大时 MFD 退化为 D8 单流向；\(x=1\) 时按坡度线性分配、水流最分散；\(x=4\) 为常用值；\(x>5\) 时逐渐向 D8 逼近。\(x\) 的选取需结合地形特征、物理过程与 DEM 分辨率，并通过数值实验验证。适用于平原或需要反映水流分散特性的场景。

程序 8-9 至程序 8-11 实现了 D8 流向、D∞ 与 MFD 流量分配、汇流累积与流域划分；配套电子资源对应章节另给出谷脊特征分析的多种实现。

**程序 8-10 D∞ 最陡下降方向与 MFD 坡度幂权重分配**

```python
import math

# 八邻域方向（顺时针，从正北开始）及其单位向量、水平距离倍数
DIRS = [(-1, 0), (-1, 1), (0, 1), (1, 1),
        (1, 0), (1, -1), (0, -1), (-1, -1)]
DIST = [1.0, math.sqrt(2), 1.0, math.sqrt(2),
        1.0, math.sqrt(2), 1.0, math.sqrt(2)]

def dinfinity(dem, i, j, cell, eps=1e-12):
    """Tarboton D∞：在 8 个相邻三角形平面上求最陡下降坡度与方向角"""
    rows, cols = dem.shape
    z0 = float(dem[i, j])
    best = (0.0, 0.0)                       # (坡度, 方位角 rad，从正北顺时针)
    for k in range(8):
        k2 = (k + 1) % 8
        di1, dj1 = DIRS[k]; di2, dj2 = DIRS[k2]
        ni1, nj1 = i + di1, j + dj1
        ni2, nj2 = i + di2, j + dj2
        if not (0 <= ni1 < rows and 0 <= nj1 < cols and
                0 <= ni2 < rows and 0 <= nj2 < cols):
            continue
        # 两条邻边方向的单位向量与沿该方向的高差率
        u1 = (dj1 / DIST[k], -di1 / DIST[k])
        u2 = (dj2 / DIST[k2], -di2 / DIST[k2])
        s1 = (float(dem[ni1, nj1]) - z0) / (cell * DIST[k])
        s2 = (float(dem[ni2, nj2]) - z0) / (cell * DIST[k2])
        det = u1[0] * u2[1] - u1[1] * u2[0]
        if abs(det) < eps:
            continue
        gx = (s1 * u2[1] - s2 * u1[1]) / det   # 平面梯度 (∂z/∂x, ∂z/∂y)
        gy = (u1[0] * s2 - u2[0] * s1) / det
        sx, sy = -gx, -gy                      # 最陡下降方向 = -∇z
        a = (sx * u2[1] - sy * u2[0]) / det    # 落在 u1,u2 扇区内的组合系数
        b = (u1[0] * sy - u1[1] * sx) / det
        if a >= -eps and b >= -eps:            # 下降方向确实位于该三角形扇区
            slope = math.hypot(gx, gy)
            if slope > best[0]:
                angle = math.atan2(sx, sy) % (2 * math.pi)  # 从北顺时针
                best = (slope, angle)
    return best

def mfd_weights(dem, i, j, cell, x=4.0):
    """Freeman MFD：按坡度 x 次幂分配各下坡方向的流量比例"""
    rows, cols = dem.shape
    z0 = float(dem[i, j])
    slopes = []
    for k, (di, dj) in enumerate(DIRS):
        ni, nj = i + di, j + dj
        if 0 <= ni < rows and 0 <= nj < cols:
            s = (z0 - float(dem[ni, nj])) / (cell * DIST[k])
            if s > 0:
                slopes.append(s)
    total = sum(s ** x for s in slopes)
    return [s ** x / total for s in slopes] if total > 0 else []

if __name__ == '__main__':
    import numpy as np
    dem = np.array([[10, 9, 8], [11, 10, 7], [12, 11, 6]], dtype=float)
    slope, angle = dinfinity(dem, 1, 1, 30.0)
    print('D∞ 坡度 %.4f，方位角 %.1f°' % (slope, math.degrees(angle)))
    print('MFD 权重（x=4）:', [round(w, 3) for w in mfd_weights(dem, 1, 1, 30.0)])
```

**逐步讲解**：

1. **D∞ 分面**：中心像元与相邻两个方向 \(k,k+1\) 的像元构成 8 个三角形平面。在第 \(k\) 个平面上，沿两个单位方向 \(u_1,u_2\) 的高差率分别为 \(s_1=(z_1-z_0)/(d_1\Delta)\) 与 \(s_2=(z_2-z_0)/(d_2\Delta)\)，梯度 \((g_x,g_y)\) 满足 \(g\cdot u_1=s_1,\ g\cdot u_2=s_2\)，解此 \(2\times2\) 线性方程组即得式中的 `gx, gy`。
2. **扇区检验**：最陡下降方向为 \(-\nabla z\)，但只有当它落在该三角形对应的两个邻边方向张成的扇区内（可写为 \(a u_1+b u_2\) 且 \(a,b\ge0\)）时，该平面才是有效的局部分面；在 8 个有效分面中取坡度最大者作为 D∞ 流向与坡度，流向角可以是任意实数值而非仅 8 个离散方向。
3. **MFD 分配**：对所有 \(S_i>0\) 的下坡邻域，按式 (8-10) 计算 \(f_i=S_i^x/\sum_j S_j^x\)，保证 \(\sum_i f_i=1\)；`x=4` 为常用集中指数。
4. **极限性质验证**：当 \(x\to\infty\) 时权重比 \((S_j/S_{\max})^x\to0\)，MFD 退化为 D8；当 \(x=1\) 时按坡度线性分配、水流最分散。程序可直接改变 `x` 观察权重向最大坡度方向集中的过程。

**案例 8-1 一条标准的流域提取流水线**

ArcGIS 的 Hydrology 工具集与开源 TauDEM、WhiteboxTools 给出的是同一条流水线，且顺序不可颠倒：

1. **填洼**（Fill）：消除闭合洼地，否则水流会“困死”其中；
2. **流向**（Flow Direction）：按 D8 或 D∞ 生成方向栅格；
3. **汇流累积**（Flow Accumulation）：按拓扑序累加上游像元数；
4. **河网提取**：对累积量阈值化；
5. **流域划分**（Watershed）：以出口或河网结点为种子反推汇水区。

工程上最容易出错的是第 1、2 步的衔接：填洼策略（是否允许轻微下切、是否保留大洼地）会改变流向，进而改变整个河网形态；不同软件的 D8 编码约定也不同（如 ESRI 的 1/2/4/8/16/32/64/128），跨软件交换数据时必须核对。

## 8.11 汇流累积量、河网提取与流域划分

8.10 节确定了每个像元的水流去向，但仍未回答水文分析中最核心的三个问题：某处汇聚了多少上游来水？哪些像元构成河网？一个观测站（出口）控制多大的汇水范围？本节把 D8 流向图转化为可计算的汇流累积量，并进一步提取河网与流域。

### 8.11.1 填洼与汇流累积量的拓扑递推

**填洼的必要性**：若 DEM 中存在闭合洼地，洼地内部像元的水流会陷入局部最低点，无法到达研究区边界，下游的汇流累积量便无法计算。常用 **Priority-Flood（优先泛洪）** 算法填洼：从全部边界像元出发，按当前高程由低到高优先队列扩散；当邻居高程低于队首高程 \(z\) 时，将其抬升至 \(z\)。该过程只做必要的少量抬升，且保证每个像元都存在通向边界的非上坡路径，时间复杂度为 \(O(mn\log(mn))\)。

**汇流累积量的定义与递推**：记 \(\mathrm{DS}(i,j)\) 为像元 \((i,j)\) 在 D8 流向下的下游像元，汇流累积量 \(A(i,j)\) 表示包括自身在内、最终流经该像元的上游像元总数：

\[
A(i,j)=1+\sum_{(p,q):\ \mathrm{DS}(p,q)=(i,j)}A(p,q). \tag{8-11}
\]

**递推顺序的推导**：填洼后的流向图中，每个像元出度不超过 1 且不存在有向环，因此它是一个（或多棵）以边界出口为根的**反向树**，其拓扑序恰为高程由高到低的次序。按高程降序扫描每个像元，式 (8-11) 中的每一项 \(A(p,q)\) 都已在之前算好，于是只需把 \(A(i,j)\) 累加到其下游像元，一次遍历即可求出全图累积量。若进一步用基数排序或优先队列泛洪的逆序代替比较排序，可降至 \(O(mn)\)。

**水量守恒性质**：若所有像元最终都流出研究区边界（或汇入指定出口），则各出口的累积量之和等于全图像元总数：

\[
\sum_{o\in\text{出口}} A(o)=mn, \tag{8-12}
\]

它可作为程序实现的正确性校验。将 \(A(i,j)\) 乘以像元面积 \(\Delta x\Delta y\) 即得实际汇水面积。

### 8.11.2 河网提取与流域划分

**河网提取**：给定汇流阈值 \(\tau\)，把 \(A(i,j)\ge\tau\) 的像元标记为河道，即得到流式河网。\(\tau\) 越小，提取的支流越密；\(\tau\) 越大，仅保留主干河道。这一尺度依赖性说明河网并非 DEM 的绝对属性，而是与阈值及 DEM 分辨率共同相关。进一步可依 Strahler 分级给河道赋值：无上游支流的河源为 1 级，两条同级别河道汇合升 1 级，不同级别汇合取较大级别。

**流域划分**：对出口像元 \(o\)，沿**反向流向**（所有直接汇入当前像元的邻域）做 BFS/DFS 漫水，收集全部可达上游像元，即得出口 \(o\) 的流域：

\[
W(o)=\bigl\{(i,j)\ \big|\ \exists k\ge0,\ \mathrm{DS}^{k}(i,j)=o\bigr\}. \tag{8-13}
\]

其中 \(\mathrm{DS}^k\) 表示连续应用 \(k\) 次下游映射。由于每个像元只有唯一的下游，各出口的流域互不相交，所有流域构成对研究区像元集合的一个划分；算法只需对每个像元访问一次，时间为 \(O(mn)\)。图 8-10 展示了汇流累积、河网阈值与流域反向漫水的关系。

![图 8-10 D8 汇流累积、河网阈值与流域反向漫水](images/ch08_flow_accumulation.png)

**程序 8-11 填洼、汇流累积、河网提取与流域划分**

```python
import heapq
import numpy as np

DIRS = [(0, 1, 1), (-1, 1, 2), (-1, 0, 4), (-1, -1, 8),
        (0, -1, 16), (1, -1, 32), (1, 0, 64), (1, 1, 128)]
OFFSET = {code: (di, dj) for di, dj, code in DIRS}

def priority_flood(dem):
    """优先泛洪填洼：返回只做必要抬升的填平 DEM。"""
    rows, cols = dem.shape
    filled = np.array(dem, dtype=float, copy=True)
    visited = np.zeros((rows, cols), dtype=bool)
    heap = []
    for i in range(rows):
        for j in (0, cols - 1):
            visited[i, j] = True
            heapq.heappush(heap, (filled[i, j], i, j))
    for j in range(cols):
        for i in (0, rows - 1):
            if not visited[i, j]:
                visited[i, j] = True
                heapq.heappush(heap, (filled[i, j], i, j))
    while heap:
        z, i, j = heapq.heappop(heap)
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ni, nj = i + di, j + dj
            if 0 <= ni < rows and 0 <= nj < cols and not visited[ni, nj]:
                visited[ni, nj] = True
                if filled[ni, nj] < z:
                    filled[ni, nj] = z
                heapq.heappush(heap, (filled[ni, nj], ni, nj))
    return filled

def d8_direction(filled):
    """在填平 DEM 上计算 D8 流向编码，边界像元或无下坡时记 0。"""
    rows, cols = filled.shape
    fd = np.zeros((rows, cols), dtype=np.uint8)
    for i in range(rows):
        for j in range(cols):
            best_slope, best_code = 0.0, 0
            for di, dj, code in DIRS:
                ni, nj = i + di, j + dj
                if 0 <= ni < rows and 0 <= nj < cols:
                    dist = np.sqrt(2) if di != 0 and dj != 0 else 1.0
                    slope = (filled[i, j] - filled[ni, nj]) / dist
                    if slope > best_slope:
                        best_slope, best_code = slope, code
            fd[i, j] = best_code
    return fd

def downstream(fd, i, j):
    code = int(fd[i, j])
    if code == 0:
        return None
    di, dj = OFFSET[code]
    return (i + di, j + dj)

def flow_accumulation(dem):
    """返回 (填平 DEM, D8 流向, 汇流累积量)。"""
    filled = priority_flood(dem)
    fd = d8_direction(filled)
    rows, cols = dem.shape
    acc = np.ones((rows, cols), dtype=float)
    # 高程降序即拓扑序：先处理高处，再累加到下游
    order = sorted(((float(filled[i, j]), i, j)
                    for i in range(rows) for j in range(cols)), reverse=True)
    for _, i, j in order:
        nxt = downstream(fd, i, j)
        if nxt is not None and 0 <= nxt[0] < rows and 0 <= nxt[1] < cols:
            acc[nxt] += acc[i, j]
    return filled, fd, acc

def delineate_watershed(fd, outlet):
    """从出口沿反向流向 BFS 漫水，返回该出口的流域布尔矩阵。"""
    rows, cols = fd.shape
    basin = np.zeros((rows, cols), dtype=bool)
    basin[outlet] = True
    stack = [outlet]
    while stack:
        i, j = stack.pop()
        for di, dj, _ in DIRS:
            ni, nj = i + di, j + dj
            if 0 <= ni < rows and 0 <= nj < cols and not basin[ni, nj]:
                if downstream(fd, ni, nj) == (i, j):
                    basin[ni, nj] = True
                    stack.append((ni, nj))
    return basin

if __name__ == '__main__':
    dem = np.array([
        [90, 88, 85, 84, 86, 89],
        [87, 82, 78, 76, 80, 85],
        [84, 76, 70, 68, 74, 82],
        [80, 72, 65, 62, 70, 78],
        [76, 66, 58, 55, 63, 74],
        [72, 60, 50, 45, 56, 70],
    ], dtype=float)
    filled, fd, acc = flow_accumulation(dem)
    rows, cols = fd.shape
    outlets = []
    for i in range(rows):
        for j in range(cols):
            nxt = downstream(fd, i, j)
            if nxt is None or not (0 <= nxt[0] < rows and 0 <= nxt[1] < cols):
                outlets.append((i, j))
    print('汇流累积量矩阵:\n', acc.astype(int))
    print('出口:', outlets, '出口累积量之和 (应为 %d):' % dem.size,
          int(sum(acc[o] for o in outlets)))
    outlet = max(outlets, key=lambda o: acc[o])
    basin = delineate_watershed(fd, outlet)
    print('最大汇流出口:', outlet, '流域像元数:', int(basin.sum()))
    print('阈值 tau=4 的河网像元数:', int((acc >= 4).sum()))
```

**逐步讲解**：

1. `priority_flood` 先把全部边界像元入堆，每次弹出当前最低高程 \(z\) 并扩散到未访问邻域；若邻域低于 \(z\) 则抬升到 \(z\)，从而以最小抬升量消除闭合洼地，保证后续流向图无环。
2. `d8_direction` 与程序 8-9 同源，但遍历范围扩展至边界像元，使出口位于边界时也有明确流向；无下坡或流向越界时编码 0。
3. `flow_accumulation` 以 `filled` 高程降序作为拓扑序：处理 \((i,j)\) 时，所有可能汇入它的上游像元高程更高，其 \(A\) 值已计算完毕，故按式 (8-11) 把 `acc[i,j]` 累加到下游即可。校验式 (8-12) 时应对**终端出口**（`downstream` 为空或越界、水流出研究区的像元）的 \(A\) 值求和，它应等于像元总数 \(mn\)；注意全图 `acc.sum()` 会沿路径重复计入中间像元，不能用作守恒检验。
4. `delineate_watershed` 沿 `downstream(fd, ni, nj) == (i, j)` 反向查找直接汇入者，用栈做式 (8-13) 的可达集漫水；每个像元至多入栈一次，复杂度 \(O(mn)\)。
5. **平坦区提示**：填洼可能产生等高区域，此时严格下坡不存在、流向编码为 0。生产级 DEM 水文工具（如 ArcGIS、WhiteboxTools、RichDEM）会额外执行“破平”（将平坦区按到出口的距离确定性导流）。本节例题 DEM 无平坦区，故程序给出精确守恒结果；将程序用到真实 DEM 时须先做破平处理。

## 常见误区与自检清单

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 用经纬度栅格直接算坡度 | 行列间距的单位是“度”，须换算为米或先投影 | 1.2.3、8.2 |
| 把坡向当成“上坡方向” | GIS 中的坡向通常指下坡朝向，与梯度方向相差 180° | 8.2.1 |
| 不填洼直接算汇流累积 | 洼地会截断水流，累积量出现异常高值或断流 | 8.11.1 |
| 认为分辨率越粗坡度越准 | 分辨率变粗会系统性削平坡度，不同 DEM 的坡度结果不可直接比较 | 8.2 |
| 认为 D8 一定优于 MFD | 平缓地区 D8 易产生平行线状水流，MFD 与 D∞ 更合理 | 8.10 |
| 通视分析只看两点连线 | 需沿视线采样判定遮挡，长距离时还应考虑地球曲率 | 8.8 |

## 本章小结

本章以规则格网 DEM 为数据基础，把 3×3 邻域差分推广为完整的地形分析体系。Horn 算法的权 1/2/1 来自加权最小二乘平面拟合（式 (8-1)），由高程梯度 \(\nabla z=(\varphi_x,\varphi_y)\) 经法矢量导出坡度 \(\tan S=\|\nabla z\|\)（式 (8-2)）与上下坡方位转换，并进一步得到曲面面积 \(S_{\text{surf}}=\Delta x\Delta y/\cos S\)（式 (8-3)）；海伦公式（式 (8-4)）与法矢量法等价，对角中点粗糙度（式 (8-5)）则等于双线性曲面交叉项 \(|d|\)。高程变异是变异系数 \(\sigma/\bar Z\)；谷脊的严格判别须依据二次曲面 Hessian 的特征值或 \(4ab-c^2\) 的符号。剖面以等间距采样式 (8-6) 配合双线性插值生成，通视由视线线性高度式 (8-7) 判定，长距离时须加入地球曲率与折光改正式 (8-9)。连通性淹没以 BFS 提取低于水位且与种子四连通的像元集（\(O(mn)\)），避免了简单阈值法的误判。流向分析中 D8 取最大坡度方向并以 2 的幂次编码，D∞ 在三角形面上求连续最陡下降方向，MFD 按坡度幂次分配流量（式 (8-10)），其集中指数 \(x\to\infty\) 的极限即 D8。在此基础上，本章进一步以优先泛洪填洼消除闭合洼地，把 D8 流向图视为无环反向树，按高程降序拓扑递推汇流累积量 \(A(i,j)\)（式 (8-11)），以出口累积量之和等于 \(mn\)（式 (8-12)）校验水量守恒；再按阈值 \(\tau\) 提取河网，并沿反向流向 BFS 漫水划分出口流域（式 (8-13)），形成从原始 DEM 到水文分析结果的完整闭环。

## 关键术语与缩略语

| 中文术语 | 英文 | 释义 |
| :--- | :--- | :--- |
| 坡度 | Slope | 地表倾斜角，\(\tan S=\|\nabla z\|\) |
| 坡向 | Aspect | 坡面下坡朝向（从北顺时针计量） |
| Horn 算法 | Horn's Method | 以权 1/2/1 的 3×3 差分估计高程梯度 |
| 法矢量 | Normal Vector | 切平面的垂直向量 \((-\varphi_x,-\varphi_y,1)\) |
| 海伦公式 | Heron's Formula | 由三边长求三角形面积 |
| 地表粗糙度 | Surface Roughness | 对角中点高差，反映局部扭曲程度 |
| 高程变异 | Elevation Variation | 局部标准差与平均高程之比（变异系数） |
| Hessian 矩阵 | Hessian Matrix | 二阶偏导数矩阵，用于判定极值类型 |
| 地形剖面 | Terrain Profile | 沿给定直线的高程变化曲线 |
| 通视分析 | Line-of-Sight Analysis | 判断两点间视线是否被地形遮挡 |
| 连通性淹没 | Connectivity Inundation | 从水体种子按低于水位条件 BFS 扩散 |
| D8 流向 | D8 Flow Direction | 取 8 邻域中最大坡度方向的单流向算法 |
| D∞ 流向 | D-infinity Flow Direction | 三角面内连续最陡下降与双方向分流 |
| 多流向 | Multiple Flow Direction (MFD) | 按坡度幂次向所有下坡方向分配流量 |
| 填洼 | Depression Filling | 填平 DEM 闭合洼地以保证流向连续 |
| 优先泛洪 | Priority-Flood | 按高程从边界优先扩散、以最小抬升量填洼的算法 |
| 汇流累积量 | Flow Accumulation | 最终流经某像元的上游像元总数 |
| 河网提取 | Stream Network Extraction | 按汇流累积阈值保留河道像元 |
| 流域划分 | Watershed Delineation | 沿反向流向漫水获取出口的全部上游汇水区 |
| Strahler 分级 | Strahler Stream Order | 依支流汇合规则对河网赋级的拓扑分级法 |

## 本章参考文献

[1] HORN B K. Hill shading and the reflectance map[J]. Proceedings of the IEEE, 1981, 69(1): 14-47.

[2] TARBOTON D G. A new method for the determination of flow directions and upslope areas in grid digital elevation models[J]. Water Resources Research, 1997, 33(2): 309-319.

[3] FREEMAN T G. Calculating catchment area with divergent flow based on a regular grid[J]. Computers & Geosciences, 1991, 17(3): 413-422.

[4] BARNES R, LEHMAN C, MULLA D. Priority-flood: an optimal depression-filling and watershed-labeling algorithm for digital elevation models[J]. Computers & Geosciences, 2014, 62: 117-127.

[5] BARNES R, LEHMAN C, MULLA D. An efficient assignment of drainage direction over flat surfaces in raster digital elevation models[J]. Computers & Geosciences, 2014, 62: 128-135.

[6] STRAHLER A N. Quantitative analysis of watershed geomorphology[J]. Transactions of the American Geophysical Union, 1957, 38(6): 913-920.

[7] 汤国安, 杨昕. ArcGIS 地理信息系统空间分析实验教程[M]. 2版. 北京: 科学出版社, 2012.

[8] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[9] O'CALLAGHAN J F, MARK D M. The extraction of drainage networks from digital elevation data[J]. Computer Vision, Graphics, and Image Processing, 1984, 28(3): 323-344.

[10] JENSEN S K, DOMINGUE J O. Extracting topographic structure from digital elevation data for geographic information system analysis[J]. Photogrammetric Engineering and Remote Sensing, 1988, 54(11): 1593-1600.

## 插图说明

图 8-1、图 8-10 为本书自绘；其余插图整理自课程材料，出版前需核实原始来源与版权授权，必要时重绘并标注图源。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【进阶】说明 Horn 算法采用 3×3 加权差分相比简单中心差分的优势，并解释平坦区坡向为何需要标记为无定义。
2. 【进阶】证明按高程降序拓扑递推汇流累积的正确性，并解释为何水量守恒须对终端出口的 \(A\) 求和，而不能对全图 \(acc\) 矩阵求和。
3. 【进阶】说明 Priority-Flood 填洼为何能保证流向图无环，以及若存在未处理的闭合洼地对汇流累积递推有何影响。
4. 【进阶】由附录 B.4 的式 (B-11) 出发，讨论：当 DEM 高程中误差 \(\sigma_z\) 固定为 5 m 时，把格网从 30 m 加密到 10 m，坡度中误差会如何变化？这与“分辨率越高越精确”的直觉为何相反？

### 诊断题（找错）

1. 【进阶】下面这段坡度、坡向计算在“东西向均匀倾斜”的合成地形上坡度完全正确，但同一地形上算出的坡向却与实地相差约 90°。请完成：(a) 指出错误所在的那一行，并写出 `np.gradient` 的返回顺序；(b) 用地形 \(z=0.1x\)（东高西低，下坡朝西，坡向应为 270°）说明错误版本算出多少度；(c) 解释为什么当 \(dx=dy\) 时坡度看不出异常，而坡向却暴露了问题；(d) 给出修正代码，并说明若 \(dx\ne dy\) 会额外造成什么错误。

```python
import numpy as np

def slope_aspect(z, dx, dy):
    """z 为二维高程数组（行对应 y、列对应 x），返回坡度（度）与坡向（度）"""
    dz_dx, dz_dy = np.gradient(z, dy, dx)
    slope = np.degrees(np.arctan(np.hypot(dz_dx, dz_dy)))
    aspect = (np.degrees(np.arctan2(-dz_dx, -dz_dy)) + 360.0) % 360.0
    return slope, aspect
```

> 提示：`np.gradient` 的第 1 个返回值沿 **第 0 轴（行、即 y）** 求偏导；先想清楚“谁应该对应 \(x\)”，再检查解包顺序。

### 开放设计题

1. 【挑战】◆ 某省要在汛期对全省 5 m DEM（约 2 亿像元）做“任意水位下的淹没范围”快速评估，要求 3 分钟内返回结果，且能标出“与河道连通的淹没区”而不把内陆洼地误判为淹没。请给出算法链并论证：(a) 填洼、流向、汇流累积、连通性淹没各步骤的次序能否交换，为什么；(b) 用 D8 还是 D-infinity，对“平原区水流方向分散”的问题如何取舍；(c) 静态成果（填洼后 DEM、流向、汇流累积）如何预计算与存储，才能让汛期只需计算最后一步；(d) 结果的不确定性如何表达——给出至少两个可量化的指标（可参考附录 B.4 的坡度误差与高程误差传播）。

### 上机实验题

1. 【基础】使用 `rasterio` 读取一个 GeoTIFF 格式的 DEM，用 Horn 算法计算坡度图，绘制坡度直方图，并检查平地区域坡向是否正确标记为无定义。
2. 【进阶】实现剖面线算法：给定起点与终点坐标，提取剖面数据，用 `matplotlib` 绘制高程剖面图；再用同一剖面实现通视判断，输出可见性结果。
3. 【进阶】实现连通性淹没算法：在 \(50 \times 50\) 的随机地形矩阵上给定水位与种子点，测试淹没扩散过程，并与简单阈值法的结果对比，说明二者差异的来源。
4. 【进阶】实现 D8 流向算法，统计 8 个方向编码的分布；思考若将 DEM 先做填洼处理，流向结果会如何变化。
5. 【进阶】运行程序 8-11：验证出口累积量之和等于像元总数；依次取 \(\tau=3,4,6,10\) 提取河网并绘制结果，观察阈值对河网密度的影响；再任选两个出口分别调用 `delineate_watershed`，验证两个流域的像元集合互不相交。
6. 【挑战】给同一幅 DEM 叠加标准差为 1 m、3 m、5 m 的高斯噪声，各重复 100 次计算坡度，统计坡度中误差并取平均，与附录 B.4 的式 (B-11) 的理论值比较；再分别用 \(3\times3\) 均值滤波与中值滤波预处理后重做一遍，说明滤波为什么能降低坡度噪声、代价是什么。
