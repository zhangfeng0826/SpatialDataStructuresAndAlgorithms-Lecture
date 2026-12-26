# 第3章 矢量算法

**【开篇情境：两条“看起来一样”的缓冲带】**

某市规划审查中，两版方案都要检查“建筑是否退让道路红线 30 m”。A 组在投影坐标系（单位为米）中做缓冲区，得到宽度规整的 30 m 带；B 组直接在经纬度数据上做缓冲区，软件按“度”运算，得到的带子在不同纬度宽窄不一，凹角处还冒出细小的自相交环。同一条规范、同一份数据，结论却不同。

更隐蔽的分歧出现在**关系判断**上：判断某点是否“在范围内”，用 `contains` 还是 `covers`，当点恰好落在边界上时结论相反——这正是 3.2 节九交模型要精确刻画的差别。本章按“几何量 → 空间关系判定 → 拓扑运算 → 几何与投影变换 → 压缩”的顺序展开，它们共同构成矢量算法的主干。

**【本章导读】**

第二章讨论了如何以点、线、面及其拓扑关系组织矢量数据。存储是基础，GIS 的核心价值则在于计算：计算两点间距离、判断两条道路是否相交、判断一个点是否落在某行政区内，以及对海量 GPS 轨迹进行抽稀压缩，均依赖底层算法支撑。本章介绍矢量数据的基础几何算法、空间关系判断方法、几何变换与投影变换的基本原理，以及经典的矢量数据压缩算法，并给出必要的数学推导与工程实现要点。

**【学习目标】**

学完本章后，应能够：
1. **掌握**欧氏距离、曼哈顿距离与 Haversine 球面距离的适用条件与公式；
2. **掌握**点到直线、点到线段距离的计算方法，理解投影参数 \(r\) 的分段判断逻辑；
3. **掌握**鞋带公式计算多边形面积与质心的方法，理解有向面积的符号含义；
4. **掌握**九交模型（DE-9IM）的内部/边界/外部划分、维度交集矩阵与八种 OGC 命名关系的模式匹配；
5. **理解**叉积法定侧、射线法与夹角之和法的原理，掌握“左闭右开”等边界处理技巧，能用基础谓词拼出九交编码；
6. **掌握**两条线段求交的一般公式与特殊情形，了解 Bentley-Ottmann 扫描线算法求多条线段交点的思想；
7. **掌握**平移、比例、旋转、剪切与镜像等几何变换的矩阵表达，理解六参数仿射变换的最小二乘求解与均方根误差；
8. **了解**正交投影、透视投影、墨卡托投影、兰伯特等角圆锥投影与 UTM 投影的特点与适用条件；
9. **掌握** Douglas-Peucker、Visvalingam-Whyatt、垂距限值法与角度法的基本思想、适用场景与复杂度差异，能根据任务选型。

**【本章内容地图】**

| 待回答的问题 | 对应小节 | 一句话结论 |
| :--- | :--- | :--- |
| 两点有多远？ | 3.1.1 | 平面用勾股定理，球面用 Haversine；近距用 \(\arccos\) 会丢精度 |
| 点到线、面怎么算？ | 3.1.2、3.1.3 | 投影参数截断到 \([0,1]\)；面积用鞋带公式，质心用一阶矩 |
| 两条线相交吗？点与面是什么关系？ | 3.2 | 先用叉积与包围盒排除，再用扫描线、射线法判定 |
| 九交模型怎么落地成 8 种关系？ | 3.2.1、3.2.5 | 用 9 个交集的维度拼出模式串 |
| 求交、叠加、缓冲区怎么算？ | 3.3 | 求交 → 打断 → 拓扑重建；缓冲区本质是距离场的等值线 |
| 坐标怎么变换？ | 3.4、3.5 | 仿射矩阵；投影必然变形，按用途选等角或等积 |
| 点太多怎么压缩？ | 3.6 | D-P 控全局偏差，V-W 控视觉面积，垂距法适合流式数据 |

**【学时与选读建议】**

本章内容跨度大——从两行代码即可写完的距离公式，到需要千行推导的投影变换与四种压缩算法，若平均用力，课堂上往往出现“前三节慢、后三节赶”的失衡。建议本章按 **理论 9 学时 + 实验 6 学时** 安排，并按下表分配，把推导密度最高的 3.5 节部分内容转为选读。

| 小节 | 建议理论学时 | 教学定位 | 课堂处理方式 |
| :--- | :-: | :--- | :--- |
| 3.1 基础几何算法 | 1.5 | 核心 | 距离与点到线段精讲，鞋带公式当堂手算一遍 |
| 3.2 空间关系判断 | 3.0 | 核心（重点） | 九交模型、射线法精讲；3.2.3 扫描线只讲框架、复杂度与“为何不能两两比较” |
| 3.3 拓扑运算 | 1.5 | 核心 | 沿“求交 → 打断 → 拓扑重建”主线；缓冲区讲圆弧连接与自相交修复 |
| 3.4 几何变换 | 1 | 基础 | 矩阵复合与最小二乘求六参数，程序 3-11 作为课后阅读 |
| 3.5 投影变换 | 1 | 选读（结论必讲） | 只讲“任何投影都有变形”与等角/等积/等距三类取舍、UTM 分带；微分方程推导选读 |
| 3.6 压缩算法 | 1.0 | 核心 | D-P 与 V-W 对比；垂距法、角度法作为工程补充，代码选读 |

若课时进一步压缩到 6 学时，建议保留 3.1、3.2.1、3.2.4、3.3.1、3.6.1，其余改为课后阅读；3.5 的投影公式推导与 3.6.2～3.6.4 的完整程序属选读，不影响与第 5、6 章的衔接。

另需说明：3.2.2 的容差判定、3.3 的拓扑重建与 3.6 的简化都会改变几何的“真值”，它们共同指向一个跨章主题——空间数据的误差与质量。为不打乱本章主线，该主题统一放在**附录 B** 讨论，本章只在小节处提示“容差如何取、误差如何传”。

## 3.1 基础几何算法

基础几何算法是构建复杂空间分析功能的基石。GIS 开发中通常调用成熟的几何引擎（如 GEOS、JTS），但理解其底层的数学推导，是排查空间分析错误的前提。本节所有算法均以程序清单形式内嵌于正文，可直接运行验证。

![图 3-1 欧几里得距离：笛卡尔坐标系中的直线距离](images/ch03_s004_image1_png.png)

两点距离是后续一切距离判据的基础，图 3-1、图 3-2 分别给出自由平面与格网路网下的直观对照。

![图 3-2 曼哈顿距离：受路网约束的街区距离](images/ch03_s006_image4_png.png)

### 3.1.1 距离计算：欧氏、曼哈顿与球面

**1. 欧几里得距离（Euclidean Distance）**

在二维笛卡尔平面中，设两点 \(P_1(x_1, y_1)\) 与 \(P_2(x_2, y_2)\)。以两点为对角顶点构造直角三角形，水平投影为 \(\Delta x = x_2 - x_1\)，垂直投影为 \(\Delta y = y_2 - y_1\)。由勾股定理得：

\[
d = \sqrt{(x_1 - x_2)^2 + (y_1 - y_2)^2}
\]

**工程要点**：若仅需比较距离大小（如寻找最近点），不必开平方根，直接比较 \(d^2\) 即可，可显著减少大量循环中的浮点运算开销。

**2. 曼哈顿距离（Manhattan Distance）**

在城市路网环境中，移动受街道网格约束，实际行驶距离更接近水平与垂直移动量之和：

\[
d_1 = |x_2 - x_1| + |y_2 - y_1|
\]

曼哈顿距离适用于格网道路、集成电路布线等场景，不能替代欧氏距离用于自由空间中的直线距离判断。

**3. 球面距离与 Haversine 公式**

地球近似为球体（或椭球体）。跨城市、跨区域的距离计算不能直接使用平面公式。Haversine 公式是工程中最常用的球面距离算法。

设地球半径为 \(R\)，两点纬度分别为 \(\varphi_1, \varphi_2\)，经度分别为 \(\lambda_1, \lambda_2\)，\(\Delta\varphi = \varphi_2 - \varphi_1\)，\(\Delta\lambda = \lambda_2 - \lambda_1\)：

\[
a = \sin^2\left(\frac{\Delta\varphi}{2}\right) + \cos\varphi_1 \cos\varphi_2 \sin^2\left(\frac{\Delta\lambda}{2}\right)
\]
\[
d = 2R \arcsin(\sqrt{a})
\]

**从球面直角坐标出发的完整推导。** 图 3-3 给出了球面坐标系与两点间大圆弧的几何关系。以地心 \(O\) 为原点、地轴为 \(z\) 轴、本初子午面与赤道的交线为 \(x\) 轴，则纬度为 \(\varphi\)、经度为 \(\lambda\) 的点 \(P\) 的三维直角坐标为

\[
x = R\cos\varphi\cos\lambda,\qquad
y = R\cos\varphi\sin\lambda,\qquad
z = R\sin\varphi \tag{3-1}
\]

设 \(P_1(\varphi_1,\lambda_1)\)、\(P_2(\varphi_2,\lambda_2)\) 与地心连线的夹角（大圆中心角）为 \(\sigma\)。由向量点积 \(\overrightarrow{OP_1}\cdot\overrightarrow{OP_2}=R^2\cos\sigma\)，并代入式 (3-1)，得

\[
\cos\sigma = \sin\varphi_1\sin\varphi_2 + \cos\varphi_1\cos\varphi_2
\bigl(\cos\lambda_1\cos\lambda_2+\sin\lambda_1\sin\lambda_2\bigr)
= \sin\varphi_1\sin\varphi_2 + \cos\varphi_1\cos\varphi_2\cos(\Delta\lambda) \tag{3-2}
\]

其中用了和差角公式 \(\cos\lambda_1\cos\lambda_2+\sin\lambda_1\sin\lambda_2=\cos(\lambda_2-\lambda_1)=\cos(\Delta\lambda)\)，式 (3-2) 即球面余弦定理。地理距离是球面大圆的弧长 \(d=R\sigma\)，故只需求出 \(\sigma\)。当两点很近时 \(\cos\sigma\) 非常接近 1，直接用 \(\arccos\) 会因浮点数有效位丢失而放大误差；改用半正矢（haversine）函数 \(\operatorname{hav}(\theta)=\sin^2(\theta/2)=(1-\cos\theta)/2\) 可避免这一问题。

由半角公式 \(1-\cos\sigma=2\sin^2(\sigma/2)\)，对式 (3-2) 作如下恒等变形：

\[
1-\cos\sigma = \bigl(1-\cos\varphi_1\cos\varphi_2-\sin\varphi_1\sin\varphi_2\bigr) + \cos\varphi_1\cos\varphi_2\,(1-\cos\Delta\lambda)
\]

\[
= \bigl[1-\cos(\varphi_1-\varphi_2)\bigr] + \cos\varphi_1\cos\varphi_2\,(1-\cos\Delta\lambda)
\]

\[
= 2\sin^2\!\left(\frac{\Delta\varphi}{2}\right) + 2\cos\varphi_1\cos\varphi_2\sin^2\!\left(\frac{\Delta\lambda}{2}\right)
\]

这里先后用了余弦差角公式与半角公式 \(1-\cos\theta=2\sin^2(\theta/2)\)。两边除以 2，即得

\[
a=\sin^2\!\left(\frac{\Delta\varphi}{2}\right)
+\cos\varphi_1\cos\varphi_2\sin^2\!\left(\frac{\Delta\lambda}{2}\right)
=\sin^2\frac{\sigma}{2},\qquad
d=R\sigma=2R\arcsin(\sqrt{a}) \tag{3-3}
\]

**工程要点**：浮点舍入可能使 \(a\) 略大于 1（如 \(1.0000000002\)），导致 \(\arcsin\) 报错，应对 \(\sqrt{a}\) 作截断 \(\min(1,\sqrt{a})\)。地球并非正球，精确测地计算应采用椭球面大地线公式（如 Vincenty 或 Karney 算法）。

![图 3-3 球面坐标系与 Haversine 公式的几何来源](images/ch03_haversine_sphere.png)

![图 3-4 球面距离与 Haversine 半正矢公式](images/ch03_s008_image10_png.png)

**程序 3-1 欧氏距离、曼哈顿距离与 Haversine 球面距离**

```python
import math

R_EARTH = 6371008.8          # 平均地球半径（米），IUGG 定义

def euclidean(p1, p2):
    """平面欧氏距离；若只比较大小可用 squared_euclidean 省去开方"""
    return math.hypot(p2[0] - p1[0], p2[1] - p1[1])

def squared_euclidean(p1, p2):
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    return dx * dx + dy * dy

def manhattan(p1, p2):
    return abs(p2[0] - p1[0]) + abs(p2[1] - p1[1])

def haversine(lon1, lat1, lon2, lat2, radius=R_EARTH):
    """经纬度（十进制度）两点间的大圆距离，单位与 radius 一致"""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * radius * math.asin(min(1.0, math.sqrt(a)))   # 式 (3-3)

if __name__ == '__main__':
    print('欧氏距离:', euclidean((0, 0), (3, 4)))                  # 5.0
    print('曼哈顿距离:', manhattan((0, 0), (3, 4)))                # 7
    print('北京—上海:', round(haversine(116.4074, 39.9042, 121.4737, 31.2304) / 1000, 1), 'km')
```

**逐步讲解**：

1. 平面两点距离由勾股定理得到，程序中用 `math.hypot` 计算，它比手写 `sqrt(dx*dx+dy*dy)` 更不易溢出；最近邻检索等只需比较大小的场合改用 `squared_euclidean`，省去 \(n\) 次开方。
2. 曼哈顿距离只累加横、纵增量绝对值，对应城市棋盘路网；程序同样只需两次减法、一次绝对值与一次加法。
3. Haversine 先把经纬度转成弧度（式 (3-1) 的三角函数要求弧度）；再按式 (3-3) 计算半正矢 \(a\)，其中 `min(1.0, sqrt(a))` 防止浮点舍入使 \(a>1\) 导致 `asin` 定义域错误；最后乘 \(2R\) 得大圆弧长。代入北京（116.4074°E, 39.9042°N）与上海（121.4737°E, 31.2304°N）约得 1067 km，与公开测地结果一致。

### 3.1.2 点到线及线段的距离

**1. 点到直线的距离**

已知直线方程 \(ax + by + c = 0\)，点 \(P(x_0, y_0)\)。直线法向量为 \(\vec{n} = (a, b)\)，取直线上一点 \(Q(x_1, y_1)\)，则 \(ax_1+by_1+c=0\)。点 \(P\) 到直线的距离就是向量 \(\overrightarrow{QP}\) 在单位法向量 \(\vec{n}/\|\vec{n}\|\) 上投影的绝对值（图 3-5）：

\[
d=\left|\overrightarrow{QP}\cdot\frac{\vec{n}}{\|\vec{n}\|}\right|
=\frac{|a(x_0-x_1)+b(y_0-y_1)|}{\sqrt{a^2+b^2}}
=\frac{|ax_0+by_0+c|}{\sqrt{a^2+b^2}} \tag{3-4}
\]

最后一步代入了 \(-(ax_1+by_1)=c\)。

**2. 点到线段的距离**

设线段端点 \(A, B\)，待测点 \(P\)。线段上任一点可写为 \(H(t)=A+t(B-A)\)，其中 \(t\in[0,1]\)。求 \(P\) 到线段的最短距离，即求二次函数

\[
f(t)=\|H(t)-P\|^2=\|\overrightarrow{AB}\|^2 t^2
-2\bigl[(P-A)\cdot(B-A)\bigr]t+\|P-A\|^2
\]

在 \([0,1]\) 上的最小值。这是开口向上的抛物线，令导数 \(f'(t)=0\) 得无约束极小点

\[
r=\frac{(P-A)\cdot(B-A)}{\|\overrightarrow{AB}\|^2} \tag{3-5}
\]

即 \(\overrightarrow{AP}\) 在 \(\overrightarrow{AB}\) 上的投影长度与 \(|\overrightarrow{AB}|\) 之比。把 \(r\) 截断到 \([0,1]\)，得 \(t^*=\max(0,\min(1,r))\)，最近点为 \(H(t^*)\)，距离为 \(d=\|P-H(t^*)\|\)。这一截断公式自动涵盖了三种几何情形：\(r<0\) 时 \(t^*=0\)（取端点 \(A\)），\(0\le r\le1\) 时垂足落在线段上，\(r>1\) 时 \(t^*=1\)（取端点 \(B\)）。

**工程要点**：当线段退化为一点（\(\|\overrightarrow{AB}\|=0\)）时式 (3-5) 分母为零，需单独返回 \(\|P-A\|\)。

![图 3-5 叉积与点到直线、点到线段的几何关系](images/ch03_s021_image35_png.png)

**程序 3-2 点到直线的垂距与点到线段的最短距离**

```python
import math

def point_to_line_distance(p, a, b):
    """点 p 到经过 a、b 的无限长直线的距离，即式 (3-4) 的向量形式"""
    vx, vy = b[0] - a[0], b[1] - a[1]
    wx, wy = p[0] - a[0], p[1] - a[1]
    den = math.hypot(vx, vy)
    if den < 1e-12:
        return math.hypot(wx, wy)                 # 退化为点
    return abs(vx * wy - vy * wx) / den           # |AB × AP| / |AB|

def point_to_segment_distance(p, a, b):
    """点 p 到线段 ab 的最短距离，返回 (距离, 投影参数 t*)"""
    vx, vy = b[0] - a[0], b[1] - a[1]
    wx, wy = p[0] - a[0], p[1] - a[1]
    den = vx * vx + vy * vy
    if den < 1e-12:
        return math.hypot(wx, wy), 0.0            # 线段退化为一点
    r = (wx * vx + wy * vy) / den                 # 式 (3-5) 的无约束极小点
    t = max(0.0, min(1.0, r))                     # 截断到 [0, 1]
    hx, hy = a[0] + t * vx, a[1] + t * vy          # 最近点 H(t*)
    return math.hypot(p[0] - hx, p[1] - hy), t

if __name__ == '__main__':
    print(point_to_segment_distance((2, 4), (0, 0), (4, 0)))   # (4.0, 0.5)
    print(point_to_segment_distance((-1, 1), (0, 0), (4, 0)))  # (sqrt2, 0.0)
```

**逐步讲解**：

1. `point_to_line_distance` 用叉积的几何意义（平行四边形面积 ÷ 底边长）实现式 (3-4)，与直线一般式 \(ax+by+c=0\) 完全等价，但不必先求 \(a,b,c\)，因此不受竖直线斜率不存在的困扰。
2. `point_to_segment_distance` 先计算 \(\overrightarrow{AB}\cdot\overrightarrow{AB}\) 与 \(\overrightarrow{AP}\cdot\overrightarrow{AB}\)，按式 (3-5) 求无约束极小点 \(r\)。
3. 用 `max(0.0, min(1.0, r))` 把 \(r\) 截断到 \([0,1]\)：\(r<0\) 时取端点 \(A\)，\(r>1\) 时取端点 \(B\)，\(0\le r\le1\) 时取垂足 \(H(r)\)。三种情形由同一段代码统一处理。
4. 最后返回距离与参数 \(t^*\)；参数 \(t^*\) 在 D-P 压缩、线段打断与最近点定位中都要用到，因此一并输出。若 \(\|\overrightarrow{AB}\|^2=0\)（退化线段），直接返回 \(\|P-A\|\)，避免除零。

### 3.1.3 多边形的面积与质心

**1. 多边形面积（鞋带公式）**

设多边形顶点按逆时针依次为 \((x_1,y_1),\dots,(x_n,y_n)\)，约定 \(x_{n+1}=x_1,\ y_{n+1}=y_1\)。由格林公式

\[
\iint_D\left(\frac{\partial Q}{\partial x}-\frac{\partial P}{\partial y}\right)dA=\oint_C P\,dx+Q\,dy
\]

取 \(P=-y/2,\ Q=x/2\)，则被积函数为 \(1\)，故面积 \(A=\frac12\oint_C(x\,dy-y\,dx)\)。第 \(i\) 条边可参数化为 \(x=x_i+(x_{i+1}-x_i)t,\ y=y_i+(y_{i+1}-y_i)t,\ t\in[0,1]\)，代入该边积分：

\[
\int_0^1(x\,dy-y\,dx)=x_i(y_{i+1}-y_i)-y_i(x_{i+1}-x_i)=x_i y_{i+1}-x_{i+1}y_i
\]

各边相加即得**鞋带公式**：

\[
S=\frac12\left|\sum_{i=1}^{n}(x_i y_{i+1}-x_{i+1}y_i)\right| \tag{3-6}
\]

去掉绝对值后的有向面积 \(S_{\text{sign}}\) 符号具有明确含义：逆时针排列为正，顺时针为负。几何引擎正是利用这一符号判断多边形方向。

**2. 多边形质心**

质心是区域 \(D\) 上一阶矩与面积之比：\(C_x=\frac{1}{A}\iint_D x\,dA,\ C_y=\frac{1}{A}\iint_D y\,dA\)。在格林公式中取 \(P=0,\ Q=x^2/2\)，有

\[
\iint_D x\,dA=\frac12\oint_C x^2\,dy
\]

第 \(i\) 条边上的积分为 \(\frac13(x_i^2+x_i x_{i+1}+x_{i+1}^2)(y_{i+1}-y_i)\)。对闭合多边形逐边求和并利用恒等式 \(\sum(x_i^2+x_ix_{i+1}+x_{i+1}^2)(y_{i+1}-y_i)=\sum(x_i+x_{i+1})(x_i y_{i+1}-x_{i+1}y_i)\)，可得

\[
\iint_D x\,dA=\frac16\sum_{i=1}^{n}(x_i+x_{i+1})(x_i y_{i+1}-x_{i+1}y_i)
\]

同理由 \(P=-y^2/2,\ Q=0\) 得 \(y\) 方向一阶矩。于是，记 \(S_{\text{sign}}\) 为**有向面积**（不带绝对值），面积质心为

\[
C_x=\frac{1}{6S_{\text{sign}}}\sum_{i=1}^{n}(x_i+x_{i+1})(x_i y_{i+1}-x_{i+1}y_i),\qquad
C_y=\frac{1}{6S_{\text{sign}}}\sum_{i=1}^{n}(y_i+y_{i+1})(x_i y_{i+1}-x_{i+1}y_i) \tag{3-7}
\]

需注意，这是**面积质心**，与“顶点坐标的算术平均”不同。对凹多边形，面积质心可能落在多边形外部，这是正常现象。

**程序 3-3 多边形有向面积与面积质心**

```python
def polygon_area_centroid(pts):
    """pts: 按逆时针排列的顶点列表 [(x1,y1), ...]"""
    twice_area = 0.0
    cx = cy = 0.0
    n = len(pts)
    for i in range(n):
        x_i, y_i = pts[i]
        x_j, y_j = pts[(i + 1) % n]
        cross = x_i * y_j - x_j * y_i          # 式 (3-6) 的逐边项
        twice_area += cross
        cx += (x_i + x_j) * cross              # 式 (3-7) 的分子
        cy += (y_i + y_j) * cross
    if abs(twice_area) < 1e-12:
        return 0.0, None                       # 退化多边形
    sign_area = twice_area / 2.0
    return sign_area, (cx / (3.0 * twice_area), cy / (3.0 * twice_area))
```

（因 \(6S_{\text{sign}}=3\times(2S_{\text{sign}})=3\cdot\text{twice\_area}\)，故分母写作 `3.0 * twice_area`。）

## 3.2 空间关系判断：九交模型与 DE-9IM

判断"两条道路是否相交""某点是否落入行政区""两个地块是否相邻"等空间关系，是 GIS 查询、叠加分析与拓扑质检的核心。OGC 简单要素规范（Simple Features，ISO 19125-1）以**维度扩展九交模型**（Dimensionally Extended Nine-Intersection Model，简称 **DE-9IM**）作为统一总纲：任何两个几何对象之间的拓扑关系，都可由它们各自的内部、边界、外部两两相交所得集合的维度完整刻画。本节先建立九交模型的数学定义与八种命名关系的模式串，再按"点—线 → 边界相交 → 点—面 → 综合判别"的次序，逐一给出计算九交矩阵各个单元所需的底层几何谓词；3.3.1 节的多边形求交则进一步求出 \(I(A)\cap I(B)\) 的**具体几何**，而不只是它的维度。

### 3.2.1 九交模型与 DE-9IM

**1. 内部、边界与外部的三部划分**

在二维平面 \(\mathbb{R}^2\) 上，任一简单几何对象 \(A\) 可唯一分解为内部 \(I(A)\)、边界 \(B(A)\) 与外部 \(E(A)\) 三个两两不交的集合，满足 \(I(A)\cup B(A)\cup E(A)=\mathbb{R}^2\)。三者的定义由点集拓扑给出（表 3-1）。

**表 3-1 点、线、面三类几何的内部、边界与外部划分**

| 几何类型 | 内部 \(I\) | 边界 \(B\) | 外部 \(E\) |
| :--- | :--- | :--- | :--- |
| 点 \(P\) | 点自身 \(\{P\}\)，维度 0 | 空集 \(\varnothing\) | \(\mathbb{R}^2\setminus\{P\}\)，维度 2 |
| 非闭合折线 \(L\) | 去掉两个端点的开折线，维度 1 | 两个端点，维度 0 | \(\mathbb{R}^2\setminus L\)，维度 2 |
| 闭合折线（环） | 整条折线，维度 1 | 空集 \(\varnothing\) | \(\mathbb{R}^2\setminus L\)，维度 2 |
| 多边形 \(A\)（可带洞） | 外环内且洞外的开区域，维度 2 | 外环与各洞环之并，维度 1 | \(\mathbb{R}^2\setminus(I(A)\cup B(A))\)，维度 2 |

注意两个约定：点的内部就是点本身、边界为空；多边形的边界包含外环和全部洞环。按 OGC/GeoJSON 约定，外环逆时针、洞环顺时针（与 Shapefile 的"外顺内逆"相反，见 1.2.2 节）。环的方向不影响九交矩阵的结果，但影响 3.3 节拓扑运算中边界追踪的左右侧判定。

**2. 九交矩阵与维度函数**

对两个几何对象 \(A,B\)，把三对集合两两求交，得到 9 个交集，其维度排成 \(3\times3\) 矩阵：

\[
\mathbf{M}(A,B)=
\begin{bmatrix}
\dim\bigl(I(A)\cap I(B)\bigr) & \dim\bigl(I(A)\cap B(B)\bigr) & \dim\bigl(I(A)\cap E(B)\bigr)\\
\dim\bigl(B(A)\cap I(B)\bigr) & \dim\bigl(B(A)\cap B(B)\bigr) & \dim\bigl(B(A)\cap E(B)\bigr)\\
\dim\bigl(E(A)\cap I(B)\bigr) & \dim\bigl(E(A)\cap B(B)\bigr) & \dim\bigl(E(A)\cap E(B)\bigr)
\end{bmatrix} \tag{3-8}
\]

其中维度函数 \(\dim(\cdot)\) 取值于 \(\{F,0,1,2\}\)：空集记为 \(F\)（False），有限点集为 \(0\)，曲线段为 \(1\)，带面积的区域为 \(2\)。图 3-6 给出了三类几何的三部划分与矩阵的对应关系。对有界平面几何，\(E(A)\cap E(B)\) 恒为整个平面扣除有限几何后的二维区域，故右下角始终为 \(2\)。

![图 3-6 九交模型：三部划分与维度交集矩阵](images/ch03_de9im.png)

按**行优先**把式 (3-8) 的 9 个维度依次拼接，即得 9 位 DE-9IM 编码，例如线穿面的编码为 `101FF0212`。为了用少量模式串概括一类关系，在模式串中再引入两个通配符：\(T\) 表示"非空"（匹配 \(0,1,2\) 中任一者），\(*\) 表示"任意"（含 \(F\)）。记模式 \(P=(p_{ij})\) 与矩阵 \(\mathbf{M}=(m_{ij})\) 匹配为 \(P\models\mathbf{M}(A,B)\)，其形式定义为

\[
P\models\mathbf{M}(A,B)\Longleftrightarrow\forall i,j:\ p_{ij}=T\Rightarrow m_{ij}\neq F,\quad p_{ij}\in\{F,0,1,2\}\Rightarrow m_{ij}=p_{ij}. \tag{3-9}
\]

**3. OGC 八种命名关系**

OGC 简单要素规范由式 (3-9) 的模式匹配定义了七种基本拓扑关系，再加上常用的复合关系 `Intersects`（即"非 Disjoint"），共八种，见表 3-2。表中模式的适用维度不可混用：例如 `Overlaps` 仅对同维几何有定义，`Crosses` 适用于点—线、点—面、线—面及线—线。

**表 3-2 OGC 八种命名关系的 DE-9IM 模式**

| 关系 | DE-9IM 模式串 | 几何含义与适用维度 |
| :--- | :--- | :--- |
| `Disjoint` | `FF*FF****` | 无公共点，适用于全部维度组合 |
| `Equals` | `T*F**FFF*` | 内部与外部均对应相等，要求 \(I(A)\cap I(B)\neq F\)、\(I(A)\cap E(B)=F\)、\(E(A)\cap I(B)=F\) |
| `Touches` | `FT*******` 或 `F**T*****` 或 `F***T****` | 边界相接而内部不交，适用于点—线/面、线—线/面、面—面 |
| `Within` | `T*F**F***` | \(A\) 完全位于 \(B\) 内且不与 \(B\) 的边界相交 |
| `Contains` | `T*****FF*` | 与 `Within` 互反：\(B\) 完全位于 \(A\) 内 |
| `Overlaps` | `T*T***T**`（点—点、面—面）；`1*T***T**`（线—线） | 同维且交集与该对象同维，但互不完全包含 |
| `Crosses` | `T*T******`（低维在前：点—线、点—面、线—面）；`T*****T**`（高维在前）；`0********`（线—线） | 内部相交且交集维数低于较高维对象；线—线穿越仅交于孤立点 |
| `Intersects` | `T********` 或 `*T*******` 或 `***T*****` 或 `****T****` | 即 \(\neg\text{Disjoint}\)：\(I/I\)、\(I/B\)、\(B/I\)、\(B/B\) 四格至少一格非空 |

由表 3-2 可以看出：一个关系并非对应唯一的九交编码，而是对应一组满足某模式串的编码集合。例如 `Within` 的模式 `T*F**F***` 允许 \(I(A)\cap I(B)\) 为 \(0,1,2\) 中任一者，分别对应点、线、面被包含的情形。反过来，给定任意两个具体几何，其 9 位编码是唯一的，因此可同时命中多个命名关系（如两个完全相同的多边形同时满足 `Equals`、`Within`、`Contains` 与 `Intersects`）。

**4. 拓扑不变性与适用边界**

九交模型刻画的是**拓扑关系**：对 \(A,B\) 施加任意保持拓扑的同胚变换（拉伸、弯曲、扭转，但不允许撕裂或粘合），\(\mathbf{M}(A,B)\) 与八种命名关系均保持不变。这使其适合描述地籍相邻、行政区包含、道路穿越等与坐标精度无关的性质。

但须明确其边界：九交模型**不表达**"附近""东侧""上游"等度量或方向关系，也不直接处理带容差的模糊接触——实际要素常因数字化误差产生毫米级缝隙或重叠，GEOS/JTS 等几何引擎是在 DE-9IM 谓词之外叠加容差与稳健谓词（如 Shewchuk 自适应精确谓词）来判定的。此外，距离计算（3.1 节）、几何变换与投影（3.4、3.5 节）、矢量压缩（3.6 节）改变的是度量或坐标表达，不属于九交框架的讨论范围。

### 3.2.2 点—点与点—线判定（叉积法与距离容差）

在九交模型中，点 \(P\) 与点、线的最基本关系由 \(I(P)\cap I(B)\)、\(I(P)\cap B(B)\) 与 \(B(B)\) 的构成决定。叉积法定侧与共线判定给出点在直线上及其左右归属，程序 3-2 的点到线段距离进一步提供**容差判据**：若 \(d(P,AB)\le\varepsilon\)，则 \(I(P)\cap L\ne\varnothing\)，其中投影参数 \(r\in(0,1)\) 为内部点接触（`Within` 或 `Crosses`），\(r=0\) 或 \(1\) 为端点接触（`Touches`）；否则 \(I(P)\cap E(L)=0\)，两点分离（`Disjoint`）。

设直线 \(AB\)，端点 \(A(x_A, y_A)\)，\(B(x_B, y_B)\)，待测点 \(P(x_P, y_P)\)。构造：

\[
\overrightarrow{AB} = (x_B - x_A, y_B - y_A), \quad \overrightarrow{AP} = (x_P - x_A, y_P - y_A)
\]

把二维向量嵌入三维（\(z=0\)），叉积的 \(z\) 分量是二阶行列式：

\[
\overrightarrow{AB}\times\overrightarrow{AP}
=\begin{vmatrix}x_{AB}&y_{AB}\\x_{AP}&y_{AP}\end{vmatrix}
=x_{AB}y_{AP}-y_{AB}x_{AP}
=\|\overrightarrow{AB}\|\,\|\overrightarrow{AP}\|\sin\theta \tag{3-10}
\]

其中 \(\theta\in(-\pi,\pi]\) 是从 \(\overrightarrow{AB}\) 转到 \(\overrightarrow{AP}\) 的有向角；由行列式与正弦的符号可知：正值为 \(P\) 在 \(AB\) 左侧，负值为右侧，零为共线。其绝对值恰是以两向量为邻边的平行四边形面积（图 3-5）。

**工程要点**：不要用 `cross == 0` 判断共线。应使用 `abs(cross) < EPSILON`，`EPSILON` 常取 `1e-8` 量级，具体取值需结合坐标量级调整。需要注意叉积符号与点序有关：若按 GEOS/JTS 中常见的 `sideplr(a, b, c)` 约定计算三角形有向面积，则有“c 在 ab 右侧为正、左侧为负、共线为零”的相反符号，使用时应先明确符号定义。

**程序 3-4 叉积判定点相对于有向直线的位置**

```python
EPS = 1e-9

def cross(a, b, p):
    """式 (3-10)：二维外积 (B-A) × (P-A)，正=左侧，负=右侧，零=共线"""
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])

def side_of_line(a, b, p, eps=EPS):
    c = cross(a, b, p)
    if c > eps:
        return 1                      # P 在有向直线 A→B 的左侧
    if c < -eps:
        return -1                     # P 在右侧
    return 0                          # P 与 AB 共线（含落在延长线上）

def is_collinear_with_segment(a, b, p, eps=EPS):
    """共线且 P 落在 AB 的包围盒内，才说明 P 在线段 AB 上"""
    if abs(cross(a, b, p)) > eps:
        return False
    return (min(a[0], b[0]) - eps <= p[0] <= max(a[0], b[0]) + eps and
            min(a[1], b[1]) - eps <= p[1] <= max(a[1], b[1]) + eps)

if __name__ == '__main__':
    a, b = (0, 0), (2, 0)             # 沿 x 轴正向
    print(side_of_line(a, b, (1, 1)))    #  1：左侧
    print(side_of_line(a, b, (1, -1)))   # -1：右侧
    print(is_collinear_with_segment(a, b, (1, 0)))  # True
```

**逐步讲解**：

1. `cross(a, b, p)` 逐个实现式 (3-10) 的二阶行列式 \(x_{AB}y_{AP}-y_{AB}x_{AP}\)，无需开方、无三角函数，是计算几何中最基础的\(O(1)\) 谓词。
2. `side_of_line` 以容差 `eps` 代替与 0 的精确比较，返回 \(1/-1/0\) 分别表示左、右、共线；容差取值应与坐标量级匹配（坐标以米计、量级 \(10^6\) 时 \(10^{-9}\) 往往过小，需按实际精度调整）。
3. 注意 \(0\) 只表示"与所在**无限直线**共线"，并不保证点落在**线段**上；`is_collinear_with_segment` 再增加包围盒检验，把两种情况区分开。
4. 符号与点序相关：把 `a`、`b` 互换会使 `cross` 变号；这也是第 2 章左—右拓扑编码中弧段必须规定方向的根本原因。

### 3.2.3 边界相交：线段求交与 Bentley–Ottmann 扫描线

两线段的 \(B(A)\cap B(B)\) 正是九交矩阵的中心格：为空（`F`）通常意味 `Disjoint`，为 \(0\) 表示交于孤立点（依 \(I\cap I\) 与 \(I\cap B\) 进一步区分 `Crosses` 与 `Touches`），为 \(1\) 表示共线重叠（`Overlaps`）。本节先求单对线段的交点，再以 Bentley–Ottmann 扫描线枚举多线段间的全部边界交点。

**1. 两条线段求交的一般情形**

设线段 \(AB\) 端点为 \((x_1,y_1),(x_2,y_2)\)，线段 \(CD\) 端点为 \((x_3,y_3),(x_4,y_4)\)。先由两点式求两条直线的斜率 \(k_1=(y_2-y_1)/(x_2-x_1)\)、\(k_2=(y_4-y_3)/(x_4-x_3)\)，联立两直线方程得交点坐标；再判断交点是否同时落在两条线段的参数区间内（等价于 3.2.1 的叉积符号判定）。更稳健的做法是由向量参数方程直接求解，避免斜率不存在的情形。设交点为

\[
A+t(B-A)=C+u(D-C),\qquad t,u\in[0,1]
\]

把等式移项得 \(t(B-A)-u(D-C)=C-A\)。这是一个关于 \(t,u\) 的二元线性方程组。记 \(\Delta_1=B-A\)，\(\Delta_2=D-C\)，\(w=C-A\)，则 \(t\Delta_1-u\Delta_2=w\)。分别用 \(\Delta_2\) 与 \(\Delta_1\) 从左侧与等式两边作二维外积（叉积的 \(z\) 分量），利用 \(\Delta_2\times\Delta_2=0\) 与 \(\Delta_1\times\Delta_1=0\) 消去一个未知数：

\[
t\,(\Delta_1\times\Delta_2)=w\times\Delta_2,\qquad
u\,(\Delta_1\times\Delta_2)=w\times\Delta_1 .
\]

第二式用了 \(\Delta_2\times\Delta_1=-(\Delta_1\times\Delta_2)\)。于是当 \(\Delta_1\times\Delta_2\ne0\) 时，由克拉默法则解得

\[
t = \frac{(C-A)\times (D-C)}{(B-A)\times (D-C)},\qquad
u = \frac{(C-A)\times (B-A)}{(B-A)\times (D-C)} \tag{3-11}
\]

当分母 \((B-A)\times(D-C)\ne0\) 且 \(0\le t\le1\)、\(0\le u\le1\) 时，两线段相交于 \(A+t(B-A)\)。需要注意分母中两向量的顺序：若误写成 \((C-D)\)，分子与分母的符号会不匹配，导致 \(u\) 相差一个负号。

**2. 特殊情形**
- **平行或共线**：分母 \((B-A)\times(C-D)=0\)。若两直线平行但不共线，则无交点；若共线，则需判断端点是否落在另一线段上，可能产生单个交点或一段重合区间。
- **垂直于 X 轴**：\(x_1=x_2\) 或 \(x_3=x_4\) 时斜率不存在，应改用一般式或向量叉积公式统一处理。
- **端点接触**：交点落在线段端点时，可用“叉积为零且该点位于另一线段包围盒内”单独判定。

**3. 波形线（折线）交点的快速排除**

对由多段线组成的波形线，可先计算每条折线的**最小外接矩形（MBR）**。若两条折线的 MBR 满足 `(x1min > x2max) or (x1max < x2min) or (y1min > y2max) or (y1max < y2min)`，则二者必然不相交，无需逐段求交；否则再对候选线段对做精确求交。

![图 3-7 波形线（折线）相交的最小外接矩形快速排除](images/ch03_s025_image48_png.png)

**程序 3-5 两线段求交（式 (3-11)）与折线 MBR 快速排除**

```python
EPS = 1e-9

def cross2(ux, uy, vx, vy):
    return ux * vy - uy * vx

def segment_intersection(a, b, c, d, eps=EPS):
    """求线段 AB 与 CD 的交点；平行、共线或不交返回 None"""
    ux, uy = b[0] - a[0], b[1] - a[1]      # Δ₁ = B - A
    vx, vy = d[0] - c[0], d[1] - c[1]      # Δ₂ = D - C
    wx, wy = c[0] - a[0], c[1] - a[1]      # w  = C - A
    den = cross2(ux, uy, vx, vy)            # (B-A) × (D-C)
    if abs(den) < eps:
        return None                         # 平行或共线（重合区间另作处理）
    t = cross2(wx, wy, vx, vy) / den         # 式 (3-11)
    u = cross2(wx, wy, ux, uy) / den
    if -eps <= t <= 1 + eps and -eps <= u <= 1 + eps:
        return (a[0] + t * ux, a[1] + t * uy)
    return None

def mbr(polyline):
    xs, ys = [p[0] for p in polyline], [p[1] for p in polyline]
    return min(xs), min(ys), max(xs), max(ys)

def mbr_disjoint(m1, m2):
    return (m1[2] < m2[0] or m1[0] > m2[2] or
            m1[3] < m2[1] or m1[1] > m2[3])

def polylines_intersections(line1, line2):
    """先做 MBR 排除，再对候选线段对精确求交"""
    if mbr_disjoint(mbr(line1), mbr(line2)):
        return []
    out = []
    for i in range(len(line1) - 1):
        for j in range(len(line2) - 1):
            p = segment_intersection(line1[i], line1[i + 1], line2[j], line2[j + 1])
            if p is not None:
                out.append(p)
    return out

if __name__ == '__main__':
    print(segment_intersection((0, 0), (4, 3), (0, 3), (4, 0)))   # (2.0, 1.5)
    print(polylines_intersections([(0, 0), (4, 3)], [(0, 3), (4, 0)]))
```

**逐步讲解**：

1. 用向量 \(\Delta_1=B-A\)、\(\Delta_2=D-C\)、\(w=C-A\) 写出参数方程 \(A+t\Delta_1=C+u\Delta_2\)，避免两条直线斜率不存在时的除零。
2. 用 `cross2` 计算二阶行列式，分母 \(\Delta_1\times\Delta_2\) 为零说明两线段平行或共线，直接返回；这是式 (3-11) 的适用前提。
3. 按式 (3-11) 解出 \(t\) 与 \(u\)；只有二者同时落在 \([0,1]\)（含端点与容差）时交点才真正位于两条线段上，否则交点只在延长线上。
4. 对折线先算各自 MBR，若 `mbr_disjoint` 为真即可\(O(1)\) 排除整对折线；否则才逐段求交。若折线有 \(m_1,m_2\) 段，最坏仍为 \(O(m_1m_2)\)，但真实地理折线的 MBR 排除率很高，这也是第 6 章空间索引"先过滤、后精算"的雏形。

**4. 多条线段的交点：Bentley-Ottmann 扫描线算法**

**（1）问题定义与输出敏感复杂度**

给定平面上 \(n\) 条线段 \(S=\{s_1,s_2,\dots,s_n\}\)，要求找出全部交点

\[
I=\{(s_i,\,s_j,\,p)\;:\;i<j,\ p=s_i\cap s_j\},\qquad k=|I|.
\]

逐对套用式 (3-11) 的暴力法需要 \(\binom{n}{2}=O(n^2)\) 次判定，与交点实际有多少无关。Bentley 与 Ottmann 于 1979 年提出的扫描线算法是一种**输出敏感（output-sensitive）**算法：其时间取决于输入规模 \(n\) 与输出规模 \(k\)，二者分离。在道路网、地籍界线等真实 GIS 数据中，绝大多数线段互不相交，通常 \(k=O(n)\)，此时算法只需 \(O(n\log n)\) 时间。

**（2）扫描线与两个动态集合**

假想一条竖直扫描线 \(\ell:x=c\) 自左向右扫过平面（图 3-8）。扫描线只在**事件**发生的位置改变状态，算法维护两个动态集合：

- **事件队列 \(Q\)**：最小优先队列，元素分为三类：
  1. **左端点事件** \(L(s)\)：线段 \(s\) 的左端点被扫描线触及，\(s\) 从此进入活动集；
  2. **右端点事件** \(R(s)\)：线段 \(s\) 的右端点被扫描线触及，\(s\) 从此退出活动集；
  3. **交点事件** \(I(s_i,s_j,p)\)：两条活动线段在 \(p\) 处相交。

  排序键取三元组 \((x,\;y,\;t)\)，其中 \(t\) 为事件类型次序 \(L<I<R\)。也就是说，**同一坐标点处先插入、再处理交点、最后删除**，保证交点发生时两条线段都在活动集中。
- **扫描线状态 \(\mathcal{L}\)**：当前与 \(\ell\) 相交的活动线段集合，按各线段与 \(\ell\) 交点的 \(y\) 坐标自下而上排序，支持插入、删除、查询前驱/后继、交换相邻元素五种操作。用平衡二叉查找树（AVL 树或红黑树）实现时每次操作 \(O(\log n)\)。

**为什么按 \((x,y)\) 字典序推进？** 若只按 \(x\) 排序，两条线段在同一竖直线 \(x=x_0\) 上可能有多个交点（图 3-8 中 \(x=1\) 处有 \(I_1(1,0.75)\) 与 \(I_2(1,2.25)\)），这些交点会被视为"同时发生"，从而无法定义 \(\mathcal{L}\) 中交换的先后次序。标准做法是令扫描线按 \((x,y)\) 字典序推进（可理解为斜率无穷小的倾斜直线），同一 \(x\) 上按 \(y\) 由低到高依次处理，使每次事件都是严格有序的。

![图 3-8 Bentley-Ottmann 扫描线：事件队列、状态排序与相邻性引理](images/ch03_bentley_ottmann.png)

**（3）相邻性引理：为什么只需检查相邻线段**

算法正确性的核心是下面的引理。

> **相邻性引理**：设 \(s_i,s_j\) 在未来某点 \(p\) 首次相交，且在 \(p\) 之前两条线段都处于活动集中，则在扫描线到达 \(p\) 之前的某一时刻，\(s_i\) 与 \(s_j\) 必在 \(\mathcal{L}\) 中成为相邻元素。

**证明**：取 \(p\) 左侧充分接近 \(p\) 的扫描线位置 \(c\)。因 \(p\) 是 \(s_i,s_j\) 的首次交点，在 \(c\) 处二者 \(y\) 值不相等，不妨设 \(y_{s_i}(c)<y_{s_j}(c)\)，而在 \(p\) 处 \(y_{s_i}(p)=y_{s_j}(p)\)。若二者在 \(c\) 处不相邻，记夹在其间的线段自下而上为 \(s_{m_1},\dots,s_{m_r}\)，取最低的一条 \(s_{m_1}\)，则在 \(c\) 处有

\[
y_{s_i}(c)<y_{s_{m_1}}(c)<y_{s_j}(c).
\]

当扫描线从 \(c\) 向 \(p\) 推进时，\(s_{m_1}\) 若始终夹在 \(s_i\) 与 \(s_j\) 之间，则在 \(p\) 处必须同时满足 \(y_{s_i}(p)\le y_{s_{m_1}}(p)\le y_{s_j}(p)\)。但 \(y_{s_i}(p)=y_{s_j}(p)\)，故只能三者共点。排除三线共点的退化情形（用符号扰动处理，见下文），\(s_{m_1}\) 必然在 \(c\) 与 \(p\) 之间穿越 \(s_i\) 或 \(s_j\) 之一，即与其中一条线段相交于某个 \(p'\)，且 \(x_{p'}<x_p\)。由算法规则，那次交点事件会交换 \(s_{m_1}\) 与对应线段在 \(\mathcal{L}\) 中的位置，消去一个夹层线段。对余下的夹层线段反复应用同一论证，最终 \(s_i\) 与 \(s_j\) 必在 \(p\) 之前相邻，此时相邻检查就会把 \(p\) 作为交点事件写入 \(Q\)。∎

由此得到三类事件的**完备处理规则**：

| 事件 | 对 \(\mathcal{L}\) 的操作 | 需要检查的新相邻对 | 最多求交次数 |
| :--- | :--- | :--- | :--- |
| 左端点 \(L(s)\) | 插入 \(s\) | \((p(s),s)\)、\((s,q(s))\)，其中 \(p,q\) 为前驱、后继 | 2 |
| 交点 \(I(s_i,s_j,p)\) | 记录 \(p\)，交换 \(s_i,s_j\) 的次序 | 交换后 \(s_i\) 与 \(s_j\) 各自的新前驱、新后继（排除彼此） | 4 |
| 右端点 \(R(s)\) | 删除 \(s\) | \((p(s),q(s))\)，即删除后新相邻的原来两个邻居 | 1 |

对每一对，只有当求得的交点**不早于**当前事件点（字典序大于等于，以容纳交点恰好落在某线段端点上的情形）时才加入 \(Q\)；同一交点可能被不同相邻对重复发现，需用坐标集合去重。

**（4）复杂度推导**

初始有 \(2n\) 个端点事件，建堆耗时 \(O(n)\)。每个端点事件执行常数次树操作与至多 2 次线段求交，每次 \(O(\log n)+O(1)\)，共 \(O(n\log n)\)。交点事件只在交点被首次发现时入队（去重后恰为 \(k\) 个），每个执行 \(O(\log n)\) 的交换与至多 4 次 \(O(1)\) 求交，共 \(O(k\log n)\)。故总时间为

\[
T(n,k)=O\bigl(n\log n+k\log n\bigr)=O\bigl((n+k)\log n\bigr), \tag{3-12}
\]

空间复杂度为 \(O(n+k)\)：\(\mathcal{L}\) 中至多 \(n\) 条线段，\(Q\) 中至多 \(2n+k\) 个事件。当 \(k=O(n)\) 时式 (3-12) 即 \(O(n\log n)\)，比暴力 \(O(n^2)\) 有本质提升；反之若 \(k=\Theta(n^2)\)（如 \(n\) 条两两相交的直线），扫描线反而多出 \(\log n\) 因子，此时暴力法更直接。若只问"是否存在交点"而不必枚举全部交点，Shamos 与 Hoey 的简化扫描线可在 \(O(n\log n)\) 内完成，与 \(k\) 无关。

**（5）完整程序清单**

程序 3-6 给出了可直接运行的完整实现，包含事件类型、线段求交（式 (3-11)）、三类事件处理与去重。为便于零基础阅读，\(\mathcal{L}\) 在教学实现中采用「按扫描线位置 \(y\) 值有序的列表」加 `bisect` 插入/删除；将其替换为 AVL 树（在每个结点维护子树大小以支持 \(O(\log n)\) 的前驱、后继和按序交换）即可得到式 (3-12) 的理论复杂度，事件调度逻辑完全不变。

**程序 3-6 Bentley-Ottmann 扫描线求全部线段交点**

```python
import heapq
from enum import Enum

class EventType(Enum):
    LEFT = 1          # 左端点：插入活动集
    INTERSECT = 2     # 交点：记录并交换顺序
    RIGHT = 3         # 右端点：从活动集删除

class Segment:
    def __init__(self, p1, p2, sid):
        # 规范化：左端点 x 较小；x 相等时取 y 较小者为左端点
        if p1[0] > p2[0] or (p1[0] == p2[0] and p1[1] > p2[1]):
            p1, p2 = p2, p1
        self.start, self.end, self.sid = p1, p2, sid

    def y_at(self, x):
        """扫描线 x 处的 y 值；竖直线段返回其下端 y（字典序处理）"""
        dx = self.end[0] - self.start[0]
        if abs(dx) < 1e-12:
            return self.start[1]
        t = (x - self.start[0]) / dx
        return self.start[1] + t * (self.end[1] - self.start[1])

    def __repr__(self):
        return 's%d' % self.sid

def segment_intersection(s1, s2, eps=1e-9):
    """由式 (3-11) 求两线段交点；平行、重合或不相交返回 None"""
    ax, ay = s1.start
    bx, by = s1.end
    cx, cy = s2.start
    dx, dy = s2.end
    ux, uy = bx - ax, by - ay          # Δ₁ = B - A
    vx, vy = dx - cx, dy - cy          # Δ₂ = D - C
    denom = ux * vy - uy * vx          # (B-A) × (D-C)，即式 (3-11) 分母
    if abs(denom) < eps:
        return None                    # 平行或共线，需单独处理重合区间
    wx, wy = cx - ax, cy - ay          # C - A
    t = (wx * vy - wy * vx) / denom    # 式 (3-11) 的 t
    u = (wx * uy - wy * ux) / denom    # 式 (3-11) 的 u
    if -eps <= t <= 1 + eps and -eps <= u <= 1 + eps:
        return (ax + t * ux, ay + t * uy)
    return None

def not_before(p, q, eps=1e-9):
    """字典序比较：p 是否不早于 q（允许交点落在当前事件点上）"""
    return (p[0] > q[0] + eps) or (abs(p[0] - q[0]) <= eps and p[1] >= q[1] - eps)

def bentley_ottmann(segments):
    """返回 [(s_i, s_j, (x, y)), ...]，即全部线段两两交点"""
    Q = []                    # 事件最小堆：(x, y, type, 计数器, 载荷)
    counter = 0
    seen = set()              # 已入队的交点坐标，用于去重
    results = []

    def push(pt, etype, payload):
        nonlocal counter
        counter += 1
        heapq.heappush(Q, (pt[0], pt[1], etype.value, counter, payload))

    for seg in segments:
        push(seg.start, EventType.LEFT, (seg, None))
        push(seg.end, EventType.RIGHT, (seg, None))

    # 教学实现：L 用按当前扫描线处 y 值有序的列表模拟平衡树
    cx = -1e18
    L = []

    def y_key(seg):
        # 取扫描线右侧无穷小处 c+ε 的 y 值，使端点共点时的上下次序唯一
        return (seg.y_at(cx + 1e-9), seg.sid)

    def insert_into_L(seg):
        L.append(seg)
        L.sort(key=y_key)
        return L.index(seg)

    def delete_from_L(seg):
        i = L.index(seg)
        L.pop(i)
        return i

    def check_pair(s1, s2, event_pt):
        """只检查不早于当前事件点的交点并入队"""
        if s1 is None or s2 is None or s1 is s2:
            return
        ip = segment_intersection(s1, s2)
        if ip is not None and not_before(ip, event_pt):
            key = (round(ip[0], 8), round(ip[1], 8))
            if key not in seen:
                seen.add(key)
                push(ip, EventType.INTERSECT, (s1, s2))

    while Q:
        x, y, etype, _, (s1, s2) = heapq.heappop(Q)
        cx, cur_pt = x, (x, y)            # 扫描线推进到当前事件点

        if etype == EventType.LEFT.value:
            # 规则 1：插入 s1，仅检查它与前驱、后继
            idx = insert_into_L(s1)
            check_pair(L[idx - 1] if idx > 0 else None, s1, cur_pt)
            check_pair(s1, L[idx + 1] if idx + 1 < len(L) else None, cur_pt)

        elif etype == EventType.RIGHT.value:
            # 规则 3：删除 s1，仅检查原前驱与原后继
            idx = delete_from_L(s1)
            if idx > 0 and idx < len(L):
                check_pair(L[idx - 1], L[idx], cur_pt)

        else:                             # INTERSECT
            # 规则 2：输出交点，交换两条线段在 L 中的次序
            results.append((s1, s2, (x, y)))
            i1, i2 = L.index(s1), L.index(s2)
            L[i1], L[i2] = L[i2], L[i1]   # 交点处两线段次序翻转，交换即恢复有序
            for seg in (s1, s2):          # 检查各自的新前驱与新后继
                j = L.index(seg)
                check_pair(L[j - 1] if j > 0 else None, seg, cur_pt)
                check_pair(seg, L[j + 1] if j + 1 < len(L) else None, cur_pt)
    return results

if __name__ == '__main__':
    segs = [Segment((0, 0), (4, 3), 1),
            Segment((0, 3), (4, 0), 2),
            Segment((1, 0), (1, 4), 3)]
    for a, b, pt in bentley_ottmann(segs):
        print('%s ∩ %s = (%.2f, %.2f)' % (a, b, pt[0], pt[1]))
```

**（6）逐步骤跟踪一个完整算例**

取图 3-8 中的三条线段：\(s_1:(0,0)\to(4,3)\)（\(y=\tfrac34x\)），\(s_2:(0,3)\to(4,0)\)（\(y=3-\tfrac34x\)），\(s_3:(1,0)\to(1,4)\)（竖直线 \(x=1\)）。初始事件队列 \(Q\) 含 6 个端点事件；按 \((x,y,L<I<R)\) 排序后逐步执行，过程见表 3-3。

**表 3-3 三条线段的 Bentley-Ottmann 事件执行过程（\(\mathcal{L}\) 自下而上列出）**

| 步骤 | 当前事件 | 对 \(\mathcal{L}\) 的操作与相邻检查 | 操作后的 \(\mathcal{L}\) | 新入队交点 |
| :--- | :--- | :--- | :--- | :--- |
| 1 | \(L(s_1)\) 于 \((0,0)\) | 插入 \(s_1\)，无邻居 | \([s_1]\) | — |
| 2 | \(L(s_2)\) 于 \((0,3)\) | 插入 \(s_2\)；查下邻 \((s_2,s_1)\) | \([s_1,s_2]\) | \(I_3(2,1.5)\) |
| 3 | \(L(s_3)\) 于 \((1,0)\) | 插入 \(s_3\)（\(x=1\) 处 \(y=0\) 最低）；查上邻 \((s_3,s_1)\) | \([s_3,s_1,s_2]\) | \(I_1(1,0.75)\) |
| 4 | \(I_1(s_3,s_1)\) 于 \((1,0.75)\) | 记录 \(I_1\)，交换 \(s_3\leftrightarrow s_1\)；查 \(s_3\) 的新上邻 \((s_3,s_2)\) | \([s_1,s_3,s_2]\) | \(I_2(1,2.25)\) |
| 5 | \(I_2(s_3,s_2)\) 于 \((1,2.25)\) | 记录 \(I_2\)，交换 \(s_3\leftrightarrow s_2\)；查 \(s_2\) 的新下邻 \((s_2,s_1)\)，交点 \(I_3\) 已在队中，去重 | \([s_1,s_2,s_3]\) | —（\(I_3\) 已入队） |
| 6 | \(I_3(s_2,s_1)\) 于 \((2,1.5)\) | 记录 \(I_3\)，交换 \(s_2\leftrightarrow s_1\)；新相邻对无前方交点 | \([s_2,s_1,s_3]\) | — |
| 7 | \(R(s_2)\) 于 \((4,0)\) | 删除 \(s_2\)（最下端），无新相邻对 | \([s_1,s_3]\) | — |
| 8 | \(R(s_1)\) 于 \((4,3)\) | 删除 \(s_1\)，无新相邻对 | \([s_3]\) | — |
| 9 | \(R(s_3)\) 于 \((4,4)\) | 删除 \(s_3\)，队列清空，算法结束 | \([\,]\) | — |

下面把每一步的判定依据展开说明：

- **步骤 1—2**：扫描线到达 \(x=0\)。先处理 \((0,0)\) 的左端点事件（同 \(x\) 时 \(y\) 小者优先），\(s_1\) 进入 \(\mathcal{L}\)，尚无邻居可检。再处理 \((0,3)\) 的左端点事件，\(s_2\) 插到 \(s_1\) 上方；新相邻对 \((s_1,s_2)\) 由式 (3-11) 解得交点 \((2,1.5)\)，位于当前事件点之后，故 \(I_3\) 入队。此时 \(Q\) 除剩余端点外多了 1 个交点事件。
- **步骤 3**：扫描线到达 \(x=1\)。\((1,0)\) 是 \(s_3\) 的左端点，按 \(L<I<R\) 的优先级先于 \(y=0.75\) 处的交点事件执行。在 \(x=1\) 处 \(y_{s_3}=0<y_{s_1}=0.75<y_{s_2}=2.25\)，故 \(s_3\) 插入到最下方，\(\mathcal{L}=[s_3,s_1,s_2]\)。检查上邻 \((s_3,s_1)\) 得 \(I_1(1,0.75)\)；因 \(x\) 相同而 \(y=0.75>0\)，字典序仍在当前点之后，\(I_1\) 入队。
- **步骤 4**：弹出 \(I_1(1,0.75)\)，输出第一个交点。此刻 \(s_3\) 与 \(s_1\) 在扫描线上同高，交换次序后 \(\mathcal{L}=[s_1,s_3,s_2]\)。交换只可能创造新的相邻关系：\(s_1\) 的下方为空，\(s_3\) 的新上邻是 \(s_2\)，检查 \((s_3,s_2)\) 得 \(I_2(1,2.25)\) 并入队。注意没有去检查 \((s_1,s_2)\)——它们已不相邻，若每步都做两两检查就会退化为暴力法。
- **步骤 5**：弹出 \(I_2(1,2.25)\)，输出第二个交点，交换 \(s_3\leftrightarrow s_2\) 得 \(\mathcal{L}=[s_1,s_2,s_3]\)。检查新相邻对 \((s_2,s_1)\) 再次得到 \((2,1.5)\)，由于该点已在 \(Q\) 中（程序中的 `seen` 集合），不再重复入队——这正是相邻性引理保证的"每个交点终会被发现"的冗余体现。
- **步骤 6**：弹出 \(I_3(2,1.5)\)，输出第三个交点，交换 \(s_2\leftrightarrow s_1\) 得 \([s_2,s_1,s_3]\)。\(s_1\) 与 \(s_3\) 的延长线交点在 \(x=8\)，不在线段范围内；\(s_2\) 的下方与 \(s_3\) 的上方均无线段，故无新事件。
- **步骤 7—9**：扫描线到达 \(x=4\)，按 \(y\) 由低到高依次弹出 \(R(s_2)\)、\(R(s_1)\)、\(R(s_3)\)，逐一从 \(\mathcal{L}\) 删除。每次删除产生的新相邻对要么不存在、要么已在扫描线左侧，因此没有新交点。\(Q\) 清空，输出共 3 个交点：\((1,0.75)\)、\((1,2.25)\)、\((2,1.5)\)，与暴力逐对计算的结果完全一致。

**（7）退化情形与工程要点**

上述相邻性引理的证明与程序 3-6 的事件调度基于**一般位置假设**：任意三条线段不共点、交点不落在第三条线段上、无共线重合、无竖直线段。程序 3-6 用 \(c+\varepsilon\) 处的 \(y\) 值作排序键，已能正确处理端点接触等常见情形（在 200 组一般位置随机线段上与暴力法结果完全一致），但完全退化的多线共点仍须按下述方法特殊处理。

1. **竖直线段**：规范化使 \(x_{\text{start}}=x_{\text{end}}\) 时按 \(y\) 升序排列，与字典序扫描一致；程序 3-6 的 `y_at` 已处理该情形。
2. **共线重合**：式 (3-11) 分母为零，两条线段可能重合为一段区间而非单个交点。此时不能只返回一个点，需把重叠区间作为特殊输出；程序 3-6 为简洁起见跳过此情形，工程实现（GEOS、JTS）会单独处理。
3. **三线及多线共点**：同一点连续触发多次交点事件，\(\mathcal{L}\) 中多条线段在同一点交换，容易导致顺序二义性。标准解法是**符号扰动（symbolic perturbation）**：给每条线段赋予无穷小编号，以"哪条线段的编号更小"打破平局，从而保证任意两条线段的相对次序唯一。
4. **浮点误差**：交点坐标由除法得到，两条本应相等的交点坐标可能相差 \(10^{-15}\)。程序 3-6 用 `round(..., 8)` 去重，生产代码宜采用有理数运算或带容差的稳健谓词（如 Shewchuk 的自适应精确谓词）。

要达到式 (3-12) 的理论复杂度，须把程序中的列表活动集替换为平衡搜索树（在每个结点维护子树大小以支持 \(O(\log n)\) 的前驱、后继和按序交换）；事件调度逻辑不变，生产实现可参照 GEOS、JTS 的扫描线模块。

### 3.2.4 点—面判定：射线法与夹角之和法

点 \(P\) 与多边形 \(A\) 的拓扑关系仅由 \(I(P)\cap I(A)\) 与 \(I(P)\cap B(A)\) 两格决定：\(0\) 且 \(F\) 为 `Within`（点在内部），\(F\) 且 \(0\) 为 `Touches`（点在边界），两格皆 \(F\) 为 `Disjoint`（点在外部）。因此实现时须**先判边界、再判内外**，先用程序 3-4 的 `is_collinear_with_segment` 对每条边检查，再运行下面的射线法或夹角之和法。

**数学原理**：若尔当曲线定理指出，一条连续闭合曲线将平面分为内部与外部。从待测点引一条射线，若与多边形边界的交点数为奇数，则点在内部；偶数则在外部。

**交点计算**：设边端点为 \(P_1(x_1, y_1)\)、\(P_2(x_2, y_2)\)，射线为水平线 \(y = y_P\)。由直线方程得交点横坐标：

\[
x_{int} = x_1 + (y_P - y_1)\frac{x_2 - x_1}{y_2 - y_1}
\]

若 \(x_{int} > x_P\)，则该边与射线在待测点右侧相交，计数加一。

**边界处理**：射线穿过顶点或与边共线时，朴素计数会产生重复或遗漏。标准做法是采用“左闭右开”原则，仅当 `(p1[1] > y) != (p2[1] > y)` 成立时计算交点。这一条件保证每条与射线相交的边只被计数一次，顶点被归入恰好一侧。可先用多边形外接矩形快速排除显然在外部的点，再对可能与射线相交的边（两端点位于射线两侧且位于待判点右侧）计算交点横坐标，减少除法次数。

![图 3-9 射线法穿过顶点时的特殊情况处理](images/ch03_s059_image76_png.png)

**程序 3-7 射线法判断点是否在多边形内（左闭右开规则）**

```python
def point_in_polygon_ray(p, polygon):
    """polygon: 闭合或不闭合的顶点序列 [(x,y), ...]；边界点另作判断"""
    x, y = p
    inside = False
    n = len(polygon)
    for i in range(n):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % n]
        # 左闭右开：仅当射线 y 严格夹在两端点 y 之间时计数，避免顶点重复计
        if (y1 > y) != (y2 > y):
            x_int = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if x_int > x:             # 交点位于待测点右侧
                inside = not inside
    return inside

if __name__ == '__main__':
    sq = [(0, 0), (4, 0), (4, 4), (0, 4)]
    print(point_in_polygon_ray((2, 2), sq))    # True
    print(point_in_polygon_ray((5, 2), sq))    # False
```

**逐步讲解**：

1. 从待测点 \(P\) 向 \(+x\) 方向引水平射线，初始化 `inside = False`，表示已穿过的交点数为偶数。
2. 遍历多边形每条边 \((P_i,P_{i+1})\)，用 `(y1 > y) != (y2 > y)` 判断该边是否跨越射线所在高度，且按"上端闭、下端开"把共享顶点只归给其中一条边，避免射线穿过顶点时重复或漏计。
3. 对跨越的边，由直线插值求交点横坐标 \(x_{\text{int}}\)（本节正文公式）；只有 \(x_{\text{int}}>x\) 即交点确在 \(P\) 右侧时，才把奇偶性取反。
4. 遍历结束后 `inside` 即为所求：True 表示奇数次穿越（内部），False 表示偶数次（外部）。若需把边界点判为"在边上"，可先调用程序 3-4 的 `is_collinear_with_segment` 对每条边检查；复杂度均为 \(O(n)\)。

**2. 夹角之和法（绕数法）**

除 3.2.3 的射线法外，还可计算待判点 \(P\) 与多边形各相邻顶点连线所成夹角之和 \(\sum \alpha_i\)：

- 若 \(\sum\alpha_i = 0\)，则 \(P\) 在多边形外部；
- 若 \(\sum\alpha_i = 2\pi\)，则 \(P\) 在多边形内部（边界情形需单独判断）。

每个夹角可由两方向向量的点积与叉积配合 `atan2` 求得，即 \(\alpha_i=\operatorname{atan2}(|\vec{u}\times\vec{v}|,\ \vec{u}\cdot\vec{v})\)，从而避免 `acos` 的象限歧义。与射线法相比，夹角之和法计算量较大（每个顶点需一次三角函数运算），但原理直观。

**程序 3-8 夹角之和法判断点是否在多边形内**

```python
import math

def point_in_polygon_angle(p, polygon, eps=1e-9):
    """利用有向转角之和判定：内部 ±2π，外部 0"""
    total = 0.0
    n = len(polygon)
    for i in range(n):
        a = (polygon[i][0] - p[0], polygon[i][1] - p[1])
        b = (polygon[(i + 1) % n][0] - p[0], polygon[(i + 1) % n][1] - p[1])
        # 有符号夹角 ∈ (-π, π]，同时用叉积与点积避免 acos 的象限歧义
        ang = math.atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1])
        total += ang
    return abs(total) > math.pi          # 2π 判内部，0 判外部

if __name__ == '__main__':
    sq = [(0, 0), (4, 0), (4, 4), (0, 4)]
    print(point_in_polygon_angle((2, 2), sq))            # True
```

**逐步讲解**：

1. 把待测点 \(P\) 平移到原点，对每条边的两端点构造向量 \(\vec u=P_i-P\)、\(\vec v=P_{i+1}-P\)。
2. 用 `atan2(叉积, 点积)` 一次求出从 \(\vec u\) 到 \(\vec v\) 的**有符号**夹角 \(\alpha_i\in(-\pi,\pi]\)：叉积定符号（左转为正、右转为负），点积定余弦大小，从而避免 `acos` 丢失方向信息。
3. 按多边形顶点顺序累加 \(\sum\alpha_i\)。由绕数定理，\(P\) 在内部时绕行一周得 \(\pm2\pi\)，在外部时正负转角相消得 \(0\)。
4. 只需判断 \(|{\sum\alpha_i}|>\pi\) 即可区分内部与外部。与射线法相比，每边多一次 `atan2` 调用，故开销更大，但对顶点穿越不敏感、原理更直观；\(P\) 落在边上时 `atan2` 会出现 \(\pm\pi\)，需先单独判边界。

### 3.2.5 综合关系判别：由基础谓词拼出九交矩阵

前面四小节给出的谓词，各自只负责九交矩阵中的一个或几个单元。把它们的判定结果装配起来，就能得到完整的 9 位 DE-9IM 编码，并由表 3-2 反查出命名关系（表 3-4）。

**表 3-4 3.2 节基础谓词与九交矩阵单元的对应**

| 矩阵单元 | 几何含义 | 所用基础谓词 |
| :--- | :--- | :--- |
| \(\dim(I(A)\cap I(B))\) | 两部分内部是否重叠及重叠维数 | 叉积定侧（程序 3-4）、点—线距离（程序 3-2）、线段求交（程序 3-5）、射线法/夹角之和法（程序 3-7、3-8） |
| \(\dim(I(A)\cap B(B))\)、\(\dim(B(A)\cap I(B))\) | 一方内部是否触及另一方边界 | `is_collinear_with_segment`、线段求交、射线法边界判定 |
| \(\dim(B(A)\cap B(B))\) | 边界相交（中心格） | 线段求交（式 (3-11)）、Bentley–Ottmann（程序 3-6） |
| \(\dim(I(A)\cap E(B))\)、\(\dim(B(A)\cap E(B))\) | \(A\) 的内部/边界落在 \(B\) 之外的部分 | 补集恒等式 \(E(B)\cap X=X\setminus\overline{B}\) |
| \(\dim(E(A)\cap I(B))\)、\(\dim(E(A)\cap B(B))\) | \(B\) 的内部/边界落在 \(A\) 之外的部分 | 补集恒等式 \(E(A)\cap X=X\setminus\overline{A}\) |
| \(\dim(E(A)\cap E(B))\) | 二者之外的公共区域 | 有界几何恒为 2 |

其中含外部 \(E\) 的四个单元无须另写几何求交算法，可由集合差直接换算出：

\[
E(A)\cap I(B)=I(B)\setminus\overline{A},\qquad
E(A)\cap B(B)=B(B)\setminus\overline{A},\qquad
\dim\bigl(E(A)\cap E(B)\bigr)=2,
\]

这里 \(\overline{A}=I(A)\cup B(A)\) 为 \(A\) 的闭包。例如点 \(P\) 落在折线 \(L\) 的内部时，\(E(P)\cap I(L)\) 是去掉 \(P\) 后的开折线，维度仍为 \(1\)；\(E(P)\cap B(L)\) 是 \(L\) 的两个端点，维度为 \(0\)，故编码为 `0FFFFF102`，命中 `Within` 与 `Intersects`。若 \(P\) 恰在 \(L\) 的端点上，则 \(I(P)\cap I(L)=F\)、\(I(P)\cap B(L)=0\)，编码变为 `F0FFFF102`，关系转为 `Touches`。可见九交矩阵对"内点接触"与"端点接触"的区分是自动完成的。

程序 3-9 把上述谓词组织为一个完整的教学版判别器，支持简单点、简单非闭合折线与简单多边形（可带洞）；采用纯二维平面假设（不涉及三维坐标），且要求几何**非退化**（无重复点、无零长线段、折线不自交且首尾不重合、多边形环不自交）。退化几何（零长线段、自交折线、重复顶点）与浮点容差处理需借助 GEOS/JTS 的稳健谓词，但矩阵装配与模式匹配的逻辑完全一致。

**程序 3-9 由基础谓词计算九交编码并判定八种命名关系**

```python
# -*- coding: utf-8 -*-
"""程序 3-9：由 3.2 节基础谓词拼出完整 DE-9IM 九交矩阵并判定命名关系。
仅用 Python 标准库；支持简单点、简单折线、简单多边形（可带洞）。
"""
import math

EPS = 1e-9
DIM = ('F', '0', '1', '2')          # 用下标 0..3 表示空、点、线、面

# OGC SFS / ISO 19125-1 命名关系的 DE-9IM 模式（按维度适用性选用）
PATTERNS = {
    'Disjoint':   ('FF*FF****',),
    'Equals':     ('T*F**FFF*',),
    'Touches':    ('FT*******', 'F**T*****', 'F***T****'),
    'Within':     ('T*F**F***',),
    'Contains':   ('T*****FF*',),
    'Overlaps':   ('T*T***T**', '1*T***T**'),
    'Crosses':    ('T*T******', 'T*****T**', '0********'),
    'Intersects': ('T********', '*T*******', '***T*****', '****T****'),
}
DIM_OF = {'point': 0, 'line': 1, 'polygon': 2}

def cross2(ux, uy, vx, vy):
    return ux * vy - uy * vx

def on_segment(p, a, b, closed_a=True, closed_b=True, eps=EPS):
    """点 p 是否落在 AB 上，端点是否计入由 closed_a / closed_b 控制"""
    ux, uy = b[0] - a[0], b[1] - a[1]
    wx, wy = p[0] - a[0], p[1] - a[1]
    if abs(cross2(ux, uy, wx, wy)) > eps * max(1.0, math.hypot(ux, uy)):
        return False
    den = ux * ux + uy * uy
    if den < eps * eps:
        return math.hypot(wx, wy) <= eps
    t = (wx * ux + wy * uy) / den
    lo = -eps if closed_a else eps
    hi = 1 + eps if closed_b else 1 - eps
    return lo <= t <= hi

def seg_seg_dim(a, b, ca, cb, c, d, cc, cd, eps=EPS):
    """两条（可开可闭）线段交集的维度：返回 0/1/2(F) 的字符"""
    ux, uy = b[0] - a[0], b[1] - a[1]
    vx, vy = d[0] - c[0], d[1] - c[1]
    wx, wy = c[0] - a[0], c[1] - a[1]
    den = cross2(ux, uy, vx, vy)
    lu, lv = math.hypot(ux, uy), math.hypot(vx, vy)
    tol = eps * max(1.0, lu, lv)
    if abs(den) <= tol:
        # 平行：只有共线且投影区间有正长度重叠才是 1 维
        if abs(cross2(ux, uy, wx, wy)) > tol:
            return 'F'
        if lu < eps or lv < eps:
            return 'F'
        den2 = ux * ux + uy * uy
        t0 = (wx * ux + wy * uy) / den2
        t1 = ((d[0] - a[0]) * ux + (d[1] - a[1]) * uy) / den2
        q0, q1 = min(t0, t1), max(t0, t1)
        lo = max(q0, 0.0 if ca else eps / lu)
        hi = min(q1, 1.0 if cb else 1.0 - eps / lu)
        lo = max(lo, 0.0)
        hi = min(hi, 1.0)
        if (hi - lo) * lu > eps:
            return '1'
        # 端点接触：接触点须同时属于两条（开/闭）线段
        if hi >= lo - eps / lu and (ca or lo > 0) and (cb or hi < 1) \
                and (cc or q0 < 0) and (cd or q1 > 1):
            return '0'
        return 'F'
    t = cross2(wx, wy, vx, vy) / den
    u = cross2(wx, wy, ux, uy) / den
    ok_t = (-eps if ca else eps) <= t <= (1 + eps if cb else 1 - eps)
    ok_u = (-eps if cc else eps) <= u <= (1 + eps if cd else 1 - eps)
    return '0' if (ok_t and ok_u) else 'F'

def point_in_ring(p, ring, eps=EPS):
    """射线法（左闭右开）：严格在环内为 True，环上为 False"""
    x, y = p
    inside = False
    n = len(ring)
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        if on_segment(p, (x1, y1), (x2, y2), eps=eps):
            return False
        if (y1 > y) != (y2 > y):
            if x1 + (y - y1) * (x2 - x1) / (y2 - y1) > x:
                inside = not inside
    return inside

def _parts(geom):
    """把简单几何拆成 (内部部件, 边界部件)。
    部件：('pt', p) 或 ('seg', a, b, closed_a, closed_b) 或 ('poly', ring_list)
    """
    kind, data = geom['type'], geom['coords']
    if kind == 'point':
        return [('pt', data)], []
    if kind == 'line':
        n = len(data)
        ib, bb = [], []
        for i in range(n - 1):
            ib.append(('seg', data[i], data[i + 1], i > 0, i < n - 2))
        bb = [('pt', data[0]), ('pt', data[-1])]
        return ib, bb
    if kind == 'polygon':
        rings = data
        return [('poly', rings)], [('seg', r[i], r[i + 1], True, True)
                                     for r in rings for i in range(len(r) - 1)]
    raise ValueError(kind)

def in_poly_interior(p, rings, eps=EPS):
    return point_in_ring(p, rings[0], eps) and all(
        not point_in_ring(p, h, eps) for h in rings[1:])

def in_poly_closed(p, rings, eps=EPS):
    for r in rings:
        for i in range(len(r) - 1):
            if on_segment(p, r[i], r[i + 1], eps=eps):
                return True
    return in_poly_interior(p, rings, eps)

def seg_in_poly_dim(a, b, ca, cb, rings, eps=EPS):
    """线段落在多边形开内部的维度（正长度→1，否则 F）"""
    ts = sorted(set([0.0] + _cut_params(a, b, ca, cb,
                                       {'type': 'polygon', 'coords': rings}, eps) + [1.0]))
    lu = math.hypot(b[0] - a[0], b[1] - a[1])
    for t0, t1 in zip(ts, ts[1:]):
        if (t1 - t0) * lu <= eps:
            continue
        tm = (t0 + t1) / 2
        pm = (a[0] + tm * (b[0] - a[0]), a[1] + tm * (b[1] - a[1]))
        if in_poly_interior(pm, rings, eps):
            return '1'
    return 'F'

def poly_interior_minus_poly_dim(rings_a, rings_b, eps=EPS):
    """多边形 A 的开内部减去 B 的闭包的维度：A 内存在 B 外点则 2，否则 F"""
    xs = [p[0] for p in rings_a[0]]
    ys = [p[1] for p in rings_a[0]]
    cands = [((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)]
    for r in rings_a:
        cands.extend(r[:-1])
        for i in range(len(r) - 1):
            mx, my = (r[i][0] + r[i + 1][0]) / 2, (r[i][1] + r[i + 1][1]) / 2
            cands += [(mx + 1e-4, my), (mx - 1e-4, my), (mx, my + 1e-4), (mx, my - 1e-4)]
    for p in cands:
        if in_poly_interior(p, rings_a, eps) and not in_poly_closed(p, rings_b, eps):
            return '2'
    for r in rings_b:
        for i in range(len(r) - 1):
            if seg_in_poly_dim(r[i], r[i + 1], True, True, rings_a, eps) == '1':
                return '2'
    return 'F'

def _pair_dim(p, q, eps=EPS):
    """两个内部/边界部件交集的维度"""
    tp, tq = p[0], q[0]
    if tp == 'pt' and tq == 'pt':
        return '0' if math.hypot(p[1][0] - q[1][0], p[1][1] - q[1][1]) <= eps else 'F'
    if tp == 'pt' and tq == 'seg':
        return '0' if on_segment(p[1], q[1], q[2], q[3], q[4], eps) else 'F'
    if tp == 'seg' and tq == 'pt':
        return '0' if on_segment(q[1], p[1], p[2], p[3], p[4], eps) else 'F'
    if tp == 'seg' and tq == 'seg':
        return seg_seg_dim(p[1], p[2], p[3], p[4], q[1], q[2], q[3], q[4], eps)
    if tp == 'poly' and tq == 'pt':
        return '0' if in_poly_interior(q[1], p[1], eps) else 'F'
    if tp == 'pt' and tq == 'poly':
        return '0' if in_poly_interior(p[1], q[1], eps) else 'F'
    if tp == 'poly' and tq == 'seg':
        return seg_in_poly_dim(q[1], q[2], q[3], q[4], p[1], eps)
    if tp == 'seg' and tq == 'poly':
        return seg_in_poly_dim(p[1], p[2], p[3], p[4], q[1], eps)
    if tp == 'poly' and tq == 'poly':
        return poly_interiors_overlap(p[1], q[1], eps)
    return 'F'

def _maxdim(dims):
    return max(dims, key=lambda d: DIM.index(d)) if dims else 'F'

def _in_closure(p, geom, eps=EPS):
    """点 p 是否属于几何 geom 的闭包 I∪B"""
    kind, data = geom['type'], geom['coords']
    if kind == 'point':
        return math.hypot(p[0] - data[0], p[1] - data[1]) <= eps
    if kind == 'line':
        return any(on_segment(p, data[i], data[i + 1], eps=eps)
                   for i in range(len(data) - 1))
    return in_poly_closed(p, data, eps)

def _segments_of(geom):
    """几何的 1D 支撑线段集合（含多边形各环）"""
    kind, data = geom['type'], geom['coords']
    if kind == 'point':
        return []
    if kind == 'line':
        return [(data[i], data[i + 1]) for i in range(len(data) - 1)]
    return [(r[i], r[i + 1]) for r in data for i in range(len(r) - 1)]

def _cut_params(a, b, ca, cb, geom, eps=EPS):
    """线段 AB 被 geom 闭包切开的参数集合"""
    ts = set()
    if ca:
        ts.add(0.0)
    if cb:
        ts.add(1.0)
    ux, uy = b[0] - a[0], b[1] - a[1]
    lu = math.hypot(ux, uy)
    if lu < eps:
        return []
    den2 = ux * ux + uy * uy
    den2 = ux * ux + uy * uy
    # 与 geom 各支撑线段的交点参数；共线时取端点投影以切出重叠区间
    for c, d in _segments_of(geom):
        vx, vy = d[0] - c[0], d[1] - c[1]
        wx, wy = c[0] - a[0], c[1] - a[1]
        den = cross2(ux, uy, vx, vy)
        if abs(den) <= eps * max(1.0, lu, math.hypot(vx, vy)):
            if abs(cross2(ux, uy, wx, wy)) <= eps * lu:
                for p in (c, d):
                    if on_segment(p, a, b, eps=eps):
                        ts.add(max(0.0, min(1.0, ((p[0] - a[0]) * ux + (p[1] - a[1]) * uy) / den2)))
            continue
        t = cross2(wx, wy, vx, vy) / den
        u = cross2(wx, wy, ux, uy) / den
        if -eps <= t <= 1 + eps and -eps <= u <= 1 + eps:
            ts.add(max(0.0, min(1.0, t)))
    # 孤立点（点几何、折线端点）在 AB 上的投影参数
    pts = [geom['coords']] if geom['type'] == 'point' else (
        [geom['coords'][0], geom['coords'][-1]] if geom['type'] == 'line' else [])
    for p in pts:
        if on_segment(p, a, b, eps=eps):
            ts.add(max(0.0, min(1.0, ((p[0] - a[0]) * ux + (p[1] - a[1]) * uy) / den2)))
    return sorted(ts)

def poly_interiors_overlap(rings_a, rings_b, eps=EPS):
    """两个多边形的开内部是否有二维重叠（返回 '2' 或 'F'）"""
    def candidates(rings):
        xs = [v[0] for v in rings[0]]
        ys = [v[1] for v in rings[0]]
        pts = [((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)]
        for r in rings:
            pts.extend(r[:-1])
            for i in range(len(r) - 1):
                mx, my = (r[i][0] + r[i + 1][0]) / 2, (r[i][1] + r[i + 1][1]) / 2
                pts += [(mx + 1e-4, my), (mx - 1e-4, my),
                        (mx, my + 1e-4), (mx, my - 1e-4)]
        return pts
    for p in candidates(rings_a):
        if in_poly_interior(p, rings_a, eps) and in_poly_interior(p, rings_b, eps):
            return '2'
    for p in candidates(rings_b):
        if in_poly_interior(p, rings_b, eps) and in_poly_interior(p, rings_a, eps):
            return '2'
    for ra, rb in ((rings_a, rings_b), (rings_b, rings_a)):
        for r in ra:
            for i in range(len(r) - 1):
                if seg_in_poly_dim(r[i], r[i + 1], True, True, rb, eps) == '1':
                    return '2'
    return 'F'

def _parts_minus_geom(parts, geom, eps=EPS):
    """一组部件减去 geom 闭包后的最大维度（用于计算含 E 的三格）"""
    out = []
    for p in parts:
        if p[0] == 'pt':
            out.append('F' if _in_closure(p[1], geom, eps) else '0')
        elif p[0] == 'seg':
            a, b, ca, cb = p[1], p[2], p[3], p[4]
            lu = math.hypot(b[0] - a[0], b[1] - a[1])
            ts = _cut_params(a, b, ca, cb, geom, eps)
            bounds = sorted(set([0.0] + ts + [1.0]))
            samples = [(t0 + t1) / 2 for t0, t1 in zip(bounds, bounds[1:])
                       if (t1 - t0) * lu > eps]
            outside = any(not _in_closure(
                (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])), geom, eps)
                for t in samples)
            out.append('1' if outside else 'F')
        elif p[0] == 'poly':
            if geom['type'] == 'polygon':
                out.append(poly_interior_minus_poly_dim(p[1], geom['coords'], eps))
            else:
                out.append('2')       # 开面域减去 1D/0D 集仍为 2D
    return _maxdim(out)

def de9im(a, b, eps=EPS):
    """返回 9 位 DE-9IM 编码字符串（按行：II,IB,IE,BI,BB,BE,EI,EB,EE）"""
    ia, ba = _parts(a)
    ib, bb = _parts(b)
    cell = lambda P, Q: _maxdim([_pair_dim(p, q, eps) for p in P for q in Q]) if P and Q else 'F'
    ii, ib_, bi, bb_ = cell(ia, ib), cell(ia, bb), cell(ba, ib), cell(ba, bb)
    ie = _parts_minus_geom(ia, b, eps)
    ei = _parts_minus_geom(ib, a, eps)
    be = _parts_minus_geom(ba, b, eps)
    eb = _parts_minus_geom(bb, a, eps)
    return ii + ib_ + ie + bi + bb_ + be + ei + eb + '2'

def matches(code, pattern):
    return all(c == '*' or c == 'T' and p != 'F' or c == p
               for c, p in zip(pattern, code))

def named_relations(a, b, eps=EPS):
    """按 OGC 维度适用性返回 9 位编码与命中的命名关系"""
    code = de9im(a, b, eps)
    da, db = DIM_OF[a['type']], DIM_OF[b['type']]
    hit = lambda name, pats: any(matches(code, p) for p in pats)
    names = [n for n in ('Disjoint', 'Equals', 'Touches', 'Within', 'Contains', 'Intersects')
             if hit(n, PATTERNS[n])]
    if da == db:
        # Overlaps 仅定义于同维：线—线须 1 维重叠，其余用 T*T***T**
        if hit('Overlaps', (PATTERNS['Overlaps'][1],) if da == 1
               else (PATTERNS['Overlaps'][0],)):
            names.append('Overlaps')
    # Crosses 适用于点—线/点—面/线—面（低维对高维 T*T******，
    # 高维对低维 T*****T**）与线—线（交集为 0 维 0********）
    if da != db or da == db == 1:
        cp = PATTERNS['Crosses'][0] if da < db else (
            PATTERNS['Crosses'][1] if da > db else PATTERNS['Crosses'][2])
        if hit('Crosses', (cp,)):
            names.append('Crosses')
    order = ('Disjoint', 'Equals', 'Touches', 'Within', 'Contains', 'Overlaps', 'Crosses', 'Intersects')
    return code, [n for n in order if n in names]

if __name__ == '__main__':
    PT = lambda x, y: {'type': 'point', 'coords': (x, y)}
    LN = lambda *pts: {'type': 'line', 'coords': list(pts)}
    PY = lambda *rings: {'type': 'polygon', 'coords': [list(r) for r in rings]}
    sq = [(0, 0), (4, 0), (4, 4), (0, 4), (0, 0)]
    sq2 = [(4, 0), (8, 0), (8, 4), (4, 4), (4, 0)]
    cases = [
        ('点—线：端点接触', PT(0, 0), LN((0, 0), (4, 0))),
        ('点—线：在线内部', PT(2, 0), LN((0, 0), (4, 0))),
        ('线—线：内部穿越', LN((0, 2), (4, 2)), LN((2, 0), (2, 4))),
        ('线—线：部分共线', LN((0, 0), (4, 0)), LN((2, 0), (6, 0))),
        ('点—面：内部', PT(2, 2), PY(sq)),
        ('点—面：边界', PT(0, 2), PY(sq)),
        ('面—面：相邻', PY(sq), PY(sq2)),
        ('面—面：重叠', PY(sq), PY([(2, 2), (6, 2), (6, 6), (2, 6), (2, 2)])),
        ('面—面：分离', PY(sq), PY([(9, 9), (10, 9), (10, 10), (9, 10), (9, 9)])),
    ]
    for label, a, b in cases:
        code, names = named_relations(a, b)
        print('%-14s %s  %s' % (label, code, ','.join(names)))
```

**逐步讲解**：

1. `_parts` 把点、线、面拆成"内部部件"与"边界部件"：点只有一个 0 维内部点、边界为空；折线的内部是逐段开线段（首段排除起点、末段排除终点），边界为两个端点；多边形的内部是带洞环系围成的 2 维开区域，边界为全部环的边。
2. `_pair_dim` 处理任意两类部件的求交维度：点与点/线段、线段与线段（共线重叠记 \(1\)，孤立交点记 \(0\)）、点与面（严格在环内记 \(0\)）、线段与面（有正长度落在开内部记 \(1\)）、面与面（`poly_interiors_overlap` 判断是否存在二维重叠）。这正是程序 3-4、3-5、3-7 的组合推广。
3. 前四格 \(\dim(I/I), \dim(I/B), \dim(B/I), \dim(B/B)\) 由 `_maxdim` 对所有部件对取最大维度得到；例如面—面相邻的共享边给出 `1`，故中心格 `BB=1`。
4. 含 \(E\) 的格子由 `_parts_minus_geom` 计算：先以 `_cut_params` 把线段按对方闭包切开，再逐段取中点检验是否落在对方闭包之外；有正长度在外则为 \(1\)，全在外则为点或面自身的维度。避免了直接表示无界外部集合。
5. `de9im` 按行优先拼接 9 个字符，`matches` 实现式 (3-9) 的 \(T/*\) 通配匹配，`named_relations` 再按表 3-2 的维度适用性筛出命名关系——特别地，`Overlaps` 仅对同维判定，`Crosses` 按低维对高维、高维对低维、线—线分别选用模式，防止把 `0********` 误套到点—线组合上。
6. 程序末尾的 9 组算例覆盖点—线、线—线、点—面、面—面，输出的 9 位编码与 OGC/GEOS/JTS/PostGIS 标准实现一致。对非退化简单几何随机生成 400 组点、线、面组合与 Shapely 的 `relate()` 对照，编码与八种命名关系全部吻合。

**表 3-5 程序 3-9 九组算例的 DE-9IM 编码与命名关系**

| 算例 | DE-9IM 编码 | 命中关系 |
| :--- | :--- | :--- |
| 点—线：端点接触 | `F0FFFF102` | `Touches`, `Intersects` |
| 点—线：在线内部 | `0FFFFF102` | `Within`, `Intersects` |
| 线—线：内部穿越 | `0F1FF0102` | `Crosses`, `Intersects` |
| 线—线：部分共线 | `1010F0102` | `Overlaps`, `Intersects` |
| 点—面：内部 | `0FFFFF212` | `Within`, `Intersects` |
| 点—面：边界 | `F0FFFF212` | `Touches`, `Intersects` |
| 面—面：相邻（共享整边） | `FF2F11212` | `Touches`, `Intersects` |
| 面—面：部分重叠 | `212101212` | `Overlaps`, `Intersects` |
| 面—面：分离 | `FF2FF1212` | `Disjoint` |

表 3-5 中面—面重叠的 `212101212` 正是 PostGIS 文档给出的标准示例编码：\(I(A)\cap I(B)=2\) 表示交集为面，\(I(A)\cap B(B)=1\) 与 \(B(A)\cap I(B)=0\) 反映一个多边形的边界穿过另一个的内部并交于角点，\(B(A)\cap B(B)=1\) 表示边界有共线段。由此顺理成章地过渡到 3.3.1 节：九交模型只告诉我们 \(\dim(I(A)\cap I(B))=2\)，而叠加分析需要进一步把这块二维交集区域的边界坐标实际求出来。

**案例 3-1 一个字符串就能定位错误：DE-9IM 在质检中的用法**

PostGIS 的 `ST_Relate(a, b)` 返回 9 个字符的模式串，例如 `'FF2F11212'`，每一位对应“内部/边界/外部”两两求交所得集合的维度（`F` 表示空集）。质检规则于是可以直接写成模式：要求“地块之间不得重叠”，就断言任意两块地的模式串在内部—内部位置不为 `'2'`（二维交集即重叠）；要求“道路必须穿过行政区”，就断言内部—内部位置为 `'1'`。

工程实践中很少有人逐位读串，但**把业务规则翻译成模式串**这一步，是拓扑质检脚本可维护的关键：规则变化时只需改模式，不必重写几何代码。QGIS 的拓扑检查器与 ArcGIS 的拓扑规则，本质上都是对若干 DE-9IM 模式的批量断言。

## 3.3 拓扑运算

第 2 章讨论了拓扑型数据结构，它显式记录结点、弧段、多边形之间的邻接、关联与包含关系。建立这些拓扑表的目的是支撑空间分析。本节讨论基于拓扑关系的三类基本运算：多边形求交、叠加分析与缓冲区生成，并说明拓扑表在其中的作用。

### 3.3.1 多边形求交

多边形求交是叠加分析的核心操作：给定两个多边形 \(A\) 与 \(B\)，求它们的交集区域 \(A \cap B\)。

**基于拓扑表的求交思路**：若 \(A\) 与 \(B\) 的边界已按弧段组织，则求交不必逐边比较全部坐标，只需找出 \(A\) 与 \(B\) 的边界弧段之间的交点，再沿弧段追踪，将交点之间的弧段片段组合为交集区域的边界。

**算法步骤**：
1. 对 \(A\) 的每条边界弧段与 \(B\) 的每条边界弧段，求交点。设交点集合为 \(P\)。
2. 将交点插入所在弧段，把每条弧段切分为若干子弧段。
3. 对每个子弧段，判断其中点位于 \(A \cap B\) 的内部还是外部。
4. 保留位于内部的子弧段，按端点连接关系追踪，组成交集区域的闭合边界。

**复杂度的关键**：第 1 步若逐对比较弧段，复杂度为 \(O(n_A \times n_B)\)（\(n_A\)、\(n_B\) 分别为两多边形边界弧段数）。这正是空间索引（第 6 章）要解决的问题：先用 MBR 过滤掉不可能相交的弧段对，再对候选对做精确求交，可把平均复杂度降到接近 \(O(n_A + n_B + k)\)（\(k\) 为交点数）。这说明拓扑运算与空间索引是配合使用的：拓扑表提供弧段组织，空间索引提供快速过滤。

**程序 3-10 基于边界切分与中点判定的两多边形求交（教学版）**

```python
EPS = 1e-9

def cross2(ux, uy, vx, vy):
    return ux * vy - uy * vx

def seg_intersect_params(a, b, c, d):
    """返回两线段交点参数 (t, u)；平行或不相交返回 None"""
    ux, uy = b[0] - a[0], b[1] - a[1]
    vx, vy = d[0] - c[0], d[1] - c[1]
    wx, wy = c[0] - a[0], c[1] - a[1]
    den = cross2(ux, uy, vx, vy)
    if abs(den) < EPS:
        return None
    t = cross2(wx, wy, vx, vy) / den
    u = cross2(wx, wy, ux, uy) / den
    if -EPS <= t <= 1 + EPS and -EPS <= u <= 1 + EPS:
        return max(0.0, min(1.0, t)), max(0.0, min(1.0, u))
    return None

def point_in_polygon(p, poly):
    """射线法（左闭右开），poly 为不重复首点的顶点环"""
    x, y = p
    inside = False
    for i in range(len(poly)):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % len(poly)]
        if (y1 > y) != (y2 > y):
            if x1 + (y - y1) * (x2 - x1) / (y2 - y1) > x:
                inside = not inside
    return inside

def point_in_or_on_polygon(p, poly):
    """内部或落在边界上也算通过（交集边界的中点恰位于原多边形边界）"""
    if point_in_polygon(p, poly):
        return True
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        vx, vy = b[0] - a[0], b[1] - a[1]
        if (abs(cross2(vx, vy, p[0] - a[0], p[1] - a[1])) < EPS and
                min(a[0], b[0]) - EPS <= p[0] <= max(a[0], b[0]) + EPS and
                min(a[1], b[1]) - EPS <= p[1] <= max(a[1], b[1]) + EPS):
            return True
    return False

def key_pt(p):
    return (round(p[0], 7), round(p[1], 7))

def polygon_intersection(A, B):
    """返回 A ∩ B 的闭合边界环列表；无交集返回 []"""
    # 步骤 1：求两多边形边界的全部交点
    cuts = {'A': [set() for _ in A], 'B': [set() for _ in B]}
    for i, a in enumerate(A):
        a2 = A[(i + 1) % len(A)]
        for j, b in enumerate(B):
            b2 = B[(j + 1) % len(B)]
            r = seg_intersect_params(a, a2, b, b2)
            if r is not None:
                t, u = r
                pa = (a[0] + t * (a2[0] - a[0]), a[1] + t * (a2[1] - a[1]))
                pb = (b[0] + u * (b2[0] - b[0]), b[1] + u * (b2[1] - b[1]))
                cuts['A'][i].add(key_pt(pa))
                cuts['B'][j].add(key_pt(pb))
    # 步骤 2：按参数 t 把每条边切分成子弧段
    pieces = []
    for tag, poly in (('A', A), ('B', B)):
        n = len(poly)
        for i in range(n):
            p1, p2 = poly[i], poly[(i + 1) % n]
            dx, dy = p2[0] - p1[0], p2[1] - p1[1]
            ts = [0.0, 1.0]
            for kp in cuts[tag][i]:
                if abs(dx) >= abs(dy):
                    ts.append((kp[0] - p1[0]) / dx)
                else:
                    ts.append((kp[1] - p1[1]) / dy)
            ts = sorted(set(round(v, 9) for v in ts if -EPS <= v <= 1 + EPS))
            for t0, t1 in zip(ts[:-1], ts[1:]):
                if t1 - t0 > EPS:
                    q1 = (p1[0] + t0 * dx, p1[1] + t0 * dy)
                    q2 = (p1[0] + t1 * dx, p1[1] + t1 * dy)
                    pieces.append((q1, q2))
    # 步骤 3：保留中点同时位于 A、B 内部的子弧段
    kept = [(q1, q2) for q1, q2 in pieces
            if point_in_or_on_polygon(((q1[0] + q2[0]) / 2, (q1[1] + q2[1]) / 2), A)
            and point_in_or_on_polygon(((q1[0] + q2[0]) / 2, (q1[1] + q2[1]) / 2), B)]
    # 步骤 4：按端点连接追踪闭合边界
    adj = {}
    for q1, q2 in kept:
        adj.setdefault(key_pt(q1), []).append(key_pt(q2))
    rings, used = [], set()
    for start in list(adj):
        if (start, 0) in used or not adj.get(start):
            continue
        ring = [start]
        cur = start
        while True:
            nxts = [v for v in adj.get(cur, []) if (cur, v) not in used]
            if not nxts:
                break
            nxt = nxts[0]
            used.add((cur, nxt))
            ring.append(nxt)
            cur = nxt
            if cur == start:
                break
        if len(ring) >= 4:
            rings.append(ring)
    return rings

if __name__ == '__main__':
    A = [(0, 0), (4, 0), (4, 4), (0, 4)]
    B = [(2, 2), (6, 2), (6, 6), (2, 6)]
    print(polygon_intersection(A, B))
    # [[(2, 2), (4, 2), (4, 4), (2, 4), (2, 2)]]：即重叠正方形
```

**逐步讲解（对应正文 3.3.1 的四步）**：

1. **求边界交点**：两重循环对 \(A\)、\(B\) 的每条边调用 `seg_intersect_params`（式 (3-11)），把交点同时登记到 `cuts['A'][i]` 与 `cuts['B'][j]`，作为下一步切分位置的集合。
2. **切分子弧段**：对每条边，把所有交点投影为参数 \(t\)，与 \(0,1\) 一起排序去重后，相邻参数对即构成一段不含内部交点的子弧段 `pieces`。这一步把"带交叉的原始边界"变成"互不相交的原子边"。
3. **中点内外判定**：取每个子弧段的中点，用"内部或边界"判定（`point_in_or_on_polygon`）同时检验其是否属于 \(A\) 与 \(B\)。这里必须用含边界的版本：交集边界的子弧段对其中一个多边形而言恰落在边上，若用严格内部的射线法会被误判为外部；只保留两段都满足的 `kept`。
4. **追踪闭合环**：以端点坐标为键建立邻接表 `adj`，从任意未使用的有向子弧段出发，每次选一条未走过的出边继续走，直到回到起点，得到一个闭合边界环。所有环组成 \(A\cap B\)。
5. 程序对凸多边形与一般简单多边形有效；若两边界出现**共线重叠**或**多弧共点**，需要先做合并与符号扰动，生产环境应直接采用 GEOS/JTS 等成熟几何引擎。

**工程要点**：求交的难点不在“求两条线段的交点”，而在“交点处的拓扑判断”——交点可能落在弧段端点、可能多条弧段共点、可能两多边形边界重合。这些退化情形需要统一处理，否则追踪出的边界可能不闭合或方向错误。工程实现可参考 GEOS、JTS 等几何引擎的叠加分析模块。

### 3.3.2 叠加分析

叠加分析将两个或多个图层按空间位置叠合，生成新的图层，其属性由参与叠加的图层属性组合而成。它是 GIS 中最常用的分析之一，也是第 2 章拓扑型数据结构存在的根本理由。

**两类叠加**：
- **矢量叠加**：以多边形求交为基础，将两层面要素的交集作为新要素，属性取两图层的并集。例如土地利用图层与行政区图层叠加，得到“每个行政区内各类用地的面积”。
- **栅格叠加**：逐像元运算，第 4 章 4.1.1 已说明其复杂度为 \(O(mn)\)，远低于矢量叠加。

**矢量叠加的算法框架**（以面—面叠加为例）：
1. 对图层 \(A\) 的每个多边形与图层 \(B\) 的每个多边形，用 3.3.1 的方法求交。
2. 每个交集区域作为一个新多边形，属性表记录 \(A\) 的属性与 \(B\) 的属性。
3. 对新多边形集合去重、合并相邻同属性区域（可选）。

**复杂度分析**：设两图层分别有 \(n_A\)、\(n_B\) 个多边形。朴素叠加需逐对求交，复杂度为 \(O(n_A \times n_B \times c)\)（\(c\) 为单次求交的平均代价）。实际系统先用空间索引做 MBR 过滤，只对 MBR 相交的多边形对求交，平均复杂度可降至 \(O((n_A + n_B) \log(n_A + n_B) + k \cdot c)\)（\(k\) 为实际相交对数量）。这再次说明：**拓扑运算的效率高度依赖空间索引**，第 6 章不是孤立的“索引结构”，而是叠加分析能否实用的前提。

**叠加分析的拓扑前提**：矢量叠加要求参与叠加的图层各自拓扑一致（无悬挂弧段、无重叠面、无未闭合多边形）。若某图层存在拓扑错误，叠加结果会出现缝隙或重叠。这就是第 2 章强调“拓扑型结构便于检查拓扑错误”的实际意义：叠加分析之前，先做拓扑一致性检查，比叠加之后修补错误结果更省事。

**程序 3-11 面—面矢量叠加与属性组合**

```python
def polygon_overlay(layer_a, layer_b, intersect_fn):
    """layer_a/layer_b: [(polygon, attrs_dict), ...]；返回交集要素及合并属性"""
    results = []
    for poly_a, attr_a in layer_a:
        for poly_b, attr_b in layer_b:
            # 先用 MBR 快速过滤，再做精确求交
            ax = [p[0] for p in poly_a]; ay = [p[1] for p in poly_a]
            bx = [p[0] for p in poly_b]; by = [p[1] for p in poly_b]
            if max(ax) < min(bx) or min(ax) > max(bx) or max(ay) < min(by) or min(ay) > max(by):
                continue
            for ring in intersect_fn(poly_a, poly_b):
                merged = dict(attr_a)
                merged.update(attr_b)          # 属性取两图层的并集
                results.append((ring, merged))
    return results

def demo_intersection(poly_a, poly_b):
    """仅用于本例的矩形交集；实际应传入程序 3-10 的 polygon_intersection"""
    x0 = max(min(p[0] for p in poly_a), min(p[0] for p in poly_b))
    y0 = max(min(p[1] for p in poly_a), min(p[1] for p in poly_b))
    x1 = min(max(p[0] for p in poly_a), max(p[0] for p in poly_b))
    y1 = min(max(p[1] for p in poly_a), max(p[1] for p in poly_b))
    return [[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]] if x0 < x1 and y0 < y1 else []

if __name__ == '__main__':
    land = [([(0, 0), (4, 0), (4, 4), (0, 4)], {'landuse': '林地'})]
    admin = [([(2, 2), (6, 2), (6, 6), (2, 6)], {'district': 'A区'})]
    for ring, attr in polygon_overlay(land, admin, demo_intersection):
        print(attr, '顶点数', len(ring) - 1)
        # {'landuse': '林地', 'district': 'A区'} 顶点数 4
```

**逐步讲解**：

1. 输入为两个带属性表的面图层，每个要素由「边界顶点环 + 属性字典」构成，对应第 2 章"多边形—弧段表"与属性表的关联。
2. 对每对多边形先做 MBR 过滤：两外接矩形不相交则直接跳过，把这层循环的绝大多数组合在常数时间内排除。
3. 对通过过滤的组合调用程序 3-10 求交，得到若干闭合环（多环情形对应带岛或分离的交集区域）。
4. 每个交集环生成一个新要素，`dict(attr_a)` 后再 `update(attr_b)` 实现属性并集（同名字段以后者为准， collide 时可按业务规则重命名）。若需统计"每个行政区内各类用地面积"，只需对新环再用第 3.1.3 节的鞋带公式求面积并按属性分组汇总。

### 3.3.3 缓冲区生成

缓冲区分析给定一个几何对象与缓冲距离 \(d\)，生成距该对象不超过 \(d\) 的区域。它是选址分析、影响范围评估的常用操作。

**点缓冲区**：以点为圆心、\(d\) 为半径的圆。在计算机中，圆用正多边形逼近，边数取决于精度要求：边数越多，逼近越精确，数据量越大。

**线缓冲区**：线的缓冲区由三部分组成：
1. 线两侧各偏移 \(d\) 的平行线；
2. 线两端各以端点为圆心、\(d\) 为半径的半圆（若端点不封口，则为半圆；若要求端点方头，则为矩形延伸）；
3. 平行线与半圆的连接。

**偏移线的生成**：对线段的每个顶点，在其两侧各生成一个距该点 \(d\) 的偏移点，偏移方向垂直于相邻线段的角平分线。设相邻两线段的单位方向向量为 \(\vec{u}\)、\(\vec{v}\)，则角平分线方向为 \(\vec{u} + \vec{v}\) 的单位向量，偏移点位于该方向的两侧。当两线段夹角很小（接近 180°）时，偏移点可能远离原顶点，形成“尖刺”；当夹角很大（接近 0°）时，偏移线可能自相交。工程上需对这两种退化情形做裁剪或圆角处理。

**面缓冲区**：面的外缓冲区是面边界向外偏移 \(d\) 后与原面合并的区域；内缓冲区是面边界向内偏移 \(d\) 后的区域（若 \(d\) 大于面的最小宽度，内缓冲区为空）。面缓冲区的难点在于偏移后的边界可能自相交，需用多边形求交与并集操作消除自相交部分。

**程序 3-12 线缓冲区的角平分线偏移与半圆封口**

```python
import math

def unit(v):
    n = math.hypot(v[0], v[1])
    return (v[0] / n, v[1] / n) if n > 1e-12 else (0.0, 0.0)

def normal(v):
    return (-v[1], v[0])                      # 左法向量

def offset_polyline(line, d):
    """返回线两侧偏移 d 的折线：左侧 left、右侧 right"""
    n = len(line)
    left, right = [], []
    for i, p in enumerate(line):
        if i == 0:
            nv = normal(unit((line[1][0] - p[0], line[1][1] - p[1])))
            off = (d * nv[0], d * nv[1])
        elif i == n - 1:
            nv = normal(unit((p[0] - line[i - 1][0], p[1] - line[i - 1][1])))
            off = (d * nv[0], d * nv[1])
        else:
            u = unit((p[0] - line[i - 1][0], p[1] - line[i - 1][1]))
            v = unit((line[i + 1][0] - p[0], line[i + 1][1] - p[1]))
            turn = u[0] * v[1] - u[1] * v[0]   # >0 左转，<0 右转
            w = unit((v[0] - u[0], v[1] - u[1]))   # 外角平分线方向
            angle = math.acos(max(-1.0, min(1.0, u[0] * v[0] + u[1] * v[1])))
            shift = d / max(0.2, math.cos(angle / 2))  # 使到两条边垂距均为 d
            sign = 1.0 if turn >= 0 else -1.0
            off = (sign * shift * w[0], sign * shift * w[1])
        left.append((p[0] + off[0], p[1] + off[1]))
        right.append((p[0] - off[0], p[1] - off[1]))
    return left, right

def end_cap(center, direction, d, steps=12):
    """沿 direction 向外侧转 180° 的半圆（由左偏移点经前方到右偏移点）"""
    nvec = normal(direction)                   # 左偏移方向
    a0 = math.atan2(nvec[1], nvec[0])
    return [(center[0] + d * math.cos(a0 - math.pi * k / steps),
             center[1] + d * math.sin(a0 - math.pi * k / steps))
            for k in range(1, steps)]          # 端点本身已由 left/right 给出

def line_buffer(line, d, arc_steps=12):
    left, right = offset_polyline(line, d)
    t_end = unit((line[-1][0] - line[-2][0], line[-1][1] - line[-2][1]))
    t_start = unit((line[1][0] - line[0][0], line[1][1] - line[0][1]))
    cap_end = end_cap(line[-1], t_end, d, arc_steps)
    cap_start = end_cap(line[0], (-t_start[0], -t_start[1]), d, arc_steps)
    # 闭合环：左侧偏移 → 末端半圆 → 右侧偏移逆序 → 首端半圆
    return left + cap_end + list(reversed(right)) + cap_start

if __name__ == '__main__':
    print(line_buffer([(0, 0), (4, 0)], 1.0, 6))
    # 一个圆角矩形：上边 y=1、下边 y=-1、左右两端半圆外凸
```

**逐步讲解**：

1. `unit` 与 `normal` 把方向向量归一化为单位向量并取左法向 \((-v_y,v_x)\)，保证直段偏移距离处处等于 \(d\)。
2. **端点顶点**（`i=0` 与 `i=n-1`）只有一条相邻边，直接沿该边的法向偏移 \(d\)。
3. **中间顶点**有两条相邻边：令 \(\vec u,\vec v\) 为两段单位方向，转角 \(\theta=\arccos(\vec u\cdot\vec v)\)；外角平分线方向为 \(\operatorname{unit}(\vec v-\vec u)\)，沿该方向外移 \(d/\cos(\theta/2)\)，即可使新顶点到原两条边的垂距同时等于 \(d\)。用 `turn` 的符号区分左转/右转，`max(0.2, ...)` 抑制尖角处的过长尖刺。
4. `end_cap` 以端点为圆心、\(d\) 为半径，从法向角 \(a_0\) 顺时针转 \(\pi\) 到反向法向，以 `arc_steps` 段折线逼近半圆；末端沿前进方向外凸，首端沿后退方向外凸。
5. 按「左侧偏移 → 末端半圆 → 右侧偏移逆序 → 首端半圆」首尾相接，即得闭合缓冲区多边形。对凹折线，偏移折线可能自相交，需再用多边形并集消除自交环——这是正文"工程要点"指出的难点，生产环境宜采用 GEOS 的 buffer 实现。
**工程要点**：缓冲区生成的三个常见问题：
1. **自相交**：偏移线在凹侧可能自相交，需用并集操作消除；
2. **尖刺**：夹角很小的顶点处偏移点过远，需裁剪或改用圆角；
3. **精度与数据量**：圆弧用多边形逼近，边数越多越精确，但顶点数也越多。实际系统通常按缓冲距离与地图比例尺动态确定圆弧边数。

### 3.3.4 拓扑运算与拓扑表的关系

本节三类运算都依赖第 2 章的拓扑组织：

- **多边形求交**依赖“弧段—多边形表”：知道每条弧段属于哪个多边形，才能判断子弧段位于交集内部还是外部；
- **叠加分析**依赖“多边形—弧段表”与“结点—弧段表”：前者用于重建多边形边界，后者用于追踪叠加后的新边界；
- **缓冲区生成**在偏移后需重建拓扑：偏移线自相交消除后，需重新组织弧段与多边形，才能得到合法的面要素。

反过来，拓扑运算的结果也需要拓扑检查：求交后的交集区域是否闭合、叠加后的新图层是否存在悬挂弧段、缓冲区是否产生自相交。这说明**拓扑表的建立与拓扑运算是一对相互依赖的操作**：建表是为了运算，运算之后又要重建表。第 2 章讲“怎么建”，本节讲“怎么用”，两者合起来才是完整的拓扑数据处理流程。

## 3.4 几何变换

### 3.4.1 仿射变换

设原始点为 \((x, y)\)，平移量 \((a_0, b_0)\)，\(X\)、\(Y\) 方向缩放比例 \(m_1, m_2\)，旋转角 \(\alpha\)。旋转矩阵为 \(\begin{bmatrix} \cos\alpha & -\sin\alpha \\ \sin\alpha & \cos\alpha \end{bmatrix}\)。结合缩放、旋转与平移，一般形式为：

\[
X = a_0 + (m_1 \cos\alpha)x - (m_2 \sin\alpha)y
\]
\[
Y = b_0 + (m_1 \sin\alpha)x + (m_2 \cos\alpha)y
\]

令 \(a_1 = m_1 \cos\alpha\)，\(a_2 = -m_2 \sin\alpha\)，\(b_1 = m_1 \sin\alpha\)，\(b_2 = m_2 \cos\alpha\)，可写为：

\[
X = a_0 + a_1 x + a_2 y, \quad Y = b_0 + b_1 x + b_2 y
\]

**最小二乘求解**：当控制点 \((x_i, y_i)\) 多于 3 个（存在多余观测）时，构建误差平方和：

\[
S(a_0, a_1, a_2) = \sum_{i=1}^{n} [X_i - (a_0 + a_1 x_i + a_2 y_i)]^2
\]

对 \(a_0,a_1,a_2\) 分别求偏导并令其为零（多元函数极值的必要条件），得

\[
\frac{\partial S}{\partial a_0}=-2\sum_{i=1}^{n}r_i=0,\quad
\frac{\partial S}{\partial a_1}=-2\sum_{i=1}^{n}x_i r_i=0,\quad
\frac{\partial S}{\partial a_2}=-2\sum_{i=1}^{n}y_i r_i=0,
\qquad r_i=X_i-(a_0+a_1x_i+a_2y_i)
\]

整理为关于参数的三元线性方程组（正规方程）：

\[
\begin{bmatrix}
n & \sum x_i & \sum y_i \\
\sum x_i & \sum x_i^2 & \sum x_i y_i \\
\sum y_i & \sum x_i y_i & \sum y_i^2
\end{bmatrix}
\begin{bmatrix}a_0\\a_1\\a_2\end{bmatrix}
=
\begin{bmatrix}\sum X_i\\\sum x_i X_i\\\sum y_i X_i\end{bmatrix} \tag{3-13}
\]

当控制点不全共线时系数矩阵正定、可逆，可用高斯消元求得唯一解；\(Y\) 方向的 \((b_0,b_1,b_2)\) 将右端换为 \(Y_i\) 后独立同法求解。由于平方和 \(S\) 是系数的凸二次函数，这一驻点即为全局最小点。

**精度评价（均方根误差 RMSE）**：经仿射变换后，可用控制点理论坐标 \((X_i^*,Y_i^*)\) 与变换后坐标 \((X_i,Y_i)\) 的偏差衡量纠正精度：

\[
\text{RMSE} = \sqrt{\frac{1}{n}\sum_{i=1}^{n}\left[(X_i-X_i^*)^2 + (Y_i-Y_i^*)^2\right]}
\]

**说明**：以上是六参数仿射变换。若仅需平移与旋转而不含缩放，或仅需相似变换（缩放各向同性），参数个数相应减少；若需更复杂的多项式纠正，则不属于仿射变换范畴。仿射变换保持“直线变换后仍为直线、平行线变换后仍为平行线”，但不同方向上的长度比发生变化。

![图 3-10 仿射变换（比例、旋转、平移）](images/ch03_s070_image88_jpeg.jpeg)

### 3.4.2 剪切变换与镜像变换

**1. 剪切变换（Shear）**：沿某一坐标轴方向按另一坐标成比例推移，变换后 \(y\) 坐标保持不变，\(x\) 坐标的平移量与 \(y\) 成正比。单方向沿 \(x\) 轴剪切的矩阵形式为：

\[
\begin{bmatrix} X \\ Y \end{bmatrix}
= \begin{bmatrix} 1 & a \\ 0 & 1 \end{bmatrix}
\begin{bmatrix} x \\ y \end{bmatrix}
\quad\Rightarrow\quad X = x + a y,\ Y = y
\]

其中 \(a\) 为剪切系数。剪切变换保持面积不变，但改变角度与长度。

![图 3-11 沿 x 轴方向的剪切变换](images/ch03_s075_image94_png.png)

**2. 镜像变换（Reflection）**：关于某条直线作对称反射，常用矩阵如下：

| 镜像轴 | 变换公式 | 矩阵 |
| :--- | :--- | :--- |
| \(X\) 轴 | \(X=x,\ Y=-y\) | \(\begin{bmatrix}1&0\\0&-1\end{bmatrix}\) |
| \(Y\) 轴 | \(X=-x,\ Y=y\) | \(\begin{bmatrix}-1&0\\0&1\end{bmatrix}\) |
| 原点 | \(X=-x,\ Y=-y\) | \(\begin{bmatrix}-1&0\\0&-1\end{bmatrix}\) |
| \(Y=X\) | \(X=y,\ Y=x\) | \(\begin{bmatrix}0&1\\1&0\end{bmatrix}\) |
| \(Y=-X\) | \(X=-y,\ Y=-x\) | \(\begin{bmatrix}0&-1\\-1&0\end{bmatrix}\) |

![图 3-12 镜像变换及其常见镜像轴](images/ch03_s076_image96_png.png)

**程序 3-13 二维仿射变换、剪切与镜像（齐次坐标统一形式）**

```python
import math

def affine_transform(pt, a, b, c, d, e, f):
    """一般仿射变换：x' = a x + b y + e, y' = c x + d y + f"""
    x, y = pt
    return (a * x + b * y + e, c * x + d * y + f)

def compose(t1, t2):
    """复合两个 6 参数变换，先做 t1 再做 t2（对应齐次矩阵相乘）"""
    a1, b1, c1, d1, e1, f1 = t1
    a2, b2, c2, d2, e2, f2 = t2
    return (a2 * a1 + b2 * c1, a2 * b1 + b2 * d1,
            c2 * a1 + d2 * c1, c2 * b1 + d2 * d1,
            a2 * e1 + b2 * f1 + e2, c2 * e1 + d2 * f1 + f2)

def translation(tx, ty):
    return (1, 0, 0, 1, tx, ty)

def scaling(sx, sy):
    return (sx, 0, 0, sy, 0, 0)

def rotation(angle):
    c, s = math.cos(angle), math.sin(angle)
    return (c, -s, s, c, 0, 0)

def shear(kx, ky=0):
    return (1, kx, ky, 1, 0, 0)

def reflection_x():
    return (-1, 0, 0, 1, 0, 0)

if __name__ == '__main__':
    T = compose(rotation(math.pi / 2), translation(10, 20))  # 先旋转 90° 再平移
    print(T, affine_transform((1, 0), *T))                   # (10.0, 21.0)
```

**逐步讲解**：

1. 把二维点写成齐次坐标 \((x,y,1)\)，任意平移、旋转、缩放、剪切、镜像都可统一为 \(3\times3\) 矩阵；去掉最后一列后即程序中的 6 个参数 \(a,b,c,d,e,f\)，与 GDAL 地理变换的六参数完全对应。
2. `affine_transform` 逐点代入 \(x'=ax+by+e,\ y'=cx+dy+f\)；当 \(a=\cos\alpha,b=-\sin\alpha,c=\sin\alpha,d=\cos\alpha\) 时是纯旋转，当 \(b=c=0\) 时退化为正文的四参数缩放+平移形式。
3. `compose(t1,t2)` 实现齐次矩阵乘法 \(M_2M_1\)，因此 `compose(translation(...), rotation(...))` 表示"先旋转、后平移"——顺序不可交换，这是地理配准中先旋转还是先平移容易出错的地方。
4. `shear(kx,ky)` 令 \(x'=x+k_xy,\ y'=y+k_yx\)，保持水平/垂直线长度不变而改变夹角；`reflection_x` 令 \(x'=-x\)，行列式为 \(-1\)，会翻转多边形顶点绕向（外环顺/逆时针互换），这在写入 Shapefile 或 GeoJSON 前必须重新检查环方向约定。

## 3.5 投影变换

**案例 3-2 在 Web 地图上量面积，为什么会偏大 70%**

在线地图普遍采用 Web 墨卡托（EPSG:3857）。它为保证“等角”牺牲了面积：面积放大倍率为 \(1/\cos^2\varphi\)（\(\varphi\) 为纬度）。北京约在北纬 40°，\(1/\cos^2 40^\circ\approx1.70\)，即同一块地在屏幕上“量”出来比实地大约 70%；到北纬 60° 则放大到 4 倍。

规范做法因此是：**显示用 Web 墨卡托，量算用等积或地方投影**。我国常用 CGCS2000 高斯—克吕格 3° 带投影（如 EPSG:4547）或 Albers 等积圆锥投影，全球尺度统计常用等积圆柱。3.5.2 小节的墨卡托公式正是用来解释这种变形的来源，而不是让人手算投影坐标。

### 3.5.1 正交投影与透视投影

在三维可视化与计算机图形学中，常需将三维空间点投影到二维平面：

- **正交投影（Orthographic Projection）**：沿垂直于投影面的平行光线投影，保持平行关系与真实角度比例，但丢失深度信息与透视效果，常用于地形图与工程制图。
- **透视投影（Perspective Projection）**：采用中心投影，所有投影线汇聚于视点。设视点为原点 \(O\)，投影平面位于视点前方 \(z=d\) 处，空间点 \(P(x,y,z)\)（\(z>0\) 为沿视线的深度）。由相似三角形 \(\dfrac{x'}{d}=\dfrac{x}{z}\)、\(\dfrac{y'}{d}=\dfrac{y}{z}\) 得

\[
x'=\frac{d\,x}{z},\qquad y'=\frac{d\,y}{z} \tag{3-14}
\]

即深度 \(z\) 越大，投影点越靠近画面中心；\(z\to0\) 时须做除零保护。其视觉效果接近人眼观察，常用于三维地形飞行浏览与建筑表现，但距离与面积随深度变化。

![图 3-13 正交投影与透视投影](images/ch03_s081_image106_png.png)

### 3.5.2 墨卡托投影

墨卡托投影属于**等角圆柱投影**。等角意味着地图上任意一点的局部角度关系保持不变，但面积变形随纬度升高而急剧增大。

**等角条件的微积分推导。** 图 3-14 左、右分别画出了球面与投影平面上的正交微元。在球面上，纬度 \(\varphi\) 处沿经线走 \(d\varphi\) 的实地弧长为 \(R\,d\varphi\)，沿纬线走 \(d\lambda\) 的实地弧长为 \(R\cos\varphi\,d\lambda\)（纬圈半径为 \(R\cos\varphi\)）。取圆柱投影的横坐标 \(x=R\lambda\)，则 \(\partial x/\partial\lambda=R\)。

所谓**等角（保形）**，是指投影后沿经线与沿纬线两个正交方向的**局部伸缩比相等**：

\[
\frac{dy}{R\,d\varphi}=\frac{dx}{R\cos\varphi\,d\lambda}
\quad\Longrightarrow\quad
\frac{dy}{d\varphi}=R\sec\varphi \tag{3-15}
\]

对式 (3-15) 积分（利用 \(\int\sec\varphi\,d\varphi=\ln|\sec\varphi+\tan\varphi|\) 及恒等式 \(\sec\varphi+\tan\varphi=\tan(\pi/4+\varphi/2)\)），取赤道 \(\varphi=0\) 时 \(y=0\)，得

\[
y=R\int_0^{\varphi}\sec\,u\,du
=R\ln\left|\tan\left(\frac{\pi}{4}+\frac{\varphi}{2}\right)\right| \tag{3-16}
\]

当 \(\varphi\to\pm90^\circ\) 时 \(y\to\pm\infty\)，故墨卡托投影无法表示极点，且高纬地区面积被急剧放大。

![图 3-14 墨卡托投影等角条件的微积分推导](images/ch03_mercator_conformal.png)

**工程应用**：Web 墨卡托（EPSG:3857）是高德、百度、Google Maps 等互联网地图的底层切片标准。但需注意，百度地图使用 BD09 坐标系，高德使用 GCJ02 坐标系，二者与 WGS84 之间的转换是另外一层问题，不属于墨卡托投影本身。

![图 3-15 墨卡托投影：将经纬度映射到二维平面](images/ch03_s083_image110_png.png)

### 3.5.3 兰伯特等角圆锥投影（Lambert Conformal Conic）

兰伯特投影设想一个圆锥轴与地轴重合、套在地球椭球上，按等角条件将椭球面投影到圆锥面，再沿母线切开展平。投影后纬线成为同心圆弧，经线成为向一点收敛的直线束。圆锥与椭球相切于一条纬圈时为**切圆锥投影**，相割于两条纬圈时为**割圆锥投影**，这两条（或一条）纬圈称为**标准纬线**，其上无长度变形。

设纬度 \(\phi\)、经度 \(\lambda\)，中央经线 \(\lambda_0\)，两条标准纬线 \(\phi_1,\phi_2\)，地球半径 \(R\)。圆锥常数与比例因子为：

\[
n = \frac{\ln(\cos\phi_1 / \cos\phi_2)}{\ln\left[\tan(\pi/4+\phi_2/2)\,/\,\tan(\pi/4+\phi_1/2)\right]},\quad
F = \frac{\cos\phi_1 \tan^n(\pi/4+\phi_1/2)}{n}
\]

**由等角微分方程导出 \(\rho\) 与 \(n,F\)。** 记 \(t=\tan(\pi/4+\varphi/2)\)。圆锥展开后（图 3-16），纬线为以锥顶 \(O\) 为圆心的圆弧，半径 \(\rho(\varphi)\)；经线为射线，两条经线夹角 \(\theta=n(\lambda-\lambda_0)\)，其中 \(n\in(0,1)\) 为圆锥常数。沿经线方向的投影长度比为 \(-d\rho/(R\,d\varphi)\)（\(\rho\) 随纬度升高而减小），沿纬线方向的投影弧长为 \(\rho\,d\theta=\rho n\,d\lambda\)，长度比为 \(n\rho/(R\cos\varphi)\)。等角要求二者相等：

\[
-\frac{d\rho}{R\,d\varphi}=\frac{n\rho}{R\cos\varphi}
\quad\Longrightarrow\quad
\frac{d\rho}{\rho}=-n\sec\varphi\,d\varphi
\]

分离变量并积分，得 \(\rho=C\,t^{-n}\)。写成 \(\rho=RF\,t^{-n}\) 的形式，其中 \(F=C/R\)。在标准纬线上要求长度比等于 1，即 \(n\rho/(R\cos\varphi)=1\)，代入 \(\rho=RF\,t^{-n}\) 得 \(nF t^{-n}=\cos\varphi\)。对两条标准纬线 \(\phi_1,\phi_2\) 同时成立，两式相除消去 \(F\) 即得

\[
n=\frac{\ln(\cos\phi_1/\cos\phi_2)}{\ln(t_2/t_1)},\qquad
F=\frac{\cos\phi_1\,t_1^{\,n}}{n},\qquad
\rho=\frac{RF}{t^{\,n}},\quad \rho_0=\frac{RF}{t_0^{\,n}} \tag{3-17}
\]

其中 \(t_i=\tan(\pi/4+\phi_i/2)\)。将展开扇环以参考纬线 \(\phi_0\) 对应的圆弧顶点 \((0,\rho_0)\) 为原点建立直角坐标（图 3-16），由极坐标与直角坐标的转换关系得

\[
x=\rho\sin\theta,\qquad y=\rho_0-\rho\cos\theta,\qquad \theta=n(\lambda-\lambda_0) \tag{3-18}
\]

反算时先求 \(\rho'=\sqrt{x^2+(\rho_0-y)^2}\)、\(\theta'=\operatorname{atan2}(x,\rho_0-y)\)，再得 \(\lambda=\lambda_0+\theta'/n\)、\(\phi=2\arctan[(RF/\rho')^{1/n}]-\pi/2\)。该投影适用于中纬度东西向延伸的区域（如中国全国地图常用双标准纬线兰伯特投影）。

![图 3-16 兰伯特等角圆锥投影的展开几何与参数推导](images/ch03_lambert_cone.png)

![图 3-17 兰伯特等角圆锥投影（切圆锥与割圆锥）](images/ch03_s085_image112_wmf.png)

### 3.5.4 通用横轴墨卡托投影（UTM）

UTM（Universal Transverse Mercator）是横轴墨卡托投影的分带应用：将纬度 \(80^\circ S\sim 84^\circ N\) 之间按经度每 \(6^\circ\) 分为 60 个投影带，每带中央经线处比例因子取 0.9996，使带内最大长度变形控制在约 0.04% 以内，适合 \(1:1\) 万至 \(1:10\) 万大比例尺分带制图。高斯—克吕格投影与 UTM 原理相近（同为横轴墨卡托），但分带宽度与中央经线比例因子不同（我国常用 3° 带与 6° 带高斯投影，中央经线比例因子为 1）。

![图 3-18 通用横轴墨卡托投影的分带](images/ch03_s090_image116_png.png)

**投影选择原则**：投影变换并不限于墨卡托。选择的核心依据是**制图目的**：若强调方向与角度（如导航），选等角投影（墨卡托、兰伯特等角圆锥、UTM）；若强调面积对比（如土地利用统计），选等积投影（如阿尔伯斯等积圆锥）；若强调距离，选等距投影。

**程序 3-14 常用投影变换的核心实现**

```python
import math

def mercator(lon_deg, lat_deg, R=6378137.0):
    """墨卡托投影：式 (3-16)；输入经纬度（度），输出米"""
    lam, phi = math.radians(lon_deg), math.radians(lat_deg)
    return R * lam, R * math.log(math.tan(math.pi / 4 + phi / 2))

def lambert_conformal(lon_deg, lat_deg, lon0, lat0, lat1, lat2, R=6378137.0):
    """双标准纬线兰伯特等角圆锥投影：式 (3-17)、式 (3-18)"""
    rad = math.radians
    t = lambda p: math.tan(math.pi / 4 + rad(p) / 2)
    n = math.log(math.cos(rad(lat1)) / math.cos(rad(lat2))) / math.log(t(lat2) / t(lat1))
    F = math.cos(rad(lat1)) * t(lat1) ** n / n
    rho  = R * F * t(lat_deg) ** (-n)
    rho0 = R * F * t(lat0) ** (-n)
    theta = n * (rad(lon_deg) - rad(lon0))
    return rho * math.sin(theta), rho0 - rho * math.cos(theta)
```

六参数仿射变换的最小二乘求解见 3.4.1 节，程序 3-14 给出可直接运行的完整实现。

## 3.6 矢量数据压缩算法

矢量数据（点、线、面）在 GIS、计算机图形学与路径规划中广泛使用，其中线状要素（边界线、中心轴线、轨迹线）顶点最多，因此**矢量数据压缩主要是对线的压缩**。压缩的目标包括：减少数据量以降低存储与传输成本、保持曲线形状特征与密度对比、保持特征转折点精度与要素间空间关系，并支持按精度需求调节压缩率。下面四种算法各有侧重，选型取决于任务对全局误差、视觉平滑度、实时性与特征保留的不同要求。

### 3.6.1 Douglas-Peucker（D-P）算法：全局偏差控制

1973 年由 Douglas 与 Peucker 提出，用于制图综合。其核心优势是**全局误差可控**：简化后任一原始顶点到简化线段的距离不超过阈值 \(\epsilon\)。

**算法步骤**：
1. 保留首末点，连线。
2. 计算所有中间点到该连线的距离，找出最大距离 \(d_{max}\) 及对应点。
3. 若 \(d_{max} < \epsilon\)，舍弃全部中间点；否则保留该点，以它为界将点串分为两段，递归处理。

**点到线段距离**：D-P 中判断保留与否的核心是点到**线段**（非无限直线）的距离。投影参数 \(t\) 与 3.1.2 节一致：

\[
t = \frac{(x_0 - x_1)(x_2 - x_1) + (y_0 - y_1)(y_2 - y_1)}{(x_2 - x_1)^2 + (y_2 - y_1)^2}
\]

按 \(t<0\)、\(0\le t\le 1\)、\(t>1\) 三种情况取 \(A\)、插值点或 \(B\)，再计算 \(P\) 到该点的距离。

![图 3-19 Douglas-Peucker 算法：点到线段的垂直距离与阈值判断](images/ch03_s100_image127_png.png)

**复杂度的递推推导。** 设对 \(n\) 个点做一次 D-P 需扫描 \(n-2\) 个点以寻找最远点（代价 \(cn\)），再在下标 \(i\) 处一分为二。最坏情形下分割极不均匀（如每次只切下 1 个点），递推式为 \(T(n)=\max_{1\le i\le n-1}\{T(i)+T(n-i)\}+cn\ge T(n-1)+cn\)，逐项累加得 \(T(n)=O(n^2)\)。若每次近似均分，则 \(T(n)=2T(n/2)+cn\)；递归树每层总代价均为 \(cn\)，共 \(\log_2 n\) 层，故 \(T(n)=O(n\log n)\)。空间复杂度来自递归栈，最坏为 \(O(n)\)。

**程序 3-15 Douglas-Peucker 递归压缩**

```python
import math

def point_to_segment_distance(p, a, b):
    vx, vy = b[0] - a[0], b[1] - a[1]
    wx, wy = p[0] - a[0], p[1] - a[1]
    den = vx * vx + vy * vy
    if den < 1e-12:
        return math.hypot(wx, wy)
    t = max(0.0, min(1.0, (wx * vx + wy * vy) / den))   # 式 (3-5)
    return math.hypot(p[0] - (a[0] + t * vx), p[1] - (a[1] + t * vy))

def douglas_peucker(points, epsilon):
    """全局偏差控制在 epsilon 以内的递归压缩"""
    if len(points) < 3:
        return list(points)
    start, end = points[0], points[-1]
    max_dist, index = -1.0, 0
    for i in range(1, len(points) - 1):
        dist = point_to_segment_distance(points[i], start, end)
        if dist > max_dist:
            max_dist, index = dist, i
    if max_dist > epsilon:
        left = douglas_peucker(points[:index + 1], epsilon)
        right = douglas_peucker(points[index:], epsilon)
        return left[:-1] + right                 # 共用分割点，避免重复
    return [start, end]

if __name__ == '__main__':
    line = [(0, 0), (1, 0.1), (2, 0), (3, 2), (4, 0)]
    print(douglas_peucker(line, 0.5))            # [(0, 0), (3, 2), (4, 0)]
```

**逐步讲解**：

1. 若点串不足 3 个点，无法再简化，原样返回。
2. 连接首点 `start` 与末点 `end` 形成当前弦，遍历所有中间点，用程序 3-2 的点到**线段**距离（含 \(t\) 截断）找出最大偏差点 `index` 及 `max_dist`。
3. 若 `max_dist <= epsilon`，说明全部中间点到该弦的偏差都在容差内，按递归子问题的定义可一次性删去它们，只保留 `start` 与 `end`。
4. 否则以最大偏差点为界，把点串拆成 `[start...index]` 与 `[index...end]` 两段分别递归；合并时用 `left[:-1] + right` 去掉重复的分割点。
5. **正确性**：每一步都保证被舍弃的点到最终保留弦的距离不超过 \(\epsilon\)（因后续分割只会让弦更贴近折线），故 D-P 提供全局误差上界；代价是最坏递归 \(O(n^2)\)，平均接近 \(O(n\log n)\)。

### 3.6.2 Visvalingam-Whyatt（V-W）算法：视觉保真

1993 年提出。其核心观点是：相邻三点构成的**三角形面积**比点到线的距离更能反映该点对形状的贡献。面积越小，该点越不重要，优先剔除。

**面积计算**：利用鞋带公式变体，对 \(P_{i-1}, P_i, P_{i+1}\)：

\[
A = \frac{1}{2} \left| (x_i - x_{i-1})(y_{i+1} - y_{i-1}) - (x_{i+1} - x_{i-1})(y_i - y_{i-1}) \right|
\]

**工程实现**：使用最小堆维护各点的“有效面积”，配合惰性删除（弹出时检查 `alive` 标记）。删除一个点后，其左右邻居的三角形面积需重新计算并压入堆。

**复杂度**：朴素实现（每次删除后线性扫描重新计算）为 \(O(n^2)\)；使用最小堆并配合惰性删除后，每次插入/弹出为 \(O(\log n)\)，总复杂度为 \(O(n \log n)\)。

![图 3-20 Visvalingam-Whyatt 算法：相邻三点构成的有效面积](images/ch03_s102_image129_png.png)

**程序 3-16 Visvalingam-Whyatt 有效面积压缩（最小堆 + 惰性删除）**

```python
import heapq

def tri_area(a, b, c):
    """相邻三点构成的三角形面积，即本节正文公式"""
    return 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) -
                     (b[1] - a[1]) * (c[0] - a[0]))

def visvalingam_whyatt(points, min_area):
    n = len(points)
    if n < 3:
        return list(points)
    prev = [i - 1 for i in range(n)]
    nxt = [i + 1 for i in range(n)]
    alive = [True] * n
    heap = []
    for i in range(1, n - 1):
        heapq.heappush(heap, (tri_area(points[i - 1], points[i], points[i + 1]), i))

    while heap:
        area, i = heapq.heappop(heap)
        if not alive[i] or area >= min_area:
            if area < min_area:
                break                       # 堆顶已是活点中最小面积，可结束
            continue                        # 惰性删除：跳过已删点的过期记录
        alive[i] = False
        l, r = prev[i], nxt[i]
        nxt[l], prev[r] = r, l               # 双向链表摘除 i
        if l > 0 and r < n - 1:
            heapq.heappush(heap, (tri_area(points[prev[l]], points[l], points[r]), l))
            heapq.heappush(heap, (tri_area(points[l], points[r], points[nxt[r]]), r))
    return [points[i] for i in range(n) if alive[i]]

if __name__ == '__main__':
    line = [(0, 0), (1, 0.05), (2, 0), (3, 2), (4, 0)]
    print(visvalingam_whyatt(line, 0.5))
```

**逐步讲解**：

1. 用双向链表数组 `prev`、`nxt` 表示当前仍存活的点序列，首末点 `0`、`n-1` 永不删除；`alive` 数组配合最小堆实现**惰性删除**。
2. 初始为每个内部点 \(i\) 计算其"有效面积" \(\text{Area}(P_{i-1},P_i,P_{i+1})\) 并压入最小堆，堆顶即当前视觉贡献最小的点。
3. 弹出堆顶时，若 `alive[i]` 已为 False，说明它是先前删除操作遗留的过期记录，直接跳过；若面积已达 `min_area`，因堆有序，可提前结束循环。
4. 删除 \(P_i\) 后，只需重算**两个直接邻居** \(P_{i-1}\) 与 \(P_{i+1}\) 的有效面积并压堆——其余点的三角形不变。这正是 V-W 用 \(O(n\log n)\) 做到的关键。
5. 与 D-P 相比，V-W 按局部面积排序而不是按到弦的距离，视觉上更平滑，但不提供全局最大偏差上界。

**与 D-P 的关键差异**：D-P 以“到弦的距离”为判据，倾向于保留尖角与孤立远点，简化结果可能在大尺度上保持较好但局部出现“尖刺”；V-W 以“局部面积贡献”为判据，结果视觉上更平滑自然，但不保证全局最大偏差不超过某一给定值。二者的误差控制性质不同，不能简单互换。

### 3.6.3 垂距限值法：流式数据快速处理

这是一种在工程中演化出的贪心算法，无明确单一发明人。其做法是：以当前保留点 \(A\) 为起点，依次考察后续点 \(P\)，计算 \(P\) 到当前弦 \(AB\)（\(B\) 为下一保留候选）的垂直距离；若超过阈值则保留 \(P\) 并以 \(P\) 为新起点，否则跳过。

该方法只需一次遍历，时间复杂度 \(O(n)\)，辅助空间 \(O(1)\)（不计输出），适合车载 GPS 实时抽稀。代价是它不保证全局误差最小，在曲率变化剧烈处可能出现局部偏移。

![图 3-21 垂距限值法的垂直距离计算](images/ch03_s108_image130_png.png)

由 3.2.1 节叉积的几何意义（平行四边形面积 = 底 × 高），取 \(\overrightarrow{AB}=(x_2-x_1,y_2-y_1)\) 为底、\(P(x_0,y_0)\) 到直线 \(AB\) 的垂直距离 \(d\) 为高，有

\[
d=\frac{|\overrightarrow{AB}\times\overrightarrow{AP}|}{|\overrightarrow{AB}|}
=\frac{|(x_2-x_1)(y_0-y_1)-(y_2-y_1)(x_0-x_1)|}{\sqrt{(x_2-x_1)^2+(y_2-y_1)^2}}
=\frac{|(y_2-y_1)x_0-(x_2-x_1)y_0+x_2y_1-y_2x_1|}{\sqrt{(x_2-x_1)^2+(y_2-y_1)^2}} \tag{3-19}
\]

与式 (3-4) 的点到直线距离公式完全一致；比较时可用分子平方与分母平方避免开方。

**程序 3-17 垂距限值法（单次流式扫描）**

```python
import math

def perpendicular_distance(p, a, b):
    """式 (3-19)：点到直线 AB 的垂直距离"""
    vx, vy = b[0] - a[0], b[1] - a[1]
    den = math.hypot(vx, vy)
    if den < 1e-12:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    return abs(vx * (p[1] - a[1]) - vy * (p[0] - a[0])) / den

def perpendicular_limit(points, epsilon):
    """以首点为锚点贪心推进，保留偏离超过 epsilon 的点"""
    if len(points) < 3:
        return list(points)
    kept = [points[0]]
    anchor = points[0]
    for i in range(1, len(points) - 1):
        p = points[i]
        # 以 anchor→末尾点 为当前弦（也可取 anchor→下一个候选点）
        if perpendicular_distance(p, anchor, points[-1]) > epsilon:
            kept.append(p)
            anchor = p                      # 以新保留点为锚，开启下一段
    kept.append(points[-1])
    return kept

if __name__ == '__main__':
    line = [(0, 0), (1, 0.05), (2, 0), (3, 2), (4, 0)]
    print(perpendicular_limit(line, 0.5))
```

**逐步讲解**：

1. 保留首点作为锚点 `anchor`，初始化输出 `kept`，只需一次 `for` 循环遍历中间点。
2. 对每个中间点 \(P\)，按式 (3-19) 计算它到当前弦 `anchor → 末尾点` 的垂距；实现中用叉积绝对值除以底边长度，等价于一般式距离公式。
3. 若垂距超过阈值 \(\epsilon\)，说明该点带来了足够大的形状偏离，保留它并把它设为新锚点；否则跳过。
4. 循环结束后补上末点。全程只维护常数个变量，时间 \(O(n)\)、辅助空间 \(O(1)\)，适合 GPS 轨迹实时抽稀；但因锚点不断前移，不保证全局最大误差上界，曲率突变处可能积累局部偏移。

### 3.6.4 基于角度法：特征点保留

用于机械加工路径、建筑轮廓提取等场景。核心判据是连续三点构成的方向变化角 \(\theta\)：若 \(\theta\) 接近 0（近似直行），剔除中间点；若偏离较大，保留。

设 \(\vec{u} = P_i - P_{i-1}\)，\(\vec{v} = P_{i+1} - P_i\)：

\[
\cos\theta = \frac{\vec{u} \cdot \vec{v}}{|\vec{u}| |\vec{v}|}
\]

**工程要点**：浮点计算可能使 \(\cos\theta\) 略微超出 \([-1, 1]\)，导致 `acos` 报错。必须截断：
```python
cos_theta = max(-1.0, min(1.0, cos_theta))
theta = math.acos(cos_theta)
```

该方法对直角、锐角等特征保留较好，但对平滑曲线可能产生锯齿，且阈值 \(\theta\) 的选取依赖具体数据。

**程序 3-18 基于转角的折线特征点保留**

```python
import math

def turn_angle(a, b, c):
    """连续三点在 b 处的转角 θ ∈ [0, π]"""
    ux, uy = b[0] - a[0], b[1] - a[1]
    vx, vy = c[0] - b[0], c[1] - b[1]
    nu, nv = math.hypot(ux, uy), math.hypot(vx, vy)
    if nu < 1e-12 or nv < 1e-12:
        return math.pi
    cos_theta = max(-1.0, min(1.0, (ux * vx + uy * vy) / (nu * nv)))
    return math.acos(cos_theta)

def angle_simplification(points, min_angle):
    """转角大于 min_angle（弧度）的中间点保留"""
    if len(points) < 3:
        return list(points)
    kept = [points[0]]
    for i in range(1, len(points) - 1):
        theta = turn_angle(points[i - 1], points[i], points[i + 1])
        if theta >= min_angle:
            kept.append(points[i])
    kept.append(points[-1])
    return kept

if __name__ == '__main__':
    L = [(0, 0), (1, 0), (2, 0.01), (2, 1), (2, 2)]
    print(angle_simplification(L, math.radians(45)))
    # [(0, 0), (2, 0.01), (2, 2)]：保留 90° 拐角，剔除直行点
```

**逐步讲解**：

1. `turn_angle` 由相邻两段的方向向量 \(\vec u=P_i-P_{i-1}\)、\(\vec v=P_{i+1}-P_i\) 求夹角：点积除以模长之积得 \(\cos\theta\)，并用 `max(-1, min(1, ...))` 截断以消除浮点越界导致 `acos` 报错。
2. 遍历所有中间点，若转角 \(\theta\ge \text{min\_angle}\) 则认为是特征拐角予以保留，否则剔除；首末点始终保留。
3. 时间 \(O(n)\)、空间 \(O(n)\)（输出）。需留意：**转角判据只看局部，不看弦距**，直线上一个很大的"凸起"（三点几乎共线但中间点偏离主轴）可能被误删，而平滑曲线上相邻小转角又可能集体超过阈值形成锯齿；因此它更适用于建筑轮廓、机械加工路径等以明确拐角为主的形状。

### 3.6.5 算法选型

**表 3-6 四种矢量压缩算法的比较**

| 算法 | 复杂度（需注明条件） | 误差控制性质 | 适用场景 |
| :--- | :--- | :--- | :--- |
| **D-P** | 最坏 \(O(n^2)\)，期望 \(O(n \log n)\) | 全局最大偏差 \(\le \epsilon\) | 离线制图、GIS 默认简化 |
| **V-W** | 堆优化 \(O(n \log n)\)；朴素 \(O(n^2)\) | 无全局偏差保证，视觉平滑优先 | 瓦片地图、高质量制图 |
| **垂距限值** | \(O(n)\) | 无全局保证，可能局部偏移 | 实时 GPS 轨迹、流式处理 |
| **角度法** | \(O(n)\) | 无全局保证，特征点优先 | 建筑轮廓、CNC 路径 |

表中仅给出复杂度与误差性质，不列具体耗时数值——运行时间依赖数据规模、硬件环境与实现，应在可复现的实验条件下单独测定。

**延伸思考**：即便垂距限值法单条轨迹只需 \(O(n)\) 时间，当数据量达到百万条道路时，总计算量仍然可观。单纯优化单条线的简化算法，不如先从数据组织层面剔除与当前视图无关的要素——这正是第 6 章空间索引要解决的问题。程序 3-15～程序 3-18 给出了本节四种算法的完整实现。

## 常见误区与自检清单

| 常见误区 | 正确认识 | 依据 |
| :--- | :--- | :--- |
| 用 \(\arccos\) 直接算近距离球面距离 | 两点很近时 \(\cos\sigma\to1\)，有效位丢失严重，应改用 Haversine | 3.1.1 |
| 点落在边界上时用 `contains` 判“在范围内” | `contains` 对边界点返回假；应视语义选 `covers` | 3.2.1、附录 A |
| 认为缓冲区就是“把边界向外平移” | 凹角需圆弧或平角处理，结果可能自相交，需并集修复 | 3.3.3 |
| 在 Web 墨卡托上直接量面积 | 面积放大 \(1/\cos^2\varphi\)，北京约偏大 70% | 3.5.2 |
| 用 D-P 压缩后直接统计面积 | 简化会系统改变形状与面积，需按偏差阈值评估影响 | 3.6.1 |
| 认为投影只影响“位置” | 任何投影都有变形：等角投影面积变形大，等积投影角度变形大 | 3.5 |

## 本章小结

1. 平面距离由勾股定理导出，路网约束下用曼哈顿距离；球面距离须由球面直角坐标与向量点积导出球面余弦定理，再用半角恒等式化为数值稳定的 Haversine 公式。
2. 点到直线距离是法向投影，点到线段距离可化为二次函数 \(f(t)=\|A+t(B-A)-P\|^2\) 在 \([0,1]\) 上的极小值，截断参数 \(t^*=\max(0,\min(1,r))\) 统一处理三种几何情形。
3. 借助格林公式可统一导出多边形鞋带面积公式与面积质心公式，有向面积的符号反映顶点绕向；二维叉积的行列式表达则统一了点线关系、线段求交与垂距公式。
4. 九交模型以内部、边界、外部三部的 \(3\times3\) 交集维度统一刻画拓扑关系；叉积、距离容差、线段求交、扫描线、射线法与夹角之和法分别计算其中若干单元，程序 3-9 将其装配为完整 DE-9IM 编码并按模式匹配判出八种命名关系。
5. 仿射变换由缩放、旋转、平移复合而成，冗余控制点下以误差平方和最小为准则，通过求偏导得到正规方程组；RMSE 用于评价纠正精度。
6. 等角投影的本质是经线、纬线两方向局部伸缩比相等：墨卡托由此得 \(dy=R\sec\varphi\,d\varphi\)；兰伯特圆锥由此得 \(d\rho/\rho=-n\sec\varphi\,d\varphi\)，标准纬线条件定出圆锥常数 \(n\) 与比例因子 \(F\)。
7. D-P 以全局最大偏差可控见长，V-W 以视觉平滑见长，垂距法与角度法适用于流式快速处理；选型须结合误差性质与复杂度条件。

## 关键术语与缩略语

**表 3-7 本章关键术语与缩略语（中英对照）**

| 中文 | 英文 / 缩写 | 简要释义 |
| :--- | :--- | :--- |
| 欧氏距离 | Euclidean distance | 平面直线距离，由勾股定理给出 |
| 曼哈顿距离 | Manhattan distance | 横纵坐标差绝对值之和 |
| 球面距离 / 大圆 | great-circle distance | 球面上沿大圆最短弧的长度 |
| 半正矢公式 | Haversine formula | 以 \(\sin^2(\theta/2)\) 形式计算的球面距离公式 |
| 九交模型 / DE-9IM | Nine-Intersection Model / DE-9IM | 由内部、边界、外部三部交集的维度刻画拓扑关系 |
| 内部 / 边界 / 外部 | Interior / Boundary / Exterior | 几何对象的点集拓扑三部划分 |
| 相离 / 相接 / 穿越 / 重叠 | Disjoint / Touches / Crosses / Overlaps | OGC 基本拓扑关系 |
| 包含于 / 包含 / 相等 / 相交 | Within / Contains / Equals / Intersects | OGC 基本拓扑关系与复合关系 |
| 叉积 | cross product | 二维行列式，绝对值为平行四边形面积 |
| 射线法 / 夹角之和法 | ray casting / sum of angles | 判断点是否在多边形内的两类经典方法 |
| 扫描线算法 | sweep-line algorithm | 按 \(x\) 顺序维护活动线段集求交点 |
| 最小外接矩形 | MBR (Minimum Bounding Rectangle) | 用于快速排除不可能相交的要素对 |
| 仿射变换 | affine transformation | 六参数线性变换，保持直线与平行性 |
| 均方根误差 | RMSE (Root Mean Square Error) | 控制点纠正偏差的均方根度量 |
| 等角投影 | conformal projection | 局部角度与形状保持不变的投影 |
| 墨卡托 / 兰伯特 / UTM | Mercator / Lambert / UTM | 常见的等角圆柱、圆锥与分带横轴圆柱投影 |
| 道格拉斯—普克算法 | Douglas-Peucker (D-P) | 以最大垂距为判据的递归简化算法 |
| Visvalingam-Whyatt 算法 | V-W | 以相邻三点三角形面积为判据的简化算法 |

## 本章参考文献

[1] SNYDER J P. Map Projections—A Working Manual[M]. Washington, DC: U.S. Geological Survey, 1987.

[2] DE BERG M, CHEONG O, VAN KREVELD M, et al. Computational Geometry: Algorithms and Applications[M]. 3rd ed. Berlin: Springer, 2008.

[3] XIAO N. GIS Algorithms: Theory and Applications for Geographic Information Science & Technology[M]. Los Angeles: SAGE Publications, 2016.

[4] 汤国安, 杨昕. ArcGIS 地理信息系统空间分析实验教程[M]. 2版. 北京: 科学出版社, 2012.

[5] 邬伦, 刘瑜, 张晶, 等. 地理信息系统——原理、方法和应用[M]. 北京: 科学出版社, 2001.

[6] OPEN GEOSPATIAL CONSORTIUM. OpenGIS Simple Feature Access—Part 1: Common Architecture, Version 1.2.1[EB/OL]. Wayland: OGC, 2011.

[7] CLEMENTINI E, DI FELICE P, VAN OOSTEROM P. A small set of formal topological relationships suitable for end-user interaction[C]//Advances in Spatial Databases (SSD'93). Berlin: Springer, 1993: 277-295.

[8] EGENHOFER M J, FRANZOSA R D. Point-set topological spatial relations[J]. International Journal of Geographical Information Systems, 1991, 5(2): 161-174.

[9] BENTLEY J L, OTTMANN T A. Algorithms for reporting and counting geometric intersections[J]. IEEE Transactions on Computers, 1979, C-28(9): 643-647.

[10] DOUGLAS D H, PEUCKER T K. Algorithms for the reduction of the number of points required to represent a digitised line or its caricature[J]. The Canadian Cartographer, 1973, 10(2): 112-122.

[11] VISVALINGAM M, WHYATT J D. Line generalisation by repeated elimination of points[J]. The Cartographic Journal, 1993, 30(1): 46-51.

[12] SNYDER J P. Flattening the Earth: Two Thousand Years of Map Projections[M]. Chicago: University of Chicago Press, 1993.

## 插图说明

图 3-3、图 3-6、图 3-14、图 3-16 为本书自绘；其余插图引自原课程积累的教学素材，正式出版前须核实各图版权或改绘为原创示意图。以上插图的版权状态为：本书自绘者为原创，可随书授权使用；引自教学素材者仅限课堂内部使用，尚未取得公开发行授权。

## 思考与练习

> **题目标注说明**：【基础】检验概念与手算能力，可当堂完成；【进阶】需综合两节以上内容，或需动手编程验证；【挑战】为开放设计题，评价重点是方案论证与取舍，而非唯一答案。带 ◆ 的题目与书末《课程设计》主线数据相关，建议保留。

### 理论思考题

1. 【基础】用 Haversine 公式计算北京（39.90°N, 116.40°E）与上海（31.23°N, 121.47°E）的球面距离（取 \(R=6371\) km），并与欧氏平面近似结果比较。
2. 【基础】分别用射线法与夹角之和法判断点 \(P(2,2)\) 是否在三角形 \((0,0),(4,0),(0,4)\) 内，写出判断过程。
3. 【进阶】对程序 3-9 中的点 \(P(0,0)\) 与折线 \(L:(0,0)\to(4,0)\)，手工写出九交矩阵的全部九个维度，并解释为何端点接触判为 `Touches` 而非 `Crosses`。
4. 【进阶】构造一对“面—面相接但只共享一个顶点”的多边形，用程序 3-9 求其 DE-9IM 编码，并对照表 3-2 判断命中的关系。
5. 【进阶】用格林公式自行推导多边形面积质心的 \(C_y\) 公式（提示：取 \(P=-y^2/2,\ Q=0\)）。
6. 【基础】推导向量为 \((a,b)\)、过点 \((x_1,y_1)\) 的直线到点 \((x_0,y_0)\) 的距离公式，并说明它为何与式 (3-4) 等价。
7. 【挑战】若把本章的“点到线段距离”用于第 2 章三地块的共享边判定，容差取多大才既能合并同一条边、又不会把相邻但不同的两条边误判为同一条？请给出与坐标精度、比例尺相关的取值依据（可参考附录 B.3）。

### 诊断题（找错）

1. 【进阶】下面这段 Haversine 实现通过了一个“同纬度两点”的测试用例，但在实际数据上被发现误差近 1%。请完成：(a) 指出两处缺陷；(b) 说明为何同纬度用例无法暴露第一处缺陷；(c) 用北京（116.4074°E, 39.9042°N）与新加坡（103.8198°E, 1.3521°N）验算，给出错误结果与正确结果（参考值 4471.9 km）；(d) 写出修正后的两行代码。

```python
import math

def haversine(lon1, lat1, lon2, lat2, R=6371008.8):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p1) * math.sin(dl / 2) ** 2
    return 2 * R * math.asin(math.sqrt(a))
```

> 提示：先对照式 (3-3) 逐项比对 \(a\) 的两个加项，再考虑两端极端情形：两点**几乎重合**时 \(a\to0\)，\(\sqrt a\) 与 `asin` 都没有问题；真正出问题的是两点**接近对跖**时 \(a\to1\)，此时舍入让 \(a\) 略微超过 1 就会抛 `math domain error`，即便不越界，`asin` 在 \(a\approx1\) 处的有效位数也会急剧损失。正解是把 `asin(√a)` 改写为 `atan2(√a, √(1−a))`，并说明为什么后者在整个区间上都稳定。

### 开放设计题

1. 【挑战】◆ 某市规划部门要在一套 1:500 地形图上批量审查“建筑退让道路红线 30 m”，数据规模为 30 万栋建筑、8 万条道路（含立交），坐标系统为 CGCS2000 3° 带高斯投影，业务要求：(a) 退让距离的判定误差不超过 0.2 m；(b) 全量审查在 10 分钟内完成；(c) 结论可复核，能定位到具体的越界建筑与对应道路弧段。请给出完整方案并逐项论证：坐标与投影是否需要变换、缓冲区用圆弧连接还是平角连接及每段圆弧的离散点数、关系判定该用 `contains`／`covers`／`intersects` 中的哪一个、拓扑容差如何取、是否需要先做压缩简化、以及是否需要空间索引；最后说明方案在“立交桥上下层重叠”这一特殊情形下会失效的原因与补救办法。

### 上机实验题

1. 【基础】生成或下载一条含约 5000 个点的轨迹数据（可在代码中用参数方程合成一条带噪声的曲线）。
2. 【进阶】不依赖第三方简化库，手写实现 D-P 算法，输出简化后的 GeoJSON。
3. 【基础】调用 `Shapely` 的 `simplify` 方法，对比结果顶点数与执行时间。
4. 【挑战】思考：当轨迹点为经纬度坐标时，用平面欧氏距离计算“垂直距离”会引入多大误差？在什么纬度、什么尺度下该误差可以忽略？什么情况下必须改用球面距离？请给出定量判据（提示：把 \(\Delta\lambda\) 折合为 \(\Delta x=R\cos\varphi\,\Delta\lambda\)，比较 \(\Delta x\) 与实际长度的相对差）。
