# 空间数据结构与算法

理论课讲义，面向 GIS 专业本科生与研究生。

本书以笔者多年讲授本课程的 PPT 和讲稿为基础，取“以空间实体为主线”的写法，把"空间数据的组织方式"和"作用在其上的算法"放在同一条线上讲：第 1 章确立度量与复杂度基准，第 2～3 章讲矢量数据组织与其上的几何算法，第 4～5 章讲栅格组织与矢栅转换，第 6 章讲空间索引（四叉树、k-d 树、R 树、矢量瓦片），第 7～8 章讲表面数据组织与表面算法，第 9～10 章讲网络数据组织与网络算法。附录 A～D 提供开源库速查、精度评定、课程设计与 16 次上机实验。

## 章节结构

- [前言](preface.md)：本书的定位、读者对象与阅读路线
- [第1章 导论](ch01-introduction.md)：空间数据模型、度量与复杂度
- [第2章 矢量数据结构](ch02-vector-data-structures.md)：实体型与拓扑型结构（Coverage、弧段—结点表、TopoJSON）及常见矢量数据格式
- [第3章 矢量算法](ch03-vector-algorithms.md)：距离与面积、DE-9IM 空间关系判定、拓扑运算、几何与投影变换、四种矢量压缩算法
- [第4章 栅格数据结构和算法](ch04-raster-structures-algorithms.md)：游程编码、四叉树、链码、块式编码，金字塔、卷积、叠加与邻域分析、连通域标记与距离变换
- [第5章 矢量和栅格的转换算法](ch05-raster-vector-conversion.md)：栅格化与栅格转矢量（边界追踪）
- [第6章 空间索引](ch06-spatial-index.md)：BST、k-d 树、四叉树、R 树，索引的工程选型与矢量瓦片（MVT）
- [第7章 表面数据结构](ch07-surface-structures.md)：规则格网内插、不规则三角网（TIN）、等值线生成、点云与 LiDAR 表面建模
- [第8章 表面算法](ch08-surface-algorithms.md)：坡度坡向、曲面面积、粗糙度、谷脊特征、剖面、通视、淹没、流向与汇流累积
- [第9章 网络数据结构](ch09-network-structures.md)：图的基本概念、邻接表与 CSR/CSC 存储、网络数据集与连通性建模
- [第10章 网络算法](ch10-network-algorithms.md)：图遍历、最小生成树、最短路径（Dijkstra/A*）、服务区与选址等网络分析专题
- [附录 A Python 地理空间库](app-a-python-libraries.md)：GDAL、Rasterio、Shapely、SciPy 等开源库的定位、协同工作流与选型
- [附录 B 质量、误差与精度](app-b-data-quality.md)：误差来源、位置精度评定、拓扑错误与容差、分辨率效应、入库质检清单
- [附录 C 课程设计指导](app-c-course-design.md)：从 OSM 数据到服务区分析的六阶段项目主线
- [附录 D 实验指导](app-d-labs.md)：16 次上机实验的任务、验收阈值与评分
- [修订记录](revision-notes.md)：V2 → V4 的改动、勘误与文档工程约定

全书目录见左侧导航（对应 `SUMMARY.md`）。

## 配套资源

- **可运行代码**：每章示例对应独立仓库 [SpatialDataStructuresAndAlgorithms](https://github.com/zhangfeng0826/SpatialDataStructuresAndAlgorithms)，采用 MIT 许可，含 `run_all.py` 批量自检与 16 组实验代码。
- **许可**：本讲义文字与插图采用 CC BY-NC-SA 4.0，条款见 [LICENSE](LICENSE)；课堂使用无需另行授权，如有其他需求请联系作者。
- **引用**：张峰.《空间数据结构与算法》. 山东农业大学, 2026.
