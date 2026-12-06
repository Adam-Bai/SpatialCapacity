# SpatialCapacity Visualization

空间转录组组织域识别、动态容量分析与分子生物学制图。Python 和 R 共享颜色配置，支持 BRCA、Mouse Brain 及其他具有空间坐标的组织切片。

## 图型

| 研究内容 | 图型 | 程序 |
|---|---|---|
| 性能比较 | 箱线图、雨云图、性能热图、配对增益、排名、Pareto、消融 | [Python](scripts/plot_python.py) · [R](scripts/plot_R.R) · [Benchmark](advanced/benchmark.py) |
| 组织结构 | H&E叠加、组织域、ROI、预测错误、边界、邻域、UMAP | [Spatial](advanced/spatial.py) · [Python](scripts/plot_python.py) |
| 动态容量 | 空间容量、分配轨迹、维度支持、三元证据、冲突、pair修正、理论与残差 | [Mechanism](advanced/mechanism.py) |
| 基因表达 | Marker气泡、基因热图、空间图谱、空间梯度、堆叠小提琴 | [Profiles](advanced/profiles.py) · [R](advanced/plot_R.R) |
| 分子功能 | 火山图、富集气泡、GSEA曲线、基因网络、配体受体、UpSet、弦图 | [Biology](advanced/biology.py) · [R](scripts/plot_R.R) |
| 组织质控 | 类别大小、Lorenz曲线、UMI、Moran I、邻域混合 | [QC](workflow/spatial_qc.py) |

完整文件、输入及输出对应关系见 [图型索引](FIGURE_INDEX.md) 和 [数据索引](DATA_INDEX.md)。

## 使用

在 visualization 目录执行（Ubuntu 已有 R）：

    bash install.sh

准备实际结果后：

    bash run_v3.sh source_data/BRCA20 output/BRCA20 pdf,svg
    bash run_v3.sh source_data/MouseBrain52 output/MouseBrain52 pdf,svg

结果目录中的 index.html 可浏览各子图。支持 PDF、SVG、PNG、TIFF；位图输出为 600 DPI。建议每次分析使用新的输出目录。

## 数据与分析

- [H5AD / Visium 数据接入](adapters/README.md)
- [Marker、配对差异表达、通路富集与空间变异分析](analysis/README.md)
- [多面板 PDF 拼版](workflow/README.md)
- [输入表头模板](source_data/templates)
- [统一配色](config/palette.json)

坐标须与组织图像匹配，预测使用原始聚类标签。Hungarian 匹配仅用于图示和匹配后类别评估，不参与训练或 ARI/NMI 计算。单切片表达分析为描述性分析；供体层面推断须有独立生物学重复。GSEA 与配体受体图读取外部分析结果。

## 检查

    bash tests/check_sources.sh
    bash run_v3.sh --demo pdf,svg

示例数据为合成数据，不是科研结果。当前完整 Ubuntu 实机验收尚未完成。
