# 图型与程序索引

输入字段见 [数据索引](DATA_INDEX.md)。DS/S 表示数据集/切片，M 表示指标。空间图默认展示预先指定的 seed=0。

## 1. 每个绘图代码文件

| 文件 | 实际能画的图 | 输入 | 输出文件名前缀（省略扩展名） |
|---|---|---|---|
| scripts/plot_python.py | ARI/NMI 箱线+切片点、性能矩阵、Fixed vs SpatialCapacity 配对连线、耗时散点、种子稳定性 | metrics.csv | benchmark_M, heatmap_M, paired_M, runtime_accuracy, seed_stability |
| 同上 | 容量预算–ARI 曲线、预算–耗时权衡、消融横条与切片点 | budget.csv, ablation.csv | capacity_curve_DS, budget_tradeoff_DS, ablation_DS |
| 同上 | 组织参考图、20/52类颜色图例、各模态连续空间图（容量/熵/UMI/RNA/形态/空间）、容量箱线、容量–熵密度 | spots.csv | reference_DS__S, domain_legend_DS, capacity_map_, entropy_map_, umi_map_, RNA_map_, Histology_map_, Spatial_map_, domain_capacity_, capacity_entropy_ |
| 同上 | 多算法空间比较、预测错误空间图、匹配后类别召回、混淆矩阵 | spots.csv, predictions.csv | spatial_comparison_, error_map_, rare_recall_, confusion_; recall CSV |
| 同上 | 预计算 UMAP 组织域分布 | embedding.csv, spots.csv | embedding_DS__S |
| scripts/plot_R.R | 分数据集 ARI/NMI 箱线+散点、雨云图 | metrics.csv | r_box_M, r_raincloud_M |
| 同上 | 组织容量小提琴 | spots.csv | r_capacity_violin_DS |
| 同上 | Marker 气泡、基因标准化聚类热图 | markers.csv | r_marker_dot, r_marker_heatmap |
| 同上 | 差异表达火山、通路富集气泡 | de.csv, enrichment.csv | r_volcano, r_enrichment |
| 同上 | 类别桑基、弦图、UpSet 基因集合交集 | transitions.csv, gene_sets.csv | r_alluvial, r_chord, r_upset |
| advanced/benchmark.py | 配对完整切片平均排名、相对基线增益矩阵（ARI/NMI/MacroF1/RareF1/BoundaryF1） | metrics.csv | rank_M__DS, paired_delta_M__DS |
| 同上 | 时间/显存/平均维度 Pareto、同预算配对 | metrics.csv, budget.csv | pareto_seconds_, pareto_memory_gb_, pareto_mean_dim_, equal_budget_ |
| 同上 | 扰动响应、参数敏感性、预计算效果量森林图、类别 Recall/F1 矩阵与稀有类增益 | robustness.csv, sensitivity.csv, effects.csv, class_metrics.csv | robustness_, sensitivity_, forest_, class_recall_, class_f1_, rare_gain_ |
| advanced/spatial.py | H&E参考及预测叠加、ROI对照、单基因空间表达、图边界错误、邻域富集 | spots.csv; images.csv, predictions.csv, rois.csv, gene_spatial.csv, spatial_edges.csv, neighborhood.csv 按需 | he_reference_, he_prediction_, roi_, gene_map_, graph_boundary_, neighborhood_; graph boundary CSV |
| advanced/mechanism.py | 三维容量分布（非组织物理高度）、证据三元图（须非负可比较）、证据冲突图 | spots.csv | capacity_landscape_, evidence_ternary_, conflict_map_ |
| 同上 | 迭代容量轨迹、容量热图、堆叠分配流、潜在维度支持矩阵 | capacity_trace.csv, dimension_support.csv | capacity_trace_, capacity_step_matrix_, capacity_allocation_, support_matrix_ |
| 同上 | 正负 pair 修正分解、净修正、优化收敛、理论预测对照、残差 | pair_audit.csv, optimization.csv, theory.csv | pair_decomposition_, net_pairs_, optimization_, theory_fit_, theory_residual_ |
| advanced/biology.py | GSEA运行分数与hit、组成比例、基因通路网络、配体受体矩阵 | gsea_curve.csv, composition.csv, gene_network.csv, ligand_receptor.csv | gsea_, composition_, gene_term_network, ligand_receptor_ |
| advanced/plot_R.R | 多层注释基因热图、环形基因热图、通路分布半小提琴、相关性矩阵 | markers.csv+domain_annotations.csv, pathway_scores.csv, correlations.csv | r_annotated_heatmap, r_circular_heatmap, r_pathway_distributions, r_correlation |
| advanced/profiles.py | 多基因空间图谱（每页最多12个基因）、组织域表达均值矩阵、非零比例气泡 | spots.csv+gene_spatial.csv | gene_atlas_, gene_domain_matrix_, gene_domain_dot_; gene_domain_means CSV |
| 同上 | 预定义空间轴位置图、沿轴容量/证据/基因分布（点与分箱中位数） | spots.csv+spatial_axis.csv; gene_spatial.csv 可选 | axis_map_, axis_profile_ |
| 同上 | 多基因堆叠小提琴（每页最多8个基因） | expression_distribution.csv | stacked_expression_violin_ |
| workflow/spatial_qc.py | 类别大小、Lorenz 曲线、UMI/基因数/线粒体比例/容量分布、UMI–容量密度 | spots.csv | class_size_, class_lorenz_, qc_distribution_, qc_umi_capacity_ |
| 同上 | 图度数分布、度数空间图、组织混合矩阵、同质性、描述性 Moran's I 热图 | spots.csv+spatial_edges.csv | graph_degree_, graph_degree_map_, graph_domain_mixing_, graph_domain_homophily_, moran_ |
| 同上 | 不画图：统计K/有效K、复核原始标签ARI/NMI | spots.csv+predictions.csv; metrics.csv 可选 | slice_qc.csv, moran_descriptive.csv, metric_recheck.csv |
| workflow/assemble.py | 按布局将PDF子图拼成多面板大图，添加a/b/c编号 | 单页PDF+布局JSON | 自定义文件名；保留源矢量内容 |
| workflow/gallery.py | HTML图册，不新增科学统计图 | 各模块 manifest 与对应文件 | index.html |

## 2. 分子分析程序

| 程序 | 分析及图表 | 输出 |
|---|---|---|
| analysis/export_counts.py | 原始计数的 Marker 描述统计；配对供体 pseudobulk | markers.csv → 气泡/热图；pseudobulk_counts.csv、pseudobulk_samples.csv |
| analysis/paired_de.R | 供体配对 edgeR 差异表达 | de.csv → 火山图；tested_genes.csv |
| analysis/ora.py | 指定 GMT 与检验背景的通路富集 | enrichment.csv → 富集气泡 |
| analysis/spatial_variation.py | 切片内 Moran I 置换检验 | svg_moran_DS__S.pdf/svg、spatial_variation.csv |

具体分析命令见 [分子分析说明](analysis/README.md)。

## 3. 数据接入与图版

| 程序 | 用途 |
|---|---|
| adapters/prepare_h5ad.py | H5AD 显式字段、基因表达、预测及图结构转入绘图数据 |
| adapters/prepare_visium.py | 标准 Visium 坐标与实验元数据匹配、图像缩放 |
| workflow/audit.py | 检查输入表、关键字段与重复记录 |
| workflow/assemble.py | 按毫米布局组合 PDF 子图 |
| workflow/gallery.py | 生成可浏览的图册 |

## 4. 论文图版建议

| 图版 | 内容 | 程序 |
|---|---|---|
| Figure 1 | 科学问题与方法框架 | 原创示意另行绘制 |
| Figure 2 | 跨数据集 Benchmark | plot_python.py、plot_R.R、benchmark.py |
| Figure 3 | BRCA 复杂肿瘤组织 | spatial.py、profiles.py |
| Figure 4 | 小鼠脑细粒度解剖区域 | spatial.py、spatial_qc.py、benchmark.py |
| Figure 5 | 动态容量与信息机制 | mechanism.py、profiles.py |
| Figure 6 | 分子生物学证据 | biology.py、plot_R.R、profiles.py、analysis/ |
| Figure 7 | 消融、效率、鲁棒性 | plot_python.py、benchmark.py |
| 补充图 | 各项独立证据 | 根据真实实验选择 |

图版为建议，并非已生成的论文结果。拼版见 [说明](workflow/README.md)。
