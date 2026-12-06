# SpatialCapacity 绘图程序总索引（v0.4）

本索引以源代码实际实现为准。相同图型按切片、基因、指标、方法重复输出不视为新图型。以下输入 CSV 的精确列名见 source_data/templates/。缺失可选文件则跳过，存在但格式错误则报错。所有图默认使用预先指定的 seed=0（空间对比），不以真实标注挑选最佳 seed。输出文件名中的 DS/S 表示 dataset/sample，M 表示指标，G 表示基因。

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

## 2. 不直接绘图的文件

| 文件 | 职责 |
|---|---|
| adapters/prepare_h5ad.py | H5AD指定字段、基因、邻接图、预测及已配准图像转CSV |
| adapters/prepare_visium.py | 标准Space Ranger位置CSV+实验metadata，匹配barcode并按指定图像缩放 |
| advanced/common.py | 主题、读表、检查、颜色、图像保存、manifest |
| advanced/run.py | 统一调度高级Python模块（包括 profiles） |
| scripts/demo_data.py | 旧版20/52类合成测试数据生成器 |
| advanced/demo.py | 小型v0.2–v0.4合成测试数据生成器，含所有新接口示例 |
| workflow/audit.py | 检查表头、空文件、重复关键字段、记录版本和输入清单 |
| workflow/demo_layout.json | 四子图PDF拼版示例（纯合成） |
| config/palette.json | Python/R共享的模型颜色与20类分类色板 |
| install.sh | Python隔离环境及R依赖安装入口 |
| scripts/install_R.R | CRAN/Bioconductor依赖安装 |
| requirements.txt | 基础Python绘图依赖 |
| requirements_adapters.txt | 可选AnnData读取依赖 |
| requirements_assembly.txt | 可选PDF拼版依赖 |
| run.sh | 基础v0.1批量入口 |
| run_v2.sh | 基础+高级绘图入口 |
| run_v3.sh | 数据审计+基础/高级绘图+QC+HTML图册；有pypdf时可拼demo PDF |
| tests/check_sources.sh | Python编译和shell语法检查；可选R语法解析（非实机图像测试） |
| README.md | 项目入口、旧版及版本更新说明 |
| advanced/README.md | 高级图接口与边界说明 |
| workflow/README.md | QC、图册、拼版方法说明 |
| adapters/README.md | H5AD/Visium数据接入方法 |
| FIGURE_INDEX.md | 本索引：逐文件图型与输出 |
| DATA_INDEX.md | 每个输入CSV对应的消费脚本和图型 |
| source_data/templates/*.csv | 仅列头模板，不是可运行实验结果 |
| logs/* | v0.1历史测试日志，不代表当前版本已通过 |
| .gitignore | 排除真实数据、生成图、缓存、环境目录 |

## 3. 按论文图版找程序

| 正文规划 | 推荐文件 |
|---|---|
| Fig.1 方法与理论 | 原创方法示意需另行设计；机制曲线由 advanced/mechanism.py 输出 |
| Fig.2 benchmark | scripts/plot_python.py, scripts/plot_R.R, advanced/benchmark.py |
| Fig.3 BRCA20 | advanced/spatial.py, advanced/profiles.py, scripts/plot_python.py |
| Fig.4 MouseBrain52 | advanced/spatial.py, advanced/benchmark.py, workflow/spatial_qc.py |
| Fig.5 动态容量机制 | advanced/mechanism.py, advanced/profiles.py, scripts/plot_R.R |
| Fig.6 生物学证据 | scripts/plot_R.R, advanced/biology.py, advanced/plot_R.R, advanced/profiles.py |
| Fig.7 消融鲁棒性 | scripts/plot_python.py, advanced/benchmark.py, workflow/spatial_qc.py |
| Supplementary | 所有模块按真实数据与科学问题选择，不能仅因图可生成就写入论文 |
| 所有大图 | workflow/assemble.py，手工定义布局与选择面板 |

## 4. 调用方式

最常用（在 visualization 目录）：

    bash run_v3.sh source_data/BRCA20 output/BRCA20 pdf,svg

单独画新版空间梯度和表达图：

    python advanced/profiles.py --input source_data/BRCA20 --output output/BRCA20/profiles --formats pdf,svg

单独画所有高级图：

    python advanced/run.py --input source_data/BRCA20 --output output/BRCA20/advanced_python --formats pdf

Python基础图、R基础图和QC可分别运行：

    python scripts/plot_python.py --input source_data/BRCA20 --output output/BRCA20/python --formats pdf
    Rscript scripts/plot_R.R source_data/BRCA20 output/BRCA20/R config/palette.json --formats=pdf
    python workflow/spatial_qc.py --input source_data/BRCA20 --output output/BRCA20/qc --formats pdf

所有输入必须是实际结果。模拟测试使用 bash run_v3.sh --demo pdf,svg。当前尚未在用户Ubuntu完整验收，不宣称全部图型已经成功实跑。

## 5. v0.5 分子分析文件（新增）

| 文件 | 做什么 | 对应图及结果 |
|---|---|---|
| analysis/export_counts.py | 从明确指定的H5AD原始计数层导出描述性基因均值、检测比例及配对供体pseudobulk | markers.csv → Marker气泡/热图；pseudobulk_counts.csv、pseudobulk_samples.csv、pseudobulk_qc.csv |
| analysis/paired_de.R | edgeR供体配对准似然差异表达（至少3个合格独立供体） | de.csv → 火山图；tested_genes.csv、de_library_qc.csv |
| analysis/ora.py | 指定GMT与实际检验背景的离线超几何通路富集 | enrichment.csv → 富集气泡图；ora_all_tested.csv |
| analysis/spatial_variation.py | 固定图上的切片内Moran I置换检验，BH校正 | svg_moran_DS__S.pdf/svg，spatial_variation.csv |
| tests/analysis_demo.py | BH与已知Moran值单元检查，生成合成DE/GMT/H5AD示例 | 不直接绘图；全部合成 |
| analysis/README.md | 分析方法、统计边界、命令、输出解释 | 不直接绘图 |

完整调用与统计约束见 [analysis/README.md](analysis/README.md)。旧版绘图入口保持不变；真实生物学分析不自动运行。
