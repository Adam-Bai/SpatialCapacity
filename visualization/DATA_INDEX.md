# 数据文件到图型的反向索引

所有文件位于一次分析的输入目录。精确CSV字段以 source_data/templates 中的表头为准；可选列在下文标出。没有对应结果就不创建文件，不要把空白模板当数据。dataset/sample/spot_id必须使用同一命名体系，预测使用原始cluster，不提前改写为真实标签。坐标x向右、y向下，图像叠加时必须已配准。

| CSV文件 | 每行对应 | 读取脚本 | 能画什么 |
|---|---|---|---|
| metrics.csv | dataset/sample/method/seed一次运行 | plot_python.py, plot_R.R, advanced/benchmark.py, spatial_qc.py | ARI/NMI箱线、雨云、排名、性能热图、配对增益、种子稳定性、Pareto；指标复核 |
| spots.csv | 单spot | plot_python.py, plot_R.R, spatial.py, mechanism.py, profiles.py, spatial_qc.py | 组织域、容量、证据、熵、UMI、冲突、三元图、质控 |
| predictions.csv | 单spot/method/seed预测 | plot_python.py, spatial.py, spatial_qc.py | 多方法对比、错误图、召回/混淆矩阵、病理预测叠加、图边界、ARI/NMI复核 |
| embedding.csv | 单spot预计算二维坐标 | plot_python.py | UMAP图（不计算UMAP） |
| budget.csv | sample/arm/预算 | plot_python.py, benchmark.py | 容量响应、耗时权衡、同预算配对 |
| ablation.csv | sample/arm | plot_python.py | 消融条形和散点 |
| markers.csv | domain/gene已计算均值和非零比例 | scripts/plot_R.R, advanced/plot_R.R | Marker气泡、聚类热图、多层注释、环形热图 |
| de.csv | 一次已定义对比中的gene | scripts/plot_R.R | 火山图 |
| enrichment.csv | 一次已定义富集中的term | scripts/plot_R.R | 通路富集气泡 |
| transitions.csv | reference/predicted交叉计数 | scripts/plot_R.R | 桑基、弦图 |
| gene_sets.csv | gene/set成员关系 | scripts/plot_R.R | UpSet |
| images.csv | sample已配准图像相对路径 | spatial.py | H&E参考/预测叠加、ROI背景 |
| rois.csv | 预指定ROI矩形 | spatial.py | ROI局部放大 |
| gene_spatial.csv | sample/spot/gene表达 | spatial.py, profiles.py | 单基因空间图、多基因图谱、表达均值矩阵、非零比例气泡、轴线基因剖面 |
| spatial_edges.csv | 一个无向图边（无重复/自环） | spatial.py, spatial_qc.py | 图边界、度数、邻接混合、同质性、Moran I |
| neighborhood.csv | domain_a/domain_b已计算z-score | spatial.py | 邻域富集热图 |
| capacity_trace.csv | step/component实际维度分配 | mechanism.py | 容量轨迹、热图、堆叠分配 |
| dimension_support.csv | component/coordinate支持权重[0,1] | mechanism.py | 维度支持矩阵 |
| pair_audit.csv | step四类实际pair修正计数 | mechanism.py | 正负修正与净修正 |
| optimization.csv | method/step真实目标函数 | mechanism.py | 收敛轨迹 |
| theory.csv | 理论预测与观察配对 | mechanism.py | parity与残差 |
| robustness.csv | method/perturbation/level的ARI/NMI | benchmark.py | 扰动曲线 |
| sensitivity.csv | 两个数值参数下的ARI | benchmark.py | 参数热图 |
| effects.csv | contrast/unit的效果量和区间 | benchmark.py | 森林图（不推断区间） |
| class_metrics.csv | domain/method的n,recall,f1 | benchmark.py | 类别矩阵、稀有域增益 |
| gsea_curve.csv | term/rank的running ES和hit | biology.py | GSEA曲线 |
| composition.csv | group/category的fraction | biology.py | 组成堆叠条形 |
| gene_network.csv | term/gene的weight | biology.py | 基因通路关系网络 |
| ligand_receptor.csv | sender/receiver/ligand/receptor已计算score | biology.py | 配体受体矩阵 |
| domain_annotations.csv | domain的容量、大小、组织大类 | advanced/plot_R.R | Marker多层注释和环形热图（需markers.csv） |
| pathway_scores.csv | term/unit已计算score | advanced/plot_R.R | 通路分布半小提琴 |
| correlations.csv | 两个feature的已计算相关系数 | advanced/plot_R.R | 相关性热图 |
| spatial_axis.csv | sample/axis/spot及预先定义distance | profiles.py | 轴线位置图和容量/证据/表达梯度 |
| expression_distribution.csv | sample/domain/gene/unit的表达值 | profiles.py | 堆叠表达小提琴 |

## 重要约束

- metrics 可选：seconds,memory_gb,mean_dim,MacroF1,RareF1,BoundaryF1；spots可选：umi,entropy,RNA,Histology,Spatial,conflict,n_genes,mito_pct；budget可选seconds。
- capacity 是实际分配维度或明确定义的有效维度，不能拿聚类编号替代。
- gene_spatial需要每个基因覆盖当前切片的全部spot，包括真实零值。表达值来自指定层，必须记录是否原始计数/归一化/对数。非零比例气泡仅适用于具有实际零含义的非负表达；没有这种含义时不要解释为检测率。
- spatial_axis的distance由研究者事先定义（物理单位或明确的相对距离），不能从最终聚类正确性反推最佳轴。梯度线是分箱中位数，不代表显著性或因果。
- expression_distribution的unit标识spot或预先定义的观测单位；小提琴是描述性分布，不将spot当独立患者做统计推断。
- 单次对比的DE/富集/marker表请分分析目录保存，避免混合组织或患者。gene_ratio为0–1数值；composition各group的比例和为1。
- graph boundary是图边上的标签不一致，不等同于病理轮廓的物理距离。
- 空间QC、配体受体及通路图本身不证明生物学机制。需独立科学验证。

## v0.5 分析中间产物（非常规绘图模板）

| 文件 | 生成程序 | 消费程序/用途 |
|---|---|---|
| pseudobulk_counts.csv | analysis/export_counts.py | analysis/paired_de.R；gene及各pseudobulk样本原始整数计数 |
| pseudobulk_samples.csv | analysis/export_counts.py | paired_de.R；sample_id, donor, group, n_spots |
| pseudobulk_qc.csv | analysis/export_counts.py | 每供体两组spot数及是否纳入 |
| tested_genes.csv | analysis/paired_de.R | analysis/ora.py；实际通过过滤的检验背景 |
| de_library_qc.csv | analysis/paired_de.R | TMM库大小及归一化因子审计 |
| ora_all_tested.csv | analysis/ora.py | 全部符合大小约束的通路及FDR |
| spatial_variation.csv | analysis/spatial_variation.py | 切片内Moran I、置换p、BH、图规模及常数基因状态 |

`markers.csv`, `de.csv`, `enrichment.csv` 仍为原有图表接口，由上述分析模块生成。各个对比与ORA方向须独立保存。详见 [analysis/README.md](analysis/README.md)。
