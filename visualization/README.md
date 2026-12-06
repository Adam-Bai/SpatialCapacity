# SpatialCapacity Figures v0.1

独立 Ubuntu 论文制图工程。Python 绘制空间、算法和机制图；R 绘制统计和组学图。只读取已计算结果，不训练模型，不根据真实标签选择超参数。

## Ubuntu 启动

```bash
cd /home/dell/jiaxing/bby
git clone https://github.com/Adam-Bai/SpatialCapacity.git
cd SpatialCapacity/visualization
# 可选隔离 Python 环境 + 利用已有 R
bash install.sh
# 或使用已有 Python，仅安装缺失依赖
# python -m pip install -r requirements.txt
# Rscript scripts/install_R.R
bash run.sh --demo pdf
# 正式数据（不要把 demo 当真实结果）
bash run.sh source_data/BRCA20 output/BRCA20 pdf,svg,png
bash run.sh source_data/MouseBrain52 output/MouseBrain52 pdf,svg,png,tiff
```

已有仓库请使用 `git pull --ff-only`。Git 版本只保存源代码、配置、模板与历史 smoke test 日志；模拟 CSV 由 `scripts/demo_data.py` 生成，示例 PDF 和生成文件不提交。正式数据与输出目录默认由 .gitignore 排除。

R 编译失败时，检查 R 版本和 Bioconductor 配对、系统库 (libcurl4-openssl-dev, libssl-dev, libxml2-dev, libcairo2-dev, libfontconfig1-dev, libfreetype6-dev, libharfbuzz-dev, libfribidi-dev, libpng-dev, libtiff-dev, libjpeg-dev, gfortran, build-essential)。不要在算法环境中盲目全量升级。

## 输入数据

`source_data/templates/` 包含仅列头模板。`source_data/demo/` 是纯合成数据，绝非 BRCA 或小鼠真实数据。生产目录可只提供已有表，缺少的模块会记录在 manifest；若存在文件但列缺失则报错。CSV 使用 UTF-8，列名区分大小写；ID 保持字符串，缺失参考标签使用空值。所有输入由实验脚本导出，禁止从论文图像反推虚假结果。

| 文件 | 每行意义 | 字段 |
|---|---|---|
| metrics.csv | 一个切片-方法-种子 | dataset,sample,method,seed,ARI,NMI；可选 seconds,memory_gb,mean_dim |
| spots.csv | 一个 spot | dataset,sample,spot_id,x,y,reference,capacity；可选 umi,entropy,RNA,Histology,Spatial |
| predictions.csv | 一个 spot 的某方法、种子预测 | dataset,sample,spot_id,method,seed,cluster |
| embedding.csv | 一个 spot 的预计算 UMAP | dataset,sample,spot_id,UMAP1,UMAP2,reference |
| budget.csv | 一个切片、容量预算、方法 | dataset,sample,arm,budget,ARI；可选 seconds |
| ablation.csv | 一个切片、消融 arm | dataset,sample,arm,ARI |
| markers.csv | 一个组织域/基因 | domain,gene,mean_expression,fraction (0–1) |
| de.csv | 一次指定对比中的一个基因 | gene,log2FC,padj |
| enrichment.csv | 一次指定富集中的一个 term | term,gene_ratio (数值0–1),count,padj |
| transitions.csv | 真实域和已定义预测域的交叉计数 | reference,predicted,count |
| gene_sets.csv | 一个基因属于一个集合 | gene,set |

- `capacity` 必须是实际分配维数或清楚定义的有效维数。`RNA/Histology/Spatial` 是实际导出的连续证据分数，不假定加和等于1。`entropy` 由算法导出。
- 坐标统一为图像像素或相同的二维组织坐标（x 向右，y 向下）。不要混用阵列坐标和像素坐标；空间对比要求同一 spot 集合。当前未读取 H&E 图像或尺度因子，不会伪造病理叠图和物理比例尺。
- 每次分析使用同一规范化标签和颜色映射；`palette_<dataset>.json` 和独立图例随图输出。52 类默认 Glasbey；若未安装则使用 CIELAB 最大最小距离近似色板，不保证色觉无障碍。跨不同数据集不把同名域自动解释为相同生物学组织。
- 默认空间展示 seed=0（预先确定），非最佳种子。可直接调用 `python scripts/plot_python.py --input ... --output ... --seed 1 --formats pdf`。
- Hungarian 一对一匹配只用于可视化和匹配后类别召回评估，不参与训练。未匹配域为灰色。ARI/NMI 必须来自未改写预测标签；预测漏 spot 时报错，不得借子集提高结果。
- 统计图先对同一切片的 seed 取均值；R 按 dataset 分面，Python 的 benchmark 箱线图跨输入切片汇总，热图按 dataset。用于正式推断时需以患者/独立生物学重复为单位并记录患者层级，不能将 spot 或 seeds 当独立患者。容量图是描述性统计。
- marker/de/enrichment 表对应单个已定义对比/分析；分数据集、组织或对比分开导出。脚本只画已计算统计量，不执行 DE/GSEA/GO/KEGG 推断、不生成显著性星号。火山图默认阈值 FDR<0.05 且 |log2FC|>=1，富集图最多20项，修改需在论文中报告。DE/富集需要真实统计分析及适当背景基因集。

## 图型清单

| Python | R |
|---|---|
| ARI/NMI 箱线+切片点 | ARI/NMI 箱线+切片点（分数据集） |
| ARI/NMI 性能矩阵 | ARI/NMI 雨云图 |
| Fixed vs SpatialCapacity 配对 | 组织容量小提琴 |
| 运行时间–ARI 散点 | Marker 气泡 |
| 种子稳定性 | Marker 基因聚类热图 |
| 预算–ARI 曲线、预算–耗时权衡 | 差异表达火山 |
| 消融图 | 通路富集气泡 |
| 参考组织域、算法对比 | 类别桑基 |
| 20/52类图例及配色映射 | 类别弦图 |
| 容量、熵、UMI、RNA、形态、空间证据图 | UpSet 交集 |
| 匹配错误图、混淆矩阵 | |
| 类别大小–召回、类别召回数据表 | |
| 组织容量箱线、容量–熵 hexbin | |
| UMAP（预计算坐标） | |

## 主题与输出

`config/palette.json` 为两语言共享颜色；白底、无装饰性网格、统一字号，PDF/SVG 可编辑文本、PNG/TIFF 600 DPI。Python 空间点层为了减小文件尺寸采用栅格化，因此并非所有图层都是矢量。若期刊要求全矢量，关闭 rasterized 参数。每种格式均单独输出；正式拼图需在确认真实数据后按论文叙事组装。当前不自动拼整张 Figure 1–7，也不含病理叠图、GSEA 曲线、边界指标计算和基因表达空间图。

## 验收

- Python 源码编译、shell 语法检查通过；缩小版 20 类合成数据完整运行，产生 26 张 PDF，manifest 正常。六切片全量 demo 运行触及原构建环境执行时限，已生成大量 PDF，未确认完整结束。详见 logs。
- 原构建环境无 Rscript，R 脚本和包安装未实机运行验证；需在 Ubuntu 执行 `bash run.sh --demo pdf` 验收。真实 BRCA20/MouseBrain52 未接入，因为实验文件列名、真实坐标和样本映射不在此环境。
- 此包为 v0.1 可复用基础工程，不是最终论文图，也不包含真实实验结果。

## v0.2 — advanced panels

The legacy entry point remains available. For the expanded modules and new templates see [Advanced figure guide](advanced/README.md). Run `bash run_v2.sh --demo pdf` to test the new small synthetic fixture, or `bash run_v2.sh source_data/BRCA20 output/BRCA20 pdf,svg` for real supplied tables. New outputs are written to `advanced_python/` and `advanced_R/`. The v0.2 runtime is not yet verified on Ubuntu.

## v0.3 — publication workflow

Added an input audit, graph QC and descriptive spatial statistics, raw-label ARI/NMI recheck, offline manifest-based gallery, and optional vector PDF panel assembly. See [workflow guide](workflow/README.md). Run `bash run_v3.sh --demo pdf,svg` or `bash run_v3.sh source_data/BRCA20 output/BRCA20 pdf,svg`. Existing v0.1 and v0.2 entry points remain available. Runtime verification on Ubuntu is pending.

## v0.4 — 原生输入、空间梯度与逐文件索引

**先看 [FIGURE_INDEX.md](FIGURE_INDEX.md)：每个程序能画什么图、读什么文件、输出文件名。再看 [DATA_INDEX.md](DATA_INDEX.md)：每个CSV对应哪些图。**

新增 [adapters](adapters/README.md)（H5AD与标准Visium数据转换）、`advanced/profiles.py`（空间轴梯度、多基因空间图谱、表达矩阵/气泡、堆叠小提琴），沿用 `bash run_v3.sh --demo pdf,svg`，自动调度新版模块。可先执行 `bash tests/check_sources.sh` 检查语法。可选H5AD依赖见 `requirements_adapters.txt`。v0.4尚未在Ubuntu完整实跑。

## v0.5 — molecular analysis

新增 [analysis/README.md](analysis/README.md)：真实原始计数的描述性Marker、供体配对pseudobulk、edgeR差异表达、离线ORA和空间基因Moran I检验。分析模块独立调用，不在常规制图过程中自动推断或挑选基因。详见 [FIGURE_INDEX.md](FIGURE_INDEX.md) 与 [DATA_INDEX.md](DATA_INDEX.md)。新增合成检查 `python tests/analysis_demo.py --output output/analysis_smoke`，尚未在Ubuntu执行验证。单张切片不支持独立供体层面的推断。
