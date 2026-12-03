# PanAxis

[![PanAxis 项目 DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24692376.svg)](https://doi.org/10.5281/zenodo.24692376)
[![Bioconda 版本](https://img.shields.io/conda/vn/bioconda/panaxis?label=Bioconda)](https://anaconda.org/bioconda/panaxis)

[English](README.md)

**构建群体泛基因组的基因共识坐标系。**

泛基因组研究可以把不同材料的基因划分为层级直系同源组（HOG），但有了分组，仍需要一套统一的染色体坐标，才能在同一条轴上定位和比较这些 HOG。许多祖先染色体重建方法依赖物种树，也常借助外群提供演化信息。对于频繁发生杂交和重组的种内群体，一棵分叉树往往难以完整描述其演化关系。

PanAxis 整合多份材料的原始基因排列和共线性证据，为每条同源染色体建立基因级共识坐标轴，无需指定单一参考基因组，也无需输入外群或系统发育树。这套坐标可用于泛基因组可视化、比较基因组学和群体遗传学分析。

每个 HOG 都有一条主记录，其他候选位置及其支持度也会保留。坐标尚未确定的 HOG 同样列在输出中。

## 快速开始

需要 Python 3.10 或更新版本。 [PanAxis 的 PyPI 页面](https://pypi.org/project/panaxis/)

```bash
pip install panaxis
```

也可以用 Conda 从 Bioconda 安装。

```bash
conda install -c conda-forge -c bioconda panaxis=0.1.0
```

在仓库根目录运行示例。

```bash
panaxis build --genes examples/genes.tsv --output-dir demo-results
panaxis locate demo-results/coordinates.tsv HOG_X HOG_Z
```

也可以在仓库根目录用 `python -m pip install .` 从源码安装，或直接运行 `python -m panaxis`。示例中两份材料支持 `HOG_X` 位于 `HOG_A` 和 `HOG_B` 之间，另一份支持它位于 `HOG_B` 和 `HOG_C` 之间。`HOG_Z` 来自未定位 scaffold，主表的坐标字段为空。

## 33 份高粱材料的真实示例

[输入准备说明](examples/sorghum33/README.md#中文)提供源文件下载链接，并说明如何在本地用补充数据 7 和原始注释生成 PanAxis 输入。输入包含 33 份材料的 988,756 条基因拷贝记录，覆盖 54,959 个 HOG。 [高粱泛基因组论文](https://doi.org/10.1038/s41586-026-10229-9)

PanAxis 0.1.0 将 53,544 个 HOG 定位到 10 条染色体轴上，并保留了 1,415 条未定位记录。随附的输出包括[离线报告](examples/sorghum33/output/report.html)，包含 33 张 dotplot 和共识在首行的群体叠图，以及[主坐标表](examples/sorghum33/output/coordinates.tsv.gz)、[候选位置表](examples/sorghum33/output/candidates.tsv.gz)和[运行摘要](examples/sorghum33/output/summary.json)。

![33 份高粱材料的群体共线性图，首行为 PanAxis 共识轴](examples/sorghum33/output/figures/cohort_collinearity.svg)

*首行是 PanAxis 共识轴，色带连接相邻两行之间的共线性区块。*

![高粱共识轴与 BTx623 的全基因组共线性点图](examples/sorghum33/output/figures/accession-001.svg)

*共识轴与 BTx623 的比较。横轴是共识 HOG 顺序，纵轴是 BTx623 基因顺序。*

![Kamjin 的 5–8 号染色体上的反向 HOG 顺序，与 PanAxis 共识轴及 BTx623 比较](docs/figures/kamjin-reverse-hog-order.png)

*上排展示 Kamjin（PI 660565）相对 PanAxis 共识轴的四个局部反向区块。下排使用单拷贝锚点直接比较 BTx623 与 Kamjin，在对应区域同样观察到反向顺序。珊瑚色为反向链，灰色为周围的同染色体锚点。*

```bash
panaxis build --genes /path/to/sorghum33.genes.tsv.gz --output-dir sorghum33-rebuilt
panaxis locate examples/sorghum33/output/coordinates.tsv.gz HOG038060
```

## 69 份拟南芥材料的真实示例

[基因位点输入](examples/arabidopsis69/genes.tsv.gz)包含 Lian 等（2024）新组装的 69 份拟南芥材料的 1,928,005 条基因拷贝记录，覆盖 33,916 个原始 OG。输入保留多拷贝成员和原始分组中的 6,708 个单基因条目，`hog` 字段沿用作者发布的 OG 编号。全部成员均与原始基因注释的 gene ID 精确匹配。染色体位置取自原始注释的基因起点，未定位 contig 上的成员保留空坐标。分组使用作者基于注释修订前的版本。 [匹配核对表](examples/arabidopsis69/gene_id_match.tsv) · [论文](https://doi.org/10.1038/s41588-024-01715-9) · [源数据（CC0 1.0）](https://doi.org/10.17617/3.AEOJBL)

PanAxis 0.1.0 将 33,880 个 OG 定位到 5 条染色体轴上，并保留了 36 条未定位记录。[离线报告](examples/arabidopsis69/output/report.html)包含染色体证据轨道、69 张全基因组 dotplot 和共识在首行的群体叠图。示例同时提供[主坐标表](examples/arabidopsis69/output/coordinates.tsv.gz)、[候选位置表](examples/arabidopsis69/output/candidates.tsv.gz)和[运行摘要](examples/arabidopsis69/output/summary.json)。

![拟南芥染色体证据轨道，展示核心锚点比例、位置得分中位数和存在备选位置的比例](examples/arabidopsis69/output/figures/chromosome_evidence.svg)

*每个窗口汇总共识轴上连续 100 个 OG。*

```bash
panaxis build --genes examples/arabidopsis69/genes.tsv.gz --output-dir arabidopsis69-rebuilt
panaxis locate examples/arabidopsis69/output/coordinates.tsv.gz OG0019623 OG0007051
```

## 输入和输出

输入为 UTF-8 TSV，可用 gzip 压缩。原始注释中的每个基因拷贝独占一行。

| 字段 | 含义 |
|---|---|
| `accession` | 材料 ID |
| `gene` | 基因 ID，在单份材料内唯一 |
| `hog` | HOG ID。保留所有拷贝，包括 scaffold 上的拷贝 |
| `chromosome` | 同源染色体统一后的编号。未定位的基因留空或填 `.` |
| `position` | 用于排序的正整数，可以是统一方向后的基因序号或起点。未定位的基因可留空或填 `.` |

输入前统一同源染色体编号和方向，并确保队列中的每份材料都有记录。某份材料缺少一条染色体时，该染色体缺少可用于选共有锚点的证据。可用 `--hog-inventory` 提供完整的 HOG 清单，每行一个 ID，允许包括输入中未观测到的 HOG。染色体默认按编号文本排序，也可用 `--chromosome-order Chr01 Chr02` 指定顺序。

结果目录包含数据表和可视化报告。

- `coordinates.tsv` 每个 HOG 一行。主坐标由 `chromosome` 和从 1 开始的共识基因序号 `rank` 组成。未定位 HOG 的这两个字段为空，`chromosome_hint` 可记录其观测到的染色体。
- `candidates.tsv` 保存所有候选位置及可用的左右锚点。`selected` 标记主记录。`position` 是相对于主干锚点的内部坐标，`supporting_accessions` 是保存在 TSV 字段中的 JSON 数组。
- `summary.json` 保存材料列表、支持阈值、基因数、HOG 数及各染色体的锚点和局部冲突统计。
- `report.html` 可离线打开，链接至 `figures/` 中的图和 `collinearity.tsv` 中的逐材料区块表。移动报告时请保留同目录文件。报告包含每 100 个 HOG 汇总的染色体证据轨道、每份材料的全基因组 dotplot，以及共识位于首行、材料按 ID 文本排序的群体叠图。叠图连接相邻两行的同源染色体区块，逐材料 dotplot 也展示跨染色体匹配。只输出数据表时可加 `--no-report`。

## 方法和解释

PanAxis 先选出在每份材料的全基因组输入中恰好出现一次、且始终位于同源染色体上的 HOG。每条染色体按跨材料中位名次固定主干锚点。其他拷贝投影到锚点之间，带权有向图只调整单个锚点区间内的顺序。局部边默认要求至少两份材料支持。

对一个候选位置，每份材料只贡献最强的一条观测。紧邻双侧锚点计 1 票，跨度较宽的双侧锚点计 0.5 票，单侧锚点计 0.25 票。位置分数等于加权票数除以材料总数再乘 100，表示材料对推断位置的支持程度。坐标的单位是基因顺序，分数用于比较定位证据。结果还分别记录染色体、区间和局部顺序的支持度。坐标取决于材料和注释版本，跨分析或跨图比较时应使用同一份已生成的坐标表。

Python API 为 `panaxis.build_coordinates`，接收 `panaxis.GeneLocus` 记录。低层建轴函数和可选的共线性区块查找和比较函数位于 `panaxis.consensus`。用 `.[plot]` 安装绘图依赖后，可以调用其中的 dotplot 函数。

## 引用和许可

如果在研究中使用了 PanAxis v0.1.0，请引用该版本的归档记录。 [版本 DOI 10.5281/zenodo.24692377](https://doi.org/10.5281/zenodo.24692377) · [CITATION.cff](CITATION.cff)

PanAxis 采用 [MIT 许可证](LICENSE)。[NOTICE](NOTICE) 记录共线性区块搜索代码的来源，并保留上游的 BSD-2-Clause 许可和版权声明。真实示例的数据来源见各示例章节。
