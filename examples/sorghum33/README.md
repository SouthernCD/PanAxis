# Sorghum pangenome example

[中文](#中文)

## Prepare the input

1. Download the publisher's supplementary ZIP and extract `SIData7_orthogroups.csv.gz`. Use `genome` as the accession, `id` as the annotation gene ID, and convert `globHOG` to a six-digit identifier such as `HOG000007`. Retain every accession–gene pair, including multiple copies in the same accession. [Supplementary Data 1–13 ZIP](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-10229-9/MediaObjects/41586_2026_10229_MOESM3_ESM.zip)
2. Obtain the original gene annotations for the 33 assemblies. Use the original GFF3 `gene` features for chromosome assignment and order. Join each row to the corresponding GFF3 by accession and exact gene ID. The study provides Phytozome genome annotations and lists the primary assembly and annotation accessions in Supplementary Table 1. [Phytozome SorghumPan](https://phytozome-next.jgi.doe.gov/sorghumpan/) · [Paper and data availability](https://doi.org/10.1038/s41586-026-10229-9)
3. Within each accession, harmonize the ten chromosome labels to `Chr01`–`Chr10`. Order the matched genes by chromosome and GFF3 start, using the end and gene ID to break ties, and use their 1-based order for `position`. Keep genes on unplaced scaffolds as rows with blank `chromosome` and `position`.
4. Write a UTF-8 TSV with columns `accession`, `gene`, `hog`, `chromosome`, and `position`. The published example prefixes each `gene` value with its accession and a dot. Check that all 988,756 rows and 54,959 HOGs are represented across 33 accessions.

From the repository root, run the build with your local input. The original run placed 53,544 HOGs on ten chromosomes and retained 1,415 unplaced records. The [original PanAxis report](output/report.html) links to the full outputs.

```bash
python -m panaxis build --genes /path/to/sorghum33.genes.tsv.gz --output-dir sorghum33-rebuilt
```

## 中文

1. 下载出版社的补充数据 ZIP，解出 `SIData7_orthogroups.csv.gz`。用 `genome` 作为材料 ID，`id` 作为注释中的基因 ID，将 `globHOG` 格式化成 `HOG000007` 这样的六位编号。保留全部材料–基因记录，包括单份材料内的多拷贝。 [Supplementary Data 1–13 ZIP](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-10229-9/MediaObjects/41586_2026_10229_MOESM3_ESM.zip)
2. 获取 33 份组装的原始 GFF3 注释，取 `gene` 记录，按材料和精确 gene ID 与原始分组表关联。基因所属染色体和位置来自 GFF3。论文补充表 1 列有原始组装和注释的提交号。 [Phytozome SorghumPan](https://phytozome-next.jgi.doe.gov/sorghumpan/) · [论文及数据可用性说明](https://doi.org/10.1038/s41586-026-10229-9)
3. 每份材料的十条染色体统一记为 `Chr01`–`Chr10`。将匹配到的基因按染色体和注释起点排序，相同起点用终点和 gene ID 排序，以从 1 开始的次序填写 `position`。未定位 scaffold 上的成员也保留，`chromosome` 和 `position` 留空。
4. 写成 UTF-8 TSV，字段为 `accession`、`gene`、`hog`、`chromosome` 和 `position`。本例在 `gene` 前加了材料 ID 和一个点。核对输入覆盖 33 份材料、988,756 条记录和 54,959 个 HOG。

准备好本地输入后，用上面的命令运行。原始运行在 10 条染色体上定位了 53,544 个 HOG，并保留了 1,415 条未定位记录。[原始 PanAxis 报告](output/report.html)提供全部输出表和图。
