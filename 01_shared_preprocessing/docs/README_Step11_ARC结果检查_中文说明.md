> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 11：Cell Ranger ARC 结果检查

本步骤使用 `Step11_check_cellranger_arc_results.py`，检查 22 个样本的 Cell Ranger ARC 关键输出文件和基础指标，帮助确认哪些样本可以继续进入下游分析。

本次按原稿保存脚本并编写说明，没有审查、修改或运行该脚本。

## 1. 文件用途

- `Step11_check_cellranger_arc_results.py`：逐样本检查结果，并在终端打印检查结论。
- `README_Step11_ARC结果检查_中文说明.md`：说明输入、检查内容、运行方法和结果含义。

## 2. 输入目录

脚本中的项目根目录固定为当前用户的 `~/rice_singlecell_atlas`。对于你的 Linux 账户，对应：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

脚本读取两个位置：

```text
metadata/cellranger_libraries/*.csv
results/cellranger_arc/样本名/outs/
```

第一个目录用于确定预期样本。脚本提取 CSV 文件名，去掉 `.csv` 后作为样本名，再按名称排序。例如，`Culm_Rep1.csv` 对应 `Culm_Rep1`。

第二个目录提供每个样本的 ARC 结果。这里的样本名必须与文库 CSV 文件名对应。

## 3. 每个样本检查哪些文件

脚本要求每个样本的 `outs/` 中存在以下 12 个文件，并且文件大小大于 0：

```text
summary.csv
web_summary.html
filtered_feature_bc_matrix.h5
raw_feature_bc_matrix.h5
gex_molecule_info.h5
atac_fragments.tsv.gz
atac_fragments.tsv.gz.tbi
atac_peaks.bed
gex_possorted_bam.bam
gex_possorted_bam.bam.bai
atac_possorted_bam.bam
atac_possorted_bam.bam.bai
```

这些文件覆盖结果摘要、表达矩阵、GEX 分子信息、ATAC 片段与峰，以及 GEX、ATAC 的 BAM 和索引。

检查文件是否存在和非空，并不等于验证文件内部内容全部正确。

## 4. 从 summary.csv 读取哪些指标

脚本将 `summary.csv` 第一行作为字段名，第二行作为字段值，读取以下五项指标：

- `Estimated number of cells`：估计细胞数，在终端显示为 `Cells`。
- `GEX Valid barcodes`：GEX 有效条形码指标，显示为 `GEX_bc`。
- `GEX Reads mapped confidently to genome`：GEX 可信基因组比对指标，显示为 `GEX_map`。
- `ATAC Valid barcodes`：ATAC 有效条形码指标，显示为 `ATAC_bc`。
- `ATAC Confidently mapped read pairs`：ATAC 可信比对读段对指标，显示为 `ATAC_map`。

脚本尝试将这五项转换为数值。终端中的四项条形码、比对指标直接显示读取到的数值，保留三位小数，没有额外转换为百分比。

## 5. 如何判定通过或异常

一个样本出现以下任意情况，就会加入异常样本列表：

- 必需文件缺失。
- 必需文件大小为 0。
- `summary.csv` 读取失败。
- 五项核心指标中的任意一项缺失或无法转换为数值。
- 任意一项核心指标小于或等于 0。

没有记录到上述问题的样本加入通过列表。

最终只有全部预期样本通过，并且通过样本数正好为 22，脚本才打印：

```text
[OK] 22 / 22 样本结果完整
```

如果存在异常样本，脚本打印样本名和具体问题，并以退出码 `1` 结束。如果没有异常，但样本数不是 22，也会以退出码 `1` 结束。全部通过时正常结束，退出码为 `0`。

## 6. 在 Linux 上运行

将本地保存的 Python 文件放到你的 Linux 项目根目录，然后运行：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
python3 Step11_check_cellranger_arc_results.py
```

如果希望保留终端结果，可以保存为日志：

```bash
mkdir -p logs
python3 Step11_check_cellranger_arc_results.py > logs/step11_arc_results_check.log 2>&1
```

脚本使用 Python 标准库，不需要额外的 Python 分析包。

## 7. 输出及其含义

输出包含预期样本数、每个样本的五项核心指标、通过样本数、异常样本数，以及异常原因。

脚本只输出终端信息，不额外生成 CSV 汇总表，不重新运行 ARC，也不修改 ARC 的结果文件。

这里的“通过”表示关键文件存在且非空、基础指标可以读取且大于 0。它不表示样本的生物学质量已经达到后续分析要求。脚本没有执行细胞过滤、环境 RNA 去除、双胞检测或细胞类型注释。

## 8. 在整体流程中的位置

```text
Step 10：运行 Cell Ranger ARC
    ↓
Step 11：检查关键结果文件和基础指标
    ↓
Step 12：汇总 ARC QC 指标
    ↓
Step 13：Seurat 细胞 QC 和 DoubletFinder 去双胞
```

Step 11 用于确认结果是否具备继续处理的基础条件；Step 12 用于集中查看和比较样本指标；Step 13 才开始在细胞层面进行质量控制和去双胞。

本地文件保存在 Mac 工作区 `/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice`，Linux 数据路径是脚本运行时读取的位置。本次保存没有连接或写入 Linux 服务器。
