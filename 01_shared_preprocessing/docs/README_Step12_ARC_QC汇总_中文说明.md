> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 12：Cell Ranger ARC QC 汇总

## 文件用途

`Step12_collect_cellranger_arc_QC.py` 将 22 个样本的 Cell Ranger ARC `summary.csv` 合并为一张 QC 总表，便于集中查看和后续比较。每个样本占一行，第一列为 `Sample`，后面保留各样本报告中的所有指标。

本次仅保存用户原稿并整理说明，没有检查、修改或运行分析代码；粘贴中的终端提示符和代码块标记不属于脚本，保存时还原为 Python 格式。

## 输入和输出

脚本的项目根目录为：

```text
~/rice_singlecell_atlas
```

在当前 Linux 账户下对应：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

输入来自：

```text
results/cellranger_arc/*/outs/summary.csv
```

其中 `*` 为样本目录，例如：

```text
results/cellranger_arc/Culm_Rep1/outs/summary.csv
```

输出保存为：

```text
metadata/cellranger_arc_QC.tsv
```

`metadata` 使用前序步骤已经建立的目录，脚本本身不会创建这个目录。输出以写入模式打开，再次运行会覆盖同名 QC 总表。

## 脚本逻辑

### 1. 收集每个样本的 QC 指标

脚本查找所有符合输入路径的 `summary.csv`，按完整路径排序后逐个读取。

每个文件的第一行作为字段名，第二行作为对应值，通过 `dict(zip(header, values))` 组成“指标名 → 指标值”的字典。脚本从输入路径的倒数第三个部分提取样本名，例如从 `Culm_Rep1/outs/summary.csv` 得到 `Culm_Rep1`，并添加为 `Sample` 字段。

每个样本的字典依次放入 `rows`，用于后续写入总表。

### 2. 要求样本数为 22

终端先打印实际读取到的样本数。只有 `rows` 中正好包含 22 个样本，脚本才继续输出总表；数量不是 22 时会抛出 `RuntimeError` 并停止。

这里的数量来自匹配到并读取的 `summary.csv`，脚本没有读取文库 CSV 来建立另一份预期样本名单。

### 3. 汇总所有字段，写出 TSV

输出字段从 `Sample` 开始，然后按输入文件中首次遇到各指标的顺序加入字段。已经加入的字段不会重复添加，因此总表包含所有输入文件出现过的指标。

`csv.DictWriter` 使用制表符作为分隔符，先写表头，再写每个样本的一行。若某个样本没有其他文件中出现的字段，该位置写为空白。

指标值保留 `summary.csv` 中读取到的原始文本。脚本不转换百分比或数值格式，不计算重复间相关性，也不进行额外筛选。

### 4. 打印完成信息

正常运行时终端会依次显示：

```text
检测到样本数 = 22
[OK] QC汇总完成
输出 = /public/home/liuzhongpeng/rice_singlecell_atlas/metadata/cellranger_arc_QC.tsv
```

以上是脚本正常完成时的输出形式，并非本次已运行得到的结果。

## 在 Linux 上运行

将脚本放到 Linux 项目目录后，在普通终端中运行即可：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
python3 Step12_collect_cellranger_arc_QC.py
```

脚本仅使用 Python 标准库 `csv`、`glob` 和 `os`，无需额外安装 Python 包，无需 GPU，也不需要通过 Slurm 提交。

## 与前后步骤的关系

- **Step 10：ARC 分析**——为每个样本生成计数矩阵、ATAC 结果和 `summary.csv`。
- **Step 11：ARC 结果检查**——检查关键文件是否存在、是否为空，并读取核心指标。
- **本脚本：ARC QC 汇总**——把 22 个样本 `summary.csv` 中的所有字段整理为一张 TSV 总表。
- **`Step12_cellbender_cpu.slurm`：CellBender**——处理背景 RNA，生成可供 CellBender 版 Step 13 使用的表达矩阵。
- **Step 13：Seurat QC 与去双胞**——使用表达矩阵进行细胞质量控制和双胞处理；本脚本的 TSV 是汇总资料，不是 Seurat 表达矩阵输入。

两个文件名称中都带有 `12`，但用途不同：`Step12_collect_cellranger_arc_QC.py` 汇总报告，`Step12_cellbender_cpu.slurm` 处理背景 RNA。
