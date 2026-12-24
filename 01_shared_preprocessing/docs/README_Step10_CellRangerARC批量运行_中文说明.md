> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 10：Cell Ranger ARC 批量分析说明

本步骤把 Step 8 生成的 FASTQ、Step 9 生成的文库 CSV 和水稻参考组装交给 Cell Ranger ARC，分别完成每个 Multiome 样本的 RNA 和 ATAC 分析。

一个样本对应一个任务、一个输出目录。Rep1、Rep2 在这里分别处理，同一样本的多个 SRR 由其文库 CSV 一起输入。这里还没有进行 Seurat QC、DoubletFinder、重复合并或细胞类型注释。

原稿内部注释写成了 Step 11。当前文件名和步骤标识统一为 Step 10，分析内容保持一致。

## 1. 保存了哪些文件

- `Step10_cellranger_arc_all.slurm`：正式运行脚本。
- `rice_analysis_2026/shared_preprocessing/backups/10_cellranger_arc_all_original.slurm`：原稿备份，保留原有逻辑，仅去掉终端提示符和粘贴产生的转义格式。
- `README_Step10_CellRangerARC批量运行_中文说明.md`：本说明。

这些文件保存在当前电脑的 `Single_cell_multiomics_in_rice` 目录。运行时把正式脚本放到 Linux 项目目录 `/public/home/liuzhongpeng/rice_singlecell_atlas/`。

## 2. 输入和输出

默认项目根目录为 `$HOME/rice_singlecell_atlas`，在你的 Linux 环境中对应：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/
├── metadata/
│   └── cellranger_libraries/
│       ├── Culm_Rep1.csv
│       ├── Culm_Rep2.csv
│       └── ……共22个样本CSV
├── fastq/
│   └── ……Step 8的FASTQ，由CSV指定完整路径
├── reference/
│   └── MSU7/MSU7/
│       └── ……cellranger-arc mkref生成的参考目录
├── logs/
│   ├── arc.作业编号_任务编号.out
│   └── arc.作业编号_任务编号.err
└── results/
    └── cellranger_arc/
        ├── Culm_Rep1/outs/
        ├── Culm_Rep2/outs/
        └── ……共22个样本目录
```

`--reference` 指向 ARC 参考目录，不是单独的 GTF 或 FASTA 文件；`--libraries` 指向 Step 9 生成的单个样本文库 CSV。CSV 中的 `fastqs`、`sample`、`library_type` 告诉 ARC 到哪里读取文件、使用哪个 FASTQ 前缀、对应 RNA 还是 ATAC 文库。[ARC 参数说明](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/command-line-arguments)

## 3. 脚本的三个小步骤

### Step 10.1：选择当前样本

脚本收集文库目录中的 22 个 CSV，按文件名排序。

```bash
LIBRARIES=("$LIB_DIR"/*.csv)
```

Slurm 的任务编号从 1 开始，Bash 数组下标从 0 开始，所以使用 `TASK_ID - 1` 提取 CSV。

```bash
LIB="${LIBRARIES[$((TASK_ID - 1))]}"
```

例如：任务 1 读取 `Culm_Rep1.csv`，任务 2 读取 `Culm_Rep2.csv`。CSV 文件名去掉目录和 `.csv` 后得到样本名。

正式版检查 CSV 数量、任务编号和所选文件，避免任务编号缺失或越界时选错样本。`LC_ALL=C` 固定排序规则；`nullglob` 让没有匹配文件时得到空数组。

### Step 10.2：检查运行条件

确认 ARC 命令可用、参考目录存在、CPU 参数有效，以及 ARC 内存预算低于 Slurm 分配的内存，然后创建 `results/cellranger_arc` 并进入该目录。

已有的样本目录继续保留，交给 ARC 判断是否完成或能够恢复。

### Step 10.3：运行 ARC 并检查输出

```bash
cellranger-arc count \
    --id="$SAMPLE" \
    --reference="$REF" \
    --libraries="$LIB" \
    --create-bam=true \
    --localcores="$CORES" \
    --localmem="$ARC_MEM"
```

ARC 从 RNA 文库生成基因表达 counts，从 ATAC 文库生成片段、峰及相关分析结果，并报告细胞条形码和质量指标。两个模态属于同一 Multiome 样本。[ARC 单样本分析说明](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/single-library-analysis)

ARC 正常退出后，脚本检查下游需要的文件是否存在且非空；全部通过才打印 `[OK]`。这个检查不能替代后续对生物学质量的判断。

`set -euo pipefail` 使关键命令失败、使用未定义变量或管道失败时停止，避免失败后仍打印成功。

## 4. 资源参数是什么意思

```bash
#SBATCH --array=1-22%1
#SBATCH --cpus-per-task=64
#SBATCH --mem=300G
#SBATCH --time=3-00:00:00
```

- `1-22`：提交 22 个数组任务，每个处理一个样本。
- `%1`：同一时间最多运行一个数组任务，其他任务等待。
- `--cpus-per-task=64`：给当前样本申请 64 个 CPU。
- `--mem=300G`：给当前任务申请 300G 内存。
- `--time=3-00:00:00`：单个任务的时间上限为 3 天。
- `-p Low`：沿用你的集群分区设置。
- `-N 1`、`-n 1`：一个任务在一个节点运行；ARC 内部使用申请到的多个 CPU。

按你目前可用的 64 核、480GB 内存配置，默认同时处理一个样本。`%1` 限制的是同时运行的样本数，不会把单个样本限制成一个 CPU。Slurm 不保证数组任务严格按编号依次开始。[Slurm 数组任务说明](https://slurm.schedmd.com/job_array.html)

ARC 中的参数：

- `--id`：样本输出目录名，例如 `Culm_Rep1`。
- `--reference`：水稻 ARC 参考目录。
- `--libraries`：当前样本的文库 CSV。
- `--create-bam=true`：输出 RNA 和 ATAC 的 BAM 文件。
- `--localcores`：ARC 本地执行使用的 CPU 数；正式版从 `SLURM_CPUS_PER_TASK` 读取，默认 64。
- `--localmem=280`：ARC 的 280GB 内存预算，在 Slurm 的 300G 配额内留出余量。它是 ARC 调度阶段使用的预算，不是操作系统层面的硬性内存上限。[ARC 参数说明](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/command-line-arguments)

## 5. 如何在 Linux 上提交

先确保 Step 9 已成功生成全部 22 个 CSV，并且当前环境可以运行 `cellranger-arc --version`。然后：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
mkdir -p logs
sbatch Step10_cellranger_arc_all.slurm
```

`logs` 必须在提交前创建，因为 Slurm 在脚本正文执行前就需要打开日志文件。`results/cellranger_arc` 由脚本创建。

不要直接用 `bash Step10_cellranger_arc_all.slurm` 启动正式批量分析；它需要 Slurm 提供数组任务编号。

日志中的 `%A` 是数组作业编号，`%a` 是任务编号；每个任务的日志也会写出样本名，便于定位错误。[Slurm 数组任务说明](https://slurm.schedmd.com/job_array.html)

## 6. 已有结果怎样处理

原稿仅检查 `outs/summary.csv` 非空就跳过。这个条件不足以确认全部下游文件完整，修正版改为再次调用相同的 ARC 命令，由 ARC 检查已有流程状态，再检查必要输出。

ARC 对同一 `--id` 的已有流程支持恢复，但需要保持原来的运行参数。如果目录不是有效的 ARC 流程目录、原来的流程还在运行，或者调用参数发生变化，ARC 会报错，脚本也会停止。修正版不删除已有样本目录或锁文件。[ARC 恢复与故障说明](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/resources/troubleshooting)

只重新提交某些任务时，可以在命令行指定数组范围。例如，在 CSV 文件名保持不变时，17、18 对应 `Spikelet_s4_Rep1`、`Spikelet_s4_Rep2`：

```bash
sbatch --array=17-18%1 Step10_cellranger_arc_all.slurm
```

已有流程恢复时，保持原来的 ARC 安装、参考、文库 CSV 和计算参数。正在运行这些数组任务期间也应保持文库目录不变，确保任务编号与样本的对应关系稳定。

## 7. 下游重点使用哪些结果

- `summary.csv`、`web_summary.html`：样本整体质量指标和分析报告。
- `filtered_feature_bc_matrix/`、`filtered_feature_bc_matrix.h5`：保留的细胞条形码矩阵，供原来的 Step 13 读取 RNA 表达。
- `raw_feature_bc_matrix.h5`：包含更多条形码的未过滤矩阵，供 CellBender 版本使用。
- `atac_fragments.tsv.gz`、`.tbi`、`atac_peaks.bed`：后续 ATAC、Signac 等分析的主要输入。
- `per_barcode_metrics.csv`：条形码相关质量指标。
- `gex_possorted_bam.bam`、`atac_possorted_bam.bam` 及其 `.bai`：比对结果和索引。

表达矩阵同时包含多个 feature type，RNA 分析时提取 `Gene Expression`；这与之前 Step 13 的读取逻辑衔接。

## 8. 本次检查的范围

正式版和备份版均通过 Bash 语法检查。使用临时模拟 ARC 验证了 22 个任务与样本的对应关系、参数传递、已完成目录、未完成目录恢复、运行失败传播及必要输出缺失等情况。

检查没有运行真实 Cell Ranger ARC 或 Slurm，也没有访问或修改 Linux 上已有的分析结果。
