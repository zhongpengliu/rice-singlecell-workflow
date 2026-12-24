> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 8：水稻 Multiome 的 SRA 转 FASTQ 与输入整理

本步骤读取 Step1–7 生成的逐 SRR 清单，把已经下载的 SRA 转换成 Cell Ranger ARC 可识别的 GEX、ATAC FASTQ。每个 SRR 单独转换、单独保存、单独记日志；同一个样本的多个 SRR 可以共同用于后续 ARC 分析。

它处理的是测序读段文件，不是细胞表达矩阵。Rep1、Rep2 在这里仍然分开；本步骤不做细胞 QC、DoubletFinder、标准化或聚类。

## 一、文件分别做什么

- `Step08_sra_to_fastq.sh`：检查并修正后的正式转换脚本，日常使用这一份。
- `Step08_sra_to_fastq.slurm`：在 Linux 集群申请资源，通过 micromamba 的 `singlecell` 环境运行正式脚本。
- `rice_analysis_2026/shared_preprocessing/backups/08_sra_to_fastq_original.sh`：附件中的原始转换脚本，保留原逻辑，仅去掉终端提示符。
- `rice_analysis_2026/shared_preprocessing/backups/08_sra_to_fastq_original.slurm`：附件中的原始提交脚本，同样仅用于备份对照。

`bak` 是备份目录，正式运行不需要调用里面的文件。注意，作者原有的 `08.Create_the_ranking_and_score_database.sh` 用于调控网络数据库构建，与我们这里的 Step8 SRA 转 FASTQ 是不同任务。

## 二、输入和输出目录

Linux 项目根目录为：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

输入：

```text
rice_singlecell_atlas/
├── metadata/
│   └── Multiome_SRR_manifest.tsv
└── sra/
    ├── SRR24653526/
    │   └── SRR24653526.sra
    └── 其他 SRR/
        └── 对应 SRR.sra
```

清单必须沿用 Step7 的七列及顺序：

```text
Sample_ID    Tissue    Treatment    Stage    Modality    GSM    SRR
```

实际文件以制表符分隔，不是用若干空格代替。转换任务读取第 1、5、6、7 列，分别代表样本名、GEX/ATAC 模态、GEO 文库编号、测序 run 编号。

本项目预期 **129 个 SRR：31 个 GEX、98 个 ATAC**。这些 SRR 属于 44 个文库，配成 22 个 Multiome 样本，来自 11 个组织/时期、各有两个重复。一个文库包含多个 SRR，不代表增加了生物学重复。[GEO 数据记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232863)

输出仍沿用你的原目录结构：

```text
rice_singlecell_atlas/
├── fastq/
│   ├── Culm_Rep1/
│   │   ├── GEX/
│   │   │   └── SRR24653526/
│   │   │       ├── Culm_Rep1_S1_L001_R1_001.fastq.gz
│   │   │       ├── Culm_Rep1_S1_L001_R2_001.fastq.gz
│   │   │       └── .done
│   │   └── ATAC/
│   │       └── SRR24653523/
│   │           ├── Culm_Rep1_S1_L001_R1_001.fastq.gz
│   │           ├── Culm_Rep1_S1_L001_R2_001.fastq.gz
│   │           ├── Culm_Rep1_S1_L001_I1_001.fastq.gz
│   │           ├── Culm_Rep1_S1_L001_I2_001.fastq.gz
│   │           └── .done
│   └── 其他样本/
├── fastq_tmp/
│   ├── tasks.tsv
│   ├── .step08.lock
│   └── 正在转换或失败的 SRR 临时目录/
└── logs/
    ├── sra2fastq.作业编号.out
    ├── sra2fastq.作业编号.err
    └── sra_to_fastq/
        ├── SRR24653526.log
        ├── 其他 SRR.log
        └── failed_SRRs.tsv
```

GEX 每个 SRR 输出 2 个 FASTQ，ATAC 每个输出 4 个，所以本项目总数为：

```text
31 × 2 + 98 × 4 = 454 个 fastq.gz
```

不同 SRR 子目录中的 FASTQ 可以同名，因为目录不同。不要把它们直接复制进同一个目录而覆盖；后续应让 ARC 读取每个模态的父目录及其子目录。ARC 官方支持递归查找 FASTQ，但目录中应避免同一份测序数据出现多次。[ARC 输入目录与命名说明](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/inputs/specifying-input-fastq-count)

## 三、分步骤理解正式脚本

### 8.1：设置路径、并发数，检查工具

默认 `JOBS=4`、`THREADS=16`。

- `JOBS`：每批最多同时转换几个 SRR。
- `THREADS`：每个 SRR 调用 fasterq-dump、pigz 时传入的线程参数。
- `SLURM_CPUS_PER_TASK`：Slurm 实际分配的 CPU 数；直接运行时默认按 64 核预算检查。

`JOBS × THREADS` 超过 CPU 预算时，脚本在开始转换前停止。线程参数为 16 不代表工具在所有阶段都持续占满 16 核；转换、磁盘读写、压缩、校验的资源需求不同。SRA Toolkit 官方也提醒，增加线程可能受到 I/O 带宽限制。[fasterq-dump 官方说明](https://github.com/ncbi/sra-tools/wiki/HowTo:-fasterq-dump)

所需工具为 `fasterq-dump`、`vdb-validate`、`pigz`、`gzip`、`awk`、`flock`。前几个在已有环境或系统中提供；`flock` 通常来自 Linux 的 util-linux，用于防止两个 Step8 同时操作同一项目。

### 8.2：验证 manifest，生成任务表

检查表头、七列结构、Sample_ID、GSM、SRR 格式、模态和 SRR 唯一性，再确认 GEX/ATAC 数量为 31/98。发现问题时停止，不启动任何转换任务。

通过后生成 `fastq_tmp/tasks.tsv`，只保留本步骤所需的四列。临时任务表不是新的一份生物学样本定义，样本来源仍以 Step7 为准。

### 8.3：一个 SRR 的检查与断点恢复

`process_one()` 是“处理一个 SRR”的函数，定义时不会转换数据。8.7 从任务表取出一行，把样本名、模态、GSM、SRR 传给它，才真正执行。

如果存在 `.done`，脚本仍检查预期文件名、文件数、非空及 gzip 完整性；全部通过才跳过。失败时先撤销旧标记，再尝试重新转换这个 SRR。

需要转换时，先检查 SRA 存在且非空，并运行 `vdb-validate`。通过后才清理**当前 SRR** 的失败输出和临时目录，并重新创建目录。

### 8.4：拆出 GEX 或 ATAC 的 read

GEX 沿用原方案，通过 `--split-files` 拆分读段。ATAC 加上 `--include-technical`，保留保存索引和细胞条形码的技术读段。

`fasterq-dump` 的默认 split-files 输出不包含 technical reads，因此 ATAC 的这个参数有实际作用。它本身不直接输出 gzip，随后使用 pigz 压缩。[SRA Toolkit 官方转换说明](https://github.com/ncbi/sra-tools/wiki/HowTo:-fasterq-dump)

正式脚本为同一个 spot 的各个 read 统一使用 `@SRR编号.spot编号` 的记录名称。这是 FASTQ 头行，不是文件名，也不是细胞条形码；read 类型由文件名区分。这样避免拆出第三、第四个 read 时，默认头行的 read 编号与重命名后的 R1/R2/I1/I2 混淆。

### 8.5：识别读段结构

检查每个 FASTQ 的首条记录是否有 `@` 头行、序列、`+` 行、相同长度的质量字符串，然后读取序列长度。

GEX 沿用本项目条件：第一个 read 至少 28 bp，第二个至少 90 bp。28 bp 对应 16 bp 细胞条形码和 12 bp UMI。90 bp 是 10x 推荐的转录本测序长度，**不是说低于 90 bp 就一定不能被 ARC 分析**。[10x Multiome 测序规范](https://www.10xgenomics.com/support/jp/epi-multiome/documentation/steps/sequencing/sequencing-requirements-for-single-cell-multiome-atac-plus-gene-expression)

ATAC 按本项目已采用的长度规则识别：两个 49/50 bp DNA read 按原出现顺序命名为 R1、R2，8 bp 命名 I1，16/24 bp 命名 I2。要求每种数量正确，不裁剪、不反向互补读段。

10x 当前规范中 ATAC DNA read 推荐 50/49 bp，I1 为样本索引，I2 捕获细胞条形码；24 bp i5 read 覆盖 16 bp 条形码和 8 bp spacer。ARC 支持原代码采用的 `R1/R2/I1/I2` 文件命名，并自动检测 i5 read 内的条形码位置和方向。[10x 测序用户指南](https://cdn.10xgenomics.com/image/upload/v1728078404/support-documents/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevG.pdf.pdf)、[ARC 条形码处理算法](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/algorithms-overview/algorithms-overview)

长度识别沿用你这份数据的转换方案：它不能独自证明未知 SRA 数据中的 read 含义。换数据集时需要重新确认文库结构。这里检查首条 FASTQ 记录和压缩完整性，没有逐条扫描所有记录，也没有把 SRA 内部的 technical/biological 标记重新定义。

### 8.6：压缩，通过检查后写完成标记

各 read 逐个压缩，避免一个 SRR 同时启动多个压缩任务。任意压缩失败立即返回失败；所有预期 gzip 通过校验、临时目录清理成功后，才写 `.done`。

失败任务可能保留部分 FASTQ 和临时文件供排查，但不会正常生成完成标记。重跑时只重建未完成或校验失败的 SRR。

### 8.7：按批并行，逐个等待结果

启动一个后台任务后，保存它的 PID 和对应清单行。每批启动至多 `JOBS` 个任务，然后逐个等待这些 PID，准确收回每个任务的退出状态。129 个任务的最后一批也会等待。

这仍是并行运行。区别在于一批全部结束才启动下一批，代码更易读；如果各 SRR 大小差异很大，个别时段可能有 CPU 空闲。

`failed_SRRs.tsv` 由主进程统一写入当前这次运行失败的 SRR，避免多个后台进程同时写表。每个 SRR 的详细转换过程保存在自己的 `.log` 中。

### 8.8：按当前清单统计结果

仅统计本次 manifest 指向的 129 个 SRR 目录，避免把 FASTQ 根目录下其他旧文件误算进来。

必须同时满足 129 个完成标记、454 个 FASTQ、所有后台任务正常退出，才打印：

```text
[OK] Step 8 全部完成：项目路径/fastq
```

## 四、如何在你的 Linux 服务器运行

把两份正式脚本复制到 Linux 项目根目录。确认 SRA 已经下载到 `sra/SRR/SRR.sra`，Step7 清单已存在。

提交前创建 Slurm 日志目录：Slurm 在脚本开始执行之前就需要打开日志文件，因此不能只依赖提交脚本内部创建目录。

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
mkdir -p logs
sbatch Step08_sra_to_fastq.slurm
```

提交脚本保留你原来的 `Low` 分区、单节点、64 核、300 GB 内存和 10 天时限；这些设置依赖你所在集群的实际规则。micromamba 默认路径仍为 `~/.local/bin/micromamba`，环境名为 `singlecell`。

如果是在已经获分配资源的终端中直接运行：

```bash
micromamba activate singlecell
bash /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/shared_preprocessing/scripts/Step08_sra_to_fastq.sh
```

若需要主动减少并发，可显式给参数，例如：

```bash
JOBS=2 THREADS=16 bash /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/shared_preprocessing/scripts/Step08_sra_to_fastq.sh
```

Linux 上默认根目录为 `~/rice_singlecell_atlas`，Slurm 脚本显式传入你的完整 ROOT 路径。修改项目目录时也需要同步修改 Slurm 的日志路径。

## 五、怎样查看失败和重跑

```bash
cat /public/home/liuzhongpeng/rice_singlecell_atlas/logs/sra_to_fastq/failed_SRRs.tsv
tail -n 50 /public/home/liuzhongpeng/rice_singlecell_atlas/logs/sra_to_fastq/SRR编号.log
```

失败清单只有表头，表示当前运行没有记录到失败 SRR；完整成功还应以主日志中的 `[OK] Step 8 全部完成` 和作业正常退出为准。

查明并修复失败原因后重新提交同一脚本，已完成且校验通过的任务会跳过。旧版产生的空 `.done` 也可被识别，但同样必须通过输出检查。

每个 SRR 的日志及失败清单在下一次运行时更新。`fastq_tmp/.step08.lock` 文件可以一直存在，文件存在本身不代表有人在运行；是否占用由系统文件锁判断。

转换期间需要同时容纳 SRA、未压缩 FASTQ、工具临时文件和压缩输出。480 GB 内存不等于同等磁盘空间；fasterq-dump 官方提醒转换会显著放大存储需求，应保留它的默认磁盘空间检查。[fasterq-dump 临时空间说明](https://github.com/ncbi/sra-tools/wiki/HowTo:-fasterq-dump)

## 六、与后续步骤的关系

```text
Step1–7：样本和 GEX/ATAC 文库配对，生成 manifest
    ↓
下载完成的 SRA
    ↓
Step8：拆出 FASTQ，识别 read，命名、压缩、检查
    ↓
Step9：生成每个 Multiome 样本的 ARC libraries.csv
    ↓
Step10：同一个样本的 GEX + ATAC 共同运行 ARC
    ↓
Step12：汇总 ARC 质量指标
    ↓
Step13：RNA 细胞 QC、DoubletFinder
```

Step8 的多个 SRR 是按测序 run 保留的。Step9/ARC 把同一个 Sample_ID 的所有 GEX SRR 作为一个 GEX 文库输入、所有 ATAC SRR 作为一个 ATAC 文库输入；Rep1、Rep2 仍分别运行 ARC。Step9已另行审核，见 `Step09_make_libraries_csv.py` 和 `README_Step09_ARC文库输入_中文说明.md`。

## 七、本次发现、修改和验证范围

原附件实际设置 `JOBS=129、THREADS=2`，与“4 × 16”注释不一致，可能同时运行 129 个 SRR，线程参数总和达到 258，超过 Slurm 的 64 核安排。现默认改为 4 × 16，并检查是否超预算。

此外，修正压缩失败没有立即返回、仅凭 `.done` 跳过、仅校验清单行数、最终全目录计数等问题。用显式 PID 按批等待替代 `wait -n`，并增加独立 SRR 日志、当前失败清单和同项目文件锁。

已进行 Bash 语法检查，以及使用 Step7 的 129 行清单和小型模拟 SRA/工具的针对性流程检查：并发上限、454 个输出、完成后跳过、压缩及转换失败、失败后恢复、损坏 gzip 重建、ATAC 49 bp/16 bp 结构、无关旧目录排除、重复 SRR 拒绝、超预算拒绝、同项目锁冲突。

还复现了原函数的一种错误：pigz 返回失败但输出一个可通过 gzip 检查的空压缩文件，原函数仍返回成功并写 `.done`；修正版能返回失败并记录 SRR。

这些检查验证了脚本调度、错误传播与文件组织逻辑。没有在你的 Linux 服务器转换真实 SRA，也未据此声称全部真实测序读段都已通过验证。
