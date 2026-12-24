> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 12：CellBender CPU 背景 RNA 去除

## 文件用途

`Step12_cellbender_cpu.slurm` 是提交给 Linux 集群的 Slurm 数组任务脚本。它读取每个样本的 Cell Ranger ARC 原始矩阵，使用 CellBender 去除背景 RNA，然后生成供 Step 13 的 CellBender 版本读取的 H5 文件。

本次仅按用户原稿保存代码、编写使用说明，没有审核、修改或运行脚本。本文描述脚本现有配置，不代表任务已经执行或结果已经通过检查。

CellBender 主要处理环境 RNA 等背景信号。它不替代 Step 13 的细胞质量过滤，也不替代 DoubletFinder 的双胞识别。

## Linux 项目目录

脚本固定使用以下项目根目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

输入目录：

```text
results/cellranger_arc
```

输出目录：

```text
results/cellbender_qc
```

以上两个相对路径均位于项目根目录中。

## 运行环境

脚本通过 micromamba 激活 `cellbender-cpu` 环境，并确认环境中可以找到：

- `cellbender`：运行背景 RNA 去除。
- `ptrepack`：提取 H5 文件中的 `/matrix` 结构，生成供 Seurat 读取的文件。

运行前需要已安装 micromamba，并已创建包含这两个命令的环境。本脚本用于 CPU 运行，没有申请 GPU，也没有传入 `--cuda`。

## 当前资源与样本安排

脚本顶部的实际配置为：

```bash
#SBATCH --array=0-21%11
#SBATCH --cpus-per-task=10
#SBATCH --mem=50G
#SBATCH --time=7-00:00:00
```

其含义是：

- 数组编号为 `0–21`，共 22 个样本任务。
- 同时最多运行 11 个任务；实际开始时间取决于 Slurm 的资源安排。
- 每个任务申请 10 个 CPU 和 50G 内存。
- 每个任务的最长运行时间为 7 天。

脚本中的 `CPU_THREADS=10` 决定传给 CellBender 的 CPU 线程数。脚本会在这个值超过 Slurm 分配的 CPU 数时退出。

## 输入文件与样本选择

脚本收集 `results/cellranger_arc` 下的一级目录名，排序后形成样本列表，并要求恰好有 22 个目录。

数组编号 `0` 对应排序后的第一个样本，编号 `21` 对应最后一个样本。每个数组任务只处理其中一个样本。

每个样本读取：

```text
results/cellranger_arc/<样本名>/outs/raw_feature_bc_matrix.h5
```

例如：

```text
results/cellranger_arc/Culm_Rep1/outs/raw_feature_bc_matrix.h5
```

这里使用原始矩阵，为背景估计提供细胞条形码和其他液滴的信息。脚本会在输入 H5 不存在或为空时退出。

## CellBender 参数

脚本对每个样本执行以下计算：

```bash
cellbender remove-background \
  --input "${INPUT_H5}" \
  --output "${OUTPUT_H5}" \
  --exclude-feature-types Peaks \
  --fpr 0.01 \
  --epochs 150 \
  --cpu-threads "${CPU_THREADS}" \
  --estimator-multiple-cpu
```

参数含义：

- `--input`：该样本的原始 H5 矩阵。
- `--output`：该样本背景校正结果的输出路径。
- `--exclude-feature-types Peaks`：在背景去除分析中排除 ATAC Peaks 特征，针对基因表达处理背景 RNA。
- `--fpr 0.01`：背景去除估计使用的目标假阳性率参数，用于控制背景去除的取舍。它不是双胞率，也不是删除 1% 细胞的条件。
- `--epochs 150`：模型训练 150 个 epoch。
- `--cpu-threads`：传入当前样本的 CPU 线程数，本稿为 10。
- `--estimator-multiple-cpu`：允许估计阶段使用多个 CPU。

每个任务先进入自己的 `<样本名>/outs` 目录，再运行 CellBender，使不同样本的工作目录和 checkpoint 文件彼此分开。

## 输出文件

每个样本的三个 H5 文件位于：

```text
results/cellbender_qc/<样本名>/outs/
├── cellbender_output.h5
├── cellbender_output_filtered.h5
└── cellbender_output_filtered_seurat.h5
```

三个文件分别用于：

- `cellbender_output.h5`：CellBender 的背景校正输出。
- `cellbender_output_filtered.h5`：CellBender 生成的筛选条形码后的输出。
- `cellbender_output_filtered_seurat.h5`：从上一个文件中提取 `/matrix` 后得到的文件，用于兼容 `Seurat::Read10X_h5()`。

`ptrepack` 这一步属于 H5 格式处理，不是再次运行 CellBender，也不是增加一轮细胞 QC。脚本设置 `--complevel 5`，并将来源文件的 `/matrix` 写入目标文件的 `/matrix`。

## 已有输出时的行为

脚本通过文件是否非空决定是否跳过对应操作：

- `cellbender_output_filtered.h5` 已存在且非空：跳过 CellBender 计算。
- `cellbender_output_filtered_seurat.h5` 已存在且非空：跳过 `ptrepack`。

这描述的是脚本现有的跳过条件，不能据此认定本次已经审核了这些 H5 的内部内容。

## 提交方法

将 `Step12_cellbender_cpu.slurm` 放到 Linux 项目根目录，然后执行：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
mkdir -p logs
sbatch Step12_cellbender_cpu.slurm
```

`logs` 目录应在提交前创建，因为 Slurm 会使用它写入任务日志。

## 日志与完成信息

标准输出和错误日志保存到项目中的 `logs` 目录：

```text
logs/cellbender_<数组任务ID>_<数组编号>.out
logs/cellbender_<数组任务ID>_<数组编号>.err
```

脚本中的 `%A` 由 Slurm 替换为数组任务 ID，`%a` 替换为数组编号。

日志会显示样本名、输入路径、CPU 线程数、开始时间、已有文件的跳过信息和完成时间。脚本最后列出三个 H5 文件及其大小。

## 与前后步骤的衔接

数据流程为：

```text
Step 10：Cell Ranger ARC
    ↓ raw_feature_bc_matrix.h5
Step 12：CellBender 背景 RNA 去除与 H5 格式处理
    ↓ cellbender_output_filtered_seurat.h5
Step 13：CellBender 输入版本的 QC 与 DoubletFinder
    ↓ 单样本 Singlet 对象
Step 14：合并同一组织或时期的重复，降维与聚类
    ↓
Step 15：使用作者 marker 手动注释
```

Step 13 的 CellBender 版本应读取各样本 `results/cellbender_qc/<样本名>/outs/cellbender_output_filtered_seurat.h5`。原来的 Step 13 版本仍使用 Cell Ranger ARC 的输入路径，两者的输入来源不同。

项目中另一个以 `Step12` 开头的文件 `Step12_collect_cellranger_arc_QC.py` 用于汇总 ARC 的 QC 指标；本文件用于背景 RNA 去除。二者用途不同。
