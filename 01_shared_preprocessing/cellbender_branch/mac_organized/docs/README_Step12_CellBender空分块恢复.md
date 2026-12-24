> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 12：CellBender MCKP 空分块错误与恢复

## 问题与证据

用户提供的 Tiller_Bud_Rep2 日志显示，后验已经保存并加入 ckpt.tar.gz，随后在 MCKP 输出阶段退出：

```text
ValueError: cannot infer dimensions from zero sized index arrays
```

报错路径为 `_mckp_chunk_estimate_noise → _subset_coo → scipy.sparse.coo_matrix`。安装版本的 `_gene_chunk_iterator` 返回所有特征分块，包括没有后验条目的空分块。空索引构建 COO 矩阵时未指定尺寸，触发错误。这不是本次日志中的训练失败、Slurm 超时或内存不足。

## 文件用途

- `Step12_fix_cellbender_empty_chunks.py`：在当前激活的环境中备份 estimation.py，仅将 MCKP 分块函数的返回语句改为过滤空块。重复运行不会重复修改。
- `Step12_cellbender_resume.slurm`：恢复22个样本的计数矩阵输出，最多同时运行2个任务，各10 CPU、50G内存。已存在完整和过滤计数矩阵的样本跳过 CellBender。缺少检查点或检查点不含后验的样本报错停止。
- 原有 `Step12_cellbender_cpu.slurm` 保留。

唯一源码变化为：

```python
# 原来
return gene_logic_arrays

# 修复后
return [logic for logic in gene_logic_arrays if np.any(logic)]
```

空块没有可估计的后验条目。过滤空块保留所有非空分块及其记录，不改变模型、非空分块算法或 FPR。

## Linux 运行

先把上述两个新脚本复制到 `/public/home/liuzhongpeng/rice_singlecell_atlas/`。不要在仍有 CellBender 作业运行时修改环境源码；用户已确认原作业停止。

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
micromamba activate cellbender-cpu
python Step12_fix_cellbender_empty_chunks.py
mkdir -p logs
sbatch Step12_cellbender_resume.slurm
```

恢复脚本继续使用原输入、排除 Peaks、epochs 150、MCKP 和 FPR 0.01，不加入新的 expected-cells 或 total-droplets-included 参数，也不更换安装版本。由于这是用户原脚本的参数，检查点对应输入文件的内容也应保持不变。

脚本使用 `--force-use-checkpoint` 处理源码变化可能引起的兼容性检查，运行前核对检查点中保存的输入路径、epochs、排除类型及后验存在性。该检查不能识别同一路径下被替换的输入内容；不要替换原始输入矩阵。

暂时移除 `--estimator-multiple-cpu`，使 MCKP 分块串行执行；PyTorch CPU 线程仍为10。关闭多进程是资源控制，空分块修复才是解决当前错误的关键。

## 成功标志与第13步输入

恢复日志应显示加载检查点及已有后验，而不是从 epoch 1 开始重新训练。最终应出现 `Completed remove-background.`，以及每个样本的三个文件：

```text
results/cellbender_qc/<Sample>/outs/cellbender_output.h5
results/cellbender_qc/<Sample>/outs/cellbender_output_filtered.h5
results/cellbender_qc/<Sample>/outs/cellbender_output_filtered_seurat.h5
```

第13步的 CellBender 版本读取最后一个文件。posterior.h5 和条形码 CSV 都不能替代去背景后的计数矩阵。

## 验证范围

本机对包含空分块的最小 NumPy/Pandas 示例复现了分块函数返回空块，并验证修复后没有空块、全部已有后验条目仍恰好出现一次。另检查修复的作用域和重复运行行为，以及 Python/Bash 语法。

本机未安装 CellBender 或 SciPy，网络环境也不能安装 SciPy，因此没有在此运行实际 MCKP 或真实样本恢复；Linux 集群任务尚未由本助手执行。恢复成功需以集群日志和真实计数文件为准。该改动是本地源码补丁，不是宣称已被上游发布的修复。

## 官方参考

- [类似 Multiome 空分块报错 #323](https://github.com/broadinstitute/CellBender/issues/323)
- [CellBender MCKP 与分块源码](https://github.com/broadinstitute/CellBender/blob/main/cellbender/remove_background/estimation.py)
- [检查点和估计器参数说明](https://cellbender.readthedocs.io/en/latest/reference/)

