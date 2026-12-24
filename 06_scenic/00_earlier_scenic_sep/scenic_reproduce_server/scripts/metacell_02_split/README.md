# 拆分运行原 02：GRN → ctx → GMT/TXT → AUCell

这个新目录将原 `02_run_pySCENIC_metacells.slurm` 中的四步拆开。原脚本和原 `metacell_steps` 文件夹没有修改。

服务器上请把本文件夹放到：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_02_split
```

## 1. 每个文件做什么

```text
metacell_02_split/
├── 01_run_GRN.slurm                       第一步：提交 GRNBoost2 作业
├── run_GRN_16workers_4threads.py           GRN 作业调用的 Python 程序
├── 02_run_ctx.slurm                       第二步：motif 富集与标准剪枝
├── 03_regulon_to_GMT.slurm                 第三步：导出 GMT 和 TXT
├── regulon2gmt.py                         GMT 作业调用的程序，原文件完整副本
├── 04_run_AUCell.slurm                    第四步：计算 metacell regulon 活性
└── README.md                             运行顺序与输入输出说明
```

这组脚本使用已经生成的 metacell 和参考库。它不重新制作 metacell，也不重新构建 cisTarget 数据库。

## 2. 第一步：GRNBoost2

功能：用表达量推断候选 TF—靶基因关系。

输入：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/input_metacells/00-2.mc_mat_for_step1.loom
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/input_metacells/Rice_motif_supported_TFs.txt
```

输出：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells/01_GRNBoost2_adjacencies.tsv
```

结果中的 `TF` 是候选调控因子，`target` 是靶基因，`importance` 是 GRNBoost2 模型给出的重要性。这一步的关系仍需下一步的 motif 支持。

`01_run_GRN.slurm` 申请 64 CPU、490G 内存，并在 pySCENIC 容器内运行 `run_GRN_16workers_4threads.py`。Python 程序创建 16 个 worker，每个 worker 使用 4 个任务线程，随后调用 `main(["grn", ...])`；这就是从 Python 调用 `pyscenic grn`。

同一个 worker 的 4 个线程共享 30GB 内存预算。`30GB` 为十进制，约 28GiB；16 个 worker 的预算合计约 447GiB。预算按实际内存使用管理，不会在启动时预占这些内存。保留随机种子 `seed=1`。

16×4 只用于 GRN。它提高了每个 worker 的内存预算，但最终汇总仍可能集中到一个 worker；尚未在你的 HPC 实际验证这套配置能够完成计算。

## 3. 第二步：ctx

功能：在候选基因集合中检验 motif 富集，并结合 motif—TF 注释进行标准剪枝。

输入：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells/01_GRNBoost2_adjacencies.tsv
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/input_metacells/00-2.mc_mat_for_step1.loom
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/Combined_CISBP310_PlantTFDBv5_rice/cistarget_db/Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/Combined_CISBP310_PlantTFDBv5_rice/final/motif_annotations.tbl
```

输出：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells/02_ctx_regulons.tsv
```

保留原参数：`--mode dask_multiprocessing`、64 个进程，以及标准剪枝。结果按 TF、motif 等记录组织；一行不一定等于一个独立 regulon，读取时会合并相关记录。

## 4. 第三步：GMT/TXT

功能：把 ctx 的相关记录合并为 regulon，再导出便于查看和下游使用的基因集合。

输入：第二步的完整 `02_ctx_regulons.tsv`。

输出：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells/02_ctx.regulons.gmt
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells/02_ctx.regulons.txt
```

每行表示一个 regulon，只导出至少含 10 个靶基因的 regulon。`regulon2gmt.py` 是原程序的完整副本。

此步骤只需 1 CPU、8G 内存。

## 5. 第四步：AUCell

功能：计算每个 regulon 在每个 metacell 中的活性评分。

输入：第一步使用的 metacell loom，以及第二步的完整 `02_ctx_regulons.tsv`。

输出：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells/03_metacells_regulon_AUC.csv
```

行是 metacell，列是 regulon，数值为 AUCell 的 AUC 活性评分。保留原 `seed=1` 和 64 个进程。

AUCell 使用完整 ctx TSV，因此它包含的 regulon 可以多于第三步筛选后导出的 GMT。第三步没有改变完整 ctx TSV。

## 6. 按顺序提交

先在服务器创建日志目录。Slurm 在脚本执行前就会打开日志文件，因此要在提交作业前运行这一行：

```bash
mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split
```

可以一次提交四步，并通过 `afterok` 让后一项只在前一项成功结束后运行：

```bash
GRN_JOB=$(sbatch --parsable /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_02_split/01_run_GRN.slurm)

CTX_JOB=$(sbatch --parsable --dependency=afterok:${GRN_JOB} /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_02_split/02_run_ctx.slurm)

GMT_JOB=$(sbatch --parsable --dependency=afterok:${CTX_JOB} /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_02_split/03_regulon_to_GMT.slurm)

sbatch --dependency=afterok:${GMT_JOB} /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_02_split/04_run_AUCell.slurm
```

如果只想运行第一步，就只执行第一条 `sbatch` 命令，等完成后再提交下一步。脚本通过 `sbatch` 运行，不要在登录节点直接执行 GRN Python 程序。

## 7. 已有结果如何处理

这组脚本沿用原来的 `input_metacells` 和 `results_metacells` 路径；新建的是代码目录和独立日志目录。

沿用原脚本的判断方式：对应输出已有非空文件时跳过。文件非空只代表有内容，不代表脚本自动确认了结果完整性或生成参数。已有邻接表非空时，提交第一步会跳过 GRN；如需用 16×4 重新计算，请先将该旧输出备份到其他位置。

新旧脚本会写入相同的结果文件，因此请不要与原 02 作业同时运行。

日志分别保存在：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/grn.<JobID>.out / .err
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/ctx.<JobID>.out / .err
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/gmt.<JobID>.out / .err
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/aucell.<JobID>.out / .err
```
