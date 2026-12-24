# 10_aucell：AUCell 活性评分

在项目根目录激活 singlecell 环境后运行，统一使用根目录的 config.yaml。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. run_AUCell.slurm

读取 loom 和完整 ctx TSV；查看行=metacell、列=regulon 的 CSV。

```bash
sbatch modules/10_aucell/run_AUCell.slurm
```

GMT 的至少 10 个靶基因筛选只用于导出，不会自动应用于 AUCell。AUCell 沿用完整 ctx TSV。
