# 05_rankings：扫描 DNA、生成 cisTarget 排名库

在项目根目录激活 singlecell 环境后运行，统一使用根目录的 config.yaml。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. build_rankings.slurm

独立提交后停止；成功后查看 RiceCombined.genes_vs_motifs.rankings.feather 及日志中的基因/motif 核对结果。

```bash
sbatch modules/05_rankings/build_rankings.slurm
```

输入默认来自 01_tss 和 04_combined，显式复用时填写 reuse_inputs.tss_fasta 和 reuse_inputs.combined_reference；使用 software.cistarget_tools 中的官方建库程序。
保留 seed=42、24 线程、-g ^ 和建库后的 gene/motif 一致性检查。
