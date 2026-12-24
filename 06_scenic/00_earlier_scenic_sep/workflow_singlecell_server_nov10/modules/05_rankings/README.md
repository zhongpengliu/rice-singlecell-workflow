# 05_rankings：扫描 DNA、生成 cisTarget 排名库

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. build_rankings.slurm

独立提交后停止；成功后查看 RiceCombined.genes_vs_motifs.rankings.feather 及日志中的基因/motif 核对结果。

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/05_rankings/build_rankings.slurm
```

输入由 inputs.tss_fasta、inputs.combined_reference 指定；使用 software.cistarget_tools 中的官方建库程序。
保留 seed=42、24 线程、-g ^ 和建库后的 gene/motif 一致性检查。
