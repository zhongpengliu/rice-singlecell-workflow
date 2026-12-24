# 11_summary：查看 regulon 与 TF–target 对

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. summarize_regulons.slurm

读取完整 ctx，输出 04_regulon_summary.tsv、04_regulon_TF_target_pairs.tsv；不依赖 AUCell。

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/11_summary/summarize_regulons.slurm
```
