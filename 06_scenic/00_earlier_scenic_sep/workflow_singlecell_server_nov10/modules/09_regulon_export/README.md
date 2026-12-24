# 09_regulon_export：导出 regulon 基因集合

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. export_regulons.slurm

读取完整 ctx；导出至少 10 个靶基因的 GMT 和 TXT。

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/09_regulon_export/export_regulons.slurm
```

GMT 的至少 10 个靶基因筛选只用于导出，不会自动应用于 AUCell。AUCell 沿用完整 ctx TSV。
