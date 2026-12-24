# 08_ctx：motif 支持筛选 regulon

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. run_ctx.slurm

读取 config.inputs 指定的邻接表/loom/排名库/合并注释，标准剪枝；查看 02_ctx_regulons.tsv。

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/08_ctx/run_ctx.slurm
```
