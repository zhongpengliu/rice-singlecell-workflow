# 06_metacells：制作 metacell counts 和 loom

在项目根目录激活 singlecell 环境后运行，统一使用根目录的 config.yaml。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. prepare_metacells.slurm

独立提交后停止；查看 00-1.mc.metadata.csv、counts 矩阵、过滤后基因数和 TF 数。

```bash
sbatch modules/06_metacells/prepare_metacells.slurm
```

保留原聚类与求和方法：每个器官分别聚类，RNA counts 求和。
对象需要已有可读取的 RNA counts 和 pca；本模块不重新执行整合或改变降维。
默认 PCA 1:20、k=15、resolution=50、min.cells=10、3 个 R worker；基因至少在 5 个 metacell 中检出。
metadata 保存 metacell 名、细胞数和器官。

输出增加 00-1.mc.members.tsv。每行包含 organ、cell_id、sample、cell_type、metacell_id 和 retained。汇总每个保留组的成员数应与 metadata 中的 CELL_COUNT 一致。metadata 明确保存 organ。分组仍以器官为单位，sample/cell_type 只用于追溯。列名可在 parameters.metadata_columns 中指定。
