# 06_metacells：制作 metacell counts 和 loom

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. prepare_metacells.slurm

独立提交后停止；查看 00-1.mc.metadata.csv、counts 矩阵、过滤后基因数和 TF 数。

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/06_metacells/prepare_metacells.slurm
```

保留原聚类与求和方法：每个器官分别聚类，RNA counts 求和。
对象需要已有可读取的 RNA counts 和 pca；本模块不重新执行整合或改变降维。
默认 PCA 1:20、k=15、resolution=50、min.cells=10、3 个 R worker；基因至少在 5 个 metacell 中检出。
metadata 保留 metacell 名和细胞数；未新增细胞成员表或 cell_type/sample 分层。
