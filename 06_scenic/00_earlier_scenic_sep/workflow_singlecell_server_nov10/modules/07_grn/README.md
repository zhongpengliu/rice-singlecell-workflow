# 07_grn：GRNBoost2 候选调控关系

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. run_GRN.slurm

内部调用 run_GRN_16workers_4threads.py；查看 01_GRNBoost2_adjacencies.tsv。

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/07_grn/run_GRN.slurm
```

默认 16 个 worker × 每个 4 个任务线程，每个 worker 的 4 个线程共享 30GB 内存预算。
30GB 是十进制，约 28GiB；16 个合计约 447GiB。Slurm 申请 64 CPU、490G。
保留 seed=1；仍由 pyscenic grn/GRNBoost2 推断，并非换了一种算法。
参数变化时需要检查 Slurm 头部资源；最终汇总仍可能由一个 worker 执行。

正式提交文件统一为 run_GRN.slurm：Normal 分区，最长 12 小时。计算参数保持 16×4、490G、seed=1。
