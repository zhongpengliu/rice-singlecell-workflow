# 水稻 SCENIC 最终统一版

今后只使用这一套入口：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml
/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/
```

这是代码入口的最终统一版，不表示 GRN、ctx、AUCell 已全部测试成功。
旧代码和旧说明集中归档到 archive/v1_before_final_20261110/；不需要在多个 YAML 或带版本后缀的提交文件之间选择。

## 唯一配置文件

config.yaml 中：

- inputs：原始输入和后续模块读取的中间文件。
- outputs：每个步骤自己的输出目录；存在时停止，不覆盖、不删除、不自动跳过。
- software：已有软件、容器和建库工具的绝对路径。
- parameters：计算参数。建库已统一为 24 线程，GRN 保持 16 worker×4 线程、每个 worker 30GB、seed=1。

所有路径写绝对路径，不用外部环境变量替换。
已有成功的 TSS、参考、排名库和 metacell 继续使用 results/scenic_v1 下的结果，没有搬动或重算。

## 正式模块顺序

每个模块内的 README 列出运行文件名、输入输出与完成后应查看什么。每次单独运行一个步骤，完成后停止。

1. modules/00_inputs：已有原始资料和输入配置说明。
2. modules/01_tss：prepare_gene_tss_fasta.py。
3. modules/02_cisbp：按 01、02、03、04 四个脚本分别执行。
4. modules/03_planttfdb：按 01、02、03、04 四个脚本分别执行。
5. modules/04_combined：按 01、02、03、04 四个脚本分别执行。
6. modules/05_rankings/build_rankings.slurm：24 CPU、120G，Low 分区。
7. modules/06_metacells/prepare_metacells.slurm：3 CPU、150G。
8. modules/07_grn/run_GRN.slurm：64 CPU、490G，Normal 分区，最长 12 小时。
9. modules/08_ctx/run_ctx.slurm：标准剪枝。
10. modules/09_regulon_export/export_regulons.slurm：GMT/TXT，至少 10 个靶基因。
11. modules/10_aucell/run_AUCell.slurm：使用完整 ctx TSV，输出 metacell 活性 CSV。
12. modules/11_summary/summarize_regulons.slurm：regulon 概览与 TF–target 表。

GMT 导出、AUCell 和汇总都依赖成功的 ctx；它们互不要求作为彼此的输入。

## 当前从哪里继续

TSS、两库整理、合并验证、全量建库、metacell 都已经通过真实数据测试。
GRN 作业 77149 已提交，切换到最终版时保留同一个作业，不重复提交。当前仍因资源排队，不能把“已提交”当作“已完成”。

可以查看：

```bash
squeue -j 77149
```

GRN 确认成功并检查邻接表后，再单独运行：

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/08_ctx/run_ctx.slurm
```

现在不要重跑已经完成的参考和 metacell，也不要重复提交 GRN。
没有自动串联脚本或 afterok 链；不会在一个模块结束后自动提交下一模块。

## 运行限制

- Slurm 的资源申请在各 .slurm 头部声明，提交时生效；YAML 不能自动改变调度器已经受理的 CPU/内存申请。
- 建库、GRN 的已确定调度设置已经合并到标准文件名，不再使用 config.rankings24.yaml 或 run_GRN_normal12h.slurm 作为入口。
- Normal 分区上限为 12 小时。GRN 超时会被 Slurm 终止并留下输出目录，不能将半成品当作成功。
- 失败目录保留；如确需重跑，先查清原因，再新建输出版本并同步后续 inputs。
- 保留原 makeMetaCells.R、矩阵转换/ID 映射/等价比较、子进程错误传递以及必要的结果完整性检查。
- metacell 仍按器官内聚类求和，未增加 sample/cell_type 分层或细胞成员追踪。
- 主机 Python 需 PyYAML，R 需 yaml。软件路径沿用已实测可用的环境，不自动安装或升级。

部署切换期间只归档代码和旧说明；results、logs、原始输入都保留原位置。旧版归档用于追溯，今后以根目录的 config.yaml、README.md、modules 为准。
