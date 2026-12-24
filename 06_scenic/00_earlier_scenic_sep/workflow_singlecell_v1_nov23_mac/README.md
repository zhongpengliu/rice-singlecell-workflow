# 日本晴水稻 MSU7 的 SCENIC 工作流

从已下载的参考资料和按器官命名的 Seurat 对象列表开始，构建水稻参考库，推断 TF 与候选靶基因的关系，再计算每个 metacell 的 regulon 活性。此目录只管理 SCENIC 阶段。

## 从这里开始

在登录节点进入下列目录，激活含 PyYAML 的 Python 和项目 R 包的环境。所有命令从项目根目录运行，Slurm 将日志写到这里的 logs/。

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell
micromamba activate singlecell
```

打开 `config.yaml`。原始数据和软件沿用服务器上已有的绝对路径。默认输出在 `results/scenic_01/`。新一轮分析修改 `result_dir` 即可，所有步骤和绘图会从同一轮的目录取文件。复制配置请将副本放在项目根目录，然后将其绝对路径传给对应脚本或作为 sbatch 脚本的第一个参数。

`reuse_inputs` 默认为空。若只更新表达分析并沿用先前同一参考库，可在此明确填写 `combined_reference` 和 `rankings` 两个绝对路径，随后从 06 开始。两者须来自同一次建库。外部文件由原位置提供，迁移时请核对 `inputs`、`software` 和 `container_bind`。

## 运行顺序

下表每一行对应一个模块。02、03 和 04 各有四个独立命令，按各自 README 的顺序逐个运行。耗时步骤分别提交，查看结果后再运行所需的下一步。

|模块|执行入口|输入 → 输出或应查看的内容|
|---|---|---|
|00 配置|[原始输入清单](modules/00_inputs/README.md)|已有 MSU7、CIS-BP、PlantTFDB、Seurat 输入|
|01 TSS|[prepare_gene_tss_fasta.py](modules/01_tss/README.md)|基因组和 GTF → 每个基因的 TSS ±3 kb FASTA|
|02 CIS-BP|[四步整理](modules/02_cisbp/README.md)|原始 PWM、RAP–MSU 对照和 GTF → MSU7 motif 和注释|
|03 PlantTFDB|[四步整理](modules/03_planttfdb/README.md)|MEME、TF 清单和来源表 → 同格式的 motif 和注释|
|04 合并|[四步合并与验证](modules/04_combined/README.md)|02 + 03 → 唯一矩阵、motif–TF 注释及来源|
|05 排名库|[build_rankings.slurm](modules/05_rankings/README.md)|01 + 04 → genes_vs_motifs.rankings.feather|
|06 metacell|[prepare_metacells.slurm](modules/06_metacells/README.md)|Seurat、04 注释、05 基因 → 表达 loom、候选 TF、metadata、成员表|
|07 GRN|[run_GRN.slurm](modules/07_grn/README.md)|06 loom + TF → 邻接表|
|08 ctx|[run_ctx.slurm](modules/08_ctx/README.md)|07 邻接表 + 05 排名 + 04 注释 + 06 loom → 完整 regulon TSV|
|09 导出|[export_regulons.slurm](modules/09_regulon_export/README.md)|08 → 至少 10 个成员基因的 GMT、TXT|
|10 AUCell|[run_AUCell.slurm](modules/10_aucell/README.md)|完整 08 + 06 loom → metacell × regulon 的 AUC 矩阵|
|11 汇总|[summarize_regulons.slurm](modules/11_summary/README.md)|完整 08 → regulon 摘要和 TF–target 表|
|12 可视化|[两个独立 R 脚本](modules/12_visualization/README.md)|06 + 10 → 器官活性热图及箱线图，11 → 指定 regulon 网络|

第一次从原始参考开始时，第一条分析命令为

```bash
python3 modules/01_tss/prepare_gene_tss_fasta.py --config "$PWD/config.yaml"
```

## 参数、成员表与结果范围

- YAML 设置实际计算并发数，Slurm 头部声明申请的 CPU、内存和时限。提交时检查实际分配的 CPU 是否足够。当前建库 24 线程，GRN 16 个 worker × 4 线程，每个 worker 30 GB。修改 worker 的内存预算时也要核对作业内存。
- 06 用每个器官的 PCA 前 20 维、k=15、resolution=50 聚类，对组内 RNA counts 求和，保留至少 10 个细胞的组。要求每个对象有一个 counts 层，同一批器官的 RNA 基因集合一致。脚本按基因名对齐后才合并。
- `00-1.mc.members.tsv` 的每行是一个细胞。用 `organ + cell_id` 回溯，`sample` 与 `cell_type` 来自单细胞 metadata，`retained` 表示该组是否通过阈值。一个 metacell 可包含多个样本或多个细胞类型。计算组分时使用 retained 为 TRUE 的细胞。
- 08 采用标准 motif 剪枝。09 的成员数阈值只影响基因集导出。10、11、12 默认使用完整 ctx 范围。12 的器官比较按 metacell 等权，展示描述性差异。
- 在旧目录的正式结果中已核对 2,714 个 metacell、34,438 个保留基因、793 个 GRN 候选 TF、133 个 regulon，其中 105 个通过 GMT 导出阈值。这些是旧批次的对照值。新目录的结果以各次运行输出为准。
- 各步骤在目标输出目录已存在时停止。失败的目录也会保留。重复运行时指定新输出，或显式复用已核对的上游产物。
