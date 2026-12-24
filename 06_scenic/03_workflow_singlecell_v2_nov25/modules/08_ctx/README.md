# 08：对照案例的2. cisTarget

优先阅读真实命令`run_ctx.sh`：inputs → outputs → reference → 参数 → time pyscenic ctx。与案例一样可逐行查看邻接表、rankings、annotation、loom和workers；保留本工程显式科学阈值。

run_ctx.py只负责同一配置到17个命名位置值的适配、创建事务输出、调用此唯一shell命令、原非空/签名校验及QC。它由workflow在现有容器内执行；shell不嵌套启动Singularity、不自动接07/09。直接运行缺少事务/适配标记时退出64；这些标记是防误用，不替代workflow的来源/失败隔离契约。新.sh已加入workflow两处code_tree hash合同。

输入：07邻接表、06 loom、05/05v的RiceCombined单库、04c motif_annotations.tbl。输出02_ctx_regulons.tsv及QC.json，通过原校验后由workflow发布至results/main_seed1/08_ctx。07/08分别确认执行，既不自动GRN也不导出GMT（09范围外）。run_ctx.slurm禁用旧入口不变。

本轮不改变64 workers、dask_multiprocessing、rank5000/AUC0.05/NES3及其余现有阈值。植物参考与人类两个rankings不等价，不能为长得像而加入hg38库。详见../../docs/07_08_CASE_ALIGNMENT_20261125.md。
