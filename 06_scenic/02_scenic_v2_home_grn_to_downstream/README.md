# GRN seed 42 — 独立 HOME 重算

创建时间：2026-11-18 12:35:22 CST（北京时间）。原任务 77543_0 已按用户要求取消，从头重算。

- 新项目：/public/home/liuzhongpeng/scenic_v2_home （真实 HOME，不经过 rice_singlecell_atlas 软链接）
- 原项目：/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep （只读，原始文件未移动、删除、归档或修改）
- 仅复制 runner、validator 和 config；没有复制表达矩阵或旧流程数据。
- loom：/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/05_expression_for_scenic.loom
- TF：/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/06_grn_TF_list.txt
- 原输入路径及来源记录在 scripts/config.yaml / provenance；其他原始输入仍只读。
- 输出：04_grn/01_adjacencies/run_00_seed42/；验证预留：04_grn/02_validation/
- 日志：logs/04_grn_JOBID_0.out/.err；心跳：输出目录的 progress.log
- 临时和缓存：_scratch/；Slurm cwd 和容器 cwd 都是本项目。
- 容器显式绑定 /public/share/Work 为只读；HOME 可写。
- 参数：GRNBoost2 / seed42 / dask32×2 / 12GB per worker；Normal64CPU/400G/12h；不预过滤。
- 本次仅 array0；未提交验证、ctx 或其他种子。
