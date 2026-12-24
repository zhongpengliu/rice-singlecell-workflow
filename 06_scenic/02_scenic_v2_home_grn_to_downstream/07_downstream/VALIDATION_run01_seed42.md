# 07_downstream run_01_seed42 第一批轻量核验

核验时间：2026-11-19 20:50 左右（北京时间）。这是对照关键不变量的简短记录，不是另行提交的正式验证作业，也不把结论写成官方“全部通过”清单。

未启动种子 43–51，未提交 03_network_example，未改写已完成的 GRN/ctx/AUCell 或共享 `scenic_v2_stepbystep` 树。

## 作业（均为 Fast，1 CPU，16G，时限 1 小时；节点 comput2；ExitCode 0:0）

时间均为北京时间（CST）。

| JobID | 名称 | 提交 | 开始 | 结束 | 用时 |
|---|---|---|---|---|---|
| 77660 | v2_home_export_run01 | 2026-11-19 20:46:55 | 20:46:56 | 20:48:10 | 00:01:14 |
| 77661 | v2_home_summary_run01 | 2026-11-19 20:46:55 | 20:46:56 | 20:48:10 | 00:01:14 |
| 77662 | v2_home_activity_run01 | 2026-11-19 20:48:58 | 20:48:58 | 20:49:31 | 00:00:33 |
| 77663 | v2_home_network_run01 | 2026-11-19 20:48:58 | 20:48:58 | 20:49:25 | 00:00:27 |

07-3 在确认 07-2 为 ExitCode 0:0 且汇总表齐全后才提交，没有使用 afterok。

## 导出与汇总

- GMT/TXT：103 个 regulon（`load_signatures` 得到 133 个后，仅导出 `len(genes)>=10` 者）。名称形如 `LOC-Os*(Ng)`，描述为 `Rice_CISBP310_PlantTFDBv5`。
- 汇总：133 个 TF / 133 个 regulon；15,635 对；`n_targets` 范围 2–1276；按 TF 名排序；靶基因已排序；表头为 `regulon/TF/n_targets/target_genes` 与 `regulon/TF/target_gene`。
- 其中 ≥10 靶基因 103 个，≥20 靶基因 72 个（后者只作观察，未用作过滤）。
- ctx md5（run_info）：`06066691a44dc992e83fef06a9ea71d3`。

## 器官活性图

预定文件均在 `03_visualization/run_01_seed42/01_activity/`（含 v1 同名 pdf/png/csv，另有 `run_info.txt`）。

- AUCell 形状 3520 × 133；loom 对照 md5 `5a03376d01a246271b1b708ad07b30cc`。
- 器官计数与 metadata 一致，合计 3520：Culm 601、Flag_Leaf 134、Leaf 412、Root 964、SAM 424、Tiller_Bud 280、SP 521、Spikelet 184。列顺序与 `organ_order` 一致。
- 热图选 30 个、箱线图选 6 个 regulon（按器官平均 AUC 的 SD）。箱线数据 6 × 3520 行。
- 日志无报错。

## 默认网络

- `network_regulon` 配置为 null，按 `n_targets` 降序、名称升序选中 `LOC-Os06g13670(+)`（1276 个靶基因）。
- 成员表保留 1276 行，其中 1 个为 TF 自身；图上绘制 1275 条非自环边，未画出自环。因超过 `network_label_limit=50`，靶基因标签按规则隐藏。
- 已写出 `TF_target_network.{pdf,png,graphml}`。stderr 仅有 igraph 常规 mask 提示，不是崩溃。
- 未创建 `03_network_example/`。

## 未改动的上游

- ctx 表时间仍为 2026-11-19 17:08；AUCell 仍为 19:59。
- 共享树 `scenic_v2_stepbystep/07_downstream` 仍为空。
