# 上游输入与软件

[模块首页](../README.md)　·　[运行顺序](commands.md)　·　[验收命令](../step66_review/README.md)

## 适用范围

09 V2 是维护版新增模块，原始 v4.0.0 附件未包含它。公开源码不包含原始测序数据、参考数据库或上游结果。输入使用本批日本晴图谱和 MSU7 标识。全量、样本、参数和报告标签都经过本批规模检查。仅更换运行名不会使脚本适用于别的物种或图谱。

使用整合版时，`09_candidate_prioritization/v2/` 已在工作流根目录中。若要迁移旧项目，请先在独立目录准备完整工作流，不要覆盖已有结果。最小复现目录需要项目根目录的 `pixi.toml`、`pixi.lock` 和下面 27 个文件。生成和复检都从此根目录运行。

## 软件和字体

- 使用 00 模块已安装的 Pixi。只需 `base`、`pyscenic`、`r` 三个环境。这里使用 NumPy、pandas、h5py、Pillow、Matrix、matrixStats 和 data.table，未重新运行 pySCENIC 网络推断。若有原锁文件对应的完整本地缓存，可在**空的新项目副本**内执行以下单独的离线安装。缓存不全时需先按 00 模块说明安装相应环境。
- R 和 Python 上游结果需来自同一批次。六个图形工具固定在 `/usr/bin/`，还需 Fontconfig、Noto Sans CJK SC、Liberation Sans 和 Liberation Mono。见[第 65 步依赖](../step65_visualization/docs/65_methods.md)。字体与这些系统程序不包含在 Pixi 锁文件里。
- 在服务器测试时每个作业只申请 1 核。第 62 步内存申请最高为 12G。完整结果约占 240 MB，输入约 405 MB（十进制），另需为 Pixi 缓存及三个环境留出空间。

```bash
pixi install --locked --offline -e base -e r -e pyscenic
```

已有环境时只执行入口检查。该脚本不安装软件。缺文件、必要列或环境时请先处理提示，然后重新检查。

```bash
python3 -I -B 09_candidate_prioritization/v2/step66_review/scripts/check_inputs.py
```

## 27 份文件

路径以项目根目录为起点。表中只列 09 直接使用的数据文件，不代表从更早步骤重算时所需的全部来源。

| 序号 | 文件 | 用途 | 生成脚本 |
|---:|---|---|---|
| 1 | `02_database/motif_selection/selected_pairs.tsv` | 核对模型所用 TF 与 motif 的配对 | [20_select_motifs.py](../../../02_database/scripts/20_select_motifs.py) |
| 2 | `03_expression/metacells/rice/metacells.tsv` | metacell、样本、器官、类型和总量 | [26_build_metacells.R](../../../03_expression/scripts/26_build_metacells.R) |
| 3 | `03_expression/metacells/rice/counts.rds` | 由原始 UMI 独立复算表达 | [26_build_metacells.R](../../../03_expression/scripts/26_build_metacells.R) |
| 4 | `03_expression/loom/rice/expression.loom` | 正式的归一化表达矩阵 | [29_export_loom.R](../../../03_expression/scripts/29_export_loom.R) |
| 5 | `04_network/aucell/rice/auc.csv` | 独立核对恒定活性标记 | [33_score_aucell.py](../../../04_network/scripts/33_score_aucell.py) |
| 6 | `06_downstream/importance/rice/tf_target.tsv` | GRN 与调控子成员权重 | [42_importance.py](../../../06_downstream/scripts/42_importance.py) |
| 7 | `06_downstream/rss/rice/rss_ranks.tsv` | 原排名及前 10 条目 | [39_rss.R](../../../06_downstream/scripts/39_rss.R) |
| 8 | `06_downstream/correlations/rice/correlations.tsv` | 全局基因表达相关校对 | [43_correlations.R](../../../06_downstream/scripts/43_correlations.R) |
| 9 | `07_validation/integration/rice/all_edges.tsv` | 结合证据与稳定条件全集 | [50_integrate_evidence.py](../../../07_validation/scripts/50_integrate_evidence.py) |
| 10 | `07_validation/integration/rice/robust_edges.tsv` | 187 条稳健关系的主键 | [50_integrate_evidence.py](../../../07_validation/scripts/50_integrate_evidence.py) |
| 11 | `07_validation/dap/rice/edges.tsv` | 实验覆盖和峰顶状态 | [45_validate_dap.py](../../../07_validation/scripts/45_validate_dap.py) |
| 12 | `07_validation/evidence/rice/graded_edges.tsv` | 同板信号与峰对等级 | [46_grade_dap.py](../../../07_validation/scripts/46_grade_dap.py) |
| 13 | `07_validation/enrichment/rice/match/matches.tsv` | 基因背景匹配状态 | [47_match_background.R](../../../07_validation/scripts/47_match_background.R) |
| 14 | `07_validation/enrichment/rice/permute/by_tf.tsv` | P1 的 TF 背景检验 | [47_permute.R](../../../07_validation/scripts/47_permute.R) |
| 15 | `07_validation/motif_position/rice/position/by_edge.tsv` | 代表位点和位置 | [48_summit_positions.py](../../../07_validation/scripts/48_summit_positions.py) |
| 16 | `07_validation/motif_position/rice/centrality/by_tf.tsv` | TF 的位置检验 | [48_test_centrality.py](../../../07_validation/scripts/48_test_centrality.py) |
| 17 | `07_validation/robustness/rice/grid/by_edge.tsv` | 自行重算结合参数命中次数 | [49_parameter_grid.py](../../../07_validation/scripts/49_parameter_grid.py) |
| 18 | `08_sample_audit/coverage/rice/flow.tsv` | 细胞来源和数量差额 | [57c_coverage.py](../../../08_sample_audit/scripts/57c_coverage.py) |
| 19 | `08_sample_audit/coverage/rice/replicates.tsv` | 样本与原始细胞类型的覆盖 | [57c_coverage.py](../../../08_sample_audit/scripts/57c_coverage.py) |
| 20 | `08_sample_audit/step58/review/rice/variance.tsv` | 主模型结果 | [58d_review.R](../../../08_sample_audit/step58/scripts/58d_review.R) |
| 21 | `08_sample_audit/step60/cross/rice/regulons.tsv` | 样本审计交叉汇总 | [60d_cross.py](../../../08_sample_audit/step60/scripts/60d_cross.py) |
| 22 | `08_sample_audit/step59/review/rice/top10.tsv` | 原榜的敏感性对照 | [59e_review.R](../../../08_sample_audit/step59/scripts/59e_review.R) |
| 23 | `08_sample_audit/step59/rss/rice/scores.tsv` | 分样本排名 | [59d_rss.R](../../../08_sample_audit/step59/scripts/59d_rss.R) |
| 24 | `08_sample_audit/step59/sensitivity/rice/scores.tsv` | 分组敏感性排名 | [59e_sensitivity.R](../../../08_sample_audit/step59/scripts/59e_sensitivity.R) |
| 25 | `08_sample_audit/step59/composition/rice/composition.tsv` | 逐组细胞和 metacell 数 | [59a_composition.R](../../../08_sample_audit/step59/scripts/59a_composition.R) |
| 26 | `08_sample_audit/step58/fits/samples/rice/fits.tsv` | 独立复核样本 ID 模型 | [58b_fit.R](../../../08_sample_audit/step58/scripts/58b_fit.R) |
| 27 | `08_sample_audit/step58/pairs/rice/regulons.tsv` | 复核两份样本的一致性 | [58a_pairs.R](../../../08_sample_audit/step58/scripts/58a_pairs.R) |

完整复现可以不携带原版 09 的任一结果。若要额外验证与旧版完全一致，再为比较脚本提供旧项目根目录。请勿将旧的 09 结果放入 V2 的新运行目录。
