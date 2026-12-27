# 24 · cisTarget 数据库验收与交付

[模块目录](../README.md) · [第 23 步排名库](23_cistarget.md) · [名单和统计](../scripts/24_prepare_tf_lists.py) · [模拟测试](../scripts/24_test_pyscenic_ctx.py) · [正式 ctx 入口](../../04_network/docs/ctx.md) · [独立复检](../scripts/check_database_validation.py)

本步回答两个问题。哪些 MSU7 基因有可用的 TF–motif 注释？用正式排名库运行 `pyscenic ctx` 时，输出的靶基因是否真的来自对应的 motif？

**本版验收结论**　两份名单和覆盖统计通过复检。用正式库测试时，原版 pySCENIC 0.12.1 返回了正确的配对和富集分数，但有部分靶基因错位。使用临时副本恢复行顺序后，主表 20 行和实验来源表 12 行全部与独立计算一致。**日常直接运行的 `pyscenic ctx` 仍是原版。** [查看原因和限制](#原版与修正模式)。

## 已有结果时

在 Linux x86_64 服务器上进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。以下命令都从这里执行。已有 `02_database/database_validation/ctx_test/aligned/` 时，只需在计算节点执行这一条只读复检。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx aligned
```

预期最后显示 `PASS  24  名单、覆盖率和 aligned 模式的 ctx 测试。`。如果只有名单和统计，先做[名单复检](#名单复检)。只读复检不会调用处理脚本或重新运行 `pyscenic ctx`。

## 准备输入

- 用[第 04 步](../../00_environment/04_database.md)的 `database` 环境生成名单并复检，用[第 05 步](../../00_environment/05_pyscenic.md)的 `pyscenic` 环境运行测试。保留仓库的锁文件。两个环境和本地输入齐备后可以离线执行。
- 从 GitHub 源码开始时，按[第 23 步](23_cistarget.md#准备输入)准备上游文件，完成[筛选库复检](23_cistarget.md#筛选库复检)和[pySCENIC 读回](23_cistarget.md#用-pyscenic-读回)。源码包不含运行结果。第 23 步全库检查和本步小规模功能测试各有用途。
- 第 24 步单独使用下表的本地文件。不需要真实单细胞数据、原始 DAP-seq 读段或重新扫描启动子。

| `02_database/` 下的目录 | 文件 | 用途 |
|---|---|---|
| `tf_mapping/` | `tf_genes.tsv`、`planttfdb_tfs.txt` | 候选基因全集及 PlantTFDB 分母 |
| `motifs/` | `tf_motif_pairs.tsv` | 追溯第 19 步是否有可用配对 |
| `motif_selection/` | `selected_pairs.tsv`、`pair_decisions.tsv` | 第 20 步入选结果及全部决策 |
| `cistarget_filtered/` | `MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather` | 1,330 个 motif × 55,986 个基因，名次从 0 开始 |
| `cistarget_filtered/` | `motif_annotations.tbl`、`motif_annotations_experimental.tbl`、`excluded_motifs.tsv` | 同一筛选版本的两张注释表及排除原因 |

## 首次生成名单

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/24_prepare_tf_lists.py
```

只生成下面的四个文件。目录已存在时会停止。脚本在同一个文件系统的临时目录写齐文件，然后用 GNU `mv -nT` 发布，防止中途失败或两次并发提交覆盖旧结果。

```text
02_database/database_validation/
├── annotated_tfs.txt        主表的 771 个 TF，单列无表头
├── experimental_tfs.txt     实验来源表的 28 个 TF，单列无表头
├── tf_coverage.tsv          全部 2,072 个候选基因，按 MSU7 编号排序
└── database_summary.tsv     8 组覆盖率及各等级配对数
```

## 名单复检

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py
```

复检脚本从第 20 步全部决策和第 23 步排除清单还原两张表，核对矩阵编号、证据、名单、逐基因统计和全部分组。预期显示 `PASS  24  仅名单和覆盖率。`。此命令不检查任何 ctx 输出。

## 测试正式库

名单复检通过后，单独执行修正模式。只会在 `database_validation/ctx_test/aligned/` 写入本次测试的四份文件。已有此目录时直接复检。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 02_database/scripts/24_test_pyscenic_ctx.py aligned
```

上面的命令分别使用一张注释表运行两次 `pyscenic ctx`，先核对 TF–motif 配对。两次使用相同的正式库、模拟输入和选项。任一命令异常时停止，不发布半套结果。**命令成功还需独立核对靶基因**，单独运行以下命令。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx aligned
```

```text
ctx_test/aligned/
├── simulated_edges.tsv          6 个 TF × 30 个候选基因，180 条等权边
├── simulated_expression.csv     20 个模拟细胞 × 125 个不同基因，首列为细胞编号
├── ctx_main.tsv                 主表应保留 5 个配对，20 行
└── ctx_experimental.tsv         实验来源表应保留 3 个配对，12 行
```

如果要重新生成，请用[独立版本](../../00_environment/07_management.md#在新目录维护)准备另一份源码与输入。检查或复跑都不会自动执行下一步。

## 原版与修正模式

| 对照 | 主表 | 实验来源表 | 独立结论 |
|---|---|---|---|
| `original` 原版 0.12.1 | 20 行中 16 行错位 | 12 行中 8 行错位 | 配对、注释、AUC 和 NES 正确，靶基因或峰值位置不符 |
| `aligned` 临时副本 | 20 行全部一致 | 12 行全部一致 | 32 行的所有检查均通过 |

这些行来自人为设置的对照，不能用于估算真实数据的错误率。比如 `LOC_Os03g25430` 配对 `CISBP_M02584_3_10` 时，原版的 `RankAtMax` 是 60，返回 26 个基因。按该矩阵独立重算应为 29 和 30 个基因。原版实际使用的结果对应另一个矩阵 `CISBP_M00208_3_10`。

**为什么会错位**　核对 [pySCENIC 0.12.1 的注释匹配代码](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/transform.py#L218-L261)和本次中间结果后，确认注释合并、排序和去重改变了行序。用于选择排名和恢复曲线的布尔数组仍按行位置生效。因此即使 TF 名、motif 编号和 NES 正确，也可能取到其他 motif 的靶基因。

**本项目的处理**　`aligned` 把当前环境的 pySCENIC 包复制到本次临时目录。核对版本和唯一插入位置后，仅在去重后、创建布尔数组前增加一行。按完整的 TF–motif 索引恢复行序，缺失索引时直接报错。

```python
annotated_features = annotated_features.loc[enriched_features.index]
```

只让两次测试子进程使用该副本。测试结束后临时副本随目录清理。没有修改已安装的包、锁文件、数据库、注释、评分公式、阈值或原版测试文件。环境版本或源码位置不符会停止，不会悄悄退回原版。

**使用边界**　该修正仅适用于这里测试的命令和版本。其他地方直接运行 `pyscenic ctx` 不会自动带上修正。正式分析使用 [04_network 的 run_ctx.py 与 check_ctx.py](../../04_network/docs/ctx.md)，已将同一行序修正应用到独立的调用入口。请勿把 `ctx_test/` 下任一文件当作真实样本结果或 AUCell 输入。

### 可选复现原版问题

已有 `ctx_test/original/` 时跳过第一条。只为对照时执行，未运行原版也可独立运行修正模式。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 02_database/scripts/24_test_pyscenic_ctx.py original
```

以下命令严格检查原版结果。当前版本实测返回非零退出码，报告 24 行不符。这个失败必须保留，不应忽略或伪装成通过。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx original
```

## 对照设计

每个 TF 从指定的排名行选择最靠前的 30 个基因，跳过这 6 个 TF 本身。只生成等权候选边和正相关模拟表达值。阴性对照借用第一个矩阵来构造信号，正式注释中并无这个配对。

| 模拟 TF | 用于选基因的矩阵 | 类型 | 主表 | 实验来源表 |
|---|---|---|---|---|
| LOC_Os05g41070 | CISBP_M00023_3_10 | A，日本晴 DNA | 保留 | 保留 |
| LOC_Os03g25430 | CISBP_M02584_3_10 | B，PBM | 保留 | 保留 |
| LOC_Os07g44200 | CISBP_M02584_3_10 | C，共用矩阵但证据为推断 | 保留 | 排除 |
| LOC_Os10g41130 | CISBP_M07530_3_10 | C，跨物种转移 | 保留 | 排除 |
| LOC_Os07g04670 | JASPAR_MA2501_1 | B，水稻蛋白与拟南芥 DNA | 保留 | 保留 |
| LOC_Os03g04070 | CISBP_M00023_3_10 | 无注释，阴性对照 | 排除 | 排除 |

- 使用 `dask_multiprocessing`、1 个 worker，最少 20 个基因，NES 下限 3.0，AUC 比例 0.05，排名范围 5,000。55,986 的 5% 四舍五入为 2,799。第 05 步的小型模拟库参数不能直接套用。[pySCENIC 参数定义](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/pyscenic.py#L306-L328)
- 这组输入下，每个保留配对分别来自 `top50`、`top5perTarget`、`top10perTarget`、`top50perTarget` 四个模块。一个配对出现四行，不能按四份独立实验计数。
- 复检时从正式库重选 30 个基因，加上 TF 自身。按 1,330 个矩阵重新计算 [AUC](https://github.com/aertslab/ctxcore/blob/0.2.0/src/ctxcore/recovery.py#L364-L386) 和 NES，逐名次统计前 5,000 名的累计命中数，按[恢复曲线差值最大的位置](https://github.com/aertslab/ctxcore/blob/0.2.0/src/ctxcore/recovery.py#L221-L267)核对 `RankAtMax`、靶基因顺序和权重。还检查完整的 4 个模块、注释和数据库名，允许模块行序与集合内顺序不同。
- 这组基因从排名库反向选择，目的是检查软件和文件是否正确配合。无法据此验证水稻中的真实结合或调控功能。

## 如何使用名单

| 研究范围 | TF 名单 | 配套注释 |
|---|---|---|
| 具有主表注释的 TF | `database_validation/annotated_tfs.txt`，771 个 | `cistarget_filtered/motif_annotations.tbl`，9,866 对 |
| 仅有直接实验来源的 TF | `database_validation/experimental_tfs.txt`，28 个 | `cistarget_filtered/motif_annotations_experimental.tbl`，55 对 |
| 较宽的 PlantTFDB 候选范围 | `tf_mapping/planttfdb_tfs.txt`，1,862 个 | 其中 769 个有主表注释，其余 1,093 个缺少本版配对 |

TF 名单用于界定候选调控因子。后续还需与真实表达矩阵的 MSU7 基因编号取交集。不要按 TF 名单裁掉表达矩阵中其他潜在靶基因。主表里另有两个 PlantTFDB 名单外的实验来源 TF，分别为 `LOC_Os02g57820` 和 `LOC_Os07g04670`。分析时从 `cistarget_filtered/` 选正式排名库和同目录的**一张**注释表。不要合并两张表，也不要同时使用完整库和筛选库。

### 覆盖率解读

| 分组 | 候选 TF | 有注释 | 覆盖率 | 有实验来源 | 仅间接 |
|---|---:|---:|---:|---:|---:|
| all | 2,072 | 771 | 37.21% | 28 | 743 |
| PlantTFDB | 1,862 | 769 | 41.30% | 26 | 743 |
| outside_PlantTFDB | 210 | 2 | 0.95% | 2 | 0 |
| DAP_all | 47 | 44 | 93.62% | 6 | 38 |
| Cold | 20 | 17 | 85.00% | 1 | 16 |
| GSE207402 | 3 | 3 | 100.00% | 3 | 0 |
| GSE266156 | 1 | 1 | 100.00% | 0 | 1 |
| GSE299004 | 23 | 23 | 100.00% | 2 | 21 |

- `database_summary.tsv` 中 `coverage_pct` 是本组有注释 TF 数除以本组候选 TF 数再乘 100。分组有重叠，不能逐行相加。`motifs` 在组内按矩阵去重，`pairs` 统计不同 TF–motif 配对。
- `tf_coverage.tsv` 每行一个候选基因。`is_planttfdb`、`planttfdb_families` 和 `dap_sources` 来自第 17 步，`.` 表示该字段无记录。`pairs_19`、`pairs_20` 是当步配对数。`A_pairs`、`B_pairs`、`C_pairs` 是筛选库各等级配对数，三者之和为该基因的 `motifs`。
- `status` 记最高证据等级 A、B、C，或无注释的原因。`no_pair_19` 表示第 19 步没有可用配对，共 1,275 个。`excluded_20` 表示第 20 步未入选，共 26 个。`removed_23` 表示剩余配对在第 23 步全部移除，本版为 0 个。筛选移除 7 对间接配对，没有损失 TF。
- 本版主表有 A 级 3 对、B 级 52 对、C 级 9,811 对。A 级可追溯到日本晴 DNA，B 级有其他实验依据，C 级为推断或跨物种转移。注释表的 0.0 和 1.0 为[读取兼容值](22_motif_annotations.md#读取结果)，不能当作实测相似性或同源性。
- DAP 分组只反映这些 TF 在现有注释中的覆盖情况。有实验来源的配对可能来自其他研究。冷响应的 NAC022、ADR3、bZIP38 在第 19 步均没有可用配对。没有用峰表推导新矩阵，也未做表达或调控网络分析。

从项目根目录查看汇总，或列出有 DAP-seq 记录但没有最终配对的基因。

```bash
cat 02_database/database_validation/database_summary.tsv
```

```bash
awk -F '\t' 'NR>1 && $4!="." && $10==0 {print $1,$4,$11}' 02_database/database_validation/tf_coverage.tsv
```

## 提交到 Slurm

以下为独立提交示例。每次只提交当前需要的一项。按所在集群配置分区、账户和 Pixi 路径。只看到作业号还不能判断通过。请核对作业退出码和 `02_database/24_*_作业号.out`，生成测试结果后还要单独复检。

```bash
sbatch --ntasks=1 --cpus-per-task=2 --mem=4G --time=00:10:00 --output=02_database/24_lists_%j.out --wrap='pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/24_prepare_tf_lists.py'
```

```bash
sbatch --ntasks=1 --cpus-per-task=2 --mem=4G --time=00:10:00 --output=02_database/24_audit_%j.out --wrap='pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py'
```

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:30:00 --output=02_database/24_ctx_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 02_database/scripts/24_test_pyscenic_ctx.py aligned'
```

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:30:00 --output=02_database/24_final_%j.out --wrap='pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx aligned'
```

需要重现原版问题时，单独选用下面对应的命令。最后一条在当前原版上预期会报告失败。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:30:00 --output=02_database/24_orig_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 02_database/scripts/24_test_pyscenic_ctx.py original'
```

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:30:00 --output=02_database/24_origcheck_%j.out --wrap='pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx original'
```

本步到此结束。
