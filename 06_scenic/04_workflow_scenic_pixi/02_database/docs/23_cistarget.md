# 23 · 日本晴 MSU7 启动子 cisTarget 排名库

[模块首页](../README.md) · [建库](../scripts/23_build_cistarget.py) · [筛选](../scripts/23_filter_cistarget.py) · [独立复检](../scripts/check_cistarget.py) · [单个 motif 复扫](../scripts/check_cistarget_score.py)

**使用正式排名库前**，请查看[第 24 步的靶基因复检](24_database_validation.md#原版与修正模式)。本步读回测试通过后，仍需检查原版 pySCENIC 0.12.1 的靶基因行顺序。

本步将第 18 步的 **55,986 个基因**按各自启动子的 Cluster-Buster 分数排序，每个 motif 单独排一次。排名从 0 开始，数值越小表示相对排名越靠前。

**已有结果时**，先看[读取结果](#读取结果)，再按需执行[完整库复检](#完整库复检)或[筛选库复检](#筛选库复检)。分析时建议使用 `02_database/cistarget_filtered/` 中的排名库和同一目录的一张注释表。完整库保留供追溯。不要同时加载这两份高度重叠的排名库。

## 准备输入

在 Linux x86_64 服务器的项目根目录逐条操作。直接运行与 [Slurm 提交](#提交到-slurm)选一种。每条命令完成后停止，不自动启动下一条。

1. 按[第 04 步](../../00_environment/04_database.md#安装环境)安装 `database` 环境、[建库工具](../../00_environment/04_database.md#安装建库工具)，并完成[模拟测试](../../00_environment/04_database.md#测试)。额外读回测试需要[第 05 步环境](../../00_environment/05_pyscenic.md#安装)。环境和输入齐备后可以离线运行。
2. 新项目先按[第 17 步](17_tf_ids.md#准备输入)准备第 08、11、15 步所需原件，依次完成第 16–22 步及各自复检。已有结果时确认[第 18 步](18_promoters.md#独立复检)、[第 21 步](21_clusterbuster.md#独立复检)和[第 22 步](22_motif_annotations.md#独立复检)通过。
3. 完整库和筛选库使用不同输出目录。两次生成各自检查目标是否已存在。遇到同名目录、文件或符号链接都会停止。不要预建目标目录，需要重做时使用[新项目副本](../../00_environment/07_management.md#在新目录维护)。

| 相对 `02_database/` 的路径 | 用途 |
| --- | --- |
| `promoters/promoters.fa` | 一基因一条，沿转录方向上游 2,000 bp、起点、下游 500 bp，含第 18 步边界截短的序列 |
| `promoters/promoters.tsv` | 复检时独立核对基因编号，复扫时核对每条序列的长度 |
| `clusterbuster/motifs.txt` 与 `clusterbuster/motifs/*.cb` | 1,331 个标准编号及同名矩阵，各扫描一次 |
| `motif_annotations/*.tbl` | 用于复检和筛选配套注释。注释证据等级不参与扫描或排名 |

## 建立完整库

在计算节点运行。下面示例用 16 个扫描进程，按实际分配调整 `--threads`，省略时用 1 个。先保证 `02_database/cistarget/` 不存在。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_build_cistarget.py --threads 16
```

本版沿用第 04 步锁定的 [Aertslab 建库程序](https://github.com/aertslab/create_cisTarget_databases/blob/304d5dc1b15e5c923908a50a1ec291c3faaccf9c/create_cistarget_motif_databases.py#L429-L568)和 `cbust 5911cd6`。

- `-g '^'` 保留每条 FASTA 标题的完整基因编号，包括带下划线及句点的编号。`-b 0` 表示没有额外填充的侧翼。使用第 18 步全部基因，不用 TF 名单限制被排名的基因。
- [上游扫描接口](https://github.com/aertslab/create_cisTarget_databases/blob/304d5dc1b15e5c923908a50a1ec291c3faaccf9c/clusterbuster.py#L239-L307)使用 `-f 4 -c 0.0 -r 10000 -b 0 -t 1`。这里 `cbust -t 1` 指每条序列只取最高分簇，与建库的并行进程数含义不同。未报告的基因在分数表中为 0。
- `-s 42` 固定[打破并列的随机种子](https://github.com/aertslab/create_cisTarget_databases/blob/304d5dc1b15e5c923908a50a1ec291c3faaccf9c/cistarget_db.py#L1564-L1676)。同分基因的先后不能解释成结合强弱差异。复现请保持相同的环境、矩阵集合及顺序。

建库程序依次写出两个方向的分数和一份基因排名。脚本再统计每个 motif 的正分基因数及分数范围，四个文件写齐后由 GNU `mv` 整体移入结果目录。计算中正式目录暂时不可见。建库程序报错时不会发布半套结果。

## 完整库复检

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py
```

复检脚本不调用建库脚本。它读取第 18 步基因表、第 21 步清单和第 22 步注释，核对 Feather v2、行列编号、数据类型、有限值和非负分数。要求两个方向的分数逐项相等，再按种子 42 和锁定版本的并列规则逐行复算，核对 **74,517,366** 个名次及分数汇总。每行名次必须恰好包含 0 至 55,985。

## 筛选全同分行

全同分行无法区分任何两个基因。先复检完整库，再单独运行下面的命令。只在 `02_database/cistarget_filtered/` 不存在时运行。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_filter_cistarget.py
```

脚本从分数库独立计算最小值和最大值。两者完全相等才移除，原因分别标为 `all_zero` 或 `constant_nonzero`。即使只有一个基因得正分，只要还有不同分数就保留。脚本直接选取已排好的完整行，不重新随机排序，不删除基因列，不重做扫描。第 22 步两张表按保留的 motif 选行，原始表不变。

## 筛选库复检

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py --filtered
```

复检包含完整库检查，另核对排除原因、保留的每个名次以及两张配套注释的每一行。

## 用 pySCENIC 读回

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 02_database/scripts/check_cistarget.py --filtered --test-pyscenic
```

上面命令再用 [pySCENIC 0.12.1 的读库入口](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/pyscenic.py#L187-L191)整表读回，按配套主表中全部 TF 编号另取子集，并检查两张注释表能通过默认筛选。去掉 `--filtered` 可测试完整库和第 22 步原表。此处不推断调控网络，不需要单细胞表达矩阵。

## 提交到 Slurm

如果使用 Slurm，请确认计算节点能找到 `pixi`，在仓库根目录按需选择下面的一条。可按本地集群要求加分区、账户和 QOS。建库示例申请 16 核、24 GB、4 小时，其余示例各申请 4 核、12 GB、1 小时。本次全量作业在 16 核计算节点上用时约 21 分钟。资源申请是示例，实际用量取决于节点、文件系统和软件版本。

完整库构建

```bash
sbatch --ntasks=1 --cpus-per-task=16 --mem=24G --time=04:00:00 --output=02_database/23_process_%j.out --wrap='pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_build_cistarget.py --threads 16'
```

完整库复检

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=01:00:00 --output=02_database/23_check_%j.out --wrap='pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py'
```

单独生成筛选库

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=01:00:00 --output=02_database/23_filter_%j.out --wrap='pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_filter_cistarget.py'
```

筛选库复检

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=01:00:00 --output=02_database/23_verify_%j.out --wrap='pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py --filtered'
```

pySCENIC 读回

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=12G --time=01:00:00 --output=02_database/23_test_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -E -s -B 02_database/scripts/check_cistarget.py --filtered --test-pyscenic'
```

日志位于 `02_database/23_任务名_作业号.out`。`sbatch` 返回作业号只表示已提交。先确认作业正常结束、退出码为 0，且日志末尾有 `PASS  23`。不要在生成任务未结束时启动下游读写。两种生成命令都不会自动重试或清理既有的正式结果。

## 读取结果

文件名前缀 `MSU7_TSS_up2000_down500` 简写为 `*`。Feather 文件名中的第一项是列，第二项是行。请保留 `.genes_vs_motifs.rankings.feather` 后缀。

| 相对 `02_database/` 的文件 | 内容 |
| --- | --- |
| `cistarget/*.genes_vs_motifs.rankings.feather` | 完整排名库，每行一个 motif，基因名作列名，名次为 int32 |
| `cistarget/*.genes_vs_motifs.scores.feather` | 每行一个 motif，分数为 float32 |
| `cistarget/*.motifs_vs_genes.scores.feather` | 每行一个基因，与上一张分数表互为转置 |
| `cistarget/motif_scores.tsv` | `positive_genes` 为正分基因数。`min_score`、`max_score` 为极值。`score_status` 的 `constant` 表示全同分，`variable` 表示存在差异 |
| `cistarget_filtered/*.variable.genes_vs_motifs.rankings.feather` | 筛选库，保留所有 55,986 个基因，删去全同分的 motif 行 |
| `cistarget_filtered/excluded_motifs.tsv` | 被排除的 motif 编号及原因 |
| `cistarget_filtered/motif_annotations.tbl` | 配套主表，包含第 22 步的实验、推断与转移证据 |
| `cistarget_filtered/motif_annotations_experimental.tbl` | 配套实验来源表，保留 A、B 级。不会为失去配对的 TF 自动补充候选 |

本版实测结果如下。矩阵数指排名库的行数，TF 数指主表中的不同基因数。

| 结果 | motif 数 | 基因列数 | 主表配对 | TF 数 | 实验来源配对 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 完整库 | 1,331 | 55,986 | 9,873 | 771 | 55 |
| 筛选库 | 1,330 | 55,986 | 9,866 | 771 | 55 |

本次仅 `CISBP_M08183_3_10` 在全部基因上都是 0 分。筛选移除了它对应的 7 个 C 级推断配对。受影响的 7 个 TF 各自仍有 5 或 6 个其他 motif，771 个 TF 全部保留。筛选库有 3 个 A 级、52 个 B 级和 9,811 个 C 级配对。实验来源表保持不变。

排名表示同一 motif 下基因间的相对顺序。不同 motif 的原始分数尺度可以不同。保留的矩阵中，正分基因数最少的是 `CISBP_M04917_3_10`，有 2,568 个。超出它的正分范围，余下名次都由零分并列产生。正分也不能单独证明体内结合。可用 `motif_scores.tsv` 复查。第 22 步的 q 值和同源一致性列仍是[兼容值](22_motif_annotations.md#读取结果)，本步没有把间接推断升级为实验验证。

## 为什么会全为零

以 `CISBP_M08183_3_10` 为例。第 19 步记录的原始实验编号 `CRC_colamp_a` 对应[拟南芥 CRC 实验 GSM1925164](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1925164)。水稻的 7 个关联都来自 CIS-BP 推断。该矩阵长 30 bp，原始矩阵中 19 个位置只有一种碱基权重大于 0。软件计算时仍会[加入伪计数并比较正反两条链](https://github.com/weng-lab/cluster-buster/blob/5911cd6/cbust.cpp#L550-L575)。

`cbust` 只保留[超过分数阈值的簇](https://github.com/weng-lab/cluster-buster/blob/5911cd6/cbust.cpp#L454-L481)。未报告命中时，[初始分数为 0](https://github.com/aertslab/create_cisTarget_databases/blob/304d5dc1b15e5c923908a50a1ec291c3faaccf9c/cistarget_db.py#L709-L737)的对应位置不会更新。若所有基因都得 0 分，排名程序仍能打破并列。此时首名没有序列分数优势。

可单独运行一次下列命令。它重扫这个矩阵，逐条核对扫描记录及分数库，约需一个计算核。每次只检查一个编号。无命中时另做模拟对照，临时文件不会写入参考数据目录。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget_score.py CISBP_M08183_3_10
```

本例逐条核对了 55,986 条实际启动子，未报告命中。等长模拟背景无命中，放入最高权重模式后，正向得 37.1 分，反向互补得 36.5 分。把实际启动子中 138,336,634 个不含 N 的 30 bp 窗口分别与两个方向比较，最接近的窗口仍相差 7 位。错配数仅作辅助说明，软件按权重、背景和簇结构打分，没有固定的 7 位错配阈值。这些检查支持当前序列与模型匹配不足的解释，不能推出 TF 在水稻中没有功能。

## 使用示例

核对完整库矩阵总数，应为 `1331`。

```bash
awk 'END {print NR-1}' 02_database/cistarget/motif_scores.tsv
```

查看全同分矩阵的数量，应为 `1`。

```bash
awk -F '\t' 'NR > 1 && $5 == "constant" {n++} END {print n+0}' 02_database/cistarget/motif_scores.tsv
```

查看示例矩阵的得分及排除原因。

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M08183_3_10"' 02_database/cistarget/motif_scores.tsv
```

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M08183_3_10"' 02_database/cistarget_filtered/excluded_motifs.tsv
```

核对两张配套注释表中除表头以外的记录数，应分别为 `9866` 和 `55`。

```bash
awk 'END {print NR-1}' 02_database/cistarget_filtered/motif_annotations.tbl
```

```bash
awk 'END {print NR-1}' 02_database/cistarget_filtered/motif_annotations_experimental.tbl
```
