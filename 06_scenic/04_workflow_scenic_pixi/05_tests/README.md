# 05_tests · 先用小数据跑通脚本

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [软件复测](../00_environment/07_management.md#逐项复测) · [正式网络](../04_network/README.md) · [下游分析](../06_downstream/README.md)

[53 · 交付前检查独立源码副本](53_release.md)可在已安装的项目中执行。先核对文件，再去新目录安装和测试。

[52 · 用模拟数据练习第 45–51 步](validation/README.md)从项目根目录开始，生成输入后按说明进入独立教学目录。

本页命令从含 `pixi.toml` 的项目目录执行。先完成 [05 pySCENIC](../00_environment/05_pyscenic.md) 和 [06 R](../00_environment/06_r.md) 的安装及测试，包括 SCopeLoomR。把 `pixi` 加入当前终端路径后，每次只运行一个代码块。已有输出目录时跳过处理，直接复检。重做可按[维护说明](../00_environment/07_management.md#在新目录维护)准备独立副本。

**这些示例使用不同的输入，彼此独立。** 前两节和 AUCell 教学示例不需要下载水稻参考基因组。第 30 步的真实 TF 覆盖和第 32 步的正式 ctx 另需本版数据库。

## 选择复检范围

[第 67 步](67_integration.md)核对干净源码和上游脚本映射。[第 66 步](../09_candidate_prioritization/v2/step66_review/README.md)检查候选模块的已有结果。没有正式图谱时只做软件测试和教学练习。

[第 53 步](53_release.md)检查新导出的完整源码。[第 56 步](56_analysis.md)只检查历史迁移的正式副本，首次使用请跳过。[第 57–60 步](../08_sample_audit/README.md)有各自的独立复检脚本，依赖对应的真实图谱输入，第 52 步的 DAP-seq 示例没有这些文件。

## 验证 Loom

1. 生成[第 28 步](../03_expression/docs/28_normalization.md#小型示例)的计数和基因去留表。已有 `05_tests/results/expression/normalization_input/` 时复用。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 05_tests/expression/make_normalization_example.R
```

2. 生成归一化矩阵。已有 `03_expression/normalized/example/` 时跳过。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 05_tests/results/expression/normalization_input/metacells 05_tests/results/expression/normalization_input/gene_filter example
```

3. 按手算公式复检。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_normalization.R 05_tests/results/expression/normalization_input/metacells 05_tests/results/expression/normalization_input/gene_filter example
```

4. [29 · 导出 metacell 表达矩阵](../03_expression/docs/29_loom.md)。结果写到 `03_expression/loom/example/expression.loom`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/29_export_loom.R 03_expression/normalized/example example
```

5. 检查全部 12 个值，其中 7 个非零。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_loom.R 03_expression/normalized/example example
```

6. pySCENIC 应读回 4 行 × 3 列。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 03_expression/scripts/check_loom_reader.py 03_expression/normalized/example example
```

## 验证 GRNBoost2

使用[第 05 步](../00_environment/05_pyscenic.md#测试-grn)的两个模拟 TF。已经有 `05_tests/results/pyscenic/run_01/grn/cells.loom` 时跳过第一条。这个示例不生成水稻 TF 名单。

```bash
bash 00_environment/05_test_pyscenic.sh grn
```

[31 · 用 GRNBoost2 推断候选网络](../04_network/docs/31_grnboost2.md)。使用两个 worker，结果写入 `05_tests/results/grn/example/`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/31_grnboost2.py 05_tests/results/pyscenic/run_01/grn/cells.loom 05_tests/pyscenic/tfs.txt 05_tests/results/grn/example --workers 2 --threads 1 --memory 4GiB
```

独立复检应得到 178 条边、2 个 TF、90 个靶基因，并重新拟合 3 个靶基因。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_grn.py 05_tests/results/pyscenic/run_01/grn/cells.loom 05_tests/pyscenic/tfs.txt 05_tests/results/grn/example
```

## 验证水稻正式库

- [30 · 筛选网络推断用的 TF](../04_network/docs/30_tfs.md) 需要第 17、23、24、27 和 29 步的正式产物，不能用上面的三个模拟基因测试水稻覆盖率。

- [32 · 用修正后的 ctx 筛选候选靶基因](../04_network/docs/32_ctx.md) 需要第 23 步的正式排名库和注释表，以及第 24 步 `aligned` 对照的两份输入。见[标准测试和预期行数](../04_network/docs/ctx.md#主表测试)。不要把第 05 步的小数据库替换成水稻正式库直接运行其模拟网络。

主表对照用两个 worker。已有同名目录时只复检。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main --workers 2
```

复检应得到 24 个候选模块、20 行主表记录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main
```

实验来源表使用另一目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv experimental 05_tests/results/ctx/experimental --workers 2
```

复检应得到 24 个候选模块、12 行实验来源表记录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv experimental 05_tests/results/ctx/experimental
```

## 练习 AUCell 和下游分析

用[教学脚本](network/make_downstream_example.py)一次性生成模拟 Loom、分组、候选边和一张手工构造的 ctx 表。共 144 个 metacell、9 个调控子，特意保留小集合、零活性集合、未知细胞类型和自身项。这些输入用来检查格式与计算规则，不能据此解释水稻的调控关系。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 05_tests/network/make_downstream_example.py
```

下面的处理和复检分开执行。所有结果都在 `05_tests/results/downstream/` 下。先通过 33 和 34。35–40 可分别运行。41 还需 37 和 40，43 和 44 都需要 42。

### [33 · 计算 metacell 调控子活性](../04_network/docs/33_aucell.md)

应核对 1,296 个 AUC 值。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 04_network/scripts/33_score_aucell.py 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/input/ctx_main.tsv 05_tests/results/downstream/aucell --workers 2
```

复检本步。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_aucell.py 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/input/ctx_main.tsv 05_tests/results/downstream/aucell
```

### [34 · 整理 regulon 和成员证据](../04_network/docs/34_regulons.md)

9 个完整集合，120 条成员记录，1 个自身项。8 个集合进入 GMT。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 04_network/scripts/34_export_regulons.py 05_tests/results/downstream/input/ctx_main.tsv 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/regulons
```

复检本步。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_regulons.py 05_tests/results/downstream/input/ctx_main.tsv 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/regulons
```

### [35 · 比较各器官的调控子活性](../06_downstream/docs/35_organ_activity.md)

4 个模拟器官，8 个集合进入热图。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/35_organ_activity.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/organ_activity
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_organ_activity.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/organ_activity
```

### [36 · 绘制一个 TF 的候选靶基因网络](../06_downstream/docs/36_network.md)

默认展示 TF01 的 14 条非自身边。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/36_network.R 05_tests/results/downstream/regulons 05_tests/results/downstream/network
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_network.R 05_tests/results/downstream/regulons 05_tests/results/downstream/network
```

### [37 · 调控子活性的 UMAP 和 PCA](../06_downstream/docs/37_embedding.md)

保留 7 个主成分。1 个恒定集合不参与 PCA。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/37_embedding.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/embedding
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_embedding.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/embedding
```

### [38 · 分解调控子活性方差](../06_downstream/docs/38_variance.md)

有 8 个拟合和 1 个恒定集合。这份模拟数据可能出现奇异和不收敛警告，读取标记并检查复检结果。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/38_variance.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/variance
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_variance.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/variance
```

### [39 · 计算器官和细胞类型特异性 RSS](../06_downstream/docs/39_rss.md)

两种分组合计 72 个位置，1 个零和集合的 RSS 记 NA。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/39_rss.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/rss
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_rss.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/rss
```

### [40 · 计算 CSI 并构建聚类树](../06_downstream/docs/40_csi.md)

8 个集合参与聚类。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/40_csi.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/csi
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_csi.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/csi
```

### [41 · 划分 CSI 模块并汇总活性](../06_downstream/docs/41_modules.md)

按 k = 4 切出 4 个模块。高度 6 在小示例中得到 1 组。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/41_modules.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/csi 05_tests/results/downstream/modules 4 05_tests/results/downstream/embedding/umap.tsv
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_modules.R 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/csi 05_tests/results/downstream/modules 4 05_tests/results/downstream/embedding/umap.tsv
```

### [42 · 核对 TF–靶基因边权](../06_downstream/docs/42_importance.md)

119 条非自身边应全部匹配。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/42_importance.py 05_tests/results/downstream/regulons 05_tests/results/downstream/input/adjacencies.tsv 05_tests/results/downstream/importance
```

复检本步。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_importance.R 05_tests/results/downstream/regulons 05_tests/results/downstream/input/adjacencies.tsv 05_tests/results/downstream/importance
```

### [43 · 扫描 TF–靶基因表达相关性](../06_downstream/docs/43_correlations.md)

检查全部 120 条成员记录，105 条进入排名。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/43_correlations.R 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/importance/tf_target.tsv 05_tests/results/downstream/correlations
```

复检本步。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_correlations.py 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/aucell/auc.csv 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/importance/tf_target.tsv 05_tests/results/downstream/correlations
```

### [44 · 按器官查询一对基因](../06_downstream/docs/44_pair.md)

第一对属于模拟调控子，第二对不属于且目标基因表达恒定。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/44_pair.R 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/importance/tf_target.tsv TF01 G01_00 05_tests/results/downstream/pair
```

复检本步。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_pair.py 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/importance/tf_target.tsv TF01 G01_00 05_tests/results/downstream/pair
```

用另一对基因检查非成员和恒定表达的处理。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/44_pair.R 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/importance/tf_target.tsv TF01 G09_00 05_tests/results/downstream/pair_other
```

复检应看到 `in_regulon False`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_pair.py 05_tests/results/downstream/input/expression.loom 05_tests/results/downstream/input/metacells.tsv 05_tests/results/downstream/importance/tf_target.tsv TF01 G09_00 05_tests/results/downstream/pair_other
```

完成后停止。正式运行时请回到[第 25 步](../03_expression/docs/25_single_cell.md#输入要求)核对自己的输入，保留模拟结果以便对照。

## 练习 DAP-seq 验证和报告

[第 52 步](validation/README.md)从 25 条模拟候选开始，使用正式脚本复核峰、信号、证据分级、匹配背景、位置和参数敏感性。先生成教学输入，逐项处理和复检，最后在网页中核对 4 条稳健关系。[答案表](validation/expected.tsv)逐条列出预期结果。已运行的示例保存在 `05_tests/results/validation52/`，与正式的 `07_validation/` 分开。

## 本版复测范围

下表汇总第 01–52 步开发时的分步验证记录。第 53 步的[复检办法和验收范围](53_release.md)单列，实际执行记录随交付包另存。换一批数据后，应按脚本输出的编号、维度和数值复检，无需追求相同的数量。

| 范围 | 实际核验 | 复现时注意 |
| --- | --- | --- |
| [01–07](../00_environment/README.md) | 同一 Linux 集群新建空的用户目录和缓存，安装 Pixi、四个环境及附加工具，分别运行软件与文件交换测试 | 仅验证了 Linux x86_64，尚未在其他集群或系统复测 |
| [08、11、15](../01_reference/README.md#正式建库所需的原件) | 对照正式建库的 11 组 48 个文件，逐组独立检查。10 组重新从来源站点取得，RAP–MSU 用已留存的同版原件 | 若下载站维护，按说明逐组导入已核验的同版文件 |
| [09、10、12–15 可选资料](../01_reference/README.md#选择步骤) | 对现存的 GSE299004、GSE266156、GSE207402、冷响应 TF 和 MSU7 重复序列资料运行独立复检 | 沿用已下载的峰表与信号，未重新下载全部附件、比对读段或重新调用峰 |
| [16–24](../02_database/README.md) | 重新从原件生成完整库和筛选库。两个方向的分数、基因及 motif 标识和名次一致，筛选库逐项核对了 74,461,380 个名次 | 测试错位使用正式库和模拟输入。原版 0.12.1 有 24/32 行不符，修正入口全部通过 |
| [25–30](../03_expression/README.md) | 从同一份 8 个器官的 Seurat 对象列表再算一次。Loom 的全部 98,545,560 个表达值和两个方向的编号完全相同，TF 去留表一致 | 输入为已经注释、含 RNA 原始计数和器官内 PCA 的对象。GitHub 仓库中没有该对象 |
| [31](../04_network/docs/31_grnboost2.md) | 检查 16,194,147 条候选边的顺序、唯一性、权重及基因覆盖，另对 3 个靶基因独立重新拟合 | 没有逐一重复拟合其余 27,977 个靶基因 |
| [32](../04_network/docs/32_ctx.md) | 对真实输入重建 8,475 个候选模块，按排名库复算。修正后主表 1,341 行和实验来源表 1 行全部通过 | 同批输入直接运行原版，有 1,057 行峰值或靶基因列表不符。正式分析请用修正入口，原版仅作对照 |
| [33–34](../04_network/README.md) | 3,522 个 metacell × 140 个调控子，493,080 个活性值和原版 AUCell 命令、独立积分一致。重新核对 19,469 条成员记录 | 45 条为自身成员，均不作为 GRN 边。仅 GMT 和 TXT 导出要求至少 10 个成员 |
| [35–41](../06_downstream/README.md) | 复算 8 个器官和 31 个细胞类型分组的活性或 RSS，读回 GraphML，检查 PCA、UMAP、方差、CSI 和模块 | 1 个集合活性恒定。139 个拟合中 77 个奇异，7 个有收敛警告，原标记保留。四组切树与高度 6 切树在本批次一致 |
| [42–44](../06_downstream/docs/42_importance.md) | 19,424 条非自身边全部匹配原始 GRN。逐条核对相关，19,420 条可排序，另有两组分器官查询 | 四条边所在调控子的活性恒定，保留在全表中。相关性只用于描述 |
| [45](../07_validation/docs/45_dap_validation.md) | 复算 19,424 条非自身关系、2,641 条原峰交集和 3,642 条同板信号比较。其中 1,999 条候选有匹配实验 | 1,022 条 GSE299004 峰顶命中，95 条冷响应区间重叠另计。没有对应实验的 17,425 条不作阴性 |
| [46](../07_validation/docs/46_dap_grades.md) | 从 19 份 narrowPeak 和全量启动子重建 1,481 对峰，逐列复检 628 条关系及其分级、两个筛选集和汇总。另测空集、跨样本拼接、边界和异常输入 | 364 条 P1，521 条 P1 或 P2。复用第 45 步已从 bigWig 核验的均值。未推断体内调控方向 |
| [47](../07_validation/docs/47_enrichment.md) | 对 1,545 条候选重建匹配、对 7,684 个配对复算峰顶与信号，逐行复查 80,000 条置换记录与 32 项检验。另做合成数据边界测试及小型枚举 | 4 条无匹配，1,541 条进入检验。8 个 TF 中 7 个在 P1 上达到校正阈值。结论依赖组内可交换假设 |
| [48](../07_validation/docs/48_motif_position.md) | 从 MSU7 基因组和 .cb 重建 2,721 个扫描组合及 7,059 条位点记录，复算 1,481 对峰及 521 对参考峰的位置。另测 26 条合成关系、零命中、8 项错误输入和小矩阵穷举 | 539/628 条有同一位点距两个峰顶均不超过 50 bp。固定参考峰后 P1 为 322/364。位置检验依赖峰内位置模型，无法判定体内调控 |
| [49](../07_validation/docs/49_robustness.md) | 核验 27,443 条位点、96 种设置、192 组交并集、10,620 行位置计算及 960 组排除比较。合成数据另测零命中、不可评估、边界、已有输出和 14 张结果表的错误识别 | 187 条 P1 在 96 种设置下均命中。敏感性分析复用原始数据，不把重复设置视为独立验证 |
| [50](../07_validation/docs/50_evidence_integration.md) | 重新复检第 42、45–49 步，按 TF 和靶基因重建 19,424 条关系，逐列核对 8 份名单和 2 张汇总。另测乱序、空集、边界、已有目录和错误输入 | 187 条在 96 种设置中均命中，另有 4 条在可评估的 64 种中均命中。两类单列，TF 检验不用于判定单条关系 |
| [51](../07_validation/docs/51_validation_report.md) | 独立重算 8 张底表，检查 24 个单图文件、9 页图册、离线报告和 187 条明细。用模拟数据检查距离边界、空名单、已有输出及 25 种错误 | 187/333 条近峰顶 P1 关系在 96 种设置中均命中。图 H 颜色和文字表示 TF 的位置检验结果 |
| [52](validation/README.md) | 独立生成小型输入，逐条运行 40 条 Pixi 命令。复检 25 条模拟候选、17 组成功匹配、30,000 条置换记录、96 种设置与图表名单 | 复用已安装的软件。所有观测均为模拟，不能据此推断真实水稻网络的准确性 |

要重现软件安装和独立复检，请按项目首页逐步执行，补齐各自所需的输入。正式分析的表格、矩阵、作业日志和图件未放进源码仓库。
