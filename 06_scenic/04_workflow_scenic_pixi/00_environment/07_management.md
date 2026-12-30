# 07 · 四个 Pixi 环境的管理、维护和测试

第一次使用时先按[仓库首页](../README.md)完成 01–06。已有环境从这里开始。所有命令都在含 `pixi.toml` 和 `pixi.lock` 的项目根目录执行。**一次选一条命令，检查输出后再决定下一步。**

| 要做的事 | 入口 | 对项目的影响 |
| --- | --- | --- |
| 看安装状态 | [07_status.sh](07_status.sh) | 只读检查一个或四个环境 |
| 运行一项功能测试 | [07_test.sh](07_test.sh) | 用模拟数据测试。已有结果会保留 |
| 查看可更新的包 | [07_check_updates.sh](07_check_updates.sh) | 预览当前版本范围内的更新，可能联网刷新软件源缓存 |
| 准备修复或试用新版 | [07_new_version.sh](07_new_version.sh) | 在上一级目录新建一份源码，不安装软件 |

## 检查安装状态

```bash
bash 00_environment/07_status.sh
```

预期看到项目路径、Pixi 版本、锁文件检查和四行 `OK`。也可以单独检查已装的某个环境。

```bash
bash 00_environment/07_status.sh r
```

| 环境名 | 用途 | 本版直接依赖 / 安装记录 | 本版主要软件 | 缺少时查阅 |
| --- | --- | ---: | --- | --- |
| `base` | 文件与信号轨道 | 11 / 66 | Python 3.12.16、SeqKit 2.14.0、pyBigWig 0.3.24 | [03 base](03_base.md) |
| `database` | 建库 | 12 / 138 | Python 3.10.22、ctxcore 0.2.0、cbust | [04 database](04_database.md) |
| `pyscenic` | GRN、ctx、AUCell | 19 / 202 | Python 3.10.22、pySCENIC 0.12.1 | [05 pySCENIC](05_pyscenic.md) |
| `r` | Seurat 对象、文件读写、统计绘图 | 22 / 343 | R 4.5.3、Seurat 5.5.1、SCopeLoomR 0.13.0 | [06 R](06_r.md) |

本版实测平台为 Linux x86_64、glibc 2.28、Pixi 0.82.0。四个环境共用一份锁文件，各自安装在 `.pixi/envs/环境名/`。R 的环境名用小写 `r`。Pixi 显示的 `default` 没有本项目的分析依赖。

- [锁文件检查](https://pixi.prefix.dev/latest/reference/cli/pixi/lock/)先核对当前项目的 `pixi.toml` 与 `pixi.lock`。只看单个环境也会检查这对文件。
- 脚本将锁定包的名称、版本、构建号与本地 `conda-meta/` 中的非空 JSON 文件名逐项比对。记录数含间接依赖。不同环境有重复包，表中的数量仅适用于本版。
- 另查关键程序入口、`tools/database/` 下的 cbust 和建库脚本，以及 `tools/r/library/` 下的 SCopeLoomR 版本声明。后两组附加工具不计入 Pixi 包数。
- 安装记录通过只能说明记录和关键入口齐全。检查不会逐个验证包文件或加载所有模块。要确认真实读写和计算，请运行下方的功能测试。

## 日常使用

脚本优先查找 `$HOME/.pixi/bin/pixi`，再查 `PATH`。若直接运行 `pixi` 提示找不到命令，先按[第一步](README.md#验证与日常使用)设置当前终端的路径。

查直接依赖的锁定版本。将 `base` 换成表中的其他环境名即可。查看全部依赖时去掉 `--explicit`。

```bash
pixi list --locked --no-install -e base --explicit --fields name,version
```

日常运行时用 `-e` 指定环境。`--locked` 要求清单与锁文件匹配，`--no-install` 禁止自动安装，`--offline` 让 Pixi 离线运行。下列示例每次只查一项。

```bash
pixi run --locked --no-install --offline -e base seqkit version
```

```bash
pixi run --locked --no-install --offline -e database python -I -B -c "from importlib.metadata import version; print(version('ctxcore'))"
```

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B -c "from importlib.metadata import version; print(version('pyscenic'))"
```

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla -e 'packageVersion("Seurat")'
```

连续操作同一环境时也可进入交互终端。进入后用 `echo "$PIXI_ENVIRONMENT_NAME"` 确认是 `base`，结束时输入 `exit` 返回原终端。

```bash
pixi shell --locked --no-install --offline -e base
```

可查阅 Pixi 的 [list](https://pixi.prefix.dev/latest/reference/cli/pixi/list/)、[run](https://pixi.prefix.dev/latest/reference/cli/pixi/run/) 和 [shell](https://pixi.prefix.dev/latest/reference/cli/pixi/shell/) 参数说明。

## 逐项复测

每行都是一条独立命令。`07_test.sh` 调用 03–06 的原测试，保留各自的参数、检查和退出状态。**确认命令成功退出，且末行有 `PASS`。** 只会运行选中的一项。

| 测试 | 单独运行 | 通过时核对 |
| --- | --- | --- |
| base | `bash 00_environment/07_test.sh base` | 2 条序列，共 12 bp |
| database | `bash 00_environment/07_test.sh database run_02` | 2 个 motif × 4 个模拟基因，3 个 Feather 文件 |
| GRN | `bash 00_environment/07_test.sh pyscenic grn run_02` | 178 条候选关系 |
| ctx | `bash 00_environment/07_test.sh pyscenic ctx run_02` | 2 组 TF 与 motif 配对，每组 30 个基因 |
| AUCell | `bash 00_environment/07_test.sh pyscenic aucell run_02` | 60 个细胞 × 2 个调控子，120 个值通过核对 |
| Dask 对照，可选 | `bash 00_environment/07_test.sh pyscenic dask run_02` | 与同名 GRN 的 178 条关系及权重一致 |
| R | `bash 00_environment/07_test.sh r run_02` | 120 个基因 × 48 个细胞，5 个主成分 |
| Loom 读回，可选 | `bash 00_environment/07_test.sh loom run_02` | 用 pySCENIC 读 R 的 Loom，与 Feather 对比，5,760 个计数一致 |

- `base` 在内存中测试。其余结果位于 `05_tests/results/database/run_02/`、`05_tests/results/pyscenic/run_02/`、`05_tests/results/r/run_02/`。`loom` 只读同名 R 结果。
- `pyscenic` 的 `grn`、`ctx`、`aucell` 需按这个顺序使用同一运行名。`dask` 只依赖同名 `grn`。`loom` 需要同名 R 结果和已安装的 `pyscenic`。
- 写结果的命令省略运行名时沿用 `run_01`。已有本项输出会停止。复测改用新名称，例如 `run_03`，首字符为英文字母或数字，后续还可用 `_` 和 `-`。中断后保留原目录排查，pySCENIC 请换名从 `grn` 开始。

## 预览更新

复现本版无需更新。要评估升级，选一个环境，也可以进一步指定包名。

```bash
bash 00_environment/07_check_updates.sh pyscenic
```

```bash
bash 00_environment/07_check_updates.sh base python
```

脚本先检查锁文件，再使用 [pixi update --dry-run](https://pixi.prefix.dev/latest/reference/cli/pixi/update/) 预览。若末尾显示 `Lock-file was already up-to-date`，本次解析未发现符合当前版本约束的变化。软件源访问失败时无法据此判断是否有更新。固定版本的附加工具需另外查阅 [04](04_database.md#安装建库工具) 和 [06](06_r.md#安装-scopeloomr)。

## 在新目录维护

只看导出清单时执行下方命令。它不复制文件。完整交付流程见[发布前检查](../05_tests/67_integration.md)。

```bash
bash 00_environment/07_new_version.sh --list
```

**保留原目录。** 在原项目根目录运行下面的命令。上一级目录需可写，新目录名若已存在会停止。要用 R，请先确认完整路径不含空白字符或冒号。

```bash
bash 00_environment/07_new_version.sh workflow_scenic_v2
```

本次整合版先检查公开清单中的 368 个文件，再用 GNU `cp --parents` 复制项目配置、第 01–53 步、[第 56 步](../05_tests/56_analysis.md)、[第 57–60 步](../08_sample_audit/README.md)、[09 V2](../09_candidate_prioritization/README.md)与[第 67 步](../05_tests/67_integration.md)的代码、说明、清单、[许可及适用范围](../LICENSE.md)、测试源码和模拟输入。只复制 `files` 列表中的文件。不会带走 Git 历史、软件环境、正式输入、下载的原件、参考库、作业日志、分析和测试结果或历史目录。新目录先做[第 53 步只读复检](../05_tests/53_release.md)，通过后再安装。如需维护自己的版本，请同步更新导出列表、复检文件数和版本号。

新副本包含 [01_reference](../01_reference/README.md)、[02_database](../02_database/README.md)、[03_expression](../03_expression/README.md) 和 [04_network](../04_network/README.md) 的说明与脚本。要复用原件，按参考数据的各步说明将 `--from-dir` 指向旧项目中该组原件所在的目录。复现[第 16 步注释](../02_database/docs/16_msu7_annotation.md)只需导入 08 的 `msu7`、11 的 `msu7_proteins` 和 15 的 `msu7_models`。复现[第 17 步 TF 编号统一](../02_database/docs/17_tf_ids.md#准备输入)时，另需导入第 08、11 步的其余八组编号资料。复现[第 18 步启动子提取](../02_database/docs/18_promoters.md#准备输入)时，用第 16 步的三组原件及本地生成的标准化注释即可。复现[第 19 步 motif 标准化](../02_database/docs/19_motifs.md#准备输入)时，使用第 17 步已经备齐的三库原件和本地生成的 TF 对应表。复现[第 20 步证据分级与筛选](../02_database/docs/20_motif_selection.md#准备输入)时，使用第 17、19 步结果及随仓库提供的清单，无需下载峰表。复现[第 21 步 Cluster-Buster 格式转换](../02_database/docs/21_clusterbuster.md#准备输入)时，只需第 20 步的入选矩阵和配对表。要用模拟序列试读，还需第 04 步的 `cbust`。

复现[第 22 步 pySCENIC motif–TF 注释表](../02_database/docs/22_motif_annotations.md#准备输入)时，使用第 19、20、21 步的本地结果。读回测试另需第 05 步的 `pyscenic` 环境。复现[第 23 步 cisTarget 排名库](../02_database/docs/23_cistarget.md#准备输入)还需要第 04 步的两个外部工具和第 18、21 步的结果。复检与配套注释筛选使用第 22 步的原表。

复现[第 24 步数据库验收](../02_database/docs/24_database_validation.md#准备输入)需要第 17、19、20、23 步的本地文件。只读复检用 `database` 环境。模拟测试使用 `pyscenic` 环境，第 24 步的 `aligned` 只修正该测试的临时副本。

复现[第 25 步单细胞表达矩阵准备](../03_expression/docs/25_single_cell.md#输入要求)需要 `r` 环境、第 16、17、24 步的四份参考文件和自己的 Seurat 列表 RDS。小型示例的生成脚本随新副本提供。原始对象、参考结果和已处理的矩阵不会随源码复制。

复现[第 26 步 metacell 构建](../03_expression/docs/26_metacells.md)需要第 25 步同一批次的 RNA 计数、基因表、细胞表和分器官 PCA。只测试这一环节时，可以直接运行[带 PCA 的模拟示例](../03_expression/docs/26_metacells.md#小型示例)，无需下载参考数据。

复现[第 27 步表达基因过滤](../03_expression/docs/27_gene_filter.md)需要第 25 步基因表、第 26 步原始计数和 metacell 表，以及第 23 步经过验收的正式排名库。没有真实数据时，可单独运行[包含小型排名库的模拟示例](../03_expression/docs/27_gene_filter.md#小型示例)。

[第 28 步归一化](../03_expression/docs/28_normalization.md)使用同一批第 26、27 步的五个文件。复用原数据时保留各自的子目录，避免两份同名的 `counts.rds` 或 `metacells.tsv` 混在一起。[四列手算示例](../03_expression/docs/28_normalization.md#小型示例)只需要第 06 步的 R 环境。

使用[正式 ctx 入口](../04_network/docs/ctx.md#准备输入)和独立复检均需 `pyscenic` 环境及第 23 步正式筛选库。提供自己的候选网络和表达矩阵，或使用第 24 步的两份模拟输入。新版本会携带修正代码，不会修改已安装的 pySCENIC。

若复制中断，检查报错后换新目录名重试。

确认新目录准备完成，**另开终端**，从原项目根目录进入副本，再用 `pwd` 确认路径。

```bash
cd ../workflow_scenic_v2
pwd
```

接下来根据目标只选一种做法。

| 目标 | 只在新目录执行的操作 |
| --- | --- |
| 重建相同版本 | 保持 `pixi.toml` 和 `pixi.lock` 不变，按[首页](../README.md)选择需要的安装步骤 |
| 按现有版本范围更新 | 先预览。确认要更新后，例如只在副本执行 `pixi update --no-install -e base python`，再检查 `pixi.lock` 的变化 |
| 增减包或修改版本范围 | 编辑 `pixi.toml` 里对应环境的 `[feature.环境名.dependencies]`，保存后执行 `pixi lock`，检查清单与新锁文件。避免直接编辑锁文件 |

需要建库时单独安装 04 的外部工具，需要 R 时单独安装 06 的 SCopeLoomR。也可复用可信的[建库工具原文件](04_database.md#安装建库工具)和 [SCopeLoomR 源码压缩包](06_r.md#用本地文件安装)。离线安装 Pixi 依赖还需要完整的包缓存。

检查完变动，再按[首页](../README.md)安装、查状态和逐项测试。发布新版本前请在新目录复测四个环境和文件交换，配套保留 `pixi.toml` 和 `pixi.lock`。要回到旧版，退出新环境的交互终端，返回原项目根目录即可。

[第 29 步 Loom](../03_expression/docs/29_loom.md) 和[第 30–34 步网络推断](../04_network/README.md)依赖相同版本的表达数据、TF 名单和配套数据库。[第 35–44 步](../06_downstream/README.md)按需复用同批次结果。[第 45 步](../07_validation/README.md)复用第 27、34、42 步的结果及 DAP-seq 参考原件。[第 46 步](../07_validation/docs/46_dap_grades.md)需要第 45 步的峰表和同板信号结果。[第 47 步](../07_validation/docs/47_enrichment.md)另需重复序列区间、启动子和同一批表达输入，按匹配、打分及置换分别复检。[第 48 步](../07_validation/docs/48_motif_position.md)使用 base 和 r 环境，读取启动子、基因组、矩阵、正式注释、调控子及第 45、46 步结果。[第 49 步](../07_validation/docs/49_robustness.md)复用 base 和 r 环境及第 46–48 步结果。[第 50 步](../07_validation/docs/50_evidence_integration.md)使用 base 和 r 环境，整合同一批第 42、45–49 步的 17 份表格。[第 51 步](../07_validation/docs/51_validation_report.md)使用 r 环境绘图，用 base 环境生成中文报告和只读复检，需第 47–50 步的 11 份表格。只验证环境和读写时可直接用[小型测试](../05_tests/README.md)。

[第 52 步](../05_tests/validation/README.md)在独立教学目录生成小型输入，复用现有环境、Loom 导出与第 45–51 步脚本。复制新版本时仅带走生成脚本、复检脚本、练习说明和答案。

## 遇到问题

| 现象 | 建议 |
| --- | --- |
| 锁文件缺失或不匹配 | 从同一版本取回清单和锁文件。复现时不要直接重做锁文件 |
| 安装记录出现 `-` 或 `+` | 减号表示本地缺记录，加号表示本地多记录。检查是否切错目录、安装中断或曾手动改包 |
| 缺少某个环境 | 若只使用部分环境，单独检查所需环境即可。要补装可回到对应的安装说明 |
| 工具缺失或测试失败且安装目录已存在 | 保留现场，检查终端中的首条错误。已存在的安装目录不会被安装脚本覆盖，可在新目录按原锁文件重建 |
| 同名测试输出已存在 | 保留旧结果，换运行名。仅重读 Loom 时应使用已有 R 测试的运行名 |

本步到此结束。测试只用模拟数据，不涉及正式水稻数据、集群并行性能或分析结论。
