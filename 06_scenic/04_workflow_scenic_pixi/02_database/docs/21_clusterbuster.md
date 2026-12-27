# 21 · 水稻 motif 矩阵转换为 Cluster-Buster 格式

[模块首页](../README.md) · [处理脚本](../scripts/21_convert_clusterbuster.py) · [独立复检](../scripts/check_clusterbuster.py) · [第 20 步结果](20_motif_selection.md#读取结果)

本步将第 20 步入选的 **1,331 个标准矩阵**分别写成 `.cb`，同时生成一份编号清单。已有 `02_database/clusterbuster/` 时直接做[独立复检](#独立复检)。需要验证软件兼容性时，再做[模拟序列测试](#模拟序列测试)。

## 准备输入

在 Linux x86_64 服务器上进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。每次单独运行一条命令。转换和默认复检使用 [database 环境](../../00_environment/04_database.md#安装环境)的 Python 标准库，发布结果使用系统 GNU `mv`。运行时不联网。

首次从仓库复现时，按[第 20 步说明](20_motif_selection.md#准备输入)准备第 08、11、15 步所需原件，依次完成第 16、17、19、20 步及各自的复检。已有结果请先确认第 20 步复检通过。本步只读以下两份数据。

| 文件 | 用途 |
| --- | --- |
| `02_database/motif_selection/selected.meme` | 读取 1,331 个矩阵，按原方向和位点顺序转换 |
| `02_database/motif_selection/selected_pairs.tsv` | 由 9,873 个配对核对所需矩阵编号，共涉及 771 个 MSU7 基因 |

第 19 步的 `motifs/motifs.meme` 还有 90 个未入选矩阵，不能代替上述输入。无需第 18 步启动子、DAP-seq 峰表或表达矩阵。这里沿用第 20 步的全部入选配对，不重新分级。

## 首次转换

只在 `02_database/clusterbuster/` 尚不存在时运行。无需手动创建输出目录。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/21_convert_clusterbuster.py
```

脚本核对矩阵编号、宽度、碱基顺序和概率后，在 `02_database/` 下的临时目录内写齐文件，再用 GNU `mv -nT` 整体移入。已有同名文件、目录（包括空目录）或符号链接时停止。并发运行也不会覆盖先完成的结果。

看到 `PASS  21` 后检查 `clusterbuster/motifs.txt` 和 `clusterbuster/motifs/`，再单独复检。需要重做时，保留已有结果，在[新副本](../../00_environment/07_management.md#在新目录维护)中准备输入并运行。

## 独立复检

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_clusterbuster.py
```

正常输出如下。

```text
核对 16,618 个位点，66,472 个还原概率全部一致。
PASS  21  1,331 个 .cb 与清单及第 20 步入选矩阵一致。
```

复检不会调用转换脚本。它从配对表重新取唯一编号，核对清单、文件名和每个文件的标题，再独立解析 MEME。对每个位置检查 A、C、G、T 四列，将 `.cb` 数值作为精确分数除以 1,000，逐项与第 20 步概率比较。行和相同但调换碱基、反向互补或改动末位也会被发现。

本步只核对当前输入与结果之间的关系。要验证基因归属、证据级别或原始矩阵，请回到[第 20 步](20_motif_selection.md#独立复检)和[第 19 步](19_motifs.md#独立复检)分别复检。数量和小数位数按本版输入固定，换库前需在新副本中重新核对。

## 模拟序列测试

此项可选。先按[第 04 步](../../00_environment/04_database.md#安装建库工具)安装 `tools/database/cbust`。测试使用仓库自带的 [genes.fa](../../05_tests/database/genes.fa)，共 4 条模拟序列，每条 96 bp。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_clusterbuster.py --test-cbust
```

这条命令先做完整复检，再让 `cbust` 逐个读取 `.cb`。参数与锁定的[建库接口](https://github.com/aertslab/create_cisTarget_databases/blob/304d5dc1b15e5c923908a50a1ec291c3faaccf9c/clusterbuster.py#L239-L260)一致，使用 `-f 4 -c 0.0 -r 10000 -b 0 -t 1`，额外用 `-v` 确认每个矩阵实际扫描了四条序列。不会写入评分文件。

本版实测 `cbust 5911cd6` 读取 1,331 个文件，其中 177 个在模拟序列上报告得分。该版本在[没有匹配结果时](https://github.com/weng-lab/cluster-buster/blob/5911cd6/cbust.cpp#L878-L896)可以正常退出且标准输出为空。其余 1,154 个矩阵同样完成了读取和扫描，全部保留。这个测试只验证格式和程序兼容性，不能判断水稻中的结合活性。

## 转换规则

1. 保留第 20 步 `motif_id`。一个编号对应一个 `.cb`，多个 TF 共享时也只写一次。编号按第 20 步 MEME 的顺序写入 `motifs.txt`，每行一个，不加表头、路径或 `.cb` 后缀。
2. 第一行写 `>motif_id`，之后每行一个位点，按 5′ 到 3′ 顺序、A/C/G/T 四列排列，用制表符隔开。没有列标题、位置编号、附加权重或间隔参数。保留零值，不再归一化、反向互补或合并矩阵。
3. 各列用 `Decimal` 将原概率乘以 1,000。第 20 步的概率有 14 位小数，乘后固定保留 11 位小数即可精确还原。每行合计 1,000。这个刻度沿用[原水稻流程](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/main/06_scenic/00_earlier_scenic_sep/workflow_singlecell_v1_nov23_mac/modules/04_combined/02_compare_CISBP_PlantTFDB_motifs.py)，不代表有 1,000 个实验样本。
4. 本步不加伪计数。[Cluster-Buster 的说明](https://github.com/weng-lab/cluster-buster#help)给出的默认伪计数为每个碱基 0.375。当前建库接口没有另外指定 `-p`。对原概率 `p`，按此刻度在程序中平滑后的比例为 `(1000 × p + 0.375) / 1001.5`。如果直接传入总和为 1 的概率且沿用同一默认值，平滑会强得多。不要再把 `.cb` 改回总和为 1 或手工加伪计数。

本批有 9,497 个原始零值。另有 2,308 个正概率小于 0.0005，乘以 1,000 后若四舍五入到整数就会变为零。本版仍保留这些正值。精确还原指文件中的十进制数值，软件内部评分仍使用浮点运算。

## 读取结果

```text
02_database/clusterbuster/
├── motifs.txt
└── motifs/
    ├── CISBP_M00023_3_10.cb
    ├── CISBP_M00024_3_10.cb
    ├── ...
    ├── JASPAR_MA1031_2.cb
    ├── ...
    └── PlantTFDB_MP00675.cb
```

| 内容 | 路径及用途 |
| --- | --- |
| 矩阵目录 | `02_database/clusterbuster/motifs/`，对应建库工具的 `-M` |
| 编号清单 | `02_database/clusterbuster/motifs.txt`，对应 `-m` |
| TF 和证据 | 继续用第 20 步的 `02_database/motif_selection/selected_pairs.tsv`，按 `motif_id` 查询 |

本版共 1,332 个文件，内容合计 1,069,751 字节。矩阵长度为 5–30 个位点。文件名前缀来自第 19 步的代表矩阵，不能单凭前缀判定某个 TF 的证据等级。`02_database/motifs/` 是第 19 步的目录，注意与 `02_database/clusterbuster/motifs/` 区分。

## 使用示例

核对清单行数，应为 1,331。

```bash
awk 'END {print NR}' 02_database/clusterbuster/motifs.txt
```

查看第一个矩阵的标题和前两个位点。

```bash
head -n 3 02_database/clusterbuster/motifs/CISBP_M00023_3_10.cb
```

```text
>CISBP_M00023_3_10
27.93526440573	84.83661478198	24.43047108546	862.79764972683
19.37944541800	45.45923100711	861.35449953613	73.80682403876
```

核对同一个矩阵有几个位点，应为 10。

```bash
awk 'END {print NR-1}' 02_database/clusterbuster/motifs/CISBP_M00023_3_10.cb
```

按编号查一个由多个基因共享的矩阵。第 20 步表中有三个配对，分别为 B、C、C 级。

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M01402_3_10"' 02_database/motif_selection/selected_pairs.tsv
```

本步到此结束。尚未对正式启动子评分，也没有生成 cisTarget 分数库或排名库。
