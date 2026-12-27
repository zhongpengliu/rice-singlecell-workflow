# 22 · 水稻 pySCENIC motif–TF 注释表

[模块首页](../README.md) · [处理脚本](../scripts/22_build_motif_annotations.py) · [独立复检脚本](../scripts/check_motif_annotations.py) · [第 20 步分级依据](20_motif_selection.md#分级与筛选)

本步把第 20 步选定的 motif 与 TF 配对写成 pySCENIC 0.12.1 可读的两张表。**已有 `02_database/motif_annotations/` 时直接[复检](#独立复检)**。两张表按用途选一张，不能拼接。

| 文件 | 配对数 | 不同 motif | 不同 MSU7 基因 | 适用范围 |
| --- | ---: | ---: | ---: | --- |
| `motif_annotations.tbl` | 9,873 | 1,331 | 771 | 主表，遵循第 20 步实验优先、缺少时补充推断或转移的规则 |
| `motif_annotations_experimental.tbl` | 55 | 55 | 28 | 主表中有实验来源的 A、B 级配对，用于限定证据范围或做对照 |

主表中 **9,818 对（99.44%）仅有间接证据**。这两张表的数值列均为兼容值，pySCENIC 不会依据文字等级自动降低 C 级配对的权重。只考虑实验来源时，请直接选第二张表。

## 准备输入

在 Linux x86_64 服务器上进入含 `pixi.toml` 和 `pixi.lock` 的仓库根目录。每次单独执行一条命令。构建和默认复检使用 [database 环境](../../00_environment/04_database.md#安装环境)的 Python 标准库，构建完成时使用系统 GNU `mv`。本步无需联网。

从源码复现时，先按[第 20 步准备输入](20_motif_selection.md#准备输入)导入第 08、11、15 步所需原件，依次完成第 16、17、19、20、21 步并各自复检。已有结果时，确认[第 20 步](20_motif_selection.md#独立复检)和[第 21 步](21_clusterbuster.md#独立复检)复检通过。本步不需要启动子序列、表达矩阵或原始测序读段。

| 相对 `02_database/` 的文件 | 构建 | 独立复检 |
| --- | --- | --- |
| `motif_selection/selected_pairs.tsv` | 按入选配对生成注释 | 核对配对范围和等级 |
| `motif_selection/pair_decisions.tsv` | 只读 `keep` 配对的来源、证据和保留原因 | 不读取 |
| `clusterbuster/motifs.txt` | 核对第 21 步矩阵编号 | 核对主表全部矩阵编号 |
| `motifs/tf_motif_evidence.tsv` | 不读取 | 从第 19 步逐条证据重建配对的来源与证据类型 |
| `motif_selection/experimental_sources.tsv` | 不读取 | 由实验材料识别 A、B 配对，核对实验来源表 |

## 首次构建

仅在结果目录不存在时运行。脚本先核对输入，再将两表写入临时目录，写齐后一起移到 `02_database/motif_annotations/`。同名文件、目录或符号链接已存在时停止，不覆盖。无需手动创建结果目录。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/22_build_motif_annotations.py
```

```text
PASS  22  主表 9,873 对，实验来源表 55 对。
```

## 独立复检

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motif_annotations.py
```

```text
PASS  22  主表 9,873 对，1,331 个矩阵，771 个基因。实验来源表 55 对，28 个基因。
```

复检不调用构建脚本。它按 `(motif_id, gene_id)` 独立还原两表，逐行核对表头、列顺序、编号、兼容值和描述。结果目录应只有这两个普通文件。复检只读，失败时先核对上游版本、目录和报错行。要重做请用[独立新目录](../../00_environment/07_management.md#在新目录维护)，保留原结果。本版数量检查与随仓库发布的参考数据版本配套。

## 用 pySCENIC 读回

已安装 [pyscenic 环境](../../00_environment/05_pyscenic.md#安装)时，可单独运行下面这条命令。它包含前面的复检，再用 `load_motif_annotations` 默认参数读取两份表，逐项核对 `(TF, MotifID)` 索引、两列数值与描述。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 02_database/scripts/check_motif_annotations.py --test-pyscenic
```

```text
pySCENIC 0.12.1 默认筛选后 motif_annotations.tbl 保留 9,873 对。
pySCENIC 0.12.1 默认筛选后 motif_annotations_experimental.tbl 保留 55 对。
PASS  22  主表 9,873 对，1,331 个矩阵，771 个基因。实验来源表 55 对，28 个基因。
```

本版另用第 05 步模拟数据的副本测试了四次 `pyscenic ctx`。只替换模拟 TF 和 motif 的编号，分别测试 A 与推断配对、B 与转移配对。两组使用主表时都能匹配两对，改用实验来源表时各只保留实验配对。此测试验证软件行为，不能据此判断水稻中的真实调控关系。上述读回命令本身不运行 `ctx`。

## 读取结果

两表位于 `02_database/motif_annotations/`，使用制表符分隔。第一行的 `#motif_id` 是列名，读表时保留 `#`。每个配对仅一行，按 motif 编号、基因编号依次排序。

| 列名 | 本版含义 |
| --- | --- |
| `#motif_id` | 第 21 步 `motifs.txt` 中的标准编号，不加 `.cb` |
| `gene_name` | TF 的 MSU7 基因编号，例如 `LOC_Os05g41070`。后续表达矩阵和网络的 TF 编号须与之匹配，避免混入转录本后缀、RAP 编号或别名 |
| `motif_similarity_qvalue` | 固定 `0.0`，仅为兼容值，未估计 motif 相似性 q 值 |
| `orthologous_identity` | 固定 `1.0`，仅为兼容值，未测量同源蛋白一致性 |
| `description` | 按顺序记录 `grade`、`basis`、`sources`、`evidence` 和 `metrics=compatibility_only`，多来源或多证据用竖线分隔 |

沿用[第 05 步模拟表](../../05_tests/pyscenic/motifs.tbl)的两个兼容值。pySCENIC 0.12.1 [读表](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/utils.py#L33-L70)时默认要求相似性 q 值 ≤ 0.001、一致性 ≥ 0，缺失值会被过滤。这组兼容值通过筛选，也不会因这两列降低[调控子评分](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/transform.py#L382-L419)。因此不能用两列数值解释显著性、证明 100% 同源或区分证据强弱。将来使用 [`--annotations_fname`](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/pyscenic.py#L355-L374) 时按证据范围选表。这里仅生成 pySCENIC 需要的五列，未生成排名库。

### 如何解释证据

- **A 级 3 对**可追溯到 [GSE207402](../../01_reference/docs/13_GSE207402.md) 的日本晴基因组 DNA。该限定针对 DNA 材料。
- **B 级 52 对**包括 51 对蛋白结合微阵列（PBM）和 1 对水稻蛋白配拟南芥 DNA 的实验。实验来源表的 55 对中，只有上述 3 对可据此标为日本晴 DNA。
- **C 级 9,818 对**包括 9,565 对仅推断、134 对仅转移、119 对二者兼有。仅给未入选实验配对且在第 17 步 PlantTFDB 名单内的基因补充。第 20 步排除的 696 对和待核实的 335 条来源记录未写入。

共有 19 个 motif 同时对应实验配对和间接配对，不能按 motif 整体保留或删除。另有 2 个实验配对同时带推断标签，仍以实验来源为准，每对只计一次。按矩阵与基因共同查[第 20 步来源明细](20_motif_selection.md#如何追溯实验)，可继续追溯样本和实验材料。

## 使用示例

先核对数据行数，去掉表头后依次应为 `9873`、`55`。

```bash
awk 'END {print NR-1}' 02_database/motif_annotations/motif_annotations.tbl
```

```bash
awk 'END {print NR-1}' 02_database/motif_annotations/motif_annotations_experimental.tbl
```

按配对观察同一个矩阵。主表有 `LOC_Os03g49880`（B）、`LOC_Os08g33530`（C）、`LOC_Os09g24480`（C），实验来源表只剩第一对。

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M01402_3_10"' 02_database/motif_annotations/motif_annotations.tbl
```

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M01402_3_10"' 02_database/motif_annotations/motif_annotations_experimental.tbl
```

统计主表中仅有间接证据的配对，应得 `9818`。

```bash
awk -F '\t' 'NR > 1 && $5 ~ /^grade=C / {n++} END {print n+0}' 02_database/motif_annotations/motif_annotations.tbl
```
