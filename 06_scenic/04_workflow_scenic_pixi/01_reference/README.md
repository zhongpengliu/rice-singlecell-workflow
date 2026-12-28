# 01_reference · 水稻参考数据

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [准备 base 环境](../00_environment/03_base.md) · [数据来源与实验重叠](docs/08_rice_experiments.md)

**从头构建本版排名库需要 11 组原件。** 先准备第 08 和 11 步的全部十组，再取第 15 步的官方模型组，合计约 204 MB。若准备其他数据，按下表单独选择。每条命令结束后都会停止。

## 正式建库所需的原件

| 用途 | 需要的组 | 对应检查 |
| --- | --- | --- |
| 日本晴组装、GFF3、TF 和 motif 资料 | [08](docs/08_reference.md) 的 `msu7`、`rap_msu`、`cisbp`、`planttfdb`、`jaspar` | [检查五组原件](docs/08_reference.md#只读复检) |
| 基因、转录本与蛋白编号 | [11](docs/11_gene_protein_ids.md) 的 `rap_ensembl`、`msu7_proteins`、`oryzabase`、`uniprot`、`jaspar_ids` | [核对编号关系](docs/11_gene_protein_ids.md#只读复检) |
| 官方代表转录本、代表蛋白、TE 相关蛋白 | [15 模型组](docs/15_msu7_models_repeats.md#模型组) 的 `msu7_models` | 只准备了模型组时，执行下方带组名的复检 |

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_msu7.py msu7_models
```

[第 16 步](../02_database/docs/16_msu7_annotation.md#准备输入)先读取三组，随后[第 17 步](../02_database/docs/17_tf_ids.md#准备输入)补用其余八组。保留 `01_reference/tables/` 下随仓库提供的清单。**第 09、10、12、13、14 步的 DAP-seq 附件和第 15 步的重复序列组可以单独准备。** 本版排名库没有把这些附件中的峰直接并入基因排名。

如果官方站点维护或动态更新，请优先保留本批次已通过复检的原件。将 `--from-dir` 指向某一组原件所在的目录，逐组导入。例如准备了 `$HOME/rice_reference_11/rap_msu/RAP-MSU.txt.gz` 时，执行下面这一条。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/08_download.py rap_msu --from-dir "$HOME/rice_reference_11/rap_msu"
```

若出现 `curl (6)`，先确认计算节点能解析和访问来源域名。遇到 `curl (56)` 等传输中断，先看目标组是否存在。不存在时可重跑单组命令，已存在时先复检。网站返回维护公告时不能将网页改名当作压缩文件。若暂时拿不到同版原件，可先练习[小型模拟流程](../05_tests/README.md)。

如果调度系统在下载中途终止作业，`raw/` 下可能留下以点开头的准备目录，例如 `.msu7-...`。该目录不是正式结果。先确认原作业已停止，并检查 `raw/msu7/`。正式目录不存在时，重新下载完整组，或用另一台机器取得的同版原件执行 `--from-dir`。不要把未下载完的文件改名后导入。

早期发布验收在 Linux 新目录按锁文件重新安装软件，并对照建库原件复检 11 组、48 份文件。10 组重新从来源站点取得，其中 MSU7 基因组和注释在另一台机器下载后导入。第 11 组 RAP–MSU 使用留存的同版文件，当时访问下载地址时跳转到了 [NARO 年末维护公告](https://www.naro.go.jp/other/laboratory/naro/161105.html)。不同日期取得的 CIS-BP 压缩包可能在外层有差异，当时对照的内部文件名与内容一致。第 53 步单独用留存的同版原件测试了离线导入和独立复检。站点状态可能变化。

## 选择步骤

下载量按本版原件的字节数估算，未计解压空间及软件环境。步骤编号保留原顺序，下面按用途排列。

### 建库基础与编号核对

| 步骤 | 数据和用途 | 下载量 | 已有原件 |
| --- | --- | ---: | --- |
| [08 基础参考](docs/08_reference.md) | 日本晴 MSU7 FASTA 与 GFF3、RAP–MSU、CIS-BP 3.10、PlantTFDB v5、JASPAR 2026 CORE | 126.09 MB | [离线导入](docs/08_reference.md#离线导入) · [只读复检](docs/08_reference.md#只读复检) |
| [11 基因与蛋白编号](docs/11_gene_protein_ids.md) | Ensembl 分发的 RAP 注释、MSU7 蛋白与功能、Oryzabase、UniProt 及 JASPAR 历史编号 | 45.36 MB | [离线导入](docs/11_gene_protein_ids.md#离线导入) · [只读复检](docs/11_gene_protein_ids.md#只读复检) |
| [15 MSU7 模型与重复序列](docs/15_msu7_models_repeats.md) | [代表 cDNA、代表蛋白和 TE 相关蛋白](docs/15_msu7_models_repeats.md#模型组)，[重复区间和掩蔽组装](docs/15_msu7_models_repeats.md#重复序列组) | 32.56 MB + 89.59 MB | [离线导入](docs/15_msu7_models_repeats.md#离线导入) · [只读复检](docs/15_msu7_models_repeats.md#只读复检) |

08 和 11 各有五组，15 有两组。每组可独立获取。已有 MSU7 GFF3 时，11 会额外核对蛋白模型和 mRNA 编号。15 会按现有原件核对 08 的注释与基因组、11 的全部模型蛋白。**RAP–MSU 网站维护时**，如有同版 `RAP-MSU.txt.gz`，请按[本地导入示例](docs/08_reference.md#离线导入)指定文件所在的目录。缺少这份原件时可先准备其他组并逐组复检。

### 可选 DAP-seq 证据

| 步骤 | 数据和用途 | 下载量 | 已有原件 |
| --- | --- | ---: | --- |
| [09 GSE299004](docs/09_GSE299004.md) | 23 个 TF 的 56 份 [narrowPeak](docs/09_GSE299004.md#下载结合峰) 和 56 份 [bigWig](docs/09_GSE299004.md#下载信号轨道)，两类单独取 | 60.26 MB + 5.30 GB | [离线导入](docs/09_GSE299004.md#离线导入) · [只读复检](docs/09_GSE299004.md#只读复检) |
| [10 GSE299004 对照](docs/10_GSE299004_controls.md) | 5 块板的 20 份对照 bigWig，按[对应表](tables/10_GSE299004_sample_controls.tsv)查同板背景 | 453.38 MB | [离线导入](docs/10_GSE299004_controls.md#离线导入) · [只读复检](docs/10_GSE299004_controls.md#只读复检) |
| [12 GSE266156](docs/12_GSE266156.md) | OsWRKY11 的两份峰表、GEO 来源记录和 ENA 编号。两个实验共用 GFP-Halo 对照 | 0.76 MB | [离线导入](docs/12_GSE266156.md#离线导入) · [只读复检](docs/12_GSE266156.md#只读复检) |
| [13 GSE207402](docs/13_GSE207402.md) | OsBZIP42、69、77 各一份峰表，另存一份 HALO-GST 阴性对照峰表 | 0.52 MB | [离线导入](docs/13_GSE207402.md#离线导入) · [只读复检](docs/13_GSE207402.md#只读复检) |
| [14 日本晴冷响应](docs/14_rice_cold_regulome.md) | 作者发布的 23 个 TF 合并表，按论文表 1 单独保存 20 个新测 TF 的 312,662 条峰记录 | 7.01 MB | [离线导入](docs/14_rice_cold_regulome.md#离线导入) · [只读复检](docs/14_rice_cold_regulome.md#只读复检) |

09、10 可单独使用，续传方法见 [09](docs/09_GSE299004.md#断点续传与已有结果) 和 [10](docs/10_GSE299004_controls.md#断点续传)。09 使用 08 的[样本索引](tables/08_GSE299004_rice.tsv)，10 还读取 09 的[样本清单](tables/09_GSE299004_samples.tsv)。11、13 核对 [JASPAR 清单](tables/08_jaspar_core.tsv)。14 依据[冷响应 TF 清单](tables/14_rice_cold_regulome.tsv)区分新测和复用数据。这些小表已随仓库分发，不要求先完成其他步骤的下载。

## 运行方法

1. 在 Linux x86_64 服务器按[项目首页](../README.md#从这里开始)完成 01–03。在有 `pixi.toml` 和 `pixi.lock` 的根目录运行 `bash 00_environment/07_status.sh base`，确认输出有 `OK    base`。
2. 选择上表中的一步。新用户可从 [08 下载 MSU7](docs/08_reference.md#下载-msu7)开始。下载与 `--from-dir` 离线导入二选一。每次只执行一条命令，查看末行 `PASS` 和输出目录。
3. 已有正式目录时下载会停止。直接点击上表的“只读复检”。只准备了一组时按组复检。复检不联网、不补下载、不修改原件。需要另一版时按[独立版本说明](../00_environment/07_management.md#在新目录维护)操作。

例如，已有 MSU7 原件时，单独检查这一组。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_reference.py msu7
```

## 目录结构

```text
01_reference/
├── README.md                选择步骤和复检入口
├── docs/                    八步操作说明及一份实验来源说明
├── scripts/                 八个下载入口、八个复检入口、两个共用文件
├── tables/                  十份样本、来源和编号清单
└── raw/                     首次下载或导入时生成，Git 忽略
    ├── msu7/                08  基因组及全部基因模型
    ├── msu7_models/         15  代表 cDNA、代表蛋白和 TE 相关模型蛋白
    ├── msu7_repeats/        15  重复序列 GFF3 及掩蔽基因组
    ├── rap_msu/             08  历史编号对照
    ├── cisbp/               08  物种 ZIP 和解出的矩阵及 TF 表
    ├── planttfdb/           08  TF 名单与矩阵
    ├── jaspar/              08  22 个版本固定的矩阵
    ├── rap_ensembl/         11  RAP 来源注释与交叉引用
    ├── msu7_proteins/       11  蛋白及功能
    ├── oryzabase/           11  水稻基因别名与历史编号
    ├── uniprot/             11  日本晴参考蛋白组编号
    ├── jaspar_ids/          11  当前和历史引用
    ├── GSE299004/
    │   ├── narrowPeak/      09  实验峰表
    │   ├── bigWig/          09  实验信号
    │   └── controls/        10  对照信号
    ├── GSE266156/           12  峰表和来源说明
    ├── GSE207402/
    │   ├── experiments/     13  实验峰表
    │   └── controls/        13  阴性对照峰表
    └── rice_cold_regulome/
        ├── original/        14  作者原表，含 23 个 TF
        └── this_study/      14  20 个新测日本晴 TF 的独立峰表
```

旧版用户可直接复用原有 `raw/`。命令里的脚本路径已移至 `01_reference/scripts/`，请使用本版说明中的 Python 参数。[reference_common.py](scripts/reference_common.py) 集中定义路径、MSU7 序列长度和报错方式。[geo_download.py](scripts/geo_download.py) 供 09、10 共同使用。两者都无需单独执行。

## 如何解读这些原件

- 以日本晴 MSU7 为坐标主线。保留转录本后缀，按 GFF3 的 `ID` 和 `Parent` 识别基因和模型。ChrUn、ChrSy 中的名称含多个点。RAP、MSU、蛋白和别名之间可能缺失或一对多。
- 请分开看物种、品种、TF 和 DNA 来源。三库包含直接实验、转移或推断关系。[实验来源表](tables/08_rice_evidence.tsv)供追溯。13 的三个实验与 08 对应的三个 JASPAR 矩阵来自同一研究。
- 峰表记录结合位置，bigWig 记录连续信号，motif 表示序列偏好。09、13 的 narrowPeak 起点从 0 开始，12 的峰表起点从 1 开始。[12 的 q 值差异](docs/12_GSE266156.md#如何读峰表)需要另行核实。各研究的对照不可混用。
- 14 的原件为七列文本，已由作者筛选。只用新测数据时选择 `rice_cold_regulome/this_study/`，切勿与 `original/` 递归合并。分表保留原始记录，不转换坐标。
- 15 的两类蛋白没有相同模型编号，其中 4 个基因座各有不同的代表转录本和 TE 相关转录本。不要按基因名直接删去全部转录本。`msu7_repeats/` 的掩蔽组装单独保存，不替换 08 的基因组。

本模块只准备和复检参考资料，第 14 步另外按 TF 分表，不获取 FASTQ、不重新调用峰、不提取启动子或生成排名库。
