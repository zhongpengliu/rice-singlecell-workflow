# 08 · 下载和检查水稻 cisTarget 参考原件

[模块总览](../README.md) · [下载脚本](../scripts/08_download.py) · [复检脚本](../scripts/check_reference.py) · [矩阵清单](../tables/08_jaspar_core.tsv) · [实验来源](08_rice_experiments.md)

本步准备日本晴 **MSU7 全基因组和注释、RAP–MSU 对照表、CIS-BP 3.10 水稻包、PlantTFDB v5 的 Osj 文件和 JASPAR 2026 水稻 CORE**。每条下载命令只处理一组，完成后停止。已有前四组时，可直接[补 JASPAR](#下载-jaspar)，再做[完整复检](#只读复检)。本步不需要表达矩阵，也不生成 TSS 序列或 cisTarget 数据库。

## 使用前

从[仓库首页](../../README.md)完成 01–03，在含 `pixi.toml` 和 `pixi.lock` 的仓库根目录执行。脚本使用 `base` 的 Python、curl 和 Linux 的 GNU mv。若找不到 `pixi`，按[第一步](../../00_environment/README.md#验证与日常使用)设置当前终端的 PATH。

```bash
bash 00_environment/07_status.sh base
```

看到 `OK    base` 后再选一组下载。本版 29 个原始下载文件合计约 120 MiB，解出 CIS-BP 后需额外空间。正式输出位于 `01_reference/raw/`，与用户的主目录、项目名称无关。

- [下载脚本](../scripts/08_download.py)先在 `raw/` 内的临时目录写入并检查。成功后才生成该组正式目录。`--locked --no-install` 避免 Pixi 修改锁文件或自动安装。
- 已经存在同名目录时，脚本会停止。请用[只读复检](#只读复检)查看已有数据。要保留两版输入，可先[创建独立源码副本](../../00_environment/07_management.md#在新目录维护)，在新目录单独安装 base。
- 若某一网站无法访问，其他来源可照常下载。已有官方原件可用[本地导入](#离线导入)，同一组下载和导入二选一。

**已有原件或 RAP–MSU 网站维护时**，直接看[离线导入](#离线导入)。网页即使返回 HTTP 200 也可能是维护公告，脚本会拒绝将 HTML 当成原件。其他组仍可单独下载和复检。

## 下载 MSU7

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/08_download.py msu7
```

使用 [UGA Rice Genome Annotation Project Release 7](https://rice.uga.edu/download_osa1r7.shtml) 发布的 Nipponbare IRGSP-1.0 完整组装及全部基因模型。

| 原件 | 用途 |
| --- | --- |
| [osa1_r7.asm.fa.gz](https://rice.uga.edu/osa1r7_download/osa1_r7.asm.fa.gz) | 未做重复序列掩蔽的完整 FASTA。含 Chr1–Chr12、ChrUn 和 ChrSy |
| [osa1_r7.all_models.gff3.gz](https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz) | 与 FASTA 匹配的 MSU7 GFF3，包含转座元件相关模型 |

预期 `PASS  msu7`。本版共 14 条序列、374,471,240 bp。813,788 条注释均应在对应序列范围内。55,986 个 gene 中有 55,801 个 `LOC_Os` 编号。仅含前 12 条染色体的 FASTA 不能直接替换。

旧流程的 `osa1_r7.all_models.gtf` 由 AGAT 1.7.0 从该 GFF3 转换生成，另有 Cell Ranger 参考目录下的 `genes.gtf.gz`。本步保留官方压缩原件，不把两种格式混用。基因总数一致不能证明转换前后的每个坐标完全一致。

## 下载 RAP 与 MSU 对照表

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/08_download.py rap_msu
```

从 [RAP-DB 下载页](https://rapdb.dna.naro.go.jp/download/build5.html)的[历史对照表](https://rapdb.dna.naro.go.jp/download/archive/build5/RAP-MSU.txt.gz)取得 `RAP-MSU.txt.gz`。本版固定使用这个历史文件，避免混用其他发布版。两列以制表符分隔，无表头。左列为 RAP 基因编号，右列为零个或多个 MSU 转录本编号。

预期 `PASS  rap_msu`。44,755 行中有 10,052 行右列为空，492 行对应多个不同的 MSU 基因。**保留空值和一对多关系**，本步不挑选对应基因。

若下载跳到[维护公告](https://www.naro.go.jp/other/laboratory/naro/161105.html)，已有同版文件时请按[离线导入](#离线导入)操作。没有原件时可先准备其他组，待网站恢复后再运行本组。

## 下载 CIS-BP

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/08_download.py cisbp
```

脚本向 [CIS-BP 批量下载页](https://cisbp.ccbr.utoronto.ca/bulk.php)提交 `Oryza_sativa`、`TF_Information` 和 `PWMs`，每次取得新的物种 ZIP 地址。保留完整 ZIP，仅解出 `TF_Information_all_motifs_plus.txt` 和 `pwms_all_motifs/` 下的原始矩阵。若官网切换版本，需要核对来源，不能只改文件名冒充 3.10。

预期 `PASS  cisbp`。plus 表有 14,695 行数据，其中 13,945 行带 motif。1,533 个 PWM 文件中 **236 个只有表头**。空文件信息在这里保留，1,533 不能直接当作可建库矩阵数。原包 `M02602_3.10.txt` 两处概率约为 1.000000476，检查时允许单值超过 1 最多 0.000001。矩阵行和允许 0.005 的舍入偏差，原数值不作修改。

读取 plus 表时注意，第 6 列和第 14 列均叫 `DBID`，前者对应 TF，后者对应 motif 来源。例如 OsbZIP42 这两列分别为 `OS05G0489700` 和 `MA2422.1`。后续关联请按列位置区分。

## 下载 PlantTFDB

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/08_download.py planttfdb
```

在 [PlantTFDB v5.0 下载页](https://planttfdb.gao-lab.org/download.php)选 `Oryza sativa subsp. japonica`，文件前缀为 `Osj`。

| 文件 | 内容 |
| --- | --- |
| [Osj_TF_list.txt.gz](https://planttfdb.gao-lab.org/download/TF_list/Osj_TF_list.txt.gz) | 2,408 个 TF 转录本，对应 1,862 个不同基因 |
| [Osj_TF_binding_motifs.meme.gz](https://planttfdb.gao-lab.org/download/motif/Osj_TF_binding_motifs.meme.gz) | MEME 格式的结合偏好矩阵 |
| [Osj_TF_binding_motifs_information.txt](https://planttfdb.gao-lab.org/download/motif/Osj_TF_binding_motifs_information.txt) | TF 与矩阵的对应关系及证据来源 |

预期 `PASS  planttfdb`。MEME 与信息表的 269 条 TF–motif 关系逐条匹配，涉及 259 个不同的 `Matrix_id`。多个 TF 可以指向同一矩阵。保留来源字段，不能把转移证据都当成水稻直接实验。

## 下载 JASPAR

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/08_download.py jaspar
```

按 [JASPAR 2026 CORE 清单](../tables/08_jaspar_core.tsv)逐个下载 22 个带版本号的 JSON。每个文件保留原始位置频数矩阵（PFM）、TF 名称、物种分类、实验类型、来源和蛋白编号。原件不做概率转换。

- 清单依据 [JASPAR 官方 API](https://jaspar.elixir.no/api/v1/docs/) 的 [CORE 水稻查询](https://jaspar.elixir.no/api/v1/matrix/?collection=CORE&tax_id=39947%2C4530&version=latest&page_size=1000)。在线查询会随发布版变化，下载脚本始终读取本版清单的完整 ID，例如 [MA0961.2](https://jaspar.elixir.no/api/v1/matrix/MA0961.2/)。
- 本项目采用粳稻组 `39947` 的 6 个和水稻种级 `4530` 的 16 个条目。种级记录不保证来自日本晴。另列的籼稻组 [MA1050.1](https://jaspar.elixir.no/matrix/MA1050.1/) 和 UNVALIDATED 集合不在本组下载范围。
- 预期 `PASS  jaspar`。共 18 个 PBM、4 个 DAP-seq 矩阵。脚本逐一核对清单、来源、宽度和四种碱基的非负数值。5 个与 CIS-BP 矩阵数值一致，保留全部原件。详见[水稻直接实验来源和重复情况](08_rice_experiments.md)。

## 离线导入

### RAP–MSU 网站维护时

在含 `pixi.toml` 的项目根目录操作，先装好 [base](../../00_environment/03_base.md)。[历史文件链接](https://rapdb.dna.naro.go.jp/download/archive/build5/RAP-MSU.txt.gz)有时会跳转到 [NARO 维护公告](https://www.naro.go.jp/other/laboratory/naro/161105.html)。即使网页显示下载成功，也不能把 HTML 改名为压缩包。

1. 检查目标目录 `01_reference/raw/rap_msu/`。已存在时直接执行下面的**复检**，不要重复导入或覆盖。
2. 目标目录不存在时，准备从原站取得并核验过的同版 `RAP-MSU.txt.gz`，保留原文件名和 gzip 格式。示例位置是 `$HOME/downloads/RAP-MSU.txt.gz`。也可把 `--from-dir` 后的**目录**换成旧项目的 `01_reference/raw/rap_msu/`。
3. 缺少原件时先做其他组或[第 52 步教学示例](../../05_tests/validation/README.md)。等原站恢复后再[在线获取](#下载-rap-与-msu-对照表)。第 17 步需要这份表，不能用另一版映射替代。发布附件不含该文件。

**导入**　只在目标目录尚不存在时执行。脚本复制并检查原件，成功后查看 `01_reference/raw/rap_msu/RAP-MSU.txt.gz`。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/08_download.py rap_msu --from-dir "$HOME/downloads"
```

**复检**　新导入和已有的原件都可以单独检查，其他组未下载时也可执行。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_reference.py rap_msu
```

核对 `PASS  rap_msu`。本版有 44,755 行，其中 10,052 行没有 MSU 对应项，492 行对应多个 MSU 基因。若检查失败，请先核对文件来源、版本和压缩格式。

### 其他四组

同样安装好 base 后，将所选组的原件放在单独目录。把导入命令中的 `rap_msu` 换成 `msu7`、`cisbp`、`planttfdb` 或 `jaspar`，并替换来源目录。文件名见下方目录树。CIS-BP 使用原始物种 ZIP，将带日期的文件重命名为 `Oryza_sativa_CISBP_3.10.zip`，不要预先解压或重新打包。JASPAR 按[清单](../tables/08_jaspar_core.tsv)放入全部 22 个原始 JSON，文件名为第一列加 `.json`。

## 只读复检

只检查一组时，在[检查脚本](../scripts/check_reference.py)后给出组名，例如检查建库所用的基因组和注释。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_reference.py msu7
```

五组都准备好后，手动执行一次完整检查。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_reference.py
```

成功时应看到五组 `PASS`，末行显示 `PASS  五组参考原件验收完成。`。完整检查额外比较基因编号，保留原始文件。

- 本版 PlantTFDB 的 1,862 个基因都在 MSU7 注释中。
- 去掉 RAP 表中 MSU 转录本编号末尾的转录本后缀（如 `.1`），仅作集合比对。共 33,822 个不同 MSU 基因，其中 33,489 个在 GFF3 中，333 个未找到。该数字针对全表，不能据此推算损失了多少 TF。后续映射时应单独记录未匹配项。
- 若某组检查失败，先看 `FAIL` 后面的原因。检查不会补下载、删除、改写文件或继续建库。本版按已验收的物种、版本、数量和结构检查，不保证识别所有保持格式和数量不变的内容变化。

## 输出目录

```text
01_reference/raw/
├── msu7/
│   ├── osa1_r7.asm.fa.gz
│   └── osa1_r7.all_models.gff3.gz
├── rap_msu/
│   └── RAP-MSU.txt.gz
├── cisbp/
│   ├── Oryza_sativa_CISBP_3.10.zip
│   ├── TF_Information_all_motifs_plus.txt
│   └── pwms_all_motifs/
├── planttfdb/
│   ├── Osj_TF_list.txt.gz
│   ├── Osj_TF_binding_motifs.meme.gz
│   └── Osj_TF_binding_motifs_information.txt
└── jaspar/
    ├── MA0961.2.json
    ├── … 其余 20 个 JSON
    └── MA2501.1.json
```

`raw/` 由本机生成，已列入 Git 忽略规则。初次使用时按需取得各组，完整检查需要五组。完成本步后到此停止。
