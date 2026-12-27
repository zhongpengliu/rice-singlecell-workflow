# 14 · 日本晴冷响应 TF 的 DAP-seq 峰表

[模块总览](../README.md) · [下载脚本](../scripts/14_download.py) · [复检脚本](../scripts/check_cold.py) · [TF 与来源清单](../tables/14_rice_cold_regulome.tsv)

本步从作者的合并峰表中取出 **20 个新测日本晴 TF** 的记录，按 TF 分别保存。后续只需读取 `01_reference/raw/rice_cold_regulome/this_study/`，共 20 份压缩表、312,662 条峰记录。上一级目录中还保留作者的原件，递归读取会重复计数。

## 数据来源和范围

[Chen 等的论文](https://www.maxapress.com/article/doi/10.48130/tp-0026-0034)研究水稻幼苗冷响应的顺式调控。方法部分说明，新测 TF 的克隆材料和基因组 DNA 来自 NPB（日本晴），每次实验有两个生物学重复。表 1 的 23 个 TF 中，20 个标为 This study，其余 3 个来自既有研究。测序项目见 [NGDC PRJCA066654](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA066654)。

本步只获取 [Rice Regulome Atlas 下载页](https://plantencode.fun/regulome/rice/#download)中的 **rice COR TF DAP-seq peaks (NPB)**，即[冷响应 DAP-seq 峰表](https://plantencode.fun/regulome/rice/data/rice_cold_regulome/03.cold_regulome_DAP-seq_peaks.bed.gz)。该表已由作者按重复支持或 motif 条件筛选。不能将其视作独立于 motif 的验证集。每个输出文件对应一个 TF，未按重复拆分，未下载 FASTQ、表达矩阵或结合开放染色质信息的靶基因表。

## 在线下载

Linux x86_64 服务器上，先按[仓库首页](../../README.md#从这里开始)完成 01–03。进入包含 `pixi.toml` 和 `pixi.lock` 的项目根目录。第 14 步只用 `base` 和仓库自带的清单及[公共定义](../scripts/reference_common.py)，可以在没有第 08–13 步原件的情况下独立运行。

```bash
bash 00_environment/07_status.sh base
```

看到 `OK    base` 后，单独运行下方命令。已有本地原件时改用[离线导入](#离线导入)。

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/14_download.py
```

原件约 7.01 MB，原件与 20 份压缩表共约 12.32 MB。下载失败时 curl 最多重试两次。脚本在临时目录按第 6 列分表，并将每个 TF 的记录与原表逐行核对。全部通过后才发布正式目录。查看末行 `PASS  rice_cold_regulome` 和输出路径。若正式目录已经存在，请直接[只读复检](#只读复检)。

## 离线导入

将离线原件包解压到 `$HOME/downloads/`，或从上方链接下载作者原件并按下方结构存放。保留作者的文件名和 gzip 压缩，不要解压内层文件。

```text
$HOME/downloads/
└── rice_cold_regulome/
    └── 03.cold_regulome_DAP-seq_peaks.bed.gz
```

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/14_download.py --from-dir "$HOME/downloads/rice_cold_regulome"
```

也可把 `--from-dir` 后的路径替换为旧项目的 `01_reference/raw/rice_cold_regulome/original/`。参数指向含作者原件的目录。只有 20 份分表的压缩包供直接取用，不能代替 23 个 TF 的合并原件进行离线复现。

## 输出与格式

```text
01_reference/raw/rice_cold_regulome/
├── original/
│   └── 03.cold_regulome_DAP-seq_peaks.bed.gz
└── this_study/
    ├── LOC_Os05g03860_bZIP38.bed.gz
    ├── LOC_Os03g55540_ADR3.bed.gz
    ├── … 另外 17 份
    └── LOC_Os05g25770_WRKY45.bed.gz
```

- `original/` 只放原始下载文件。本版原件为 7,010,003 字节，23 个 TF 共 345,906 条记录。
- `this_study/` 只放[清单](../tables/14_rice_cold_regulome.tsv)中 `paper_source=this_study` 的记录，文件名采用 `基因编号_TF名称.bed.gz`。清单中 `ref_27`、`ref_28` 和 `ref_26` 分别对应文献序号 27、28、26。点号表示本步不赋值。
- 复用的 bZIP39（5,682 条）、DREB1C（16,459 条）和 NIGT2（11,103 条）共 33,244 条，只保留在原表中。三者不计入本步骤的新测 TF，清单未给它们填入日本晴品种。
- 作者文件是无表头的七列制表符文本。前 3 列是染色体、起点、终点，第 6 列为 TF 名称。第 4、5、7 列均按原文保留。切勿用第 09 或 13 步的十列 narrowPeak 规则解释。分表不改变坐标、顺序、重复行或任何字段。
- 本批坐标位于 Chr1–Chr12，均在本项目 MSU7 序列长度范围内。范围检查无法单独证明参考版本、起点约定或坐标与其他研究完全一致。后续跨研究合并前应另行核实。峰记录数按行统计，尚未合并重叠区间或转换为 motif。

## 新测的 20 个 TF

基因编号、符号和家族按论文表 1 排列，峰记录数来自本版原件。

| TF | MSU 基因编号 | 家族 | 峰记录数 |
| --- | --- | --- | ---: |
| bZIP38 | LOC_Os05g03860 | bZIP | 7,970 |
| ADR3 | LOC_Os03g55540 | C2H2 | 33,493 |
| EIL2 | LOC_Os07g48630 | EIL | 6,071 |
| DREB1G | LOC_Os02g45450 | ERF | 29,906 |
| WOX13 | LOC_Os01g60270 | Homeobox | 7,630 |
| SPL7 | LOC_Os05g45410 | HSF | 6,651 |
| MYB1 | LOC_Os11g10130 | MYB | 19,759 |
| MYB102 | LOC_Os06g43090 | MYB | 20,676 |
| MYB110 | LOC_Os10g33810 | MYB | 17,294 |
| MYB12 | LOC_Os11g45740 | MYB | 7,253 |
| MYB2 | LOC_Os03g20090 | MYB | 9,154 |
| MYB30 | LOC_Os02g41510 | MYB | 11,989 |
| MYB4 | LOC_Os04g43680 | MYB | 23,122 |
| MYB511 | LOC_Os04g49450 | MYB-related | 11,269 |
| NAC022 | LOC_Os03g04070 | NAC | 6,343 |
| NAC19 | LOC_Os03g60080 | NAC | 23,194 |
| NAC4 | LOC_Os01g60020 | NAC | 2,857 |
| NAC5 | LOC_Os11g08210 | NAC | 6,010 |
| WRKY53 | LOC_Os05g27730 | WRKY | 42,888 |
| WRKY45 | LOC_Os05g25770 | WRKY | 19,133 |
| **合计** | **20 个基因** | **10 个家族** | **312,662** |

## 只读复检

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_cold.py
```

复检不联网，不写入文件。它核对清单、完整文件集合、gzip 可读性、七列结构、基因组范围、逐 TF 记录数和分表逐行内容。预期末尾包含以下信息。

```text
original    23 个 TF，345,906 条记录，其中 33,244 条来自 3 个复用 TF。
this_study  20 个日本晴冷响应 TF，312,662 条记录。
PASS  rice_cold_regulome  原件和 20 份新测 TF 峰表逐行一致。
```

出现 `FAIL` 时先核对目录、清单与原件版本。原件大小或条数发生变化时，先确认作者是否更新了数据。需要保留不同版本时，按[在新目录维护](../../00_environment/07_management.md#在新目录维护)分别保存。本步到此结束。
