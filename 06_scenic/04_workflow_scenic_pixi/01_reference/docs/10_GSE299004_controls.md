# 10 · 下载 GSE299004 的同板阴性对照

[模块总览](../README.md) · [下载脚本](../scripts/10_download.py) · [复检脚本](../scripts/check_controls.py) · [对照清单](../tables/10_GSE299004_controls.tsv) · [样本对应表](../tables/10_GSE299004_sample_controls.tsv)

为[第 09 步的 56 个日本晴样本](../tables/09_GSE299004_samples.tsv)补充研究者公开的 **20 份阴性对照 bigWig**，共 453,379,330 字节，约 453 MB。同一块板上的多个样本共享对照，每个文件只保存一份。

本步只下载和检查公开附件。保留作者的峰与信号轨道，不下载 FASTQ，不重新比对、合并 BAM 或调用峰。

## 下载对照

在 Linux 服务器上按[仓库首页](../../README.md)完成 01–03，进入包含 `pixi.toml` 和 `pixi.lock` 的项目根目录。使用已有的 `base` 环境，建议预留至少 500 MB。脚本读取仓库内的第 08、09 步清单，无需先下载 56 个样本的文件。

```bash
bash 00_environment/07_status.sh base
```

看到 `OK    base` 后，单独运行下面一条命令。

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/10_download.py
```

等待末行显示 `PASS  controls` 和正式目录路径。进度行 `[01/20]` 代表正在处理第 1 份。全部原件验收通过后，脚本才会将临时目录改为 `01_reference/raw/GSE299004/controls/`，随后停止。

## 只读复检

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_controls.py
```

预期输出为

```text
PASS  56 个样本，5 块实验板，20 个同板阴性对照。
PASS  controls  20 份 bigWig，453,379,330 字节，每份含 14 条 MSU7 序列。
```

- 第一行核对两张表、每个样本的 TF 和实验板、同板对照集合及数量。两行都通过才表示本步复检完成。
- 第二行核对各文件的名称和 GEO 公布的字节数，检查 bigWig v4 首尾标识、索引偏移以及 MSU7 的 14 条序列名称和长度。日常复检没有逐块解码信号，无法排除文件中部的等长损坏。
- 复检只读，不写结果、不补下载。第 09 步的 112 份附件仍使用[原来的复检命令](09_GSE299004.md#只读复检)。

## 断点续传

正式目录 `controls/` 已存在时，下载和续传都会停止，请先复检。需要另存一版时可[创建独立项目副本](../../00_environment/07_management.md#在新目录维护)。

网络中断时，确认先前的下载已经退出，且 `01_reference/raw/GSE299004/.controls.incomplete/` 仍在，然后运行

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/10_download.py --resume
```

已完整的文件先复检，未完成的文件从断点续传。连续 45 秒速度低于 64 KiB/s 时，脚本会断开慢连接，等 3 秒再续传。同一位置无进展的临时错误最多重试两次。不要并发写同一个临时目录。文件损坏或来源不一致时，先核实报错，将异常文件移至临时目录以外保留，再续传。

## 离线导入

服务器无法访问 GEO 时，可将 20 份原名 `.bw` 文件放在同一目录，把命令中的路径替换成该目录。联网下载和本地导入任选一种。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/10_download.py --from-dir "$HOME/downloads/GSE299004/controls"
```

本地导入只复制、检查文件，全程离线。复制中断时保持原件不变，在原导入命令末尾追加 `--resume`。文件大小不符时先核对原件，不要用其他实验板的文件补缺。

## 按样本查找对照

1. 在[样本与对照对应表](../tables/10_GSE299004_sample_controls.tsv)搜索 `sample_gsm`，查看 `plate_id` 和 `control_gsms`。每个样本占一行，多个对照用逗号分开。
2. 用 `control_gsms` 中的编号查询[阴性对照清单](../tables/10_GSE299004_controls.tsv)。每个对照有独立的 GSM、带板号的 multiDAP 样本号、SRX、GEO 标题和附件大小。文件名为 `<gsm>_<geo_title>_dedup_norm.bw`。
3. 例如 [GSM9030000](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9030000) 来自 `96P354`，对应 `GSM9030337`、`GSM9030338`、`GSM9030339`。在 `controls/` 中按这三个编号查找即可。

| GEO 实验板 | 第 09 步样本数 | 第 10 步对照数 | 同板对照 GSM 范围 |
| --- | ---: | ---: | --- |
| 96P354 | 11 | 3 | GSM9030337–GSM9030339 |
| 96P358 | 10 | 5 | GSM9030340–GSM9030344 |
| 96P361 | 12 | 3 | GSM9030345–GSM9030347 |
| 96P364 | 10 | 5 | GSM9030348–GSM9030352 |
| 96P247 | 13 | 4 | GSM9030353–GSM9030356 |
| 合计 | 56 | 20 | 20 份不同的原件 |

按同板关系展开共有 221 个样本与对照组合。不同板可能出现相同孔位和相同的条码前缀，例如 `96P364` 和 `96P247` 都有 `DAPi712A01`。因此必须核对完整板号。

## 数据来源和使用边界

在 [GSE299004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004) 的 [362 条样本记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004&targ=gsm&form=text&view=brief)中筛选 `genotype = Nipponbare` 且 `tf id = negative_control` 的记录。24 个阴性对照中，按 `96 well_plate_id` 保留第 09 步涉及的 5 块板，排除 `96P220` 的 4 个对照（GSM9030333–GSM9030336）。按对照标记筛选，不能要求对照具有水稻 TF 来源字段。

[论文方法](https://escholarship.org/content/qt8d88b106/qt8d88b106_noSplash_d7858976a954217722d976cd97be0aae.pdf#page=8)描述了每板 4 个阴性对照孔。GEO 中所选各板实际公开了 3–5 个对照条目，例如 [GSM9030342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9030342) 的孔位为 `96P358` 板的 G12。这里按 GEO 实际板号完整列出，不假定差异原因，不跨板补配。**对应表反映同板已公开的对照，无法单凭附件确认每个对照是否最终进入原作者的合并背景。**

[原文的数据处理方法](https://escholarship.org/content/qt8d88b106/qt8d88b106_noSplash_d7858976a954217722d976cd97be0aae.pdf#page=10)说明作者按板合并对照 BAM，再以合并后的背景调用峰。[GEO 附件清单](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299004/suppl/filelist.txt)中这些对照各有 1 份归一化 bigWig，没有对应的 narrowPeak。信号轨道可用于查看同板背景，直接平均这些轨道无法还原作者的合并 BAM。

## 文件位置

```text
01_reference/raw/GSE299004/
├── narrowPeak/                    第 09 步可选的 56 个峰文件
├── bigWig/                        第 09 步可选的 56 个信号文件
└── controls/                      第 10 步新增的 20 个对照信号文件
```

仓库只保存源码、清单和说明。`raw/` 下的原件和中断文件已由 Git 忽略。本步在对照文件检查完成后结束。
