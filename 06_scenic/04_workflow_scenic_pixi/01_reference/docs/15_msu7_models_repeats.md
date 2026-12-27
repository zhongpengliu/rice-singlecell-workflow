# 15 · 日本晴 MSU7 代表模型、TE 相关模型和重复序列

[模块总览](../README.md) · [下载脚本](../scripts/15_download.py) · [独立复检脚本](../scripts/check_msu7.py) · [UGA 官方下载页](https://rice.uga.edu/download_osa1r7.shtml)

本步原样保存日本晴（Nipponbare）IRGSP-1.0 组装和 MSU7 注释配套的五份 gzip 文件。**如果两组数据已经在 `01_reference/raw/`，请直接[只读复检](#只读复检)。** 两组彼此独立，首次使用可选任意一组。每条命令完成即停止。

| 需要什么 | 选择哪一组 | 原件大小 |
| --- | --- | ---: |
| 确定官方代表转录本和蛋白，查找转座元件（TE）相关的模型编号 | [模型组](#模型组) `msu7_models` | 32.56 MB |
| 查看重复区间，比较掩蔽和未掩蔽组装 | [重复序列组](#重复序列组) `msu7_repeats` | 89.59 MB |

## 运行前

在 Linux x86_64 服务器上按[首页](../../README.md#从这里开始)完成 01–03，进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。先检查 `base` 环境。

```bash
bash 00_environment/07_status.sh base
```

看到 `OK    base` 后，选择下方的一条在线命令，或使用[离线导入](#离线导入)。脚本依据自身位置确定输出目录。无需先下载 08 和 11，若已有对应原件，会多做跨文件比对。

## 模型组

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/15_download.py msu7_models
```

查看末行 `PASS  msu7_models` 和 `01_reference/raw/msu7_models/` 下这三份文件。

| 官方压缩原件 | 本版实测 | 用途 |
| --- | ---: | --- |
| [`osa1_r7.gene_models.repr.cdna.fa.gz`](https://rice.uga.edu/osa1r7_download/osa1_r7.gene_models.repr.cdna.fa.gz) | 39,049 条 | 非 TE 代表转录本的 cDNA，含剪接后的外显子序列 |
| [`osa1_r7.gene_models.repr.pep.fa.gz`](https://rice.uga.edu/osa1r7_download/osa1_r7.gene_models.repr.pep.fa.gz) | 39,049 条 | 对应的代表蛋白，模型编号与 cDNA 完全一致 |
| [`osa1_r7.te_related_models.pep.fa.gz`](https://rice.uga.edu/osa1r7_download/osa1_r7.te_related_models.pep.fa.gz) | 17,272 条 | TE 相关模型蛋白，涉及 16,941 个基因座 |

## 重复序列组

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/15_download.py msu7_repeats
```

查看末行 `PASS  msu7_repeats` 和 `01_reference/raw/msu7_repeats/` 下这两份文件。

| 官方压缩原件 | 本版实测 | 用途 |
| --- | ---: | --- |
| [`osa1_r7.asm.repeat_masked.gff3.gz`](https://rice.uga.edu/osa1r7_download/osa1_r7.asm.repeat_masked.gff3.gz) | 490,856 条 | 来源为 RM 的 `repeat_region` 区间，GFF3 从 1 计数且包含两端 |
| [`osa1_r7.asm.repeat_masked.fa.gz`](https://rice.uga.edu/osa1r7_download/osa1_r7.asm.repeat_masked.fa.gz) | 374,471,240 bp | 在重复区间用 `N` 掩蔽的组装，含 Chr1–Chr12、ChrUn 和 ChrSy |

两组共 122,150,827 字节。在线下载使用 `base` 中的 curl，通过 HTTPS 连接 UGA，出错最多重试两次。先在 `raw/` 下的临时目录检查，全部通过后才发布该组。若目标已存在，脚本会停止。需要另一版时请先[创建独立副本](../../00_environment/07_management.md#在新目录维护)。

## 离线导入

在可连接 UGA 的机器用上方链接取得所选组的原件，保留文件名和内层 gzip 压缩。如果使用配套的 `msu7_models_step15.zip` 或 `msu7_repeats_step15.zip`，只把所选外层 ZIP 解压到服务器的 `$HOME/downloads/`。目录应与下例相同，准备一组即可。

```text
$HOME/downloads/
├── msu7_models/
│   ├── osa1_r7.gene_models.repr.cdna.fa.gz
│   ├── osa1_r7.gene_models.repr.pep.fa.gz
│   └── osa1_r7.te_related_models.pep.fa.gz
└── msu7_repeats/
    ├── osa1_r7.asm.repeat_masked.gff3.gz
    └── osa1_r7.asm.repeat_masked.fa.gz
```

导入模型组时运行下面一条命令。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/15_download.py msu7_models --from-dir "$HOME/downloads/msu7_models"
```

导入重复序列组时单独运行下面一条命令。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/15_download.py msu7_repeats --from-dir "$HOME/downloads/msu7_repeats"
```

`--from-dir` 指向直接包含原件的目录。也可填旧项目的 `01_reference/raw/msu7_models/` 或 `01_reference/raw/msu7_repeats/`。导入时复制并执行相同检查，旧文件保持不变。

## 只读复检

复检不联网，不补下载，不生成结果文件。已有两组时使用下方命令。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_msu7.py
```

只准备了一组时单独选用对应命令。下面先列模型组。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_msu7.py msu7_models
```

仅检查重复序列组时运行下面的命令。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_msu7.py msu7_repeats
```

每组检查完整文件名单、压缩字节数和 gzip 可读性，随后检查具体内容。缺少其他步骤的原件时，会列出跳过的比对。补齐对应文件后可以重新复检。

| 本组 | 无其他原件也会检查 | 已有其他步骤时额外检查 |
| --- | --- | --- |
| 模型 | FASTA 编号、序列字符、数量、代表 cDNA 与蛋白一一对应，TE 与代表蛋白的模型编号不重叠 | 用 [08 GFF3](08_reference.md#下载-msu7) 的 `Parent` 检查基因座和外显子总长，用 [11 全部模型蛋白](11_gene_protein_ids.md#下载-msu7-蛋白和功能注释) 核对 56,321 条所选蛋白的每条序列 |
| 重复序列 | GFF3 类型、编号、坐标、14 条序列的名称和长度、总 N 数及区间内的掩蔽 | 用 [08 未掩蔽组装](08_reference.md#下载-msu7) 在内存里按 GFF3 区间替换为 N，逐碱基对比官方掩蔽组装 |

两组均通过时能看到下面两行，中间还有序列数量与跨文件检查信息。

```text
PASS  msu7_models  复检通过。
PASS  msu7_repeats  复检通过。
```

遇到 `FAIL` 先看组名和报错。检查文件是否完整、名称和版本是否一致，目录中不要混入其他文件。若提示 HTTPS 证书错误，先确认使用的是本文的 Pixi 命令，或使用通过 HTTPS 取得的离线原件。若 UGA 更新发布文件，先核对新旧版本差异。

## 结果怎么读

- **代表模型**。UGA 以最长 CDS 选取非 TE 代表模型。请沿用官方完整编号。38,864 个 `LOC_Os` 代表模型中，1,636 个后缀不是 `.1`。另有 185 个位于 ChrUn 和 ChrSy。代表模型没有提供特定细胞中的主要转录起始位点证据。
- **基因座与模型**。第 08 步用 GFF3 的 `mRNA` 和 `Parent` 区分转录本、基因。39,049 个代表基因座与 16,941 个 TE 相关基因座有 4 个交叉，合并共 55,986 个。下表列出交叉位点。第 15 步保留两类模型，不自动剔除基因。查所有转录本请使用第 08 步 GFF3 和第 11 步全部模型蛋白。
- **TF 名单**。本版 PlantTFDB 的 1,862 个 TF 基因中，有 132 个落在 TE 相关基因座且没有出现在非 TE 代表表里，其中 114 个归为 FAR1。两套资源的分类用途不同。是否排除这些 TF 需要另行评估。
- **重复区间**。多个区间可重复覆盖同一碱基。本版区间合并覆盖 128,273,808 bp，其中 3,509 bp 在未掩蔽组装中已是 `N`。掩蔽后共有 128,435,553 个 `N`，包含原组装中的 165,254 个 `N`。重复区间注释与 TE 模型名单用途不同，不能用一种替代另一种。

| 同时出现的基因座 | 代表模型 | TE 相关模型 |
| --- | --- | --- |
| LOC_Os01g06050 | LOC_Os01g06050.1 | LOC_Os01g06050.2 |
| LOC_Os01g62040 | LOC_Os01g62040.1 | LOC_Os01g62040.2、LOC_Os01g62040.3 |
| LOC_Os11g23880 | LOC_Os11g23880.1 | LOC_Os11g23880.2 |
| LOC_Os11g27329 | LOC_Os11g27329.1 | LOC_Os11g27329.2 |

数据口径采用 [UGA 下载页](https://rice.uga.edu/download_osa1r7.shtml)列出的 Release 7 更新原件（2024 年 9 月版），数量按本批文件实测。[项目注释说明](https://rice.uga.edu/annotation_pseudo_current.shtml)中的历史汇总与当前文件存在差异。TF 家族分布和重叠碱基数为本版核对结果，日常复检不会重做这些统计。模型组的日常检查核对 cDNA 编号和长度，不逐个碱基重建 cDNA。

本步到此结束。第 08 步基因组、第 11 步蛋白和其他原件保留原位，未筛选基因、提取启动子或构建数据库。
