> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 9：为水稻 Multiome 样本生成 Cell Ranger ARC 文库输入表

Step9 把 Step7 的样本/run 清单与 Step8 的 FASTQ 目录连接起来，为每个 Multiome 样本生成一个 `libraries.csv`。后续 ARC 根据 CSV 找到该样本的全部 GEX 和 ATAC FASTQ。

本步骤仅整理输入路径，不读取表达矩阵、不合并细胞、不做标准化或聚类，也不运行 Cell Ranger ARC。

## 一、使用哪个文件

- `Step09_make_libraries_csv.py`：检查并修正后的正式脚本，日常使用这一份。
- `rice_analysis_2026/shared_preprocessing/backups/09_make_libraries_csv_original.py`：附件里的原始代码，只去掉终端提示符，用于对照或恢复。
- `README_Step09_ARC文库输入_中文说明.md`：本说明文档。

正式脚本保留原有的七个小步骤、“每样本一个 CSV、每 SRR 一行”的原则、输出目录、三列表头和排序方式。只使用 Python 标准库，不需要安装 pandas。

作者原有的 `09.Construction_gene_regulatory_networks_with_PySCENIC.sh` 是调控网络分析脚本，与本项目的 Step9 文库输入整理不是同一个步骤。

## 二、输入和输出

Linux 项目根目录为：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

输入沿用前两步的结果：

```text
rice_singlecell_atlas/
├── metadata/
│   └── Multiome_SRR_manifest.tsv
└── fastq/
    └── 样本名/
        ├── GEX/
        │   └── SRR编号/
        │       ├── 样本名_S1_L001_R1_001.fastq.gz
        │       ├── 样本名_S1_L001_R2_001.fastq.gz
        │       └── .done
        └── ATAC/
            └── SRR编号/
                ├── 样本名_S1_L001_R1_001.fastq.gz
                ├── 样本名_S1_L001_R2_001.fastq.gz
                ├── 样本名_S1_L001_I1_001.fastq.gz
                ├── 样本名_S1_L001_I2_001.fastq.gz
                └── .done
```

manifest 的七列必须与 Step7 一致，使用制表符分隔：

```text
Sample_ID    Tissue    Treatment    Stage    Modality    GSM    SRR
```

输出为 22 个 CSV：

```text
metadata/cellranger_libraries/
├── Culm_Rep1.csv
├── Culm_Rep2.csv
├── Flag_Leaf_Rep1.csv
├── Flag_Leaf_Rep2.csv
└── 其他样本.csv
```

本项目预期有 22 个 Multiome 样本、129 个 SRR，其中 GEX 31 个、ATAC 98 个。因此 22 个 CSV 的**数据行合计为 129 行**。每份 CSV 各有一个表头，不能把表头也计入 SRR 数。

## 三、CSV 的三列是什么意思

表头固定为：

```csv
fastqs,sample,library_type
```

- `fastqs`：当前 SRR 的 FASTQ 目录完整路径，不是某一个 FASTQ 文件的路径。
- `sample`：用于选择 FASTQ 的样本名前缀，例如 `Culm_Rep1`，必须匹配 Step8 的 FASTQ 命名。这里不填写 GSM 或 SRR。
- `library_type`：GEX 写 `Gene Expression`，ATAC 写 `Chromatin Accessibility`，大小写和空格保持一致。

这是 ARC 官方要求的文库输入格式。对于同一文库的多组 FASTQ，官方允许添加更多行并保持相同的文库类型。[ARC libraries.csv 规范](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/single-library-analysis)

例如，`Culm_Rep1.csv` 中的部分行可以是：

```csv
fastqs,sample,library_type
/public/home/liuzhongpeng/rice_singlecell_atlas/fastq/Culm_Rep1/GEX/SRR24653526,Culm_Rep1,Gene Expression
/public/home/liuzhongpeng/rice_singlecell_atlas/fastq/Culm_Rep1/ATAC/SRR24653523,Culm_Rep1,Chromatin Accessibility
/public/home/liuzhongpeng/rice_singlecell_atlas/fastq/Culm_Rep1/ATAC/SRR24653524,Culm_Rep1,Chromatin Accessibility
```

多个 ATAC SRR 来自同一个 ATAC GSM，因此是一个文库的多个测序 run，不是额外的生物学重复。GSM 用于在 manifest 中核对文库归属，不是 ARC CSV 的第四列。

同样，`Culm_Rep1.csv` 与 `Culm_Rep2.csv` 是两份独立输入。这里只汇集同一个 Sample_ID 下的所有 run，不把 Rep1 和 Rep2 混在同一份 CSV。

## 四、七个小步骤的逻辑

### 9.1：设置路径

默认 ROOT 为 `~/rice_singlecell_atlas`，输入清单、FASTQ 和输出目录都由 ROOT 推导。也可用 `--root` 指定路径。

### 9.2：准备输入检查，不删除旧 CSV

确认 manifest 存在，定义七列格式及计数容器。原版在这里清空旧 CSV；修正版把输出写入推迟到全部检查完成之后。

### 9.3：读取清单，按样本收集 SRR

逐行检查列数、样本名、GEX/ATAC、GSM/SRR 编号。每个 SRR 只能出现一次。

`samples[sample]` 保存该样本对应的所有 run。每一项记录模态、GSM、SRR 和对应的 FASTQ 目录。

同时记录每个 GSM 的归属：同一个 GSM 可以对应多个 SRR，但必须属于同一样本、同一模态。这样可防止把同一文库错误分给两个样本，或同时当作 GEX 和 ATAC。

### 9.4：检查项目总体数量

必须满足 129 个 SRR、31 个 GEX、98 个 ATAC、22 个样本。这些数量用于检查当前水稻数据集，不是适用于所有 Multiome 数据的通用参数。

### 9.5：检查每个样本和每个 SRR 的实际文件

每个样本必须对应一个 GEX GSM 和一个 ATAC GSM。每个 SRR 必须具备：

1. 对应的 FASTQ 目录。
2. Step8 的 `.done` 完成标记。
3. GEX 的 R1/R2，或 ATAC 的 R1/R2/I1/I2，文件名正确、文件存在且非空。
4. 目录及子目录中没有预期以外的 `.fastq.gz`。

旧版 Step8 使用 `touch` 创建空 `.done`，修正版仍兼容。新版非空 `.done` 保存 Sample_ID、Modality、GSM、SRR，还会核对这四项是否与 manifest 一致。

ARC 会扫描 FASTQ 目录的子目录，因此复制残留或多余读段也可能被纳入输入。这里发现多余文件就停止，要求先移出，避免额外读入。[ARC FASTQ 目录扫描说明](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/inputs/specifying-input-fastq-count)

若输出目录已有不属于本次 22 个样本的 CSV，也会在写入前停止并列出文件名，不自动删除。这样避免后续按 `*.csv` 循环时误用旧样本。

### 9.6：全部检查通过后，写出每样本 CSV

样本按名称排序；每个样本内部先写 GEX，再写 ATAC，同一模态按 SRR 排序。每个 SRR 一行，只引用其独立目录，不拼接 FASTQ。

每个 CSV 先写临时文件，再替换正式文件。这样单个文件不会因为写到一半而留下残缺内容；**22 个文件不是一个整体事务**，写盘失败仍可能留下部分更新，应以整个脚本成功退出为使用条件。

### 9.7：确认输出并打印汇总

检查本次预期的 22 个 CSV 存在且非空，然后打印样本数、SRR 数及成功信息：

```text
[SUMMARY] 样本=22 | SRR=129 | GEX=31 | ATAC=98
[OK] 22个libraries.csv全部生成：项目路径/metadata/cellranger_libraries
```

## 五、如何运行

把正式脚本复制到 Linux 项目根目录。Step8 完成后运行：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
python3 Step09_make_libraries_csv.py
```

也可从其他目录指定完整路径运行：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/shared_preprocessing/scripts/Step09_make_libraries_csv.py \
  --root /public/home/liuzhongpeng/rice_singlecell_atlas
```

本步骤只整理少量目录和文本表，不需要 64 核、多进程或 GPU。原有 `singlecell` 环境中有 Python3 即可运行。

查看一个样本的输入表：

```bash
cat /public/home/liuzhongpeng/rice_singlecell_atlas/metadata/cellranger_libraries/Culm_Rep1.csv
```

报错会指出对应 SRR 或文件。解决问题后重跑；输入检查失败不会删除或更新现有 CSV。若提示多余 CSV/FASTQ，应先核对来源，再将它们移到当前输入目录以外保存。

## 六、怎样衔接 ARC

```text
Step7：manifest 描述样本、文库和 run 的关系
    ↓
Step8：生成每个 run 的 FASTQ 和 .done
    ↓
Step9：每个样本生成一个 libraries.csv
    ↓
Step10：把对应 CSV 传给 cellranger-arc count --libraries
    ↓
ARC 输出矩阵、fragments、BAM 和 QC 报告
```

例如，Culm_Rep1 的 ARC 输入参数应指向：

```text
--libraries=/public/home/liuzhongpeng/rice_singlecell_atlas/metadata/cellranger_libraries/Culm_Rep1.csv
```

该 CSV 包含同一样本的一组 GEX 文库和一组 ATAC 文库，各可由多个 run 组成。Rep1、Rep2 分别运行 ARC，后续再在 Step14 按组织/时期合并细胞进行聚类。

## 七、本次检查与实际范围

已核对 ARC 官方三列格式和多目录输入规则。原版的文库类型、FASTQ 前缀、“每个 SRR 一行”方式均正确。

主要修正：提前删除所有 CSV、缺少全局重复 SRR 检查、GSM 可以跨样本/模态复用、未检查额外 FASTQ，以及写出时可能留下残缺 CSV。

本地使用 Step7 的 129 行清单和 Step8 小型模拟 FASTQ 检查：

- 原版与修正版生成的 22 个 CSV 逐字节一致，数据行合计 129。
- 输入不存在时，复现原版先删除旧 CSV 的问题；修正版保持原文件。
- 重复 SRR、GSM 复用、缺少或错误 `.done`、空 FASTQ、多余及子目录 FASTQ、多余 CSV、错误表头和多列记录均能拒绝，且保持原 CSV。
- 兼容旧版空 `.done`，恢复有效输入后可正常重跑。

Step9 不重新遍历解压 454 个 FASTQ，gzip 完整性校验由 Step8 承担。存在 `.done` 和非空压缩文件，不等于本步骤证明了全部 FASTQ 记录的质量。本次未在你的服务器运行真实数据，也未运行 Cell Ranger ARC。
