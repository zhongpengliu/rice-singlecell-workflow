> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 1–7：水稻 Multiome 样本信息整理与 GEX/ATAC 配对

本阶段整理公共测序编号与样本的关系，为后续下载、FASTQ整理和Cell Ranger ARC输入准备提供依据。它处理的是**样本与测序文库的metadata**，不读取表达矩阵、不筛选细胞，也不合并Rep1与Rep2。

## 一、应该使用哪个文件

- `Step01_07_make_metadata.py`：检查并修正后的正式脚本，日常使用这一份。
- `rice_analysis_2026/shared_preprocessing/backups/01_07_make_metadata_original.py`：从附件提取的原始代码，只用于留档对照；已去掉首尾的终端提示符。

正式脚本保留原来的分步骤结构、六个输出文件名、字段顺序和Sample_ID转换方式。主要减少过多空行，补齐校验，并把所有输出推迟到全部检查通过以后。

## 二、编号分别代表什么

**SRR**是一次测序run，**SRX**是一个SRA experiment，**GSM**是一个GEO样本记录。一个GSM文库可以对应多个SRR，不能把每个SRR都当作新的生物学重复。

本数据的RNA和ATAC文库分别登记为GSM。来自同一批核、同一组织或时期、同一个重复的两个GSM，配成一个Multiome样本。

例如：

```text
Rice-scRNA-Culm-Rep1  → GEX GSM  → 一个或多个GEX SRR
Rice-scATAC-Culm-Rep1 → ATAC GSM → 一个或多个ATAC SRR
                     ↓
                Culm_Rep1
```

`Culm_Rep1`与`Culm_Rep2`在本阶段始终是两个独立样本。直到Step14才按同器官/时期把两批细胞放入共同分析对象，原重复身份仍应保留。

当前公共记录对应GSE232863 / PRJNA974167。2026-09-13从NCBI官方SOFT和run-info核对得到：129个SRR，其中31个RNA-Seq、98个ATAC-seq；44个GSM可配为22个Multiome样本，来自11个组织/时期、各有Rep1和Rep2。[GEO记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232863)、[BioProject记录](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA974167)

脚本中的129、44、22、31、98是这份数据的预期数量，**不是所有Multiome项目都应该满足的数量**。数据集发生变化时应先核实来源，而不是随意改数值让检查通过。

## 三、输入文件及目录

默认项目根目录：

```text
~/rice_singlecell_atlas/
├── Step01_07_make_metadata.py
├── SraRunTable.csv
└── metadata/
    └── GSE232863_family.soft.gz
```

在你的Linux服务器，`~`展开后的项目路径为：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

两个输入的用途不同：

- `SraRunTable.csv`提供`Run`、`Experiment`、`Assay Type`及组织、处理、时期信息。
- `GSE232863_family.soft.gz`提供GSM标题及其正式SRA experiment关联。

SraRunTable必须包含以下列，大小写及空格保持一致：

```text
Run, Experiment, Assay Type, tissue, treatment, stage
```

CSV可以有额外列。组织、处理或时期字段为空时，输出写为`NA`；Run和Experiment必须是有效的SRR/SRX编号。正式脚本不把NCBI标准run-info表直接当作SraRunTable，因为二者字段不同。

脚本不自动下载输入。若需要重新取得SOFT，NCBI官方地址为[SOFT元数据文件](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232863/soft/GSE232863_family.soft.gz)。确认文件完整以后再运行。

## 四、每一步在做什么

### 1. 设置路径和预期数量

默认使用`~/rice_singlecell_atlas`；也可通过`--root`指定其他目录。只使用Python标准库，无需安装pandas或其他第三方Python包。

### 2. 读取SraRunTable，建立SRR → SRX

检查文件是否存在、CSV表头是否重复、必要列是否齐全、每行字段数是否正确，以及SRR/SRX格式。随后检查129个SRR是否有重复。

### 3. 解析SOFT，建立SRX → GSM及GSM → title

进入每个`^SAMPLE = GSM...`区块，读取`!Sample_title`，从正式的`!Sample_relation = SRA:`字段提取SRX。遇到其他SOFT区块时离开当前GSM，避免把不同记录混在一起。

所有输入SRX都必须找到GSM，一个SRX不能对应多个GSM。本项目最终应有44个GSM。

### 4. 连接SRR → SRX → GSM

把CSV和SOFT的两个关系接起来。每个SRR都能追溯到自己的experiment和GEO文库。

### 5. 将同一GSM下的SRR汇总

根据Assay Type识别RNA/GEX或ATAC。要求同一GSM下不同run的Assay、Modality、Tissue、Treatment、Stage保持一致，然后按数字顺序汇总SRR列表。

31个GEX SRR与98个ATAC SRR的数量不同，不说明生物学重复数不同：多个run可以属于同一个文库。最终应得到22个GEX GSM和22个ATAC GSM。

### 6. 根据原始title后缀配对

首先按原始后缀完全一致的GEX和ATAC标题配对；配对完成后才把`-`转为`_`生成Sample_ID。

例如，`Spikelet-s4-Rep1`转换成`Spikelet_s4_Rep1`。还要检查不同原始标题是否生成同名Sample_ID，以及每个组织/时期是否同时包含Rep1、Rep2。

本步骤保持作者记录中的样本名称，不根据词义擅自把`Spikelet`改成Seed或把SP改成其他名称。组织/时期的生物学解释由实验设计和论文核实。

### 7. 汇总样本表和逐run清单，最终验证后写出

一个Multiome样本的GEX和ATAC必须具有一致的组织、处理、时期。随后生成22行样本表，并展开成129行逐SRR清单。

最后要求SRR不遗漏、不重复，最终集合与原SraRunTable一致，且GEX/ATAC run数量分别为31/98。全部通过以后才写六张表。

输入校验失败不会更新旧表。写入时，每个TSV先写到临时文件，再替换同名结果；六个文件不是一个整体事务，下游应在脚本正常退出并打印`[OK] Step 1–7 全部完成`后使用。

## 五、六个输出文件各有什么用途

所有正式输出都在`ROOT/metadata/`，不在脚本所在目录随意散落。

1. **`SRR_to_GSM.tsv`，129行**：字段为`SRR、SRX、GSM`。用于从一个run追查它属于哪个experiment和GEO文库。
2. **`GSM_to_SRR.tsv`，44行**：字段为`GSM、Assay、Tissue、Treatment、Stage、N_SRR、SRRs`。用于查一个文库包含多少个run及其列表。
3. **`GSM_title.tsv`，44行**：字段为`GSM、Title`。保存作者的原始样本标题，方便人工核对。
4. **`GSM_pair_map.tsv`，22行**：字段为`Sample_ID、GEX_GSM、ATAC_GSM、GEX_Title、ATAC_Title`。这是RNA与ATAC文库配对的证据表。
5. **`Multiome_samples.tsv`，22行**：字段为样本身份、组织/处理/时期、两个GSM及各自SRR数量和列表。适合按样本组织文件和准备ARC文库输入。
6. **`Multiome_SRR_manifest.tsv`，129行**：字段为`Sample_ID、Tissue、Treatment、Stage、Modality、GSM、SRR`。适合逐SRR下载、转换FASTQ和检查归属，是后续逐run处理的主要清单。

行数均不包括第一行表头。SRR列表使用逗号分隔；清单中每个SRR独占一行。

## 六、如何运行和查看结果

把正式脚本复制到Linux项目根目录，确认两个输入已存在，然后运行：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
python3 Step01_07_make_metadata.py
```

其他目录也可以运行，不依赖当前工作目录：

```bash
python3 /脚本所在目录/Step01_07_make_metadata.py \
  --root /public/home/liuzhongpeng/rice_singlecell_atlas
```

成功后会打印：

```text
[6] Multiome_samples.tsv：samples = 22
[7] Multiome_SRR_manifest.tsv：SRR=129，GEX=31，ATAC=98
[OK] Step 1–7 全部完成：项目路径/metadata
```

可查看样本配对和逐run归属：

```bash
head metadata/GSM_pair_map.tsv
head metadata/Multiome_samples.tsv
head metadata/Multiome_SRR_manifest.tsv
wc -l metadata/*.tsv
```

只计算这六张表时，含表头行数分别为130、45、45、23、23、130。metadata目录可能还有其他表，不应要求所有TSV都是这些数量。

## 七、怎样衔接后续流程

本阶段生成的清单可提供：

```text
SRR清单 → 下载SRA → Step8转换FASTQ
样本与文库配对 → Step9准备libraries.csv
RNA/ATAC FASTQ及参考 → Step10运行Cell Ranger ARC
ARC结果 → Step12收集QC → Step13及后续分析
```

Step8、Step9已另行审核，两份正式脚本均读取本步骤生成的七列manifest。分别见 `README_Step08_SRA转FASTQ_中文说明.md` 和 `README_Step09_ARC文库输入_中文说明.md`，后者为每个样本生成独立的ARC libraries.csv。

`Multiome_samples.tsv`并不是最终的ARC `libraries.csv`。后者还需要正确的FASTQ目录及文库标识。样本配对正确也不等于已经证明FASTQ的读段、索引结构或文件命名正确；这属于后续输入准备阶段的核对范围。

## 八、本次检查与修改记录

原脚本核心映射逻辑正确。确定需要改进的是：

- 附件首尾是终端提示符，不能存成Python代码，已剔除。
- 原先先替换标题中的符号再配对，可能把不同标题归到同一个Sample_ID；现改为先原始标题配对，再检查名称碰撞。
- 原先在后续检查前已经写表，验证失败可能留下部分更新；现全部校验完成才开始写出。
- 补齐空CSV、重复表头、字段数、编号格式、未知/模糊Assay Type检查。
- SRX仅从正式SRA关联字段提取，避免把描述中的编号当作对应关系。
- 增加每组Rep1/Rep2完整性检查，但不新增或改变下游表字段。
- 增加UTF-8输出、单文件临时写入及可选`--root`参数。

本次验证使用2026-09-13下载的NCBI官方SOFT和SRA run-info。从run-info的LibraryStrategy及SOFT的组织/处理/时期信息重建了一份输入CSV，再分别运行原版和修正版：两者均成功，六个输出文件**逐字节一致**。这说明在当前官方数据上，修改没有改变原来的样本命名、配对和输出格式。

另外检查了标题后缀不匹配、空CSV、字段数不足、重复表头：修正版均拒绝输入，六张已有结果表保持不变。

验证输入在临时目录中，没有替换你服务器实际的SraRunTable，也没有重新运行下载、Cell Ranger ARC或Step13–15。此前分析不会因为这次保存脚本而自动改变。
