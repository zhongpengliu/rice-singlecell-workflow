# JASPAR 2026 水稻 motif 整理为 MSU7/pySCENIC 输入

JASPAR 按物种分类，不按 MSU7 或 RAP 注释版本分类。因此，本流程先下载日本晴分类（tax_id 39947）和通用水稻分类（tax_id 4530），然后只保留能够唯一对应到 MSU7 GTF 中 `LOC_Os...` 基因的 motif。

## Step 1：把脚本复制到 HPC

需要复制：

```text
Step23_2A_Download_JASPAR2026_rice.py
Step23_2B_Prepare_JASPAR2026_MSU7.py
```

HPC 目标目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/
```

## Step 2：下载 JASPAR 和 RAP–MSU 对照表

```bash
ROOT=/public/home/liuzhongpeng/rice_singlecell_atlas

python3 "$ROOT/scenic/scripts/Step23_2A_Download_JASPAR2026_rice.py" \
  --outdir "$ROOT/scenic/reference/JASPAR2026_MSU7"
```

程序下载两个证据等级：

```text
CORE         JASPAR 已整理并具有较强支持，作为主结果
UNVALIDATED  缺少充分独立验证，只作为探索性结果
```

## Step 3：转换为 MSU7

```bash
python3 "$ROOT/scenic/scripts/Step23_2B_Prepare_JASPAR2026_MSU7.py" \
  --jaspar-dir "$ROOT/scenic/reference/JASPAR2026_MSU7" \
  --msu-gtf "$ROOT/reference/MSU7/raw/osa1_r7.all_models.gtf"
```

脚本依次使用三种映射方法：

```text
JASPAR名称已经是LOC_Os
    ↓
直接标准化成LOC-Os

JASPAR名称是Os01g...（RAP ID）
    ↓
官方RAP–MSU对照表
    ↓
LOC-Os...

JASPAR名称是OsCCA1、DREB1G等基因符号
    ↓
不能可靠猜测
    ↓
写入unresolved_symbol_map.tsv
```

## Step 4：核对未映射基因符号

第一次运行会创建：

```text
JASPAR2026_MSU7/manual_symbol_to_msu.tsv
```

格式为：

```text
jaspar_name	msu_gene_id
OsCCA1	LOC_Os08g06110
```

只有经过 RAP-DB、MSU7、UniProt 或原始论文核对的对应关系才能写入。不要根据基因名称猜测。填写后重新运行 Step23_2B，无需重新下载。

## 输出

```text
JASPAR2026_MSU7/
├── original/
│   ├── RAP-MSU.txt.gz
│   ├── CORE/
│   │   ├── index.json
│   │   ├── metadata.tsv
│   │   └── profiles_json/
│   └── UNVALIDATED/
├── manual_symbol_to_msu.tsv
├── CORE_MSU7/
│   ├── motifs_cb_format/
│   ├── Rice_JASPAR2026_CORE_MSU7_motifs_list.txt
│   ├── Rice_JASPAR2026_CORE_MSU7_TF_list.txt
│   ├── rice_JASPAR2026_CORE_MSU7_motif.tbl
│   ├── mapping_audit.tsv
│   └── unresolved_symbol_map.tsv
└── UNVALIDATED_MSU7/
```

用于正式 pySCENIC 建库的是 `CORE_MSU7`。`UNVALIDATED_MSU7` 不应直接与 CORE 合并后作为相同证据等级解释。

脚本只保留满足以下两个条件的结果：

1. JASPAR TF 能唯一转换成一个 MSU7 locus；
2. 转换后的 `LOC-Os...` 确实存在于指定的 MSU7 GTF。

因此，输出 motif 数少于 JASPAR 下载数是预期现象，具体原因记录在 `mapping_audit.tsv`。
