# CIS-BP 3.10 水稻参考数据：四步整理流程

这套流程只保留四个脚本。原来的“第 2 步映射”和“第 3 步展开一对多候选”已经合并为新的第 2 步。

```text
CIS-BP 原始 TF–motif 表和 PWM
             │
             ▼
01 提取具有 motif 的记录
             │
             ▼
02 映射到 MSU7，并直接保留一对多的全部候选
             │
             ▼
03 只合并完全相同的 motif–TF 记录，并检查 PWM
             │
             ▼
04 生成 .cb、motif 列表、TF 列表和 annotations.tbl
```

## 一个必须记住的规则

一个 motif 对应多个 TF 是正常的，尤其是同一转录因子家族的成员可能识别相同或相近的 DNA 序列。例如：

```text
motif M1 → TF-A
motif M1 → TF-B
motif M1 → TF-C
```

这三条关系都会保留。第 3 步只会合并下面这种完全相同的重复关系：

```text
motif M1 → TF-A  来源记录 1
motif M1 → TF-A  来源记录 2
```

合并后仍是一条 `M1 → TF-A`，同时在证据字段中保存两条来源。去重键是 **Motif_ID + MSU7 gene_name**，不会按 Motif_ID 单独去重。

## 四个脚本分别做什么

### Step 01：提取 CIS-BP 记录

脚本：`01_extract_CISBP_motif_TF_records.py`

从 `TF_Information_all_motifs_plus.txt` 中保留 `TF_Status=D` 或 `I` 且具有 Motif_ID 的记录。它还没有把 TF 转换成 MSU7 ID。

主要输出：

```text
work/01_motif_TF_records.tsv
```

### Step 02：映射到 MSU7，并保留全部候选

脚本：`02_map_CISBP_TFs_to_MSU7.py`

它同时完成两件事：

1. 用原始 LOC_Os ID 或 RAP–MSU 对照表把 CIS-BP TF 转换为 `LOC-Os...`。
2. 一个 RAP ID 对应多个 MSU7 locus 时，直接展开为多行并全部保留。

主要输出：

```text
work/02_TF_to_MSU7_all_candidates.tsv
work/02_motif_TF_all_candidates.tsv
work/02_unresolved_TFs.tsv
```

不再运行旧的 `03_expand_all_MSU7_candidates.py`。

### Step 03：精确去重并检查 PWM

脚本：`03_check_CISBP_motifs_and_PWM.py`

按 `Motif_ID + gene_name` 合并完全相同的关系，汇总证据，并确认每个实际使用的 motif 恰好有一个 PWM 文件。

主要输出：

```text
work/03_motif_TF_unique.tsv
work/03_motif_TF_unique_all.tsv
work/03_motifs_list.txt
work/03_motif_supported_TF_list.txt
work/03_PWM_inventory.tsv
work/03_excluded_motifs.tsv
```

其中 `03_motif_TF_unique_all.tsv` 保留检查前的全部关系；只有表头、没有任何 PWM 数值行的 motif 会记录在 `03_excluded_motifs.tsv`，不会进入 Step 04。

### Step 04：生成 cisTarget / pySCENIC 最终输入

脚本：`04_build_CISBP_cb_and_annotations.py`

把 CIS-BP PWM 转换成 Cluster-Buster `.cb`，并生成与其 ID 一致的 motif 列表和 pySCENIC 注释表。

主要输出位于：

```text
final/
├── motifs_cb_format/
├── motifs_list.txt
├── motif_supported_TF_list.txt
├── motif_annotations.tbl
├── motif_TF_relationships.tsv
└── motif_source_manifest.tsv
```

## 运行顺序

```bash
python3 01_extract_CISBP_motif_TF_records.py
python3 02_map_CISBP_TFs_to_MSU7.py
python3 03_check_CISBP_motifs_and_PWM.py
python3 04_build_CISBP_cb_and_annotations.py
```

如果 Step 01 的输出已经存在且原始 CIS-BP 文件没有改变，可以从 Step 02 开始重新运行。
