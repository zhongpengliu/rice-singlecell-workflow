# CIS-BP 3.10 水稻 motif 整理

本目录只处理 CIS-BP 3.10，不负责合并 PlantTFDB 或 JASPAR。

## 数据目录

服务器上的 CIS-BP 数据目录为：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/CISBP_3.10_rice/
├── original/   官方下载文件，不修改
├── work/       Step 01–03 中间结果
└── final/      Step 04 标准化结果，供后续两库合并使用
```

## 四个步骤

```text
01 提取具有 motif 的 CIS-BP TF–motif 记录
             ↓
02 转换为 MSU7；一对多时保留全部候选
             ↓
03 合并完全相同的 motif–MSU7 TF 关系并检查 PWM
             ↓
04 生成标准化 final/ 目录
```

运行顺序：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/01_extract_CISBP_motif_TF_records.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/02_map_CISBP_TFs_to_MSU7.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/03_check_CISBP_motifs_and_PWM.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/04_build_CISBP_cb_and_annotations.py
```

## 每一步的主要输出

### Step 01

```text
work/01_motif_TF_records.tsv
work/01_summary.txt
```

### Step 02

```text
work/02_TF_to_MSU7_all_candidates.tsv
work/02_motif_TF_all_candidates.tsv
work/02_unresolved_TFs.tsv
work/02_summary.txt
```

### Step 03

```text
work/03_motif_TF_unique.tsv
work/03_motif_TF_unique_all.tsv
work/03_motifs_list.txt
work/03_motif_supported_TF_list.txt
work/03_PWM_inventory.tsv
work/03_excluded_motifs.tsv
work/03_summary.txt
```

Step 03 只合并 `Motif_ID + MSU7 gene_name` 完全相同的记录，并汇总其证据。一个 motif 对应多个不同 MSU7 TF 时全部保留。只有表头、没有任何数值位置的空 PWM 无法用于 DNA 扫描，会记录在 `03_excluded_motifs.tsv` 并从 Step 04 输入中排除；原始文件不会删除。

### Step 04

```text
final/
├── motifs_cb_format/
├── motifs_list.txt
├── motif_supported_TF_list.txt
├── motif_annotations.tbl
├── motif_TF_relationships.tsv
├── motif_source_manifest.tsv
├── conversion_audit.tsv
└── summary.txt
```

本流程合并 PlantTFDB 和 CIS-BP 时，只读取 `final/`，不读取 `original/` 和 `work/`。

## 文件用途

- `motifs_cb_format/`：cisTarget 建库扫描使用的 motif 矩阵。
- `motifs_list.txt`：参与扫描的 motif ID。
- `motif_supported_TF_list.txt`：具有 CIS-BP motif 注释的 MSU7 TF。
- `motif_annotations.tbl`：pySCENIC `ctx` 使用的 motif–TF 注释。
- `motif_TF_relationships.tsv`：包含原始 CIS-BP TF_ID 和证据的完整关系表。
- `motif_source_manifest.tsv`：每个最终 motif 的原始 ID、版本、证据和文件来源。
- `conversion_audit.tsv`：PWM 转换成 `.cb` 的审计信息。
- `summary.txt`：最终 motif、TF 和注释关系数量。
