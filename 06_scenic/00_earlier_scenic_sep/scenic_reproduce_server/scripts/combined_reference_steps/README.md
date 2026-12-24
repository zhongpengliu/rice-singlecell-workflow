# 合并 CIS-BP 3.10 与 PlantTFDB v5

本流程合并已经整理完成的两套 `final/`：

```text
CISBP_3.10_rice/final/
PlantTFDB_v5_rice/final/
```

不会重新解析原始 CIS-BP 或 PlantTFDB 文件。

## 合并原则

### 保留的关系

一个 motif 对应多个 TF、一个 TF 对应多个 motif 都是正常关系，全部保留。

### 合并的内容

只有 A/C/G/T 数学矩阵完全相同的 motif 才共用一个最终 `.cb`。反向互补
矩阵也属于同一 DNA 识别模型。即使两个 motif 共用一个 `.cb`，它们来自
两个数据库的 TF 注释和证据仍保存在审计表中。

```text
CISBP motif-A ─┐
                ├─ 数学矩阵相同 → RiceCombined_<hash>.cb
Plant motif-B ─┘                         │
                                        ├─ TF1 注释
                                        ├─ TF2 注释
                                        └─ 两个数据库的来源证据
```

## 五个步骤：01–04 整理，05 建库

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/01_check_CISBP_PlantTFDB_finals.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/02_compare_CISBP_PlantTFDB_motifs.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/03_build_CISBP_PlantTFDB_combined_reference.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/04_validate_CISBP_PlantTFDB_combined_reference.py
```

验证通过后提交合并库建库任务：

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/05_build_combined_cisTarget_rankings.slurm
```

Step 05 使用水稻 TSS ±3 kb FASTA 和合并后的 motif 重新计算 scores 与
rankings。它不会覆盖旧的 PlantTFDB 或 CIS-BP 数据库。

默认输出目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/
Combined_CISBP310_PlantTFDBv5_rice/
├── work/
└── final/
```

## 最终文件

```text
final/
├── motifs_cb_format/                  合并后的唯一 motif 数学矩阵
├── motifs_list.txt                    cisTarget 建库 motif 列表
├── motif_annotations.tbl              pySCENIC ctx 注释表
├── motif_supported_TF_list.txt        有 motif 注释的 TF
├── all_candidate_TF_list.txt          GRN 候选 TF 并集
├── motif_source_manifest.tsv          每个 combined motif 的来源
├── source_motif_to_combined_motif.tsv 原始 motif 到 combined motif 的对照
├── source_motif_TF_relationships.tsv  未压缩的来源关系和证据
├── summary.txt
└── validation_report.txt
```

建库使用：

```text
motifs_cb_format/
motifs_list.txt
```

pySCENIC 使用：

```text
all_candidate_TF_list.txt   → 全部候选 TF 并集，供选择候选范围使用
motif_annotations.tbl      → pyscenic ctx --annotations_fname
```

当前 metacell 主线从 motif_annotations.tbl 提取有 motif 支持的 TF，再与过滤后的表达基因取交集，生成 input_metacells/Rice_motif_supported_TFs.txt 交给 GRNBoost2。

完成合并后需要用合并后的 `motifs_cb_format/` 和 `motifs_list.txt` 重新构建
新的 `genes_vs_motifs.rankings.feather`。旧的 269-motif PlantTFDB rankings
或 CIS-BP rankings 不能直接冒充合并后的 rankings。

新的主要排名库将保存在：

```text
Combined_CISBP310_PlantTFDBv5_rice/cistarget_db/
Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather
```
