# PlantTFDB v5 日本晴水稻 motif 整理

本目录只整理 PlantTFDB v5 的日本晴水稻数据。本流程合并 CIS-BP 与
PlantTFDB 时，只读取本流程的 `final/`。

## 目录结构

服务器目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/PlantTFDB_v5_rice/
├── original/   PlantTFDB 官网下载的三个原始文件
├── work/       Step 01–03 中间结果
└── final/      Step 04 标准化结果
```

`original/` 需要包含：

```text
Osj_TF_binding_motifs_information.txt
Osj_TF_binding_motifs.meme.gz
Osj_TF_list.txt.gz
```

## 四个步骤

```text
01 提取 TF–motif 关系和全部 TF 目录
                  ↓
02 从 MEME 提取概率矩阵，并核对共用 Matrix_id
                  ↓
03 检查 MSU7 GTF、关系和矩阵是否一致
                  ↓
04 生成标准化 final/ 目录
```

运行：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/01_extract_PlantTFDB_motif_TF_records.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/02_extract_PlantTFDB_motif_matrices.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/03_check_PlantTFDB_MSU7_inputs.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/04_build_PlantTFDB_cb_and_annotations.py
```

脚本默认使用服务器路径。若在其他目录测试，可给每一步传入：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/01_extract_PlantTFDB_motif_TF_records.py --root /其他目录/PlantTFDB_v5_rice
```

Step 03 还可以用 `--gtf` 指定 MSU7 GTF。

## 为什么 269 条记录只生成 259 个 `.cb`

PlantTFDB 信息表和 MEME 文件含 269 条 TF–motif 记录，但只有 259 个不同
`Matrix_id`。有 10 个 `Matrix_id` 各分配给两个 TF。检查显示，每个共用
`Matrix_id` 的概率矩阵完全相同。

因此最终结构是：

```text
259 个不同 motif 数学模型 → 259 个 .cb 文件
269 条 motif–TF 关系       → 269 行 annotations.tbl
```

这没有删除一个 motif 对多个 TF 的关系，只是避免用同一数学矩阵重复扫描
DNA。例子：一个 `Matrix_id` 同时注释给 TF1 和 TF2 时，建库只扫描一次，
`motif_annotations.tbl` 中仍分别保存 `motif→TF1` 和 `motif→TF2` 两行。

## 证据分类

- `rice_direct`：`Datasource` 为 `PMID:...`，当前有 12 条。
- `cross_species_transfer`：`Datasource_ID` 写明 `transfer from ...`，当前有
  257 条。

两类都会进入全集，但证据类别保存在关系表、注释描述和来源清单中。

## Step 04 标准输出

```text
final/
├── motifs_cb_format/             259 个 Cluster-Buster motif
├── motifs_list.txt               参与 DNA 扫描的 motif ID
├── motif_supported_TF_list.txt   具有 motif 支持的 MSU7 TF
├── all_TF_catalog_MSU7.txt       PlantTFDB 全部候选 MSU7 TF
├── motif_annotations.tbl         pySCENIC ctx 的 motif→TF 注释
├── motif_TF_relationships.tsv    完整关系与证据
├── motif_source_manifest.tsv     每个 motif 的来源和 TF 数
├── conversion_audit.tsv          概率矩阵转 .cb 的审计信息
└── summary.txt                   最终数量
```

`all_TF_catalog_MSU7.txt` 与 `motif_supported_TF_list.txt` 含义不同：前者是
PlantTFDB 收录的全部候选 TF，可用于 GRN 的 TF 候选集合；后者只包含当前
有 motif 注释的 TF，可用于检查 `ctx` 可验证的覆盖范围。
