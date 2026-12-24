# 水稻 SCENIC：流程脑图与脚本索引

整理日期：2026-09-30。本文件与当前主线代码一起保存在 SCENIC_workflow 中。依据是本机保存的代码、README，以及你此前贴出的服务器命令和输出。

浏览器版：[SCENIC 流程与脚本导航（离线 HTML）](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/docs/SCENIC_流程与脚本导航.html)。包含可点击脑图、按文件夹展开的脚本说明、服务器路径复制和打印功能。

这份索引整理的是后来采用的 **metacell + CIS-BP 3.10 / PlantTFDB v5 合并参考库**。最初的 PlantTFDB 版本放在最后回顾。箭头表示输入依赖；脚本存在、任务提交和结果成功生成是不同状态。

服务器脚本总目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/
```

本机保存的脚本总目录：

```text
/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/
```

## 总体脑图

按脚本所在文件夹组织脑图：`combined_reference_steps` 包含合并和建库的全部五步；`metacell_steps` 包含表达输入、正式计算和结果汇总。基因序列是合并建库第 5 步需要的独立输入。

```mermaid
flowchart TB
    C["CIS-BP 3.10 水稻物种包<br/>cisbp_steps：01 → 04"] --> M
    P["PlantTFDB v5 水稻文件<br/>planttfdb_steps：01 → 04"] --> M
    G["MSU7 基因组 FASTA 和 GTF"] --> T["提取 TSS 上下游序列<br/>prepare_gene_tss_fasta.py"]
    subgraph COM["combined_reference_steps：合并与建库"]
        M["01 检查 → 02 比较 → 03 合并 → 04 验证"] --> D["05 建立排名库<br/>05_build_combined_cisTarget_rankings.slurm"]
    end
    T --> D
    O["Step14 的 8 个器官对象<br/>annotated_list.rds"] --> E
    subgraph MC["metacell_steps：表达输入、计算与汇总"]
        E["01_prepare_metacells.R<br/>内部调用 makeMetaCells.R"] --> R["02_run_pySCENIC_metacells.slurm<br/>GRNBoost2 → ctx → GMT → AUCell"]
        R --> S["03_summarize_regulons.py<br/>汇总 regulon 和 TF–target 关系"]
    end
    M --> E
    D --> E
    D --> R
    M --> R
```

`01_prepare_metacells.R` 读取合并注释表和排名库，过滤表达基因并准备 TF 名单。因此当前保存的完整表达导出脚本依赖已经准备好的合并参考库。

## 每一步具体用哪个文件

### A. 基因调控区序列

脚本：[prepare_gene_tss_fasta.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/prepare_gene_tss_fasta.py)。

输入为 MSU7 基因组和 GTF；输出为 `Rice_gene_tss_updown3k.fasta`。你曾检查到 55,986 条基因序列。这份序列后来继续用于合并 motif 库的扫描。

### B. CIS-BP：提取关系、映射 MSU7、检查矩阵、转换格式

目录：[cisbp_steps](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/cisbp_steps)。按编号顺序：

1. [01_extract_CISBP_motif_TF_records.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/cisbp_steps/01_extract_CISBP_motif_TF_records.py)：从物种包提取有 motif 的 TF–motif 关系并保留证据来源。
2. [02_map_CISBP_TFs_to_MSU7.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/cisbp_steps/02_map_CISBP_TFs_to_MSU7.py)：用 RAP–MSU 对照表和 MSU7 GTF 转换基因 ID；当前版本已经纳入一对多的全部有效候选。
3. [03_check_CISBP_motifs_and_PWM.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/cisbp_steps/03_check_CISBP_motifs_and_PWM.py)：合并完全相同的 motif–MSU7 TF 关系，并检查 PWM 文件对应情况。
4. [04_build_CISBP_cb_and_annotations.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/cisbp_steps/04_build_CISBP_cb_and_annotations.py)：将可用矩阵转换为 `.cb`，生成 motif 列表、TF 列表、注释表和来源审计。

输入目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/CISBP_3.10_rice/original/`。

输出目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/CISBP_3.10_rice/final/`。

你此前运行报告的最终结果：**1,296 个有效 motif、738 个 MSU7 TF、10,378 条 motif–TF 注释**。

历史名称对应：你早期单独运行过 `03_expand_all_MSU7_candidates.py`，后来按你的要求合入现在的第 2 步；早期 `04_deduplicate_and_check_CISBP_inputs.py` 的工作归入现在的第 3 步。因此当前四步的编号和最早终端记录不完全相同。

### C. PlantTFDB：提取关系、提取矩阵、检查 MSU7、转换格式

目录：[planttfdb_steps](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/planttfdb_steps)。按编号顺序：

1. [01_extract_PlantTFDB_motif_TF_records.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/planttfdb_steps/01_extract_PlantTFDB_motif_TF_records.py)：提取 motif–TF 关系与全部候选 TF catalog。
2. [02_extract_PlantTFDB_motif_matrices.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/planttfdb_steps/02_extract_PlantTFDB_motif_matrices.py)：解析 MEME 矩阵，核对共用 Matrix_id 的矩阵是否一致。
3. [03_check_PlantTFDB_MSU7_inputs.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/planttfdb_steps/03_check_PlantTFDB_MSU7_inputs.py)：核对 MSU7 基因和矩阵，整理唯一 motif–TF 关系。
4. [04_build_PlantTFDB_cb_and_annotations.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/planttfdb_steps/04_build_PlantTFDB_cb_and_annotations.py)：生成 `.cb`、motif 列表、TF 列表和注释表。

原始输入包括 `Osj_TF_list.txt.gz`、`Osj_TF_binding_motifs.meme.gz`、`Osj_TF_binding_motifs_information.txt`。

输出目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/PlantTFDB_v5_rice/final/`。

你此前运行报告的最终结果：**259 个唯一 motif、269 个有 motif 支持的 TF、269 条 motif–TF 注释**。全部候选 TF catalog 为 1,862 个基因；它与有 motif 支持的 TF 列表用途不同。

### D. 两库合并，并建立新的 cisTarget 排名库

目录：[combined_reference_steps](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/combined_reference_steps)。按编号顺序：

1. [01_check_CISBP_PlantTFDB_finals.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/combined_reference_steps/01_check_CISBP_PlantTFDB_finals.py)：读取两库 final 输出并检查输入。
2. [02_compare_CISBP_PlantTFDB_motifs.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/combined_reference_steps/02_compare_CISBP_PlantTFDB_motifs.py)：识别相同数学矩阵；反向互补矩阵按同一识别模型处理。
3. [03_build_CISBP_PlantTFDB_combined_reference.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/combined_reference_steps/03_build_CISBP_PlantTFDB_combined_reference.py)：统一 motif ID、合并对应关系并追踪来源。
4. [04_validate_CISBP_PlantTFDB_combined_reference.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/combined_reference_steps/04_validate_CISBP_PlantTFDB_combined_reference.py)：验证 `.cb`、列表、注释和来源记录一致。
5. [05_build_combined_cisTarget_rankings.slurm](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/combined_reference_steps/05_build_combined_cisTarget_rankings.slurm)：用合并 motif 扫描 TSS 序列，调用 `create_cistarget_motif_databases.py` 建立排名库；内部也调用第 4 步验证脚本。

当前合并库建库脚本使用 `-g '^'` 直接生成 genes 类型排名库，所以这条主线不需要再接早期的 `Step23_1_Convert_region_rankings_to_genes.py`。

你此前报告第 4 步验证通过：**1,403 个 motif、10,498 条 motif–TF 关系、804 个有 motif 支持的 MSU7 TF**。候选 TF 并集为 1,892 个。你也贴过新库扫描日志；最后是否成功完成建库，要以对应任务完成记录为准。

供后续 ctx 使用的文件：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/Combined_CISBP310_PlantTFDBv5_rice/final/motif_annotations.tbl
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/Combined_CISBP310_PlantTFDBv5_rice/cistarget_db/Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather
```

### E. metacell_steps：表达输入、正式计算和结果汇总

这个文件夹内依次使用 `01_prepare_metacells.R`、`02_run_pySCENIC_metacells.slurm`、`03_summarize_regulons.py`。`makeMetaCells.R` 和 `regulon2gmt.py` 分别由主脚本内部调用。

#### 第 1 步：表达矩阵，8 个器官分别制作 metacell

主脚本：[01_prepare_metacells.R](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/metacell_steps/01_prepare_metacells.R)。它在内部调用 [makeMetaCells.R](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/metacell_steps/makeMetaCells.R)。

输入：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds
```

当前保存的代码按器官聚类，将同组细胞的 RNA counts 相加。随后保留至少在 5 个 metacell 中检出、且在排名库中存在的基因，导出表达输入。它当前使用 PCA 1:20；这与最早手动 R 代码的 UMAP 1:2 参数不同，不能把两个版本的参数混为一谈。

输出目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/input_metacells/`。

```text
00-1.mc.mat.rds
00-1.mc.metadata.csv
00-2.mc_mat_for_step1.loom
Rice_motif_supported_TFs.txt
```

当前真正交给 GRNBoost2 的是 `Rice_motif_supported_TFs.txt`：从合并注释中的 804 个 motif 支持 TF 出发，再与过滤后的表达基因取交集。当前脚本没有使用 1,892 个全部候选 TF 并集作为 GRN 输入。

#### 第 2 步：正式 pySCENIC；第 3 步：结果汇总

主脚本：[02_run_pySCENIC_metacells.slurm](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/metacell_steps/02_run_pySCENIC_metacells.slurm)。内部依次执行：

```mermaid
flowchart TB
    R["02_run_pySCENIC_metacells.slurm"] --> G["pyscenic grn<br/>生成 TF–target 邻接表"]
    G --> C["pyscenic ctx<br/>结合 rankings 和 annotations 标准剪枝"]
    C --> X["regulon2gmt.py<br/>转换 GMT / TXT，保留至少 10 个 target"]
    X --> A["pyscenic aucell<br/>计算 metacell × regulon 活性"]
    C --> S["另行运行 03_summarize_regulons.py<br/>导出 regulon 汇总和 TF–target 配对"]
```

`regulon2gmt.py` 是主脚本内部调用的文件；GRN、ctx、AUCell 的命令都写在这个 Slurm 脚本中。当前 AUCell 命令读取 ctx 的完整结果，GMT 中“至少 10 个 target”的过滤不会自动应用到 AUCell。

结果目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/results_metacells/`。

```text
01_GRNBoost2_adjacencies.tsv
02_ctx_regulons.tsv
02_ctx.regulons.gmt
02_ctx.regulons.txt
03_metacells_regulon_AUC.csv
```

汇总脚本：[03_summarize_regulons.py](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/scripts/metacell_steps/03_summarize_regulons.py)。输出：

```text
04_regulon_summary.tsv
04_regulon_TF_target_pairs.tsv
```

你最后贴出的运行状态：`01_GRNBoost2_adjacencies.tsv` 和 `02_ctx_regulons.tsv` 均为 0 字节。那次运行没有有效的新 regulon 结果，汇总脚本因此无法继续。空 GRN 的具体根因尚未被日志证实。当前本机 Slurm 脚本已经删除旧版的 `--sparse` 并添加空 GRN 停止检查；本机代码内容不能直接当作当时提交版本的证据。

## 最早那一版放在哪里

你最早实际启动 pySCENIC 时运行的是：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/01_run_pyscenic_singularity.sh
```

它用的是最初 PlantTFDB 269 motif 参考库、1,862 个候选 TF，以及手工 R 代码生成的 metacell loom。最初 R 代码调用 `/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/R/makeMetaCells.R`，没有证据确认当时整段 R 代码独立保存成哪个主脚本。

你明确运行过的早期参考检查/转换工具还包括：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23_0_Check_reference.py
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23_1_Convert_region_rankings_to_genes.py
```

历史结果为：

- `01-step1_adj.tsv`：GRN 邻接表，服务器目录清单显示约 836 MB。
- `01-step2_reg.tsv`：标准剪枝结果，曾检查到 17 个 regulon。
- 后来同名 shell 加入 `--no_pruning`，生成 `01-step2_reg_no_pruning.tsv`；日志显示 1,663 个 regulon。它与标准剪枝结果的解释不同。
- `01-step3_aucell_no_pruning.loom` 写入失败；目录里的约 67 MB 文件不能作为完整成功结果。

NMF、Sketch 抽样、JASPAR、单细胞 LogNormalize 路线都曾讨论或保存过脚本；最后这条 metacell + 两库合并主线没有纳入它们。作者原始 `09.Construction_gene_regulatory_networks_with_PySCENIC.sh` 是参考代码，不能据此认定你直接运行过作者服务器路径中的文件。
