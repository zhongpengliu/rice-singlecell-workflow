# 作者 `Rice_plantTFDB_TF_list.txt` 公开性核查

核查日期：2026-09-19  
论文：Wang et al., *A single-cell multi-omics atlas of rice*, Nature (2025), DOI `10.1038/s41586-025-09251-0`

## 结论

作者分析时**确实使用过**一个名为 `Rice_plantTFDB_TF_list.txt` 的文件，因为公开的 pySCENIC 脚本把它作为 `pyscenic grn` 的 TF 输入。但是，截至本次核查，这个文件本身没有出现在作者公开的 GitHub/Zenodo 代码包、Nature 附件、GEO 附件或 GitHub 发布资产中。

因此，目前不能从作者公开文件直接证明该名单究竟有 1,862、269 或其他数量的 TF，也不能声称本项目重建的 1,862 行文件与作者文件逐字节相同。

最有依据的重建方案是：从论文指定的 PlantTFDB v5.0 日本晴水稻 TF 表取得 `Gene_ID`，去除转录本重复后得到 1,862 个基因位点。这个结果很可能接近作者用于 GRNBoost2 的完整候选 TF 名单，但仍属于**可复现重建**，不是找回的作者原文件。

## 已核查的公开来源

### 1. 作者 GitHub 仓库及完整 Git 历史

- 官方仓库：<https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice>
- pySCENIC 脚本：<https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/v1.0/09.Construction_gene_regulatory_networks_with_PySCENIC.sh>
- 脚本引用的是作者服务器上的绝对路径：

  ```text
  /data2/lidongwei/work/work_scMultiome/part_scenic/allTissue/planTFDB_motif/input/motif_data/Rice_plantTFDB_TF_list.txt
  ```

- 完整克隆后核查全部可达 Git 对象和 32 个提交：仓库只有 `master` 分支和 `v1.0` 标签；历史中没有名为 `Rice_plantTFDB_TF_list.txt` 的已提交或删除文件，也没有相关 Git LFS 指针。
- GitHub `v1.0` release 没有额外 assets：<https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/releases/tag/v1.0>
- 唯一公开 issue 与 TF 名单无关：<https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/issues/1>

这说明“脚本引用了该路径”只能证明作者计算环境中存在该文件，不能证明文件已经随代码公开。

### 2. 论文指定的 Zenodo 代码档案

- Nature 论文的 Code availability 指向 Zenodo：<https://doi.org/10.5281/zenodo.15501781>
- Zenodo API 记录：<https://zenodo.org/api/records/15501781>
- 记录中只有一个 7,752,015 字节的代码压缩包，MD5 为 `ead18feb342b69f9b64bf169a30afc08`；压缩包内容与 GitHub v1.0 代码快照一致，不含 TF 名单、motif 注释表或 cisTarget 数据库。

### 3. Nature 正文、补充表和 Source Data

- 官方论文页：<https://www.nature.com/articles/s41586-025-09251-0>
- Data availability 明确写明水稻 TF motif 来自 PlantTFDB v5.0；Code availability 只链接 Zenodo 代码档案。
- Supplementary Tables 官方压缩包含 Supplementary Tables 1–12 和一个说明文档，没有 `Rice_plantTFDB_TF_list.txt`：<https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-025-09251-0/MediaObjects/41586_2025_9251_MOESM3_ESM.zip>
- Supplementary Table 4 是 54 个细胞类型的富集 TF 结果，Supplementary Table 5 是 motif 富集与 TF 表达相关性，二者都不是 GRNBoost2 的完整输入 TF 名单。
- Nature 提供的 Source Data 是图 2–5、Extended Data Fig. 5–7 对应的 XLSX，也没有该名单。

### 4. NCBI GEO

- 主数据集 GSE232863：<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232863>
- 官方附件目录：<https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232863/suppl/>
- 该目录只有 `GSE232863_RAW.tar`、`GSE232863_scRNA_omics.Rds` 和 `filelist.txt`；没有 TF 名单。
- 同时核查了论文列出的 GSE273875 和 GSE245410，未发现该 TF 名单：
  - <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273875>
  - <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245410>

## 能否判断作者最开始使用 1,862 个还是 269 个 TF？

公开证据只能确定作者向 `pyscenic grn` 传入了 `Rice_plantTFDB_TF_list.txt`，并向 `pyscenic ctx` 传入了另一个文件 `rice_plantTFDB_motif.tbl`。这两个文件承担不同作用：

```text
Rice_plantTFDB_TF_list.txt
    └─ GRNBoost2 的候选调控 TF 名单

rice_plantTFDB_motif.tbl
    └─ cisTarget 阶段的 motif–TF 注释
```

所以不能因为当前重建的 motif 表只有 269 个 TF，就断言作者的 GRN 输入也只有 269 个 TF。文件名和流程结构反而更符合“完整 PlantTFDB 水稻 TF 名单用于 GRN、较小的有 motif TF 集合用于 ctx”的做法。

PlantTFDB v5.0 日本晴水稻 TF 下载文件：<https://planttfdb.gao-lab.org/download/TF_list/Osj_TF_list.txt.gz>

本项目下载并核对的该表包含：

- 2,408 条 TF 记录；
- 1,862 个不同的 `Gene_ID`；
- 本项目按 `Gene_ID` 去重并转换为表达矩阵使用的 `LOC-Os...` 格式后，生成了 1,862 行候选 TF 文件。

本项目的重建说明见：

- `rice_analysis_2026/author_obj_pipeline/reference/pyscenic_rice/README_TF_list.md`
- `rice_analysis_2026/author_obj_pipeline/reference/pyscenic_rice/Rice_plantTFDB_TF_list.txt`

## 对“主刊 Nature 应该公开”的准确理解

论文公开了正文、补充表、Source Data、GEO 数据和 Zenodo 代码，但并不意味着作者服务器上的每个中间参考文件都已随稿件上传。这里存在明确的复现缺口：代码引用了 TF 名单、motif 注释表和 cisTarget 数据库的私有绝对路径，而公开档案没有包含这些文件。

如需确定作者原始文件的精确行数和内容，剩余的可靠途径是通过 GitHub issue或论文通讯作者索取；在得到原文件前，应把 1,862 行文件标记为“依据 PlantTFDB v5.0 重建”，不能标记为“作者原始文件”。
