# Nature 水稻单细胞多组学图谱：聚类参数官方资料核查

核查日期：2026-09-07  
论文：Wang et al., *A single-cell multi-omics atlas of rice*, Nature (2025), DOI: 10.1038/s41586-025-09251-0

## 结论

官方资料公布了若干 `resolution`，但没有公布“当前 11 个组织/时期分别对应一个最终 resolution”的清单。

能够确认的两个主图谱相关数值作用于不同分析对象：

- `resolution = 0.5`：GEO 对原八器官样本的说明中，用于**所有 scRNA 样本整合后的 integrated assay 的 SNN 聚类**。
- `resolution = 0.1`：论文 Zenodo/GitHub 的脚本 04 中，用于**合并 RNA+ATAC 后的全局 WNN 图的 `wsnn` 聚类**。

两者都不是“Culm、Root、SP3 等 11 组各自的最佳 resolution”。

作者确实写明：每个样本先在 `0.1–2.0` 范围用 Clustree 检查，再为每个样本选择合适的值；但公开的论文、附件、GEO 元数据和冻结代码都没有列出这些逐样本最终值。

## 为什么容易产生矛盾

公开资料保留了至少两版流程描述：

1. GEO 样本元数据使用 Seurat v4.3.0，描述了 SCTransform、FindIntegrationAnchors、IntegrateData，以及 integrated assay 的 `resolution = 0.5`。
2. 最终 Nature Methods 使用 Seurat v5.1.0，描述的是所有对象 `merge` 后，对 RNA 和 ATAC 分别运行 Harmony，再构建 WNN；主图谱 Methods 没有写 `FindClusters` 或 resolution。
3. Zenodo v1.0 冻结代码在全局 `wsnn` 上写了 `resolution = 0.1`，但后续脚本重新运行 Harmony/WNN 后没有重新聚类，而是直接使用此前生成的 `cluster_names`。

因此，不能把 GEO 的 0.5、脚本 04 的 0.1 和每个样本人工挑选的 resolution 当成同一个参数。

如果目标是模仿最终发表的 Nature Methods，应以 Seurat v5.1.0 的 `NormalizeData → FindVariableFeatures → ScaleData → RunPCA` 为准。GEO 中的 SCTransform 是另一版处理流程的记录，不应与最终论文的标准 LogNormalize 流程混在同一条分析链中。

## 各分析层级的官方证据

### 1. 单个样本层级

GEO 的原八器官样本处理说明写明：

- 过滤少于 500 个基因或少于 1,000 UMI 的细胞；
- 使用 2,000 个高变基因；
- 根据 elbow plot 选前 20 个 PC；
- 用 Clustree 检查 `0.1–2.0`；
- 为每个样本分别选择合适的 resolution。

问题在于，GEO 只描述了选择过程，没有给出每个样本最后选择的数值。

作者脚本 02 与此相呼应：它循环运行 `seq(0.1, 2, 0.2)`，实际得到 `0.1, 0.3, ..., 1.9`，生成 Clustree，随后写着 `stop to select suitable resolution`。代码中没有自动选择，也没有逐样本的人工选择映射。

脚本保存的 `data.1.9.Rdata` 只是因为循环变量 `i` 最终等于 1.9。对象内保留多个 resolution 列，但默认 `seurat_clusters` 是最后一次运行的 1.9。这个文件名不能证明 1.9 是作者认可的最佳值。

### 2. Rep1 与 Rep2 合并后的组织/时期层级

作者脚本 03 合并同一组织的重复，然后运行 ScaleData、FindVariableFeatures、RunPCA 和 RunUMAP。公开脚本没有在这些合并对象上重新运行 FindNeighbors 或 FindClusters，也没有列出每个组织/时期的 resolution。

脚本还引用了未在公开代码中创建的 `allmerge.list` 和 `cluster_name`。因此，“合并重复后如何形成最终 cluster_name”这一段人工注释流程没有完整公开。

当前项目里的 `group_list` 是为了补齐这一缺口而设计的 RNA-only 工作流：每组把 Rep1、Rep2 放进共同空间，再生成多个候选 cluster。它合理且便于作者 marker 注释，但不是作者公开脚本中逐行完整出现的原步骤。

### 3. 所有 scRNA 样本整合层级

GEO 明确描述：各样本合为一个对象，SCTransform 后运行 FindIntegrationAnchors（`dims = 1:20`）和 IntegrateData，再对 integrated assay 运行 ScaleData、RunPCA、UMAP、SNN，最后 `resolution = 0.5`。

这个 0.5 是官方值，但适用对象是全样本 integrated RNA 对象，不是 11 个 `group_list` 元素各自的值。

而且这段说明出现在原八器官的 GSM 条目中；新增的 SP3、SP4、SP6 条目只保留 CellRanger ARC 等简短处理说明，没有重复写 Clustree 或 0.5。因此不能声称 0.5 已由官方明确验证适用于新增三时期。

### 4. 全局 RNA+ATAC WNN 层级

Zenodo v1.0 与 GitHub v1.0 是同一提交 `6020ed1525997a3aff964c521caec6c4a2f67ca4`。脚本 04 在 `wsnn` 图上调用：

```r
FindClusters(
    obj,
    graph.name = "wsnn",
    algorithm = 3,
    resolution = 0.1
)
```

这是冻结代码里唯一与主图谱全局 WNN 直接相关的明确 resolution。

但后续脚本 05 对 RNA 和 ATAC 重新运行 Harmony，重新构建 WNN 后没有再次调用 FindClusters，而是绘制预先存在的 `cluster_names`。公开代码没有展示这些 `cluster_names` 的完整生成过程，且脚本 04 写入的是 `$cluster`，脚本 05 读取的是 `$cluster_names`。所以 0.1 可以称为“作者公开代码中的全局 wsnn 参数”，不能无条件称为“最终 56 个 cluster 的唯一确定参数”。

## 论文中的八器官与当前 11 组不是同一个分析层级

论文主图谱的 116,564 个细胞来自八个器官，并报告 56 个 cluster、54 个已注释 cluster。SP3、SP4、SP6 是后来加入的穗发育时期，与原八器官中的 SP8 一起用于四时期 panicle 分析。

因此，当前 11 组实际包含：原八器官/时期组，加上 SP3、SP4、SP6 三组。论文没有把这 11 组分别作为 11 个最终图谱并公布各自 resolution。

GEO 中一个 multiome 文库被分别登记为 scRNA 和 scATAC 两个 GSM，所以 11 组 × 2 个重复 = 22 个文库，对应 44 个 GSM 记录。

## 其它 resolution 不能移用到主图谱

- Nature Methods 中的 `resolution = 0.2` 属于 WT 与 `osltpl120` 根部的独立 scRNA 实验。
- 脚本 11 的 0.3、0.5 属于 Leaf 与 Flag Leaf 的专门比较/子集分析。
- 脚本 15 的 0.8、0.5 属于 LTPL120 根部实验。

这些值都不能当作当前 11 组的最终参数。

## 对当前 Step 14/15 的直接建议

如果目标是先用作者 marker 注释当前 RNA 数据，继续保留 `group_list` 是合适的。每个元素代表一个组织或时期的 Rep1+Rep2；在每组内比较候选 resolution，并以 marker 的特异性、两个重复的共同贡献、cluster 稳定性和小群是否有生物学证据来定值。

当前 Step 14 使用 `NormalizeData → FindVariableFeatures → ScaleData → RunPCA`，与最终 Nature Methods 和作者脚本 02、04 的 RNA 处理方式一致，不需要改成 SCTransform。

0.5 可以保留在待检查的候选范围内，但它来自 GEO 的 SCT integrated RNA 图。resolution 依赖具体细胞集合、降维结果和邻居图，因此不能把 0.5 直接解释成当前 LogNormalize 组内对象的官方起始值，更不能写成“作者给出的该组织最佳值”。

如果目标是严格复现论文主图谱，则应建立全局 RNA+ATAC Harmony/WNN 对象，并把脚本中的 0.1 作为公开实现依据，同时记录公开代码缺失 `cluster_names` 生成链这一限制。

如果目标是严格复现四时期穗发育分析，应只整合 SP3、SP4、SP6、SP8；官方资料没有公布该四时期对象的 FindClusters resolution。

## 已核查的官方资料

- [Nature 正文与 Methods](https://www.nature.com/articles/s41586-025-09251-0)
- [GEO GSE232863](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232863)
- [GEO 示例样本 GSM7384994：包含 Clustree 与 resolution 0.5 的完整处理说明](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7384994)
- [GEO family SOFT：可逐条核查 44 个 GSM](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232863/soft/GSE232863_family.soft.gz)
- [Zenodo：Single Cell Multiomics in Rice v1.0](https://zenodo.org/records/15501781)
- [Zenodo：Rice Root Cell Type Prediction Tool v1.0](https://zenodo.org/records/15501779)（用于根细胞类型预测模型，不含主图谱聚类 resolution）
- [GitHub v1.0 脚本 02：扫描 resolution 与人工停止点](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/v1.0/02.QC_removes_doublet_cells_and_determines_resolution.R#L85-L98)
- [GitHub v1.0 脚本 03：合并重复后未重新聚类](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/v1.0/03.Merging_duplicate_samples_within_the_same_tissue.R#L36-L54)
- [GitHub v1.0 脚本 04：全局 wsnn resolution 0.1](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/v1.0/04.Integration_based_on_ATAC_and_RNA_data.R#L88-L93)
- Nature Supplementary Information、Reporting Summary、Supplementary Tables 1–12 及 legends、各 Source Data 工作簿
- 作者在线图谱下载页与 UMAP 文件

上述 Nature 附件中没有发现逐样本或逐组织 resolution 清单。

## 尚可进行的最终核验

GEO 提供了约 5.52 GB 的 `GSE232863_scRNA_omics.Rds`。Seurat 对象的 `commands` 槽有可能保留实际运行过的 `FindClusters` 调用；若作者保存对象前没有清理该槽，可以从中恢复更多参数。由于文件使用 gzip 压缩，无法通过只下载文件尾部读取该槽，必须完整下载并在有足够内存的 Linux 环境中载入。

即使该 RDS 中存在 0.5 的命令记录，它更可能对应全局 integrated RNA 对象；是否能恢复每个样本的人工选择值，取决于对象是否保留了各自的元数据列或命令历史。
