# Seurat 中 RNA、SCT、PCA、UMAP 与聚类

本文用于解释当前水稻单细胞分析中最容易混淆的几个概念，并对应 Step 13 去双胞、Step 14 合并同组织重复、Step 15 使用作者 marker 注释的实际流程。

## 1. 先回答最关键的问题

下面的代码可以使用：

```r
seob <- RunPCA(seob, assay = "RNA")
```

但 `RNA` 不是“标准化方法”，也不表示数据一定已经标准化。`RNA` 是 Seurat 对象中的一个 **assay 名称**，用于存放基因表达数据。

在 Seurat v5 中，一个 RNA assay 通常包含多个 layer：

- `counts`：原始 UMI 计数；
- `data`：`NormalizeData()` 生成的标准化表达值；
- `scale.data`：`ScaleData()` 生成的中心化、缩放后数值；
- variable features：`FindVariableFeatures()` 选出的高变基因名单，它不是一个新的表达矩阵 layer。

`RunPCA(seob, assay = "RNA")` 通常使用 RNA assay 中的高变基因，并从 `scale.data` 读取这些基因的数值计算 PCA。因此，传统 RNA 路线中应先完成：

```r
seob <- NormalizeData(seob, assay = "RNA")
seob <- FindVariableFeatures(seob, assay = "RNA")
seob <- ScaleData(seob, assay = "RNA")
seob <- RunPCA(seob, assay = "RNA")
```

这里真正的数据传递关系是：

```text
RNA counts
    ├── NormalizeData ─────────────→ RNA data ──┐
    └── FindVariableFeatures ──────→ 高变基因名单 ─┤
                                                   ↓ ScaleData
RNA scale.data
    ↓ RunPCA
PCA 坐标
```

所以，更准确的说法是：**RNA assay 可以同时保存原始 counts、标准化 data 和缩放后的 scale.data；PCA 通常使用其中的 scale.data，而不是把“RNA”三个字当作标准化结果。**

## 2. 用“柜子和抽屉”理解 Seurat 对象

可以把一个 Seurat 对象理解成一个柜子：

```text
Seurat 对象 seob
├── RNA assay
│   ├── counts       原始 RNA UMI
│   ├── data         LogNormalize 结果
│   └── scale.data   ScaleData 结果
├── SCT assay（只有运行 SCTransform 后才有）
│   ├── counts
│   ├── data
│   └── scale.data   Pearson residuals，通常供 PCA 使用
├── reductions
│   ├── pca
│   └── umap
├── graphs
│   ├── RNA_nn
│   └── RNA_snn
└── meta.data
    ├── sample
    ├── replicate
    ├── analysis_group
    ├── cluster
    └── celltype
```

`RNA` 和 `SCT` 是两个不同的 assay；`counts`、`data`、`scale.data` 是 assay 内部不同用途的 layer；`pca` 和 `umap` 则是计算后保存的降维结果。

## 3. `DefaultAssay()` 与 `assay =` 分别做什么

```r
DefaultAssay(seob) <- "RNA"
```

这表示：后续没有明确填写 `assay` 的函数，默认处理 RNA assay。它不会执行标准化，也不会修改表达值。

```r
seob <- RunPCA(seob, assay = "RNA")
```

这表示：这一次 PCA 明确使用 RNA assay。它与先设置 `DefaultAssay(seob) <- "RNA"` 再运行 `RunPCA(seob)` 在当前场景下通常等价。

显式写 `assay = "RNA"` 的优点是阅读代码时更清楚。前提仍然是 RNA assay 已经有正确的高变基因和 `scale.data`。

## 4. 传统 RNA 路线中每一步做什么

### `NormalizeData()`

默认 `LogNormalize` 对每个细胞分别计算：

1. 每个基因的 counts 除以该细胞总 counts；
2. 乘以默认比例因子 10,000；
3. 使用 `log1p` 转换；
4. 将结果写入 RNA 的 `data` layer。

它不覆盖原始 `counts`。

### `FindVariableFeatures()`

它从大量基因中选出在细胞之间变化较明显的一批基因，供 PCA 等步骤集中使用。在 Seurat v5 的默认 `vst` 方法中，这一步通常依据 counts 估计基因变异，并记录高变基因名单；它不生成新的表达 layer。高变基因不等于细胞类型 marker，也不等于差异表达基因。

### `ScaleData()`

它通常读取 RNA 的 `data` layer，对每个基因做中心化和缩放，并将结果写入 `scale.data`。如果指定 `vars.to.regress`，还会先回归相应变量。

### `RunPCA()`

它默认使用该 assay 的高变基因；这些基因必须存在于 `scale.data`。PCA 把“每个细胞的数千个基因值”压缩成 PC1、PC2、PC3 等连续坐标，并把结果保存为 `pca` reduction。

PCA 不产生 cluster，也不需要 `resolution`。`npcs` 表示计算并保存多少个 PC；后续 `dims = 1:30` 表示使用其中前 30 个。

## 5. SCT 是另一套标准化路线

如果运行：

```r
seob <- SCTransform(seob, assay = "RNA", new.assay.name = "SCT")
```

它读取 RNA `counts`，拟合计数模型并建立一个新的 `SCT` assay。随后通常使用：

```r
seob <- RunPCA(seob, assay = "SCT")
```

这时 PCA 主要使用 SCT assay 的 `scale.data`，其中保存的是 Pearson residuals。传统路线和 SCT 路线应作为二选一的主要预处理方案：

```text
传统路线：RNA counts → NormalizeData → FindVariableFeatures → ScaleData → PCA

SCT 路线：RNA counts → SCTransform → SCT assay → PCA
```

不要仅因为对象中同时存在 RNA 和 SCT assay，就认为两种标准化会自动组合。`RunPCA(..., assay = "RNA")` 和 `RunPCA(..., assay = "SCT")` 使用的是不同输入。

为了贴近该水稻论文及作者公开流程，当前 Step 14 采用传统 RNA 路线是合理选择。

## 6. PCA、邻居图、UMAP 和聚类不是同一件事

```mermaid
flowchart LR
    A[高维基因表达] --> B[PCA<br/>得到几十维连续坐标]
    B --> C[RunUMAP<br/>得到二维可视化坐标]
    B --> D[FindNeighbors<br/>建立 KNN/SNN 图]
    D --> E[FindClusters<br/>得到离散 cluster 标签]
    E --> F[结合作者 marker<br/>赋予 celltype 名称]
    C --> G[在二维平面展示细胞、cluster 和 marker]
```

### PCA

PCA 是线性降维。它把表达矩阵转换成较少的综合表达轴，尽量保留主要变化。一个细胞在 PCA 中得到一串连续坐标，但不会自动获得“第几群”的标签。

### UMAP

UMAP 是非线性降维，通常把选定的 PCA 坐标压缩成二维，主要用于画图和观察局部结构。`RunUMAP(seob, dims = 1:30)` 默认从 `pca` reduction 读取前 30 个 PC，并在算法内部构建其优化所需的邻域关系。

因此，`RunUMAP()` 不要求事先运行 Seurat 的 `FindNeighbors()`。UMAP 内部使用的邻域结构服务于二维布局，通常不会替代 Seurat 对象里供聚类使用的 SNN 图。

### `FindNeighbors()`

它通常读取 PCA 坐标，寻找每个细胞的近邻，并在 Seurat 对象中保存 KNN/SNN 图。这个图是 `FindClusters()` 的直接输入。

### `FindClusters()`

它在 SNN 图上寻找细胞社区，把连续的细胞关系划分成离散 cluster。`resolution` 控制划分粒度：一般而言，resolution 越高，cluster 越多；但不存在适用于所有组织的固定最佳值。

### 细胞类型注释

cluster 只是计算得到的编号，例如 0、1、2。使用作者 marker 查看各 cluster 的表达模式后，才能将 cluster 标记为 Cortex、Epidermis、Mesophyll 等生物学类型。作者对象中的 cluster 3 不必对应你的 cluster 3。

## 7. 为什么可以先 RunUMAP，再 FindNeighbors

下面的写法可以正常生成 PCA 和 UMAP：

```r
seob <- RunPCA(seob, assay = "SCT")
seob <- RunUMAP(seob, reduction = "pca", dims = 1:30)
```

因为 UMAP 可以直接读取 PCA 坐标并完成自己的二维嵌入。此时对象有 UMAP 坐标，但还不一定有用于 Seurat 聚类的 SNN 图，也不一定有当前分析生成的 cluster。

如果还要聚类，则补充：

```r
seob <- FindNeighbors(seob, reduction = "pca", dims = 1:30)
seob <- FindClusters(seob, resolution = 0.5)
```

`RunUMAP()` 与 `FindNeighbors()` 谁先运行通常不影响另一方，因为两者都可以独立读取 PCA。为了让分析逻辑更容易阅读，常写成：

```text
PCA → FindNeighbors → FindClusters → UMAP/绘图
```

也可以写成：

```text
PCA → FindNeighbors → UMAP → FindClusters
```

关键不是代码的先后外观，而是明确：UMAP 用于二维展示，SNN 图用于图聚类。

## 8. 为什么流程中会多次看到标准化

标准化不是在同一组数值上反复相乘。只要每次都从原始 RNA `counts` 开始，并覆盖相应的派生 layer，就不会形成“越标准化越严重”的累积效果。

在当前流程中：

1. Step 13 单样本标准化、PCA 和聚类，是为了 DoubletFinder、单样本 QC 与检查；
2. 去除 Doublet 后，细胞集合发生变化，需要重新计算至少高变基因、Scale、PCA、邻居图和 cluster；
3. Step 14 把同一组织或时期的 Rep1、Rep2 合并后，分析的细胞集合再次变化；因此从合并后的共同 `counts` 重新标准化并建立共同 PCA/cluster 空间；
4. Step 15 主要读取 Step 14 已有的标准化结果，显示作者 marker，一般不需要为了画 marker 再重新标准化。

Step 13 的 PCA 不能直接代表 Step 14 合并后的共同 PCA，因为两个重复需要使用同一套高变基因、缩放参数和坐标轴重新计算。

## 9. 当前 Step 14 的实际数据流

你的 Step 14 不是把全部 22 个样本混在一张巨型图里，而是得到 11 个组织或时期对象：

```text
Culm_Rep1       + Culm_Rep2       → Culm
Flag_Leaf_Rep1  + Flag_Leaf_Rep2  → Flag_Leaf
...
Spikelet_s3_Rep1 + Spikelet_s3_Rep2 → Spikelet_s3
Spikelet_s4_Rep1 + Spikelet_s4_Rep2 → Spikelet_s4
Spikelet_s6_Rep1 + Spikelet_s6_Rep2 → Spikelet_s6
```

每个对象内部的数据流是：

```text
两个 Singlet 对象
    ↓ merge（细胞放入同一个对象，counts 不相加）
多个 counts layers
    ↓ JoinLayers（整理为共同 counts layer）
RNA counts
    ↓ NormalizeData → FindVariableFeatures → ScaleData → RunPCA
共同 PCA 空间
    ├── FindNeighbors → FindClusters → 多个 resolution 候选 cluster
    └── RunUMAP → 二维图
候选 cluster
    ↓ 作者 Supplementary Table 2 marker
celltype 注释
```

`sample` 和 `replicate` 保存在每个细胞的 metadata 中，所以合并后仍能区分 Rep1 与 Rep2。合并对象便于共同聚类和注释，不会把两个生物学重复变成一个统计重复。

## 10. 如何检查一个对象目前具有什么

```r
DefaultAssay(seob)       # 当前默认 assay
Assays(seob)             # 对象中有哪些 assay，例如 RNA、SCT
Layers(seob[["RNA"]])    # RNA 中有哪些 layer
VariableFeatures(seob)   # 当前 assay 的高变基因
Reductions(seob)         # 是否已有 pca、umap 等降维结果
Graphs(seob)             # 是否已有 NN/SNN 图
colnames(seob[[]])       # 每个细胞有哪些 metadata 列
```

判断 `RNA` 是否已经完成传统预处理，不能只看 `DefaultAssay(seob)`。至少要检查：

- RNA 是否有 `counts`；
- 是否运行过 `NormalizeData()` 并得到 `data`；
- 是否已经选择 variable features；
- 是否运行过 `ScaleData()` 并得到 `scale.data`；
- PCA 是否对应当前这批细胞，而不是删除双胞或合并之前的旧结果。

## 11. 当前分析应采用的原则

1. 为贴近作者流程，Step 14 继续使用 RNA 的传统 LogNormalize 路线。
2. 每个组织或时期合并 Rep1、Rep2 后，从共同 RNA counts 重新执行预处理和 PCA。
3. 使用 PCA 空间建立邻居图和候选 cluster；UMAP只承担可视化，不把二维距离直接当作差异表达证据。
4. 使用作者 marker 给自己的 cluster 命名，不照搬作者 cluster 编号。
5. 后续差异表达保留 `sample` 与 `replicate`，按生物学重复进行统计；聚类时合并细胞不等于差异分析时丢弃重复。

## 12. 官方文档

- [NormalizeData](https://satijalab.org/seurat/reference/normalizedata)
- [ScaleData](https://satijalab.org/seurat/reference/scaledata)
- [RunPCA](https://satijalab.org/seurat/reference/runpca)
- [FindNeighbors](https://satijalab.org/seurat/reference/findneighbors)
- [RunUMAP](https://satijalab.org/seurat/reference/runumap)
- [FindClusters](https://satijalab.org/seurat/reference/findclusters)
- [SCTransform](https://satijalab.org/seurat/reference/sctransform)
