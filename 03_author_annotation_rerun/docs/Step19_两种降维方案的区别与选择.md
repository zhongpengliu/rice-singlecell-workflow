# Step19：两种降维方案的区别与选择

整理日期：2026年9月15日。

适用范围：使用自己的 ARC raw RNA 计数，保留作者选定的细胞及细胞类型注释，对8个器官建立全局 hdWGCNA 共表达网络。

**当前建议：先使用“合并 RNA counts 后直接降维”的方案作为主要分析起点；根据同一细胞类型在两个重复中的表现，判断是否需要增加整合。** 这是一项结合研究目标的选择，尚不能认定哪种方案对当前数据一定最优。

## 1. 两种方案分别做什么

### 方案一：合并 counts，直接建立共同降维空间

流程：JoinLayers → NormalizeData → FindVariableFeatures → ScaleData → PCA → UMAP。

JoinLayers 将分层保存的 counts 拼成一张“基因 × 细胞”矩阵，每个细胞仍占一列，不会把不同细胞的计数相加成为一个样本。随后重新计算共同 PCA，使8个器官的细胞使用同一套坐标；UMAP用于展示。

这里的 LogNormalize 仍然按每个细胞自己的总计数进行标准化，不是把所有细胞的总计数作为共同分母。这个方案没有主动校正批次，生物学差异和技术差异都可能影响降维结果。

### 方案二：保留样本分层，整合后建立降维空间

流程：按 sample 分层 → NormalizeData → FindVariableFeatures → ScaleData → PCA → IntegrateLayers → 使用整合后的降维结果运行 UMAP。

如果目标是比较16个重复样本，就需要按 `sample` 保留或重新拆分 RNA layers。Seurat v5会在分层数据上分别进行标准化和高变基因选择，并形成共同的高变基因集合。IntegrateLayers 尝试让不同样本中共享的细胞类型在低维空间中对齐；仅仅保留 layers，并不会自动完成批次校正。[Seurat 官方整合教程](https://satijalab.org/seurat/articles/seurat5_integration)

**JoinLayers 管理矩阵的存储，IntegrateLayers 建立整合后的低维空间。** 两者可以出现在同一个流程中，例如先整合，再 JoinLayers 方便提取表达矩阵。

## 2. 为什么当前先选择方案一

你的目标是寻找跨8个器官的共表达模块，器官之间的真实表达差异本身可能是研究对象。当前脚本已经保留作者的细胞类型注释，可以用这些注释帮助检查共同降维结果。

此外，当前 metacells 在同一 `tissue + sample` 内构建：先寻找相近细胞，再聚合表达。Rep1与Rep2不会进入同一个 metacell。按生物学样本分别构建 metacells 符合 hdWGCNA 官方教程的建议，但这项分组本身不等于批次校正。[hdWGCNA 官方教程](https://smorabit.github.io/hdWGCNA/articles/basic_tutorial.html)

因此，直接降维是合理的起点。是否增加整合，需要结合实际数据判断。整合有助于对齐共享细胞类型，也可能降低部分真实生物学差异的区分度，需要比较整合前后的结果。[Seurat 官方整合教程](https://satijalab.org/seurat/articles/seurat5_integration)

## 3. 什么时候值得尝试方案二

优先检查**同一器官、同一细胞类型**的Rep1与Rep2，而不是要求不同器官的全部细胞混在一起。

- 如果同一细胞类型的两个重复明显分开，并且结合表达、QC和实验信息判断主要来自技术差异，值得尝试整合。
- 如果两个重复的表现较一致，而差异主要对应器官或细胞类型，可以继续直接降维方案。
- 如果后续重点是比较不同器官中共享的某一细胞类型，也值得评估整合是否改善该类型细胞的对齐。

不能仅凭UMAP中两个重复是否混合就判断优劣；也不能因为整体pseudobulk相关性很高，就认定每种细胞都没有批次影响。整合后还要检查细胞类型的marker是否符合预期、不同类型是否仍能合理区分。

## 4. 两种方案对 hdWGCNA 的影响在哪里

在当前设计中，PCA用于决定哪些细胞彼此相近，再在各样本内部构建 metacells。采用整合方案时，可以改用整合后的坐标寻找邻居。

**寻找邻居的坐标，与建网使用的基因表达，是两件事。** 两种方案都可以使用 RNA 标准化表达建立网络。IntegrateLayers 返回整合后的低维表示，并不意味着 RNA 表达矩阵中的技术影响全部被消除。[Seurat 官方整合教程](https://satijalab.org/seurat/articles/seurat5_integration)

最终需要检查模块信号在Rep1、Rep2中是否一致。跨器官全局网络的模块可能反映器官、细胞类型或细胞组成差异；如果研究的是某一细胞类型内部的共表达关系，应提取该类型细胞另建网络。

## 5. 当前代码采用哪种方案

当前 [Step19脚本](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scripts/Step19_hdWGCNA_ARC_raw_author_annotations.R) 采用方案一：合并 RNA counts，重新进行 RNA 标准化、PCA和UMAP，然后在各器官、各样本内部构建 metacells。

脚本目前没有运行 IntegrateLayers；但在建网后按照作者逻辑，以与 `tissue` 相同的 `group` 对模块特征值运行Harmony，同时保存MEs和hMEs。这里讨论的“共同PCA空间是否整合”与后续“模块特征值是否校正”属于不同步骤。

完整输入、输出和表达矩阵说明见 [Step19说明文档](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/docs/README_Step19_ARC_raw与作者注释_hdWGCNA.md)。
