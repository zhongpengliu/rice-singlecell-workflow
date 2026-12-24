# Step19：为什么使用 RNA LogNormalize，而不是 SCTransform

整理日期：2026年9月15日。

适用脚本：[Step19_hdWGCNA_ARC_raw_author_annotations.R](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scripts/Step19_hdWGCNA_ARC_raw_author_annotations.R)

## 1. 当前选择

当前Step19继续使用：

```text
RNA counts
  → NormalizeData
  → FindVariableFeatures
  → ScaleData
  → PCA和UMAP
  → 按tissue + sample构建metacells
  → NormalizeMetacells
  → RNA data用于hdWGCNA建网
```

这是有意选择，不是遗漏了SCTransform。主要原因是Step19最终要建立基因共表达网络。对这个目的，RNA assay中的LogNormalize表达更直接、更容易解释，也符合hdWGCNA基本教程的常规路线。hdWGCNA虽然提供了SCT工作流，但其官方说明明确表示总体上不推荐将SCTransform用于hdWGCNA，使用时需要谨慎。[hdWGCNA的SCTransform说明](https://smorabit.github.io/hdWGCNA/articles/sctransform.html)

这不代表SCTransform较差。SCTransform和LogNormalize针对的问题不同，是否采用取决于后续分析要使用什么数值。

## 2. 先区分两个不同目标

### 目标一：让细胞适合降维和聚类

PCA、UMAP和聚类希望减少测序深度等技术因素的影响，并突出细胞间主要变化。SCTransform对这类任务很有价值：它对每个基因建立正则化负二项模型，进行方差稳定化，然后用Pearson残差表示观测值相对模型预期的偏离程度。

因此，SCTransform经常用于高变基因选择、PCA、UMAP、聚类和数据整合。

### 目标二：根据基因之间的表达关系建立网络

hdWGCNA关注的是：当一个基因在不同metacells中升高或降低时，另一个基因是否表现出相似变化。它根据基因与基因之间的相关性构建网络，再把相关模式相近的基因划分到同一模块。

因此，建网阶段需要一张含义清楚的“metacells × 基因”表达矩阵。当前脚本使用RNA LogNormalize表达：数值仍然可以解释为经过测序深度校正和对数转换后的相对表达。SCT Pearson残差则表示相对模型预期的偏离，不再是同一种表达尺度。

## 3. NormalizeData究竟生成什么

`NormalizeData(..., normalization.method = "LogNormalize")`对每个细胞分别计算：

```text
标准化值 = log(该基因UMI / 该细胞总UMI × 10000 + 1)
```

结果保存到：

```r
alldata[["RNA"]]$data
```

它具有以下特点：

- 每个细胞根据自己的总UMI进行测序深度校正；
- 不会把不同细胞的counts加在一起；
- 不会修改RNA原始counts；
- RNA data通常保留对象中的全部RNA基因；
- 数值为非负的log1p标准化表达。

`FindVariableFeatures`随后选择适合PCA的高变基因。`ScaleData`只为PCA等步骤建立中心化、标准化的 `scale.data`。这两个步骤不会将RNA data中其余基因删除。

所以当前脚本中存在三类用途不同的数据：

- `RNA counts`：原始UMI计数，保留原始测量；
- `RNA data`：LogNormalize表达，用于保存表达、计算平均表达和hdWGCNA建网；
- `RNA scale.data`：高变基因的标准化值，主要用于PCA。

## 4. SCTransform究竟生成什么

如果运行：

```r
alldata <- SCTransform(
  alldata,
  assay = "RNA",
  vst.flavor = "v2"
)
```

Seurat默认建立一个新的 `SCT` assay，并保留原来的 `RNA` assay。SCT中主要包含：

- `SCT counts`：模型校正后的UMI；
- `SCT data`：校正UMI的log1p值；
- `SCT scale.data`：Pearson残差，主要供高变基因和PCA使用；
- `SCT misc`：模型参数等信息。

SCTransform不是简单地给RNA counts除以细胞总UMI。它对每个基因拟合模型，试图将测序深度引起的变化从表达变化中分离。Seurat官方将其定位为方差稳定化方法，并说明它可以替代常规的 `NormalizeData → FindVariableFeatures → ScaleData` 降维预处理流程。[Seurat SCTransform文档](https://satijalab.org/seurat/reference/sctransform)

默认情况下，`return.only.var.genes = TRUE`，所以 `SCT scale.data` 通常只保留选定的高变基因，例如3000个。原始RNA assay中的全部基因并没有因此消失，但如果hdWGCNA直接使用SCT scale.data，实际可用的网络基因范围会受到该矩阵中基因集合的限制。

## 5. 为什么SCT用于降维很好，却不一定适合当前建网

### 原因一：建网更重视基因相关结构

PCA的目标是压缩细胞间的主要变化；WGCNA的目标是估计基因之间的相关性。SCT Pearson残差经过逐基因模型校正，使用它建网等于研究“基因相对模型预期的共同偏离”，与研究LogNormalize相对表达的共同升降并不完全相同。

这并不表示SCT相关性错误，而是它回答的问题发生了变化。若没有明确理由选择残差相关网络，RNA LogNormalize结果通常更容易作出生物学解释。

### 原因二：SCT scale.data默认基因范围较窄

当前Step19先用“至少在一个器官的5%细胞中表达”选择候选网络基因，然后由SetDatExpr排除零方差等不适合建网的基因。这允许数据本身决定较完整的候选范围。

如果直接使用默认SCT scale.data，网络很可能主要限定在SCT选择的高变基因内。低变但可能参与稳定生物学过程的基因可能无法进入网络。

### 原因三：metacell本身已经降低稀疏性

单细胞表达矩阵存在大量零值。当前Step19先在同一器官、同一样本内部把相近细胞组成metacells，再对metacell counts运行LogNormalize。聚合后的表达比单细胞矩阵稠密，能够缓解dropout对相关性估计的影响。

因此，在当前流程中，SCT不是解决稀疏性的唯一手段；metacell聚合已经承担了重要作用。[hdWGCNA基本教程](https://smorabit.github.io/hdWGCNA/articles/basic_tutorial.html)

### 原因四：官方把SCT-hdWGCNA视为需要谨慎的替代路线

hdWGCNA官方专门提供了SCT教程，说明技术上可以使用SCT assay和scale.data建网；但同一教程明确提醒，总体上不推荐该路线，并要求使用者理解SCTransform的模型及其假设。[hdWGCNA的SCTransform说明](https://smorabit.github.io/hdWGCNA/articles/sctransform.html)

所以这里的结论不是“hdWGCNA不能使用SCT”，而是：没有额外证据证明SCT残差网络更符合当前问题时，优先采用RNA LogNormalize标准流程。

## 6. 为什么Step14使用SCTransform，Step19又使用NormalizeData

两个步骤的目标不同，所以并不矛盾。

Step14按器官分别处理Rep1和Rep2，SCTransform主要用于：

```text
每个器官内部的PCA
  → UMAP
  → 聚类分辨率选择
  → 辅助检查细胞注释
```

Step19已经继承作者的细胞类型注释，不需要依赖新的全局聚类重新确定细胞身份。它从8个器官对象中提取RNA counts和metadata，重新建立RNA对象，再计算8个器官共同的RNA空间。Step14各器官中的SCT模型和各自PCA不会直接作为Step19的全局建网输入。

因此：

```text
Step14的SCT：服务于单个器官内部降维和聚类
Step19的RNA LogNormalize：服务于跨8器官共同空间、metacell和共表达网络
```

标准化方法应服从分析目的，不要求整个项目从开始到结束只能使用一种方法。

## 7. 能否用SCT计算共同PCA，但仍用RNA建网

技术上可以采用混合方案：

```text
SCT scale.data → PCA → 用于寻找相近细胞和展示UMAP
RNA counts → metacells → NormalizeMetacells → RNA data用于建网
```

此时必须明确：SCT只决定哪些细胞在低维空间中相近；真正进入WGCNA相关性计算的仍然是RNA标准化表达。这样做不会自动把SCT的批次校正传递到RNA建网矩阵。

混合方案增加了一套数据体系，也可能改变metacell成员组成。只有在直接RNA PCA明显受测序深度等技术因素影响、并且SCT空间经作者细胞类型和重复样本检查后更合理时，才有必要把它作为对照方案。

## 8. 当前脚本中每一步使用的数据

当前Step19的关键路径是：

```text
自己的ARC raw RNA counts
  ↓ 保留作者选定细胞和作者cell_type
8器官RNA对象
  ↓ JoinLayers(counts)
共同RNA counts
  ↓ NormalizeData
RNA data
  ↓ FindVariableFeatures + ScaleData + RunPCA
共同RNA PCA
  ↓ 在每个tissue + sample内部寻找近邻
metacell counts
  ↓ NormalizeMetacells
metacell RNA data
  ↓ SetDatExpr
metacells × 基因的建网矩阵
  ↓ ConstructNetwork
模块、kME和核心基因
```

PCA坐标用于判断细胞邻近关系；UMAP用于画图；metacell RNA data才是实际的网络表达输入。这三者不能当作同一类数值。

## 9. 对当前分析的建议

当前主分析继续保留RNA LogNormalize方案。运行后重点检查：

1. 同一器官、同一作者细胞类型中的Rep1与Rep2是否表现一致；
2. 每个 `tissue + sample` 是否都成功形成足够的metacells；
3. 软阈值拟合、平均连接度和模块树是否合理；
4. 模块信号是否能在两个重复中一致出现；
5. 核心基因和模块富集结果是否具有可解释的生物学功能。

如果这些检查出现明确问题，再建立一个独立的SCT对照脚本，比较metacell组成、软阈值、模块保存性和生物学解释。不能只因为SCT更新或模型更复杂，就默认它对hdWGCNA一定更合适。

## 10. 一句话理解

**SCTransform擅长为细胞降维和聚类建立方差稳定的表示；当前Step19选择RNA LogNormalize，是因为hdWGCNA需要一张基因范围较完整、数值含义清楚、适合解释基因共同升降关系的metacell表达矩阵。**
