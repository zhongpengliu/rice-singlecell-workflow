# 案例来源与兼容边界

- 原案例：用户提供/原授权快照 `SC00_GRN/scripts/03_ifnb_affected_cell_types.R`；SHA256 `d3667e2cc9b55eb119a029a97e8f885c2b0de279ee1429c9e2b63b08578a0d69`。
- 原helper：本次从在线Mac `SC00_GRN/R/compute_module_score.R`逐字节读取（1843 bytes）；SHA256 `29d65ac72f20c74d2f69a315b155204b384b160807a2757548b49104937cf5a0`。不是凭空仿写package function。
- 原launcher：只读核对 `~/rstudio_hpc/rstudio_no_workspace_scenic_v2.slurm`；SHA256 `0f7dffc9257acf029daf12a70c2a223d2b3c2342d6d1b3d2d3ce933f04f319de`；原文件未修改，未读其日志。
- 本模块主脚本沿原案例的段落顺序与seu/regulons/rg.names/regulon.list/p1等变量、真实R函数调用。未获得/观看视频，不猜测未提供内容。

## 本次静态核对的API资料

2026-11-25（上海时间）只读了官方公开源码：

1. <https://github.com/aertslab/AUCell/blob/master/R/01_buildRankings.R>：基因×细胞；相同值随机打平；sparse可自动分块；BPPARAM控制内层并行，nCores已弃用。
2. <https://github.com/aertslab/AUCell/blob/master/R/02_calcAUC.R>：默认aucMaxRank=ceiling(0.05*nGenes)、normAUC=TRUE。本模块显式采用这些参数，不声称默认值在所有历史版本相同。
3. <https://github.com/satijalab/seurat-object/blob/master/R/assay5.R>：Layers/LayerData；多层不能静默取首层。
4. <https://github.com/satijalab/seurat/blob/master/R/dimensional_reduction.R>：RunUMAP/RunPCA，uwot线程取future workers。本模块显式future::sequential，不嵌套超配。

这些是读取时的公开master资料，不冒充已安装AUCell源码或锁定版本。服务器已安装Seurat5.5.1/SeuratObject5.4.0的DESCRIPTION和NAMESPACE导出已核对；未加载包。R_ENV的R头文件为4.5.3，SIF文件名4.4.2不代表所绑定R_ENV的版本。

## helper相对原版的必要变化

- 原版逐500细胞建排名→AUCell→cbind保留；新增drop=FALSE防单细胞尾批降维、结果列/行核对、失败停止。
- 不再用Assay5不存在的@counts；明确RNA且唯一counts层；v4对象通过GetAssayData兼容。拒绝未核验外置/延迟指针，不自动JoinLayers或转稠密。
- 用SerialParam显式串行排名内层；calcAUC nCores=1，RStudio默认外层cores=1，可选值受Slurm与3核上限约束。RStudio fork有风险，未建议直接开5核。
- 主脚本显式与RNA基因背景求交后按>=10可测成员筛选；相较原案例只按原集合大小筛选，这是一项**透明QC/方法差异**，不是物种强制条件。缺失/剔除完整记录，不补0。
- 本模块R seed=1、L’Ecuyer-CMRG；不同版本/批次/核数不承诺位等价。
- Seurat可能把包含_或|的feature改名（水稻LOC_Os常见），因此AUCell assay使用RG000001等一一对应内部ID；GMT/list与另存分数仍保留canonical ID，feature_map和seu@misc存可逆映射，不用TF(Ng)名称合并。
- 降维只排除零方差集合；全套分数保留。correlation距离的常数细胞、过少feature/cell、NA/Inf明确停止。

## 未验证

未读任何真实RDS，未加载R包，未执行任何测试/mock/preflight/分析/容器/Slurm/RStudio。未核验真实assay/layers、RNA基因ID覆盖、原UMAP来源、HVG来源、单器官与总对象等价性或外置指针。13超时/真实生物重复未确认等旧阻断不因增加该模块消失。
