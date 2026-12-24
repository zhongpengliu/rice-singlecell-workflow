# 00：指定已有原始资料

本版从你已下载的 CIS-BP/PlantTFDB 原文件和已有 Step14 对象开始。
先编辑 `/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml` 的 inputs、software；本目录不自动下载、安装或复制大文件。

输入资料：

- MSU7 genome.fa 与用于 TSS 的 genes.gtf.gz。
- MSU7 原始 GTF 和 RAP–MSU 对照表，用于 TF ID 核对。
- CIS-BP Build 3.10：TF_Information_all_motifs_plus.txt 与 pwms_all_motifs/。
- PlantTFDB v5：Osj_TF_list.txt.gz、Osj_TF_binding_motifs.meme.gz、Osj_TF_binding_motifs_information.txt。
- Step14：annotated_list.rds，包含你的八个器官 Seurat 对象。
- 已安装的软件环境、pySCENIC 0.12.1 SIF 和完整 create_cisTarget_databases 工具目录。

原始资料的官网入口：[CIS-BP](https://cisbp.ccbr.utoronto.ca/bulk.php)、[PlantTFDB](https://planttfdb.gao-lab.org/download.php)、[RAP–MSU](https://rapdb.dna.naro.go.jp/download/archive/build5/RAP-MSU.txt.gz)。
这里列出的是原流程使用的资料和入口，不声称这些网站今天仍提供相同版本、内容或下载形式。

默认 inputs 指向你现有 scenic_reproduce/reference 下的原始文件；只读取，不改写。
如果文件实际在旧 scenic 下，直接修改 inputs 对应的绝对路径。
后续生成的 loom、排名库、邻接表、ctx 也在 inputs 列出：可以指向本版前序输出，也可以显式指向已有旧结果。
