# 水稻 SCENIC 流程与代码

整理日期：2026-09-30。当前主线是 **CIS-BP 3.10 + PlantTFDB v5 合并参考库，以及 metacell 版本 pySCENIC**。

先打开 [流程脑图与脚本导航](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/docs/SCENIC_流程与脚本导航.html)；需要文字版时看 [完整流程索引](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow/README_SCENIC_流程脑图.md)。

## 文件夹结构

```text
SCENIC_workflow/
├── README.md
├── README_SCENIC_流程脑图.md
├── docs/
│   └── SCENIC_流程与脚本导航.html
└── scripts/
    ├── prepare_gene_tss_fasta.py          MSU7 → TSS 上下游序列
    ├── cisbp_steps/                      01–04：整理 CIS-BP
    ├── planttfdb_steps/                  01–04：整理 PlantTFDB
    ├── combined_reference_steps/         01–05：合并、验证、建排名库
    └── metacell_steps/                   01–03：表达输入、pySCENIC、汇总
```

每个分组都有自己的 README；`makeMetaCells.R` 和 `regulon2gmt.py` 保存在 `metacell_steps/`，由主脚本调用。

## 阅读与运行顺序

1. `prepare_gene_tss_fasta.py`：准备建库需要的 MSU7 TSS 序列。
2. `cisbp_steps` 与 `planttfdb_steps`：分别整理 motif 矩阵、MSU7 TF ID 和对应关系。
3. `combined_reference_steps` 的 01–05：合并两库并建立新的 cisTarget 排名库。
4. `metacell_steps` 的 01：读取 Step14 对象，制作 metacell counts 和 loom。
5. `metacell_steps` 的 02：GRNBoost2 → ctx → GMT/TXT → AUCell。
6. `metacell_steps` 的 03：查看 regulon 清单和 TF–target 关系。

序列提取与两库各自整理可以独立进行；合并建库和表达导出需要前面的输入已经准备好。阅读顺序不代表要重新运行已经完成的步骤。

## 本机保存与服务器运行

本机统一保存目录：

```text
/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/SCENIC_workflow
```

这里集中保存代码和说明。程序文件复制自现有主线，计算参数及服务器数据路径保持原样；原文件保留。此操作没有启动或重新运行分析，也没有上传服务器。

服务器的脚本目录仍为：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/
```

以后需要上传代码时，把本文件夹 `scripts/` 的内容放进该服务器目录，保留四个分组目录。这样主脚本内部的 `source()`、验证脚本和 GMT 转换脚本的绝对路径仍然有效。

原始下载资料、Step14 对象、参考库、表达 loom、结果、日志和 Singularity 镜像继续使用脚本内已有的服务器位置，它们没有复制进本文件夹。建库依赖的官方 `create_cisTarget_databases` 工具也继续使用原有服务器位置。

## 如何理解这里记录的结果

HTML 和文字索引中的统计来自你此前贴出的输出。合并参考验证曾报告：1,403 个 motif、804 个有 motif 支持的 TF、10,498 条 motif–TF 关系。

你最后贴出的新 GRN、ctx 文件均为 0 字节，因此不能把这份整理当作新 pySCENIC 计算成功的记录。旧的 17 个 regulon、`--no_pruning` 的 1,663 个结果等历史情况在流程索引末尾单独说明。
