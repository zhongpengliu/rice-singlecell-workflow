# 水稻 SCENIC 流程交接

更新时间：2026-11-13（Asia/Shanghai）。本文件记录当前工作状态；服务器作业与路径已在本日通过只读查询核对。

## 1. 当前任务与最重要的结论

用户希望在崖州湾服务器的 `workflow_singlecell` 中整理完整 SCENIC 流程，采用模块化脚本和唯一 `config.yaml` 指定输入、输出与参数，并完成全流程真实数据测试。

本次范围是 **SCENIC**，从已有参考原始资料和 Step14 的八器官 Seurat 对象开始，不包含重新执行单细胞质控、整合、注释或 hdWGCNA。用户后来要求统一最终版本、提供 HTML 运行手册；这些代码整理和文档交付已完成。

**当前状态：**

- TSS、CIS-BP、PlantTFDB、参考合并、全量 cisTarget 建库和 metacell 已实际完成并验证。
- GRN 作业 `77149` 已完成，不再排队：`COMPLETED`，`ExitCode=0:0`，用时 `00:47:14`。
- GRN 实际开始于 **2026-11-10 19:15:03**，结束于 **2026-11-10 20:02:17**，运行节点 `comput6`。
- 原项目路径目前无法访问，GRN 输出文件内容尚未在本次交接中核验。
- ctx、GMT/TXT、AUCell、汇总尚未由本对话提交并完成本版全量验证；不能称为“全流程已经测试通过”。

**下一项实际工作：先恢复服务器项目目录访问，再核验 GRN 文件，之后单独提交 ctx。不要重复提交 GRN。**

本轮用户要求整理 `HANDOFF.md`，因此只做状态核对与文档记录，没有提交新计算、改变参数、删除输出或修复存储路径。

## 2. 正式代码、配置与文档在哪里

服务器唯一正式入口（原部署位置）：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/
├── config.yaml
├── README.md
├── VALIDATION.md
├── SCENIC_运行手册.html
├── modules/
├── results/scenic_v1/
├── logs/
└── archive/v1_before_final_20261110/
```

本机最终版目录：

```text
/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/workflow_singlecell_final_2026-11-10/
```

可直接打开的本机资料：

- [最终版 config.yaml](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/workflow_singlecell_final_2026-11-10/config.yaml)
- [最终版 README.md](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/workflow_singlecell_final_2026-11-10/README.md)
- [验证记录 VALIDATION.md](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/workflow_singlecell_final_2026-11-10/VALIDATION.md)
- [HTML 运行手册](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/workflow_singlecell_final_2026-11-10/SCENIC_运行手册.html)

**时效说明：**上述 README、VALIDATION 和 HTML 的进度记录停留在 2026-11-10 的查询时刻，其中“77149 排队中”已经过期。最新状态以本文件和后续服务器查询为准；本次未覆盖这些历史文档。

独立交付包是本机 `rice_analysis_2026/workflow_singlecell_final_2026-11-10.zip`。该压缩包先于 HTML 手册制作，HTML 是另行交付的文件。旧版本目录、旧压缩包仍保留，不应重新覆盖打包。

服务器切换最终版时，只将旧代码和旧说明归档到 `archive/v1_before_final_20261110/`，已有 `results`、`logs` 原位保留。现在应使用根目录 `config.yaml` 和 `modules/`；不要再从旧 `Step23*`、`scenic_reproduce` 或临时资源补丁文件中挑选执行入口。

SSH 使用已配置别名 `yazhou`。交接文件不记录密码、私钥或临时登录凭据。

## 3. 已完成的工作与证据

### 3.1 流程整理与部署

- 已创建独立最终版，上传到上述服务器正式目录。
- 一个 `config.yaml` 分为 `inputs`、`outputs`、`software`、`parameters`。
- 每一步独立执行、结束后停止；没有自动提交下一步或 `afterok` 串联。
- 每一步使用自己的输出目录；目录已存在时停止，即使是空目录，也不自动覆盖、清空或跳过。
- 保留了原矩阵转换、ID 映射、等价矩阵比较、metacell 算法及必要的错误传递和结果完整性检查。
- 建库设置已统一为 24 CPU / 24 线程；GRN 的正式 Slurm 已统一为 Normal 分区、12 小时时限。
- 切换正式入口时暂时 hold 过排队作业 `77149`，核对配置一致后释放的是同一个作业，没有重复提交。

### 3.2 真实数据测试

- **环境测试：77142。** 主机 Python/YAML、R 依赖、Singularity 中 pySCENIC 和建库依赖通过测试。
- **TSS：77143。** 55,986 条序列，其中 55,801 条为 LOC-Os 标识；序列长度 4,144–6,001 bp。TSS 上下游各取 3 kb，染色体边界处截短。
- **CIS-BP 四步。** 原始有 motif 的关系 13,945 条、787 个 CIS-BP TF_ID、1,533 个 motif。映射保留一对多全部候选；MSU7 映射后使用 1,532 个 motif，排除 236 个空 PWM，最终 1,296 个有效矩阵、738 个有支持的 MSU7 TF、10,378 条注释。
- **PlantTFDB 四步。** 269 条 TF–motif 关系对应 259 个 Matrix_id；最终 269 个有 motif 支持的 TF。全部候选 TF 目录是 1,862 个 locus（2,408 个转录本）；其中有 motif 的关系包括 12 条水稻直接证据、257 条跨物种转移证据。
- **合并四步。** 合并前 1,555 个来源 motif、10,647 条来源关系；最终 1,403 个数学矩阵、10,498 条唯一 motif–TF 关系、804 个有 motif 支持的 TF；全部候选 TF 并集为 1,892。147 个等价矩阵组跨两个数据库。验证通过。
- **全量建库：77145。** 24 CPU、120G、seed=42，35 分 58 秒成功。最终排名库核对为 55,986 个基因、1,403 个 motif，集合与输入一致。原 30 CPU 作业 `77144` 在排队时取消，由 77145 替代，CPU/线程调整经用户明确同意。
- **metacell：77148。** 5 分 29 秒成功。过滤前矩阵 55,986 基因 × 2,714 metacell；过滤后 loom 为 34,438 基因 × 2,714 metacell；GRN TF 列表为 793 个。过滤前 counts 保存在 RDS，过滤后矩阵保存在 loom。
- **GRN：77149。** 本次 `sacct` 新核实为成功结束，47 分 14 秒。因当前存储路径不可访问，尚未核对最终邻接表的行数、表头、TF/target 和文件完整性。

旧 `scenic_reproduce` 中的历史 GRN 作业 `63839` 也曾使用 16 worker × 4 线程成功，但它属于旧运行，不可代替本最终版 77149 的结果文件验收。

### 3.3 HTML 运行手册

- 已生成并上传 `SCENIC_运行手册.html`，包含流程图、config 说明、20 个独立执行步骤、脚本名、输入输出、命令、参数、日志、结果含义与重跑规则。
- 浏览器检查通过：桌面/手机无横向溢出，导航目标有效，复制按钮正常，Bash 命令语法通过，无外部资源请求和页面脚本错误。
- 当时服务器回读确认文件完整，大小 68,038 字节。当前仍可使用本机 HTML；服务器副本受本次目录访问问题影响。

## 4. 当前卡住的问题：服务器存储路径不可访问

2026-11-13 的只读查询发现：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
    -> /public/.lzp-bak/rice_singlecell_atlas/
```

这是软链接。登录节点 `admin1` 和原 GRN 运行节点 `comput6` 均返回：

```text
ls: cannot access '/public/.lzp-bak': No such file or directory
```

因此 `workflow_singlecell`、其结果和日志目前均无法通过原路径读取。

**已知事实：**Slurm 记录 GRN 已成功；上述软链接目标在这两个节点的当前文件系统视图中不可见。

**尚不明确：**是存储挂载异常、目录迁移、路径调整还是其他原因。本次没有足够证据判断，更不能直接断言文件被删除。

不要自行替换该软链接、创建新的 `/public/.lzp-bak`、向原路径重新部署一套空目录，或因为路径不可见就重复计算。先确认实际存储位置或等待挂载恢复；必要时由用户向集群管理员确认。未经明确要求，不代替用户向管理员发送消息。

本次 `squeue -j 77149` 提示 `Invalid job id specified`，但 `sacct` 明确查到 `COMPLETED`。已经结束的作业不在活动队列中，不能因此判断作业不存在或失败。

本文件先保存在本机项目根目录；**目前未同步到服务器**，因为指定工作目录不可访问。

## 5. 运行顺序与具体文件

以下相对路径均以服务器正式目录下的 `modules/` 为起点。每个文件独立运行，成功后再人工选择下一步。

```text
00_inputs/README.md                       已有原始输入说明；不是自动下载脚本
│
├─ 01_tss/prepare_gene_tss_fasta.py        基因组 + GTF → TSS FASTA
│
├─ 02_cisbp/
│    01_extract_CISBP_motif_TF_records.py
│    02_map_CISBP_TFs_to_MSU7.py
│    03_check_CISBP_motifs_and_PWM.py
│    04_build_CISBP_cb_and_annotations.py
│
├─ 03_planttfdb/
│    01_extract_PlantTFDB_motif_TF_records.py
│    02_extract_PlantTFDB_motif_matrices.py
│    03_check_PlantTFDB_MSU7_inputs.py
│    04_build_PlantTFDB_cb_and_annotations.py
│
└─ 04_combined/                           读取前面分别完成的两套参考
     01_check_CISBP_PlantTFDB_finals.py
     02_compare_CISBP_PlantTFDB_motifs.py
     03_build_CISBP_PlantTFDB_combined_reference.py
     04_validate_CISBP_PlantTFDB_combined_reference.py
       │
       ▼
05_rankings/build_rankings.slurm
  └─ build_rankings.py                    TSS FASTA + 合并 motif → 排名库
       │
       ▼
06_metacells/prepare_metacells.slurm
  └─ 01_prepare_metacells.R
       └─ makeMetaCells.R                Step14 对象 → counts、metadata、loom、TF 列表
       │
       ▼
07_grn/run_GRN.slurm
  └─ run_GRN_16workers_4threads.py        loom + TF 列表 → 邻接表
       │
       ▼
08_ctx/run_ctx.slurm
  └─ run_ctx.py                          邻接表 + loom + 排名库 + 注释 → ctx TSV
       │
       ├─ 09_regulon_export/export_regulons.slurm
       │    └─ regulon2gmt.py             GMT/TXT（至少 10 个靶基因）
       │
       ├─ 10_aucell/run_AUCell.slurm
       │    └─ run_AUCell.py              完整 ctx + loom → metacell AUC CSV
       │
       └─ 11_summary/summarize_regulons.slurm
            └─ 03_summarize_regulons.py   完整 ctx → 概览与 TF–target 长表
```

09、10、11 都依赖成功的 ctx；它们互不要求作为彼此输入。图中的箭头表示数据依赖，不表示自动运行。

## 6. 关键配置与输入输出

权威配置在最终版 `config.yaml`，不要靠本文件手工重新拼接一套配置。

### 原始输入

- 基因组：`/public/home/liuzhongpeng/rice_singlecell_atlas/reference/MSU7/MSU7/fasta/genome.fa`。
- TSS 注释：`/public/home/liuzhongpeng/rice_singlecell_atlas/reference/MSU7/MSU7/genes/genes.gtf.gz`。
- TF 映射核对用 GTF：`/public/home/liuzhongpeng/rice_singlecell_atlas/reference/MSU7/raw/osa1_r7.all_models.gtf`。
- RAP–MSU 对照表、CIS-BP 原始关系/PWM、PlantTFDB 原始 MEME/信息表/TF 列表，复用 `scenic_reproduce/reference/` 中已有资料，确切位置见 YAML 的十项原始 `inputs`。
- Seurat 对象：`/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds`。

TSS 和 TF 映射使用两份不同 GTF，作用不同，不要随意互换。当前模块化版本从这些已有资料开始，没有重新下载原始资料的执行模块。

### 后续直接读取的结果

以下路径相对于正式目录中的 `results/scenic_v1/`：

```text
01_tss/Rice_gene_tss.fasta
04_combined/03_final/motifs_cb_format/
04_combined/03_final/motifs_list.txt
04_combined/03_final/motif_annotations.tbl
05_rankings/RiceCombined.genes_vs_motifs.rankings.feather
06_metacells/00-1.mc.mat.rds
06_metacells/00-1.mc.metadata.csv
06_metacells/00-2.mc_mat_for_step1.loom
06_metacells/Rice_motif_supported_TFs.txt
07_grn/01_GRNBoost2_adjacencies.tsv
08_ctx/02_ctx_regulons.tsv
09_regulon_export/02_ctx.regulons.gmt
09_regulon_export/02_ctx.regulons.txt
10_aucell/03_metacells_regulon_AUC.csv
11_summary/04_regulon_summary.tsv
11_summary/04_regulon_TF_target_pairs.tsv
```

07 的任务已成功结束但文件待核验；08–11 是计划输出，不能仅因列在这里就认为已经存在。

### 保留的计算设置

- metacell：逐器官，RNA counts 求和，PCA 1:20，`k=15`，`resolution=50`，最少 10 个细胞，3 核；基因至少在 5 个 metacell 中检测到，再与排名库基因取交集。
- GRN：GRNBoost2，16 个 worker × 4 个线程，每 worker 30GB，seed=1；Slurm 申请 64 CPU、490G、Normal、12 小时。
- 建库：24 CPU / 24 线程、120G、Low、seed=42。24 线程是用户明确同意的最终配置。
- ctx：64 workers，`dask_multiprocessing`，标准剪枝，未添加 `--no_pruning`；Slurm 为 Low、64 CPU、490G、7 天。
- GMT/TXT：至少 10 个靶基因；1 CPU、8G。
- AUCell：64 workers、seed=1，读取完整 ctx TSV，输出 CSV；Slurm 为 Low、64 CPU、490G、7 天。
- 汇总：1 CPU、8G，读取完整 ctx TSV。

Slurm 的 CPU、内存、分区和时限在 `.slurm` 头部；算法参数在 YAML。只改 YAML 不会改变已提交作业的调度资源，修改 Slurm 文件也不会更新已经提交的作业副本。

## 7. 下一步计划

1. **恢复目录访问。** 先确认 `/public/.lzp-bak` 的真实位置或挂载状态。恢复前不重建、覆盖或提交下游计算。
2. **验收 GRN 结果。** 目录可访问后，读取 `logs/Rice_GRN_N12.77149.out`、`.err`；确认 `07_grn/01_GRNBoost2_adjacencies.tsv` 非空、表头为 `TF / target / importance` 且有有效记录，并与当前 loom / TF 输入匹配。
3. **确认 ctx 输出目录未存在、没有同一阶段的运行作业后，单独提交 ctx：**

   ```bash
   sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/08_ctx/run_ctx.slurm
   ```

   以上是后续计划，**本轮没有执行**。若输出目录已存在，先检查是否成功结果或半成品，不能自动删除、覆盖或重新提交。

4. **ctx 完成后验收。** 核对作业退出状态、文件可读取性、实际 regulon 数、TF 数和靶基因数。不要以原始 TSV 的行数当作 regulon 数，也不要为了追求旧文章中的数量而随意放宽剪枝。
5. **分别运行 09 导出、10 AUCell、11 汇总。** 各步骤完成后停止并检查对应结果。
6. **完成全量验证后再更新说明。** 新记录注明 GRN / ctx / AUCell 实测情况、输出维度和限制；保留旧文档与交付包。根据用户要求，修改已有流程时创建独立新版本，不覆盖历史内容。

本轮可复查调度记录的命令：

```bash
sacct -j 77149 --format=JobID,State,ExitCode,Elapsed,Start,End
```

## 8. 踩过的坑与分析限制

### 文件与运行环境

- **文件存在不等于成功。** 旧 GRN 曾产生 0 字节邻接表，ctx 随后报 `No columns to parse from file`。当前保留了错误传递与非空检查；不能只用“作业提交了”或日志里有 `finished` 判断成功。
- **容器路径必须与绑定方式一致。** 旧流程混用 `/scenic/...`、`/data/...` 和宿主绝对路径导致找不到文件。正式版使用 `--bind /public:/public` 和服务器绝对路径。它不能解决宿主机本身缺失的目录或存储挂载。
- **R 代码不能直接贴到 Bash；Python 包也属于具体环境。** pySCENIC 在既有 SIF 内；不要因为主机报 `No module named pyscenic` 就修改全局环境。最终 Slurm 已指定软件路径。
- **HDF5 文件句柄。** 导出 loom 后必须 `loom$close()`；早期未关闭时出现锁冲突。现有脚本保留原 HDF5 设置，不要让其他进程同时改写输入 loom。
- **SCope 提示。** `No default embedding set for the loom` 仅说明缺少 SCope 可视化坐标，本流程 pySCENIC 不要求该 embedding。
- **大型 AUCell loom 写出。** 历史 no-pruning 结果写 loom 曾报 HDF5 `object header message is too large`；当前使用 AUC CSV，避免重复走该写出方式。

### Dask、内存与 Slurm

- 旧 64-worker 运行曾超过单 worker 的内存预算，反复重启，最后 `KilledWorker`。节点还有很多空闲内存，并不表示单 worker 可以使用全部内存。
- 当前每 worker 4 个线程共享 30GB；不是每线程 30GB，也不是每 worker 490G。16 个 worker × 4 线程属于一个 Slurm 作业内的 Dask 配置，并非 16 个独立 Slurm 作业。
- GRN 最终合并任务可能集中在某个 worker；总内存申请和任务内存峰值要分别考虑。当前 16×4 配置已在旧运行成功，本版 77149 也已由 Slurm 确认正常退出。
- `Found stale lock ... purging` / 临时目录 `Device or resource busy` 是 Dask 清理信息，不足以单独判定整个计算失败。不要删除活跃 worker 的临时目录，也不要以忽略日志代替验收结果。
- `sbatch --test-only` 是调度预检，不是实际提交。历史 77146、77147 是预检返回过的编号，不应记作已执行分析。
- 服务器资源等待估计会变化，11 月 10 日曾显示后续日期才能启动，但 77149 实际当天晚间已经运行；旧 ETA 不可继续当成事实。

### 参考库与结果解释

- **TF、motif、关系条数、表达基因数是不同概念。** 当前合并参考为 1,403 motif / 804 个有支持 TF / 10,498 条关系；与表达基因过滤后 GRN 使用 793 TF；loom 是 34,438 基因 × 2,714 metacell。
- **一对多关系必须保留。** 去重只合并完全相同的 motif–MSU7 TF 组合并汇总来源；不是强制一个 motif 只能对应一个 TF。
- CIS-BP 中不同 TF_ID 曾通过 MSU 和 RAP 名称映射到同一 MSU7 基因，确实产生重复组合。已核对的例子包括 `LOC-Os05g36160` 和 `LOC-Os08g36920`，去重有实际依据。
- **有 PWM 文件名不代表有有效矩阵。** CIS-BP 发现只含 `Pos A C G T` 表头的空 PWM，最终记录并排除。不能仅凭“1,533 个文件齐全”就认定全部可建库。
- 最终仍含跨物种推断与一对多候选映射；有 motif 支持不等于每条 TF–target 关系经过水稻直接结合实验验证。
- `--no_pruning` 改变筛选含义，历史由 17 增至 1,663 的结果不能解释为“更准确”。本最终版采用标准剪枝；旧 17 / 1,663 不是本轮结果或必须达到的目标。
- GRN 从表达量提出候选关系；ctx 用 DNA motif 排名和 motif–TF 注释筛选；AUCell 对靶基因集合的表达排名评分。AUC/RAS 不是 TF 本身表达量，也不是直接结合概率。
- GMT 的至少 10 个靶基因过滤仅作用于导出。AUCell 与汇总仍读完整 ctx，出现数量差异要先确认输入集合，而不是直接当成程序错误。

### metacell 与下游限制

- Seurat v5 的 Assay5 不能直接用旧 `@counts` 访问；已适配的 `makeMetaCells.R` 应保留，不要退回案例旧实现。
- 列表元素名称与 `seu@project.name` 是不同对象属性。旧 metacell 使用相同 `SeuratProject` 前缀导致列名重复；当前逐器官设置 `project.name`，同时保持矩阵列名与 metadata 行名对应。
- 当前使用 PCA 1:20 做近邻，不能在只有 2 维的 UMAP 上直接设 `dims=1:10`。
- `k`、`resolution` 和 `min.cells` 不保证每个 metacell 恰好固定数量的细胞；`min.cells` 是保留阈值。
- 当前版本按器官聚类求和，**没有新增 sample / cell_type 分层，也没有保存完整单细胞→metacell 成员映射**。不能直接声称 metacell 一定属于一个已注释细胞类型。
- AUCell 当前输出的是 metacell 活性。若后续要做原始单细胞或细胞类型活性分析，需要另行准备对应评分输入或成员映射，不能把 metacell AUC 当成每个原始细胞的评分。
- 不再切换到 NMF 填补或重新设计抽样。当前执行方案已明确为 metacell，除非用户另有要求。

## 9. 后续协作必须延续的约束

- 用户希望代码简洁、注释清楚、输入输出明确，避免把全部流程塞进一个自动运行脚本。
- 每个模块独立完成一个目的，重计算任务可单独提交，结束后停止。
- 修改流程创建独立新版本；保留旧文件和旧压缩包。输出目录存在时停止，不自动删除或覆盖。
- 不为精简而改变算法、科学参数、错误传递或必要的完整性检查。修改资源参数也应说明影响。
- 不额外添加默认 trap、状态文件、校验和、环境快照、自动提交链或多层包装。
- 区分“代码检查通过”“作业成功退出”和“结果内容验收完成”；未执行的部分明确写出。
- 避免多套“当前版本”并存；正式入口只有 `workflow_singlecell/config.yaml` 与 `modules/`。历史资料用于追溯。

交接完成后，最先处理的仍是第 4 节的路径访问问题，随后按第 7 节继续；不要从头重复建库或制作 metacell。
