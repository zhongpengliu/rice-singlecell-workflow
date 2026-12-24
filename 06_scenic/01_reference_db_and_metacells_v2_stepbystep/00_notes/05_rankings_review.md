# 05 cisTarget 排序库（rankings）：审查与评估记录（scenic_v2）

- 时间：2026-11-17（北京时间）
- 审查对象：`workflow_singlecell/modules/05_rankings/build_rankings.py`、`build_rankings.slurm`（只读，未改动）；旧结果 `results/scenic_v1/05_rankings/`（作业 77145）
- 新脚本：`scripts/05_rankings/{01_build_rankings.py, 02_validate_rankings.py, run_05_rankings.slurm}`
- 状态：**完成，验证通过**（作业 77504，见第五节）
- 输出：`02_cistarget_db/05_rankings/`（建库）、`02_cistarget_db/05_rankings_validation/`（验证报告）
- 用户决定：**64 线程**（旧版 24）

## 一、这一步做什么

用 Cluster-Buster 对每个 motif 扫描每个基因的 TSS ±3 kb 序列，得到 CRM 分数，再把每个 motif 的全部基因按分数从高到低排名。
ctx 用这个排名库判断：GRNBoost2 共表达模块里的基因，是不是在某个 motif 的排名里显著靠前。只有靠前的才保留为 regulon 靶基因。
输入是 01 的 `Rice_gene_tss.fasta`（55,986 个基因）和 04 的 `03_final`（1,363 个 .cb + motifs_list）。

## 二、旧脚本逐项审查

| # | 检查点 | 旧版 | 结论 | v2 处理 |
|---|---|---|---|---|
| 1 | 建库程序与参数 | 官方 create_cisTarget_databases（git 304d5dc，2025-06-18）`create_cistarget_motif_databases.py -f -M -m -o -g ^ -t 24 -s 42` | 正确 | 保留；线程改为 64 |
| 2 | `-g ^` | 无注释 | 正确但隐晦。正则 “^” 替换为空，基因 ID 不变；作用是让工具把序列当作“基因”，输出才叫 genes_vs_motifs，ctx 才能按基因用。每个基因只有 1 条序列，“多条取最大”不起作用 | 保留，脚本里写明 |
| 3 | 输入 | 指向 v1 的 TSS FASTA 和 04 结果 | v2 的 TSS FASTA 与 v1 逐字节相同；motif 换成 v2 的 1,363 个（v1 是 1,403 个） | 从 v2 config 的 `inputs.tss_fasta` / `inputs.combined_reference` 读取 |
| 4 | Cluster-Buster 路径 | 靠把环境 bin 加到 PATH 找 `cbust`（登录 PATH 里没有 cbust） | 能用但依赖环境 | 新增 `software.cbust` 绝对路径，用 `--cbust` 传入；运行前检查可执行 |
| 5 | seed 42 | `-s 42` | 正确。seed 只用于同分基因（例如整段没有命中、分数为 0）的随机排序，固定后可重复。注意：工具代码是 `args.seed if args.seed else 随机`，所以 seed=0 会被当成“未设置” | 保留 42；01 遇到 seed=0 就停止 |
| 6 | 线程与 slurm 一致 | YAML 24 线程，slurm `--cpus-per-task=24`，手工同步 | 容易不一致 | 01 检查 `SLURM_CPUS_PER_TASK == threads`，不一致就停止（不会悄悄降线程） |
| 7 | 背景 padding / 屏蔽 | 不加 `-b`、不加 `--mask` | 正确：01 的序列没有额外 padding，也没有小写碱基（已检查：小写 0、非 ACGTN 0），`--mask` 加不加一样 | 保留 |
| 8 | 输出格式 | `RiceCombined.genes_vs_motifs.rankings.feather` 等 3 个文件 | 正确：feather v2（文件头 ARROW1），行 = motif，列 = 基因（int32）+ `motifs` 列，正是 pySCENIC 0.12.1 / ctxcore 0.2 读取的格式 | 保留文件名；02 用 ctxcore 实际打开 |
| 9 | 基因 ID | FASTA 序列名 | FASTA 55,986 条：55,801 个 `LOC-OsXXgXXXXX`，185 个 ChrSy/ChrUn fgenesh 基因（MSU7 自带的 ID）。后面的表达矩阵必须用同一套 ID（`LOC-Os`，不是 `LOC_Os`），否则 ctx 会找不到靶基因 | 02 自动检查旧表达矩阵 loom 的基因 ID 格式和重合数（v2 表达矩阵做好后再查一次） |
| 10 | 内存 / 时间 | 申请 120G、Low 分区 7 天；实际 36 分钟（打分 2,093 秒）、峰值 6.2 GB | 申请远大于需要 | 64G、2 小时、Fast 分区（上限 4 小时）；64 线程预计约 15 分钟 |
| 11 | 验证 | 只核对 gene / motif 集合 | 不够 | 保留这项核对；另加 05-2 独立验证（见下） |

## 三、新增验证（05-2，在 pySCENIC 0.12.1 容器里运行）

1. 用 ctxcore `FeatherRankingDatabase` 打开（ctx 就是这样读的），形状应为 1,363 个 motif × 55,986 个基因。
2. motif 集合 = motifs_list；基因集合 = TSS FASTA = gene_id_map。
3. 没有缺失值；每个 motif 的排名正好是 0…55,985 的一个排列。
4. 排名与分数方向一致：按排名从前到后，分数不增。
5. 与旧排序库比较：基因集合、共有 motif 的 CRM 分数是否完全相同（同一 .cb、同一序列，应该为 0，可以证明 64 线程不改变打分）、排名完全相同的 motif 数（不同只可能来自同分基因的随机打破顺序，因为 motif 集合变了）。
6. 旧表达矩阵 loom 的基因 ID 格式和重合数。

## 四、集群与提交情况

- 8 个计算节点都是 64 CPU / 515 GB。分区：Fast（comput2–8，上限 4 小时）、Normal（comput1–8，12 小时）、Low（默认，10 天）。提交时 comput4 整机空闲。
- **你的账号 QOS 限制：每人最多同时使用 200 个 CPU。** 你另有 3 个 64 CPU 作业在 Low 分区运行（77473 pmat2 已运行约 13 小时、77480 Gap_Aid 约 4.8 小时、77488 EDTA 约 4.4 小时，时间上限都是 10 天），已占 192 个 CPU。
- 所以作业 **77504（Fast，64 CPU）在排队：QOSMaxCpuPerUserLimit**。它要等上面某个作业结束后才会自动开始；开始后约 15 分钟完成，验证会自动运行。
- 另外 77478（64 CPU）在等 77473 结束（afterany）。77473 结束后，77478 和 77504 会争同一份 CPU 额度。

**需要你决定（没有替你降线程）**（已解决：用户选 A 继续等，之后改到 Normal 分区的 comput1 运行，见 5.1）
- A. 继续等（当前状态，不用做任何事）；
- B. 改用剩下的 8 个 CPU 马上跑：按旧版 24 线程 2,093 秒线性推算，打分约 1.7–2 小时，结果完全相同，只是慢。需要先 scancel 77504，再把 `parameters.rankings.threads` 和 slurm 的 `-c` 都改为 8；
- C. 暂停或结束你的某个 Low 作业，让出 64 个 CPU。

## 五、结果（2026-11-17 22:40 补充，北京时间）

### 5.1 作业

- 77504 起初在 Fast 分区排队（先是 QOSMaxCpuPerUserLimit，后来是 Resources：Fast 节点没有 64 个空闲 CPU）。用户指出 comput1 空闲后，用 `scontrol update JobId=77504 Partition=Normal` 改到 Normal 分区，在 **comput1** 上运行。脚本里的 `#SBATCH -p Fast` 没改；以后重跑如 Fast 仍满，可以 `sbatch -p Normal`。
- 状态 **COMPLETED，ExitCode 0:0**；20:47:12 开始，21:02:46 结束，**用时 15 分 34 秒**。
- Cluster-Buster 打分 **784 秒**（旧版 24 线程 2,093 秒，加速 2.67 倍，正好等于 64/24，线程利用接近线性）；写 3 个 feather 和排名约 34 秒；验证约 1.5 分钟。
- **峰值内存 12.1 GB**（MaxRSS 12,117,164 K），申请 64G 足够；TotalCPU 13 小时 20 分，平均约 51 个核在忙。
- `.err` 1,366 行，全部是逐个 motif 的进度信息和 “random seed set to 42”，没有 error、warning、traceback。

### 5.2 输出

| 文件 | 大小 |
|---|---:|
| `RiceCombined.genes_vs_motifs.rankings.feather` | 204,010,338 B |
| `RiceCombined.genes_vs_motifs.scores.feather` | 212,095,834 B |
| `RiceCombined.motifs_vs_genes.scores.feather` | 153,379,426 B |
| `05_rankings_validation/validation_report.txt` | 968 B |

### 5.3 自动验证（05-2）：通过

- ctxcore `FeatherRankingDatabase` 能读，total_genes = 55,986，形状 **1,363 motif × 55,986 基因**；文件头 ARROW1（feather v2），排名为 int32。
- motif 集合 = motifs_list（1,363）；基因集合 = TSS FASTA = gene_id_map（55,986）。
- 没有缺失值；**1,363/1,363** 个 motif 的排名正好是 0…55,985 的排列；1,363/1,363 个排名与分数方向一致。
- 与旧版（1,403 motif）比：基因集合相同；新版 1,363 个 motif 全部在旧版中（旧版多出的 40 个就是 04 选项 B 并掉的 PlantTFDB 舍入近似重复）；**共有 motif 的 CRM 分数最大差 0**，说明 64 线程、换一批 motif 都不改变打分。
- 旧表达矩阵 loom 的 34,438 个基因全部在排序库中（34,405 个 `LOC-Os`，33 个 ChrSy/ChrUn 的 fgenesh 基因），没有 `LOC_Os` 写法。

### 5.4 我额外做的检查（`_scratch/05_extra_check/`，作业 77509，只读）

自动验证里有两个数字需要解释，所以单独查了一遍：

1. **“排名完全相同只有 30/1,363”是不是问题？不是。**
   - Cluster-Buster 输出的分数精度有限（约 3 位有效数字，如 20.3、723），每个 motif 中位数 **97%** 的基因与别的基因同分；1,363 个 motif 没有一个是“无同分”的。
   - 旧版排名用新版分数检查，也是 1,363/1,363 方向一致；新旧分数又完全相同，所以两版的差别**只可能在同分基因内部**。
   - 同一个 seed 结果仍不同，是因为 motif 集合从 1,403 变成 1,363，随机数被分配到每个 motif 的顺序变了。
   - 对 ctx 的实际影响：每个 motif 前 5,000 名（ctx 默认 rank_threshold）的基因集合，新旧相比中位数只差 **5 个基因**；1,281 个 motif 有至少 1 个不同。最大差 4,562 个来自下面第 2 点的全 0 motif。
   - 结论：这是 cisTarget 本身的特点（同分随机打破），不是错误；seed 固定后 v2 自身可以重复。
2. **“分数为 0 的比例最高 1.000”**：有 1 个 motif 在所有基因上都是 0 分。
   - `RiceCombined_ff27c27f31791902` = CIS-BP `M08183_3.10`（DAP-seq，O'Malley 2016），注释给 6 个 YABBY TF（YAB1/2/3/4/6 和 LOC-Os03g11600；CIS-BP 的家族栏写的是 “Sox”）。矩阵 30 bp，几乎每个位置都是单一碱基（信息量极高），在任何一条 6 kb 序列上都达不到 Cluster-Buster 的 CRM 阈值。
   - 后果：它的排名完全由 seed 决定，等于随机，不提供任何 motif 证据。旧版也一样（分数相同）。
   - 影响很小：这 6 个 TF 都还有 5–6 个其他 motif，没有 TF 因此失去 motif 支持；随机排名在 ctx 中达到 NES ≥ 3 的机会很低。
   - 处理：**暂不重建排序库**（重建要 15 分钟，而且要改 04 的 motif 列表）。ctx 之后检查有没有 regulon 只靠这个 motif；如有，剔除。以后如果加 motif 库，可以在 04 加一条“全 0 分 motif”的检查。
   - 0 分比例分布：中位数 0.0001，90% 分位 0.069；28 个 motif 超过一半基因是 0 分，只有 2 个 ≥ 90%（上面那个全 0 的，和 `RiceCombined_21ec7792cc01c21b` = CIS-BP M08064，98% 为 0、最高分 723，说明只有少数强位点）。只要非 0 基因数多于 ctx 实际用的排名前部（默认 rank_threshold 5,000、AUC 取前 5% 约 2,800 个），前部就不受随机打破影响；只有这 2 个 motif 在第 5,000 名处落入 0 分区。

### 5.5 结论

05 没有问题，可以进入下一步。排序库路径已写进 `config.yaml` 的 `inputs.rankings`。
