# 04 GRN（GRNBoost2 共表达网络）审查记录

日期：2026-11-17/18（北京时间）。状态：**G1–G5 已按推荐并入 config；作业 77532_0（种子 42）于 8 小时 TIMEOUT；已按推荐提高内存/时限并重跑（只提交 --array=0）。未提交 1–9，未跑正式验证，未开始 ctx。**

## 一、这一步做什么
对 loom 里的每个基因（target），用 1,525 个候选 TF 的表达去回归它的表达（梯度提升树），
每个 TF 的特征重要性 = 这条 TF→target 边的强度。输出是一张三列表 `TF  target  importance`（adjacencies）。
它只是"共表达"证据，下一步 ctx 会用 motif 富集去掉没有直接结合证据的边、生成 regulon。

输入：
- `03_expression/01_metacells/05_expression_for_scenic.loom`：3,520 metacell × 27,979 基因，log1p(CP10k)；行属性 `Gene`，列属性 `CellID`、`nGene`
- `03_expression/01_metacells/06_grn_TF_list.txt`：1,525 个 TF（全部在 loom 中，03 验证已确认）

## 二、旧流程（只读）做了什么
`workflow_singlecell/modules/07_grn/run_GRN_16workers_4threads.py` + `run_GRN.slurm`，作业 77149：
- `pyscenic grn`（grnboost2，`--seed 1`），自建 dask LocalCluster：16 worker × 4 线程，每 worker 30 GB；
- 输入 2,714 metacell × 34,438 基因、793 TF；
- Normal、comput6、64 CPU、申请 490G；用时 47:14（推断约 45 分钟），TotalCPU 36.2 小时 → 平均只有约 46 核在忙；MaxRSS 20.8 GB；
- 输出 `results/scenic_v1/07_grn/01_GRNBoost2_adjacencies.tsv`：13,224,256 条边，660 MB；
- 输出检查只有"文件非空"。

## 三、读源码确认的事实（pySCENIC 0.12.1 容器：arboreto 0.1.6、dask/distributed 2022.11.1、sklearn 1.1.3）
1. **GRNBoost2 参数**：`GradientBoostingRegressor(learning_rate=0.01, n_estimators=5000, max_features=0.1, subsample=0.9)`，
   用 out-of-bag 改进做早停（窗口 25）；importance = `feature_importances_ × 实际树数`。GENIE3 = 1000 棵随机森林、max_features='sqrt'。
2. **可复现性**：arboreto 对**每个 target 单独**用 `random_state=seed` 新建回归器（`core.fit_model`），
   所以结果只取决于种子，与 dask 调度顺序、worker 数、线程数无关。`--seed` 不给时 = 随机 → 不可复现。
3. **无自环**：`core.clean()` 在回归前把 target 自己从 TF 矩阵里去掉；**只保留 importance > 0 的边**（`to_links_df`）。
4. `arboreto_with_multiprocessing.py` 在容器 `/opt/venv/bin/` 里（不在 PATH，需写全路径）。它用 `multiprocessing.Pool.imap(chunksize=1)`，
   调用同一个 `infer_partial_network`，所以同种子结果应与 dask 版一致。
   **潜在问题（读代码推断，未在全量上实测）**：它把整个表达矩阵绑在 `partial` 里，Pool 每个任务都要重新序列化一次；
   全量 27,979 个 target × 约 0.4–0.8 GB 矩阵 → 可能出现严重的序列化瓶颈。小测试矩阵只有 2,000 基因，看不出这个问题。
5. **pySCENIC 的一个小 bug**：`find_adjacencies_command` 里用 `len(ex_mtx.columns.isin(tf_names))` 统计"匹配的 TF"，
   这永远等于基因总数，所以"TF 匹配不足 80%"的警告永远不会触发 → **TF 是否在 loom 里必须自己检查**（03 验证已做；04 验证再查一次）。
6. 输出：pySCENIC 按 importance 全局降序写 tsv（后缀 `.tsv` → 制表符）。

## 四、小测试（`_scratch/04_grn_test/`，作业 77524，Fast，8 核，19.5 分钟，MaxRSS 2.9 GB）
子集：从 1,525 TF 中随机取 50 个（rng 种子 1）+ 1,950 个非 TF 基因，全部 3,520 metacell。
| 运行 | 方式 | 种子 | 用时 | 边数 |
|---|---|---|---|---|
| A | `pyscenic grn`（dask，8 worker） | 42 | 275 s | 96,110 |
| B | 同 A 再跑一次 | 42 | 274 s | 96,110 |
| C | `arboreto_with_multiprocessing.py`（8 进程） | 42 | 280 s | 96,110 |
| D | `pyscenic grn` | 43 | 276 s | 96,149 |

- A = B = C：**逐值完全相同**（最大差 0）→ 固定种子完全可复现，dask 与 multiprocessing 等价；
- A vs D（只换种子）：importance Spearman 0.964；全局 top 10% 边 Jaccard 0.821、top 1% 只有 0.730；**每个 target 的 top-5 TF 只有 86% 重合**；
  → 单次运行有明显的随机波动，排在前面的边约有 1/7 会因为种子不同而换掉；
- 所有运行：无自环、TF 全在列表里、无 NaN、importance 全 > 0。

脚本端到端测试（`_scratch/04_grn_test2/`，用 `scripts/04_grn/` 草稿 + 测试 config，seeds [42, 43]，dask 4 worker × 2 线程）：
- 作业 77528（数组 0–1，Fast，8 核）：每次 5.7 分钟，MaxRSS 1.3 GB；77529 验证 1.2 分钟，"全部通过"；
- run_00（种子 42）与 A.tsv、run_01（种子 43）与 D.tsv **逐字节相同** → 自建 LocalCluster（不同 worker/线程数）不影响结果；
- 验证报告：两次运行边集 Jaccard 0.969，Spearman 0.964，**全局 top 1% 边 Jaccard 只有 0.730**（越靠前的边随种子变化越明显）；
  （50 个 TF 时每 target top50 = 全部边，所以这一项与边集 Jaccard 相同；全量 1,525 TF 时才有区分度）；
- 旧 GRN 对照代码能跑通（子集上只作功能测试，数字无意义）；
- 测试后的两处小修改（不影响结果）：dask 仪表盘端口改为随机（`:0`，避免同节点两个任务都抢 8787 的警告）；日志里打印实际 scheduler 地址。

## 五、旧流程的问题 / 可以改进的地方
1. **内存申请严重过量**：申请 490G，实际峰值 20.8 GB；占着整节点内存会挡住别人和自己的其他作业。
2. **只跑一次**：种子固定（=1）所以可复现，但没有评估随机波动；本次测试显示 top 边约 14% 随种子变化。
3. **CPU 利用率约 72%**：16 worker × 4 线程，梯度提升里的 Python 循环要抢 GIL；改为更多 worker、更少线程会更好。
4. **检查太弱**：只检查文件非空；没检查 TF/target 合法性、自环、覆盖率、importance 分布；加上 pySCENIC 自身 80% 警告失效，TF 名不匹配也不会被发现。
5. 输入变化（不是 bug，是 03 的决定）：793 → 1,525 TF（D6），34,438 → 27,979 基因（D5），2,714 → 3,520 metacell（D1–D3）。

## 六、需要你决定的事（G1–G5）
**G1 算法**
- A：GRNBoost2（**推荐**）。pySCENIC 官方默认，速度快，与旧流程可比。
- B：GENIE3。随机森林，更慢（约 5–10 倍），结果不一定更好。

**G2 并行后端**（两者结果已测试逐值相同，只是工程差别）
- A：dask，脚本里自建 LocalCluster，worker 数 / 线程数 / 每 worker 内存上限写在 config（**推荐**；与旧流程、官方 CLI 相同，矩阵只分发一次）。
- B：`arboreto_with_multiprocessing.py`。不依赖 dask，但全量可能有序列化瓶颈（见三.4）；作为 dask 出问题时的备选。

**G3 运行次数**
- A：只跑 1 次（种子 42）。约 1.5–2 小时；后续 ctx/AUCell 也只跑 1 次。
- B：10 次（种子 42–51），ctx 之后做 regulon 层面的一致性（保留在 ≥ X% 次运行中都出现的 regulon / target，pySCENIC 官方 multi-run 做法）。
  GRN 总计约 15–20 小时 × 64 核；ctx 也要跑 10 次。
- C：先跑 1 次（run_00，种子 42）走通 05 ctx → AUCell 全流程；确认没问题后再补 run_01–09 做稳健性（**推荐**）。
  脚本已按数组作业设计：`--array=0` 先跑 1 次，之后 `--array=1-9%2` 补跑，不需要改代码。
- 不推荐"把 10 次 importance 平均成一张网络再做 ctx"：pySCENIC 官方不这样做，也会掩盖随机性。

**G4 进入 ctx 之前是否预过滤边**
- A：不过滤（**推荐**）。ctx 自己按 importance 建模块（top50、top 5/10/50 个 TF/target、阈值 0.75/0.90 等），提前截断会改变模块。
- B：按 importance 阈值或每 target top-N 截断，只是为了省空间，不建议。

**G5 资源**
- A：Normal，64 CPU，200G，8 小时；dask 32 worker × 2 线程，每 worker 上限 6 GB（**推荐**）。
- B：64 worker × 1 线程（CPU 更满，但每 worker 都持有一份矩阵，内存约翻倍，单 worker 内存更紧）。
- 同时并发：QOS 每人 200 CPU，你常有其他作业占 176–192 CPU → 10 次运行用 `%1` 或 `%2` 限流；可能要排队。

## 七、资源 / 用时估计
- 计算量 ≈ 旧版 ×（27,979/34,438）×（3,520/2,714）×（1,525/793）≈ 2.0 倍 → 64 核上每次约 **1.5–2 小时**（旧版 47 分钟）；
  小测试每 target 约 1.1 核·秒（50 TF），旧版约 3.6 核·秒（793 TF），按 TF 数与 metacell 数外推得到同一量级。
- 内存：旧版峰值 20.8 GB（16 worker）；新矩阵 3,520 × 27,979（约 0.4 GB float32 / 0.8 GB float64），32 worker 各持一份 → 预计 40–100 GB，申请 200G 留余量。
- 输出：旧版 1,322 万条边 660 MB；新版预计 1,500–2,500 万条边、约 0.8–1.3 GB / 次；10 次约 10–13 GB。
- 10 次总计：约 15–20 小时 × 64 核；`%2` 并发时墙钟约 8–10 小时，`%1` 约 15–20 小时。

## 八、脚本草稿（`scripts/04_grn/`，草稿也备份在 `_archive/04_scripts_draft/`）
- `01_run_grn.py --config C --run-index I`：一个种子一次；dask（自建 LocalCluster，`if __name__ == "__main__"` 保护）或 multiprocessing；
  先写 `.tmp` 再改名；输出目录已存在就报错；写 `run_info.txt`（种子、后端、worker、用时、边数、输入 md5、命令）。
- `02_validate_grn.py --config C`：表头；TF ⊂ 列表；target ⊂ loom；无自环；无重复边；importance 有限且 > 0；有边 TF/target 覆盖；
  importance 分位数；运行间（以 run_00 为参照）边集 Jaccard、Spearman、全局 top1% Jaccard、每 target top-50 Jaccard；
  与旧 GRN 对照（只作参考）。
- `run_04_grn.slurm`（数组作业）、`run_04_grn_validate.slurm`。
- `config_04_grn_draft.yaml`：`inputs.grn_loom / grn_tf_list / old_grn_adjacencies`、`outputs.grn / grn_validation`、`parameters.grn`。
  **等你对 G1–G5 拍板后再并入 `scripts/config.yaml`**（并入前备份）。

## 九、测试作业清单（全部已结束，无遗留）
| 作业 | 内容 | 状态 | 用时 |
|---|---|---|---|
| 77522 | 容器内 pySCENIC/arboreto 源码检查 1 | COMPLETED | 1:06 |
| 77523 | 源码检查 2（multiprocessing 脚本、cli、core） | COMPLETED | 0:54 |
| 77524 | 子集测试 A/B/C/D | COMPLETED | 19:31 |
| 77528_0/1 | 草稿脚本端到端（种子 42/43） | COMPLETED | 5:44 / 5:46 |
| 77529 | 草稿验证脚本 | COMPLETED | 1:12 |
测试目录：`_scratch/04_grn_inspect/`、`_scratch/04_grn_test/`（子集 loom 14 MB + 4 个 tsv 各 4.7 MB）、`_scratch/04_grn_test2/`、上传暂存 `_scratch/uploads_20261117_04grn/`。


## 十、作业 77532_0 的 TIMEOUT（北京时间）

正式第一次提交：`sbatch --array=0 scripts/04_grn/run_04_grn.slurm` → 作业 **77532_0**。

| 项 | 值 |
|---|---|
| 分区 / 节点 | Normal / comput1 |
| 申请 | 64 CPU / 200G / 8 小时；dask 32 worker × 2 线程，每 worker 上限 6GB；种子 42 |
| 开始 | 2026-11-18 00:37:58 |
| 结束 | 2026-11-18 08:38:23 |
| 状态 | TIMEOUT（Elapsed 08:00:26，TimeLimit 08:00:00） |
| batch ExitCode | 0:15（被 slurm 因时限 SIGTERM） |
| sacct MaxRSS | 24,676,392 KB ≈ 23.5 GiB（batch 步骤；未必合计全部 worker） |
| 输出 | `04_grn/01_adjacencies/run_00_seed42/adjacencies.tmp.tsv` 始终为 0 字节（pySCENIC 等全部算完才一次写出） |

日志要点：
- 00:38:50 进入 Inferring regulatory networks；图分成 32 个 partition（每个 worker 一个，约 874 个 target）。
- **03:33:56** `distributed.worker_memory`：worker `tcp://127.0.0.1:40299`（pid 829147）超过 95% 内存预算，nanny 重启该 worker。
- **06:23:57** 同样警告：worker `tcp://127.0.0.1:37101`（pid 829159）被重启。
- 08:38:23 `JOB 77532 ON comput1 CANCELLED DUE TO TIME LIMIT`。
- 整个 8 小时没有任务进度日志（pySCENIC 这一阶段默认不打印），当时无法区分是在缓慢推进还是重启后卡住。
- 01:24 抽查时 CPU 约 97.6%、32 个 worker 各约 200%，说明至少前 46 分钟是在算，不是一上来就死锁。

判断：
1. **每 worker 6GB 偏紧。** 两次重启都明确写了 "exceeded 95% memory budget"。arboreto 把任务分成 32 个大分区，worker 被重启会丢掉该分区里已算完的 target，整个分区要重跑，可能再增加数小时。
2. **8 小时时限不够。** 原先按旧流程 47 分钟 × 约 2 倍估成 1.5–2 小时，没有把 worker 重启和 TF 数增加后单 target 更慢估计进去。
3. 算法、种子、GRNBoost2 参数本身没有问题；这是资源和观测不足，不是结果算错。

失败目录已归档（不删除）到 `_archive/04_grn_run00_seed42_job77532_TIMEOUT/`（含 0 字节 tmp、slurm 日志副本、sacct、dask 临时目录）。官方路径 `04_grn/01_adjacencies/run_00_seed42/` 已移走，以便重跑。

## 十一、按推荐重跑种子 42（2026-11-18 批准）

只改工程配置，**不改算法、种子、GRNBoost2 参数、worker 数和线程数**：
- `parameters.grn.dask_memory_limit`：6GB → **12GB**（32 × 12 = 384 GB ≤ 申请 400G）。config 只改了这一项（备份 `scripts/config.yaml.bak_before_04grn_rerun`）。
- slurm：`--mem=400G`，`-t 12:00:00`（Normal 上限 12 小时）。备份 `scripts/04_grn/run_04_grn.slurm.bak_before_04grn_rerun`。
- `01_run_grn.py` 增加每 60 秒的心跳：任务状态计数、worker 内存/溢出、worker 离开/加入（重启次数），写入 stdout 和 `progress.log`。只读 scheduler，不改变计算。
- 仍只提交 `--array=0`（种子 42）。1–9、验证、ctx 都不提交。

重跑作业：**77543_0**。提交命令（在 `scripts/04_grn/` 下）：`sbatch --array=0 run_04_grn.slurm`。
2026-11-18 09:02:04 起在 comput5 上 RUNNING（申请 64 CPU / 400G / 12 小时；日志写 mem=409600）。心跳已写入 `progress.log`。未提交 1–9、验证或 ctx。
