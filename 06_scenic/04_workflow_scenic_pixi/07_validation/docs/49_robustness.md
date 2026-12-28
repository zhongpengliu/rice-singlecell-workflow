# 49 · 参数敏感性与稳健性验证

[项目首页](../../README.md) · [模块首页](../README.md) · [46 证据分级](46_dap_grades.md) · [47 匹配背景](47_enrichment.md) · [48 motif 与峰顶](48_motif_position.md)

**换扫描门槛、距离范围、对照条件或参考峰后，哪些结果仍然成立？** 本步冻结第 46–48 步结论，以第 48 步 P1 的 333 条近峰顶命中为主要比较名单。调整参数只用于评估敏感性，不改分级、不重做网络、不从替代设置中挑选新门槛。

本批 P1 在 50 bp 下，宽松、原始、严格三档分别命中 356、333、234 条。其中 **187 条在全部 96 种设置下均命中**。去掉贡献最多的两个 TF 后，P1 相对匹配背景仍为 2.71 倍。建议先读[本批结果](#本批结果)，逐条核对时看[查询示例](#查询示例)。

## 准备输入

在含 `pixi.toml` 和 `pixi.lock` 的项目根目录执行。使用已安装的 [base 与 r 环境](../../00_environment/07_management.md)，批次名为 `rice`。换批次时请同时替换批次名和路径。先完成同一批次的上游复检。

- [第 18 步](../../02_database/docs/18_promoters.md)的启动子 FASTA、BED 和坐标表，原始 MSU7 基因组，原始 `selected.meme`、第 21 步 .cb、正式注释和第 34 步成员表。路径同[第 48 步](48_motif_position.md#准备输入)。
- `07_validation/evidence/rice/` 的等级与峰对，`motif_position/rice/` 的扫描、逐边位置和参考峰表。
- 49D 另读 `07_validation/enrichment/rice/` 下的 47A 匹配组与基因特征、47B 基因打分和 47C 配对与汇总。

**一次执行一条命令。** 各项处理和复检独立运行，互不提交。每次处理成功后，再单独执行相应复检。已有结果可直接复检。处理遇到已有目录会停止，重跑时换新路径，后续命令也要指向新路径。计算集群可选用[单独提交到 Slurm](#提交到-slurm)的命令。

结果均在 `07_validation/robustness/rice/` 下。每项的处理日志应有 `DONE`，复检末行应有对应编号的 `PASS`，同时确认退出码为零。

## 49A 比较三档扫描门槛

[处理](../scripts/49_scan_thresholds.py)在第 46 步全部 628 条关系上使用原矩阵重扫至 1e−3，再从同一份位点取 1e−4 和 1e−5 两档。原 48A 位点只保留至 1e−4，不能直接从它恢复更宽松的命中。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_scan_thresholds.py rice 07_validation/robustness/rice/scan
```

[独立复检](../scripts/check_scan_thresholds.R)从 MSU7 基因组、.cb 矩阵及网络成员重算序列、分数上尾和全部坐标，另核对原 48A 的每条位点。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_scan_thresholds.R rice 07_validation/robustness/rice/scan
```

- `scan/by_threshold.tsv` 每档一行。`attainable_motifs` 是能达到门槛的不同矩阵数，`evaluable_edges` 要求该关系至少有一个可达矩阵且有不含未知碱基的窗口。
- `scan/scans.tsv` 每条关系的每个矩阵一行。`min_p` 是最高分的背景上尾概率，`sites_1e3`、`sites_1e4`、`sites_1e5` 依次表示三个负指数门槛下的命中数。
- `scan/sites.tsv` 是最宽松一档的位点及 `p_site`。沿用 [48A 的打分与去重](48_motif_position.md#48a-扫描位点)。所有门槛均为单个窗口、单个方向的名义上尾概率，未做全启动子多重检验校正。

## 49B 比较命中集合

[处理](../scripts/49_parameter_grid.py)只比较两个峰顶都唯一归属、在两峰交集内且跨板的关系，保留 P1、P2。P3、P4 只参加 49A。以下各行取值相互组合，共 96 种设置。

| 参数 | 比较内容 | 主设置 |
| --- | --- | --- |
| `rule` | `max` 两份信号均严格高于本板最大对照，`median` 均严格高于中位数 | `max` |
| `pair_mode` | `any` 允许任一合格峰对，`fixed` 先定一对峰再看 motif | `any` |
| `scope` | `all` 全部参考序列，`main` 去掉 ChrSy 和 ChrUn | `all` |
| `p_limit` | 1e−3、1e−4、1e−5，含等号 | 1e−4 |
| `radius_bp` | 25、50、100、200 bp，两侧都要满足，含等号 | 50 bp |

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_parameter_grid.py rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid
```

[独立复检](../scripts/check_parameter_grid.R)从第 46 步单峰的板号、归属数、位置和信号重新判定，另用按关系和设置排列的布尔矩阵复算交集与并集。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_parameter_grid.R rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid
```

**先看对照条件，再看峰对。** `median` 允许同一 P1 关系下所有超过中位数的合格峰对，包括只达到 P2 的峰对。[48B](48_motif_position.md#48b-核对同一位点)只认与关系最高等级一致的峰对。为了复原 48B，程序另按 P1 用 `max`、P2 用 `median` 核对原始距离和参考峰。固定峰对时不使用 motif 信息，先按峰顶间距最小，再按共同区间最长，最后按 GSM 和原峰行号排序。

| 文件 | 如何读 |
| --- | --- |
| `grid/grid.tsv` | 每个设置的纳入数 `eligible`、可评估数 `evaluable`、命中数 `hits`。比例 `hit_pct` 和 `evaluable_pct` 分别以纳入数和可评估数为分母 |
| `grid/overlap.tsv` | `primary` 对照原 P1 主名单，`same_group` 固定当前信号、选峰、染色体范围，只比较位点门槛和距离，参照为 1e−4 与 50 bp。保留率为交集数除以参照数乘 100，Jaccard 为交集数除以并集数。分母为零记 `NA` |
| `grid/by_edge.tsv` | 每条关系每个信号条件、位点门槛一行。`any_bp` 和 `fixed_bp` 是同一完整位点到两个峰顶的较远距离的最小值，保留半个碱基。没有共同位点时为 `NA` |
| `grid/anchors.tsv` | 每条关系每个可用信号条件的参考峰、峰顶和截到启动子范围内的共同区间。坐标为 0-based 左闭右开 |
| `grid/stability.tsv` | 逐边记录纳入、可评估和命中的设置数。普通染色体的 P1 可纳入 96 种，P2 只纳入 48 种，特殊序列再减半。不同分母不能直接排名 |

## 49C 复核固定峰对的命中机会

[处理](../scripts/49_fixed_peak_chance.py)对 48 种固定峰对设置计算位置期望。窗口越宽或位点越多，其他位置也越容易命中。用这一项判断观察数增加了多少，基于峰内可用位置的期望又增加了多少。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_fixed_peak_chance.py rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance
```

[独立复检](../scripts/check_fixed_peak_chance.R)改用 1-based 闭区间，减去邻近启动子占用的碱基，按原样本方向平移，逐个位置计算两侧距离。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_fixed_peak_chance.R rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance
```

- `chance/by_anchor.tsv` 固定实际交集内的位点和两峰顶间距。共同平移两个峰顶，两者都须留在交集内且只归属目标启动子。一个平移位置即使有多个位点符合也只计一次。`chance` 为达标位置数除以全部可用位置数。概率为 0 或 1 时 `informative=0`，移动位置不会改变结论。
- `chance/summary.tsv` 和 `chance/by_tf.tsv` 给出命中数、期望数及倍数。期望是各关系概率之和。无共同位点的关系概率为零。不可评估的关系也不会贡献命中或期望，请结合 49B 的分母解释。期望为零时倍数为 `NA`。

沿用[第 48 步的峰内模型](48_motif_position.md#48c-检验峰内位置集中)，假设每个可用位置等可能。实际峰顶可受峰形和峰调用规则影响。`any` 会按命中机会搜索多对峰，不套用单对峰的参照模型。

## 49D 逐个排除 TF

[处理](../scripts/49_leave_tf_out.py)先报告完整结果，再逐一排除第 47 步可做跨板比较的每个 TF，最后同时排除在主设置中贡献命中最多的两个 TF。两名按原主名单计数，平局按编号。其他设置不重新选择这两个 TF。只有一个有命中的 TF 时不做双排除。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_leave_tf_out.py rice 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance 07_validation/robustness/rice/influence
```

[独立复检](../scripts/check_leave_tf_out.R)从 47A 匹配组、47B 基因打分重算背景权重，从 48B 取主名单，并按 TF 分别累计 49B 距离与 49C 的位置数。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_leave_tf_out.R rice 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance 07_validation/robustness/rice/influence
```

| 文件 | 如何读 |
| --- | --- |
| `influence/background.tsv` | 按原 47C 匹配组计算体外结合富集。每个匹配组中 k 个背景各占 1/k。仅对已匹配候选统计观察数和背景期望。排除 TF 时移去它的所有组，其他组不重新匹配。这里的 `max`、`median` 对应 P1 和 P1+P2 |
| `influence/position.tsv` | 每个设置与排除场景一行。按 49B 纳入关系重新汇总。固定参考峰时另给 49C 的期望和倍数。保留没有匹配背景但能评估位置的关系 |
| `influence/by_tf.tsv` | 每个有纳入关系的 TF 在各设置中的贡献。`expected` 和 `fold` 只用于固定峰对。单个 TF 没有可用关系时，不能据此判定没有体外结合 |

场景 `full` 表示不排除，`leave_one` 表示逐个排除，`leave_top2` 表示同时排除前两名。第 47 步的**背景期望**与第 48 步的**峰内位置期望**有不同分母。本步不重新分配置换标签，不为每种设置报告新的 P 值。所有比较均为描述性的敏感性分析。

## 本批结果

### 位点门槛和距离

49A 复核 628 条关系、53 个矩阵和 2,721 个扫描组合。下表后三列使用全部序列上的 P1，距离固定为 50 bp。

| 位点门槛 | 可达矩阵 | 可评估关系 | 位点记录 | P1 任一峰对 | P1 固定峰对 | 固定峰对期望 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1e−3 | 53 | 628 | 27,443 | 356 | 355 | 240.02 |
| 1e−4 | 53 | 628 | 7,059 | 333 | 322 | 170.40 |
| 1e−5 | 49 | 610 | 2,342 | 234 | 219 | 95.70 |

最严格一档有 4 个矩阵达不到门槛，涉及 173 条关系。155 条还有其他可用矩阵。其余 18 条来自 `LOC_Os10g40810`，其中 8 条 P1、10 条 P2。此时 P1 命中占全部 P1 的 234/364，按可评估关系计算为 234/356。主名单减少的 99 条中有 5 条不可评估。

固定原位点门槛 1e−4，比较距离对 P1 的影响。Jaccard 一列比较任一峰对的名单与 333 条主名单。

| 半径 | 任一峰对 | Jaccard | 固定峰对 | 固定峰对期望 | 实际 / 期望 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 25 bp | 286 | 0.859 | 274 | 98.06 | 2.79 |
| 50 bp | 333 | 1.000 | 322 | 170.40 | 1.89 |
| 100 bp | 340 | 0.979 | 330 | 266.38 | 1.24 |
| 200 bp | 341 | 0.977 | 332 | 328.19 | 1.01 |

从 50 放宽到 200 bp，任一合格峰对只增加 8 条命中。固定峰对下，200 bp 时的实际数已经非常接近模型期望。距离窗口明显影响位置集中的解释。

### 对照条件、参考序列和 TF 贡献

- 在 1e−4、50 bp 下，P1 的任一峰对与固定峰对分别命中 333、322 条。放宽到中位数时分别为 459、442 条。第 49 步允许的峰对增多，5 条 P1 的预选峰对改变。中位数模式的固定峰对期望因此为 248.86，第 48 步按原等级计算为 248.45。两次的 442 条实际命中逐条相同。
- 去掉 ChrSy 和 ChrUn 后 P1 命中不变。中位数模式去掉了 1 条 ChrSy 的 P2，任一峰对从 459/521 变为 458/520。该关系在 47A 未匹配，剔除它不会改变已匹配组的富集倍数。
- 187 条 P1 在全部 96 种设置中命中，涉及 7 个 TF、187 个不同靶基因。另有 4 条 P1 在可评估的 64 种设置中全部命中，最严一档无法评估。P2 不参加最大对照比较，不与 96/96 合并。
- 主名单中 `LOC_Os10g40810`、`LOC_Os10g28340` 各贡献 147、78 条，合计 225/333。排除结果见下表。逐个排除列是每项的最小值至最大值。

| P1 比较 | 全部 TF | 逐个排除 | 同时排除前两名 |
| --- | ---: | ---: | ---: |
| 相对匹配背景倍数 | 3.75 | 3.24–4.64 | 2.71 |
| 固定峰对实际 / 期望，1e−4、50 bp | 1.89 | 1.78–2.01 | 1.86 |

同时排除两名后，在 409 条有匹配背景的候选中观察到 126 条 P1，背景期望 46.50 条。对剩余 126 条 P1 核对位置，任一峰对命中 108 条，固定峰对命中 105 条，位置期望 56.55 条。富集方向仍保留，强度随 TF 构成变化。

**解释边界。** 96 种设置共享原始数据，部分结果相同，不能当作 96 次独立实验。命中次数是对这组参数的描述，不能当成每条边成立的概率。没有重复拟合 GRN、改变启动子范围或加入其他实验。TF–motif 对应仍为 C 级，体内结合、细胞类型和调控方向仍待验证。

### 查询示例

列出实际纳入且命中全部 96 种设置的 P1。第 6、7、8 列依次为纳入、可评估和命中设置数。

```bash
awk -F '\t' 'NR==1 || ($3=="P1" && $6==96 && $7==96 && $8==96)' 07_validation/robustness/rice/grid/stability.tsv
```

固定 1e−4、50 bp，查看 P1 的固定峰对在各排除场景下的实测值与模型期望。两条查询只打印结果。

```bash
awk -F '\t' 'NR==1 || ($1=="max" && $2=="fixed" && $3=="all" && $4=="1e-4" && $5==50)' 07_validation/robustness/rice/influence/position.tsv
```

## 提交到 Slurm

下面与前文直接运行的八条命令相对应。选择一种方式即可。按所在集群要求补充账户和分区，确保计算节点可调用 Pixi。每次只投递一项，先查 `COMPLETED`、退出码 `0:0` 和相应日志，再手动选择下一项。

**49A 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_A_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_scan_thresholds.py rice 07_validation/robustness/rice/scan"
```

**49A 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_A_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_scan_thresholds.R rice 07_validation/robustness/rice/scan"
```

**49B 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_B_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_parameter_grid.py rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid"
```

**49B 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_B_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_parameter_grid.R rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid"
```

**49C 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_C_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_fixed_peak_chance.py rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance"
```

**49C 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_C_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_fixed_peak_chance.R rice 07_validation/robustness/rice/scan 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance"
```

**49D 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_D_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/49_leave_tf_out.py rice 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance 07_validation/robustness/rice/influence"
```

**49D 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/49_D_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_leave_tf_out.R rice 07_validation/robustness/rice/grid 07_validation/robustness/rice/chance 07_validation/robustness/rice/influence"
```

到第 49 步停止。各脚本只执行指定任务。
