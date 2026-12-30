# 第 65 步 · 日本晴候选调控网络与细胞类型报告

[回到 09 V2 总览](../README.md)　·　[统一运行顺序](../docs/commands.md)

**V2 运行名**　示例使用 `rice`。若从第 61 步改用 `repeat66`，请同步替换 09 V2 的输入、输出和查询路径中的运行名。第 02 至 08 模块路径保持不变。

[输入、方法和图例](docs/65_methods.md)　·　[绘图工具](scripts/graphics65.py)　·　[独立图像检查](scripts/verify65.py)

本模块只读取已核查的结果，不重新推断网络、不改变第 64 步分级。输出为 8 张独立图、10 页中文报告及一张网页补充矩阵。主图与结论针对本批日本晴数据。命令均从含 `pixi.toml` 的正式分析项目根目录执行。

## 已有正式结果时

以下路径相对 `09_candidate_prioritization/v2/step65_visualization/`。图件和报告含具体基因编号，源码包不含分析结果。

- **先看网页** `report/rice/candidates.html`。浏览器本地打开，可离线跳转。选择靶基因或点击图 E 至 H 的对应行，可在四幅图及完整矩阵中同步高亮。点击同一条关系或“重置”恢复。高亮不改变分母。图 F 只列优先关系，选择待核关系时该图没有高亮行。
- **打印和固定版式**用 `report/rice/candidates.pdf`。第 1 页概览，第 2 至 9 页是图 A 至 H，第 10 页给出总体对照和解读边界。网页补充矩阵不在这 10 页中。
- **回查单图**时，用下表所列路径选择 `.svg`、`.pdf` 或 `.png`。PDF 内嵌字体，SVG 文字可编辑，PNG 为 3600 × 2545 像素。网页的“全部 56 组”包含 14 条关系与 56 个原始类型组合的 784 个分类结果。

| 页 | 图件路径（省略后缀） | 阅读重点 |
|---|---|---|
| 2 | `selection/rice/A_selection` | 19,424 条关系如何逐层缩小，未进入各层的原因 |
| 3 | `selection/rice/B_grades` | 187 条逐条分档，区分匹配缺口、强反向和不可比 |
| 4 | `evidence/rice/C_factors` | 7 个 TF 的绝对贡献、模型状态和 P1 位置检验 |
| 5 | `evidence/rice/D_paths` | 41 条加严关系与 52 条组别记录，路径如何进入 14 条查阅名单 |
| 6 | `networks/rice/E_review` | 3 个 TF 与 14 个靶基因，包含 3 条待核关系 |
| 7 | `networks/rice/F_first` | 2 个 TF、11 个靶基因和 4 个细胞类型组合 |
| 8 | `contexts/rice/G_types` | 12 个有加严或强反向记录的组合，末列列出全部组的计数 |
| 9 | `contexts/rice/H_samples` | 15 条入选记录的两份样本相关与共同检出率差 |

## 运行和复检

从含 `pixi.toml` 的项目根目录提交作业。首次运行前核对[输入、字体与依赖](docs/65_methods.md)。在已有结果的项目里，**只运行下面相应的复检命令**。每个代码块独立执行，无需手工创建图件目录。

- 图件运行名同时选择第 61 至 64 步同名结果。完整复现请统一使用新名称，例如 `repeat66`。允许英文字母、数字、下划线和短横线，以字母或数字开头。
- A 至 D 可分别提交。逐项确认作业退出码为 0、处理显示 `DONE`，再单独运行该项复检。复检显示 `PASS` 后再决定是否汇编。脚本不自动启动下一项。
- E 有两个参数，依次为图件运行名和报告运行名。若四组图都使用 `repeat66`，处理和复检都填 `repeat66 repeat66`。仅重新汇编已有正式图件时可用 `rice report02`。已有输出目录将停止，失败时保留现场，需要新运行名时从第 61 步重做。
- 示例使用 `-E -s -B`，以便导入同目录脚本并忽略外部 Python 设置、用户站点包，避免生成字节码。复检使用断言，不要加 `-O`。所有命令均不联网、不重新安装环境。

### 65A　结合筛选与表达分级

[处理](scripts/65a_selection.py)　·　[独立复检](scripts/check_selection.py)

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65a_selection.py rice
```

单独复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_selection.py rice
```

### 65B　TF 与细胞类型的证据分布

[处理](scripts/65b_evidence.py)　·　[独立复检](scripts/check_evidence.py)

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65b_evidence.py rice
```

单独复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_evidence.py rice
```

### 65C　14 条与 11 条候选网络

[处理](scripts/65c_networks.py)　·　[独立复检](scripts/check_networks.py)

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65c_networks.py rice
```

单独复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_networks.py rice
```

### 65D　细胞类型与两份样本对照

[处理](scripts/65d_contexts.py)　·　[独立复检](scripts/check_contexts.py)

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65d_contexts.py rice
```

单独复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_contexts.py rice
```

### 65E　汇编 PDF 和离线 HTML

[处理](scripts/65e_report.py)　·　[独立复检](scripts/check_report.py)　·　[离线网页模板](scripts/report65.html)

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65e_report.py rice rice
```

单独复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_report.py rice rice
```

## 在 Slurm 中单独提交

本次单个作业申请 1 个 CPU 核、4G 内存、20 分钟。登录节点只做提交和查日志。请按集群要求选择分区、账户和服务质量参数，确保计算节点能在 PATH 中找到 `pixi`。下例复检已生成的两张正式网络图。

```bash
mkdir -p 09_candidate_prioritization/v2/step65_visualization/logs
```

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:20:00 \
  --output=09_candidate_prioritization/v2/step65_visualization/logs/check-65c-%j.out \
  --wrap='umask 077 && pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_networks.py rice'
```

提交其他项时将 `umask 077 &&` 后的单项命令和日志前缀一起替换。每条命令只做一件事。提交后请看调度器退出状态和本次作业日志。报告复检末行出现 `PASS 65E` 且退出码为 0 后停止。

## 从图回查原证据

第 64 步表格仍在 `09_candidate_prioritization/v2/step64_integration/`。先看 14 条关系在两条路径中的分布，再按 TF、靶基因和类型核查任意一条。第二条按第 30 列双榜标记查询两个冠根类型，保留实际 TF 和靶基因编号。

```bash
awk -F '\t' 'NR>1 {n[$6,$7]++} END {for (k in n) {split(k,a,SUBSEP); print a[1],a[2],n[k]}}' 09_candidate_prioritization/v2/step64_integration/graded/rice/review.tsv | sort
```

```bash
awk -F '\t' 'NR==1 || ($30==1 && $5=="Root" && ($6=="Exodermis" || $6=="Root_cap"))' 09_candidate_prioritization/v2/step64_integration/graded/rice/strict_contexts.tsv
```
