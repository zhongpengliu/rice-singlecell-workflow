# 正式运行 pySCENIC ctx 并独立复检

[模块首页](../README.md) · [调用脚本](../scripts/run_ctx.py) · [复检脚本](../scripts/check_ctx.py) · [第 24 步错位对照](../../02_database/docs/24_database_validation.md#原版与修正模式)

**分析自己的网络时，使用 `run_ctx.py`。** 每次只处理一份网络和一张注释表。结果已存在时，直接用 `check_ctx.py` 复检。两条命令互相独立。直接运行 `pyscenic ctx` 仍使用原版，不会获得本项目的修正。

首次使用可先[复现标准对照](#主表测试)。已有候选网络时看[自己的输入](#用自己的数据)。执行命令前须进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。

## 准备输入

在 Linux x86_64 使用[第 05 步安装的 pyscenic 环境](../../00_environment/05_pyscenic.md#安装)，两个脚本都使用该环境。版本为 pySCENIC 0.12.1 和 ctxcore 0.2.0。安装完成后可离线运行，不需要修改 `.pixi/`。计算节点也需要能找到 `pixi`。

[第 23 步筛选库](../../02_database/docs/23_cistarget.md#读取结果)位于 `02_database/cistarget_filtered/`。脚本按项目位置自动找到下列文件。

| 文件 | 如何选用 |
|---|---|
| `MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather` | 固定使用 1,330 个 motif × 55,986 个 MSU7 基因的正式库，已排除全同分行 |
| `motif_annotations.tbl` | `main` 主表，9,866 个配对，771 个 TF，含推断与转移证据 |
| `motif_annotations_experimental.tbl` | `experimental` 实验来源表，55 个配对，28 个 TF |

两张表分开运行，不合并。此处的实验来源指 TF–motif 关联的来源，不能证明每个靶基因都已通过水稻实验验证。

下列演示还要用到[第 24 步](../../02_database/docs/24_database_validation.md#测试正式库)生成的 `02_database/database_validation/ctx_test/aligned/simulated_edges.tsv` 和 `simulated_expression.csv`。**正式入口只取这两份模拟输入，不会读第 24 步的 ctx 答案。** 源码包不含数据库或模拟结果。若使用配套示例包，参考文件和这两份输入已就位。

## 主表测试

1. 首次运行。已存在 `05_tests/results/ctx/main/` 时跳到第 2 条。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main
```

2. 使用同一网络、表达矩阵、表名和目录复检。预期末行含 `PASS  ctx  main`、24 个候选模块、20 行结果。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main
```

结果为 `05_tests/results/ctx/main/ctx_main.tsv`。这 20 行对应 5 个不同的 TF–motif 配对，每对来自 4 种模块规则。阴性对照 `LOC_Os03g04070` 应缺席。

## 实验来源表

1. 单独使用 `experimental`。已存在 `05_tests/results/ctx/experimental/` 时跳到第 2 条。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv experimental 05_tests/results/ctx/experimental
```

2. 独立复检。预期末行含 `PASS  ctx  experimental`、24 个候选模块、12 行结果。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv experimental 05_tests/results/ctx/experimental
```

结果为 `05_tests/results/ctx/experimental/ctx_experimental.tsv`。仅有 3 个不同的配对。第 24 步的两组间接证据和阴性对照都应缺席。

## 用自己的数据

这两条命令的路径只是示例。换成自己已有的文件，在计算节点分别执行。前四个参数在调用和复检时必须一致。

| 参数顺序 | 输入要求 |
|---|---|
| 1. 候选边表 | pySCENIC GRN 生成的 TSV 或 CSV。首行依次为 `TF`、`target`、`importance`。每对基因只出现一次，权重为有限非负数。此入口不接受预先附加相关系数的五列表 |
| 2. 表达矩阵 | 生成该候选网络时的同一份数据。CSV 或 TSV 为细胞 × 基因，首列是细胞名，首行是基因名。Loom 为基因 × 细胞，行属性 `Gene` 和列属性 `CellID`。细胞和基因编号均须唯一 |
| 3. 注释范围 | 选择 `main` 或 `experimental` |
| 4. 输出目录 | 首次运行给出一个全新的目录。复检时给出已有结果目录。推荐将不同样本、注释表和重跑结果分开放置 |
| 可选的 `--workers` | 仅调用脚本接受，默认 1。对应单节点本地 Dask 进程数。复检不需要该参数 |

先核对网络中的 TF 和靶基因均存在于表达矩阵中。使用 MSU7 编号，例如 `LOC_Os05g41070`。不按行号匹配，不把表达矩阵裁剪到只有 TF。[第 25 步](../../03_expression/docs/25_single_cell.md#读取结果)保存的是 R 稀疏计数，不能直接作为本命令的输入。此处不执行转换、过滤、归一化或 GRN 推断。

1. 按主表筛选，结果为 `04_network/ctx/root_main_v1/ctx_main.tsv`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 04_network/inputs/root_edges.tsv 04_network/inputs/root.loom main 04_network/ctx/root_main_v1 --workers 2
```

2. 复检同一份结果。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 04_network/inputs/root_edges.tsv 04_network/inputs/root.loom main 04_network/ctx/root_main_v1
```

实验来源表使用 `experimental` 和另一个新目录。结果文件名为 `ctx_experimental.tsv`。自己的数据没有 20 行或 12 行的固定要求。

**内存提醒**　[原版命令读入表达矩阵时](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/pyscenic.py#L122-L151)使用稠密矩阵，默认还会[计算基因间相关性](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/utils.py#L155-L174)。第 25 步全量矩阵若转为双精度稠密数组，单个数组约 48.1 GiB，另有副本、相关矩阵和排名库的开销。复检也会重新读入表达数据。下方资源申请只针对小型模拟输入，不应直接用于全量单细胞数据。

## 提交到 Slurm

下面用主表的**模拟输入**举例。在项目根目录单独提交第一条。确认作业完成、退出码为 0 且结果文件已生成，再提交第二条。已有结果只需第二条。按服务器要求补充分区、账户或软件路径。

```bash
sbatch --ntasks=1 --cpus-per-task=2 --mem=12G --time=00:30:00 --output=04_network/ctx_run_main_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main'
```

```bash
sbatch --ntasks=1 --cpus-per-task=2 --mem=12G --time=00:30:00 --output=04_network/ctx_check_main_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main'
```

示例每项申请 2 核、12 GB、30 分钟。输出日志在 `04_network/ctx_任务名_表名_作业号.out`。如果使用实验来源表，请把两条命令的 `main` 和对应目录同时改成 `experimental`。不需要增加作业依赖或自动提交下一步。

## 修正方法

[pySCENIC 0.12.1 的 transform.py](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/transform.py#L218-L261)在合并注释后对记录排序、去重，随后按行位置从排名和恢复曲线取值。两处的行序可能不同，导致一个 motif 取到另一个 motif 的靶基因。

[调用脚本](../scripts/run_ctx.py)每次复制当前 Pixi 环境中的 pySCENIC 包。检查版本及唯一插入位置后，在临时副本中仅增加一行，位置在注释去重之后、生成布尔筛选条件之前。

```python
annotated_features = annotated_features.loc[enriched_features.index]
```

脚本确认实际使用的富集函数来自临时副本，再调用官方 ctx 命令入口。当前进程和本地计算进程使用该副本。整个操作不改动 Pixi 安装、锁文件、排名和注释。版本不符、插入位置缺失或重复、已修正、原版函数已提前加载时均停止。不会回退到原版。

沿用第 24 步参数，`dask_multiprocessing`、`rank_threshold=5000`、`auc_threshold=0.05`、`nes_threshold=3.0`、`min_genes=20`。不调整原版的基因权重、模块规则或富集公式。脚本先写到本次临时目录，确认存在富集行再使用 GNU `mv -nT` 发布。已有目标不覆盖，正常退出和可捕获的异常都会清理本次临时目录。

## 验收依据

[只读复检](../scripts/check_ctx.py)不导入调用脚本、不使用临时修正包，也不读取预存的正确答案。它复用原版的数据读入和[候选模块构造](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/utils.py#L267-L399)。后续计算独立完成，不调用 pySCENIC 的富集函数或 ctxcore 的评分函数。

1. 从输入重建每个候选模块。沿用[原版缺失基因处理](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/transform.py#L298-L310)，缺失比例达到 20% 的模块跳过。其他模块只计算排名库能匹配的成员。
2. 用正式库内的 1,330 个 motif 分别重算 [AUC 和 NES](https://github.com/aertslab/ctxcore/blob/0.2.0/src/ctxcore/recovery.py#L364-L386)。排名从 0 开始，5% 对应 2,799，积分按本版规则使用 2,798 作为截点。保留 NES 至少为 3 且在选定表内有注释的配对。
3. 对前 5,000 个名次累计命中数。按 motif 编号取该行的曲线，减去全库均值与两倍标准差之和，找出差值最大处的首个位置 `RankAtMax`。再按排名取出[截至该位置的靶基因及原模块权重](https://github.com/aertslab/ctxcore/blob/0.2.0/src/ctxcore/recovery.py#L221-L267)。
4. 按 TF、motif 和模块上下文核对每一行。允许整行顺序变化，同时检查重复、缺失、多余的行，核对库名、注释、AUC、NES、峰值、靶基因顺序和权重。

**只有退出码为 0 且末行显示 `PASS  ctx` 才通过。** 单看文件已写出或 NES 正确不足以验收。通过说明相对于这组输入和参数，结果与独立计算一致，不能证明真实调控关系或输入样本的生物学质量。

| 第 24 步同一组模拟对照 | 原版错位行 | 本入口错位行 |
|---|---:|---:|
| 主表 | 16 / 20 | 0 / 20 |
| 实验来源表 | 8 / 12 | 0 / 12 |

例如 `LOC_Os03g25430` 与 `CISBP_M02584_3_10` 的原版峰值位置为 60，返回 26 个靶基因。修正后为 29 和 30 个，与独立重算一致。以上比例只描述本组人为对照。另用 2,016 条不同权重的模拟边、33 个模拟细胞的 Loom 和 2 个 worker 测试，122 个候选模块产生的 557 行均通过复检。

### 可选的反例复检

若保留了 `ctx_test/original/`，可用同一脚本只读识别旧错误。两条命令各自预期返回非零，并分别显示 `16/20` 和 `8/12`。不要将这两条反例检查当作正常工作流程运行。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 02_database/database_validation/ctx_test/original
```

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv experimental 02_database/database_validation/ctx_test/original
```

## 常见问题

- **输出目录已存在。** 已有结果只复检。确需重跑时指定新目录，复检也要指定同一新目录。
- **缺少排名库或模拟输入。** 对自己的网络只需正式库、相应注释表和自己的两个文件。复现对照需另备上述模拟输入。
- **表达列名、细胞名或候选边重复。** 检查原始文件和基因编号，不要静默重命名或合并。CSV/TSV 的行是细胞，Loom 的列是细胞。
- **没有可用的富集行。** 检查 MSU7 编号、覆盖率、网络与表达是否配套、模块大小和证据范围。也可能确实没有达到阈值的配对。脚本不发布空结果，不自动放宽阈值。
- **复检失败。** 保留结果和日志。先检查四个位置参数、原始输入和软件版本。确认使用了项目的 `run_ctx.py`。不要将失败的结果交给后续分析。
