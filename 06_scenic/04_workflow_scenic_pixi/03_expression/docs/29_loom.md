# 29 · 导出 metacell 表达矩阵

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/29_export_loom.R) · [独立复检](../scripts/check_loom.R) · [pySCENIC 读回](../scripts/check_loom_reader.py)

## 准备输入

先通过[第 28 步归一化复检](28_normalization.md)。传入含 `log1p_cp10k.rds` 和 `normalization.tsv` 的目录，第二个参数是新运行名。需要 [R 与 SCopeLoomR](../../00_environment/06_r.md) 导出和复检，另用 [pySCENIC](../../00_environment/05_pyscenic.md) 确认实际读入。

导出时只改变文件格式。沿用第 28 步按全基因 UMI 作分母的 `log1p(CP10K)`，没有第二次归一化或转置写入。R 端会将稀疏矩阵展开为双精度数值，内存峰值高于 Loom 文件大小。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `03_expression/loom/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/29_export_loom.R 03_expression/normalized/rice rice
```

## 独立复检

R 复检每次读回 64 列，按 hdf5r 的读取方向转置后，与 RDS 逐值精确比较。Python 复检调用 [pySCENIC 0.12.1 的矩阵读取器](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/utils.py)，核对返回的 metacell × 基因矩阵、每列非零数及 `expm1` 还原的 CP10K 列和。两次都要看到 `PASS  29`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_loom.R 03_expression/normalized/rice rice
```

继续用 pySCENIC 读回同一文件。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 03_expression/scripts/check_loom_reader.py 03_expression/normalized/rice rice
```

## 读取结果

首先在 `03_expression/loom/rice/` 下查看 `expression.loom`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `expression.loom` 的 `/matrix` | 磁盘上按基因 × metacell 存放，含零，双精度浮点数。 |
| `/row_attrs/Gene` | 与第 28 步基因行名及行序一致，例如 `LOC_Os03g60080`。 |
| `/col_attrs/CellID` | 与第 26 步 `metacells.tsv` 的 `metacell_id` 一一对应。器官、样本和细胞类型继续从该表读取。 |

本批次为 27,980 个基因 × 3,522 个 metacell，共 98,545,560 个值，40,615,885 个非零值。pySCENIC 读回 3,522 行、27,980 列。遇到 `No default embedding` 提示可以继续两项复检。本文件供网络分析使用，没有为 SCope 浏览器添加默认降维坐标，也不把对数表达列和标记为原始 UMI。

[用四列手算示例测试](../../05_tests/README.md#验证-loom)。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=24G --time=00:25:00 --output=03_expression/29_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/29_export_loom.R 03_expression/normalized/rice rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=12G --time=00:20:00 --output=03_expression/29_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_loom.R 03_expression/normalized/rice rice'
```

3. pySCENIC 读回

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=3 --mem=16G --time=00:30:00 --output=03_expression/29_reader_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 03_expression/scripts/check_loom_reader.py 03_expression/normalized/rice rice'
```
