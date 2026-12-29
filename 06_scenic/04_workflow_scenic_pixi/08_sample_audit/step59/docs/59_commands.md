# 59 · 逐项运行与独立复检

[本步输入和输出](../README.md) · [样本核查总览](../../README.md)

在含 `pixi.toml` 的根目录执行。使用已安装的环境，每个命令只运行一个任务。下面的资源为参考申请量。请在合适的计算节点执行，或将单条命令交给调度器。

首次完整运行统一用 `rice`。确认处理正常退出，再逐一运行对应的复检。已有结果时直接选复检，保留原目录。遇到失败请先核对输入和日志。

59B 的文库核查另需上游图谱目录。若原件放在别处，请同时修改该项处理和复检命令里的 `08_sample_audit/inputs/atlas`。

## 59A　样本与细胞类型构成

由单细胞、metacell 对照和样本来源重建各组份额，查看 `composition/rice/samples.tsv` 和 `composition.tsv`。

**处理**　[59a_composition.R](../scripts/59a_composition.R)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step59/scripts/59a_composition.R rice
```

**独立复检**　[check_composition.py](../scripts/check_composition.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_composition.py rice
```

## 59B　器官内组成差异

对两个重复的类型份额按器官计算总变差距离，查看 `differences/rice/by_organ.tsv` 和 `by_type.tsv`。

**处理**　[59b_differences.R](../scripts/59b_differences.R)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step59/scripts/59b_differences.R rice
```

**独立复检**　[check_differences.py](../scripts/check_differences.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_differences.py rice
```

## 59B 补充　文库和条码交叉核对

核查 Root、Tiller_Bud、Spikelet 六份文库。处理读 HDF5，复检另读 Matrix Market 文本。查看 `origins/rice/origin.tsv` 和 `cross.tsv`。

**处理**　[59b_origin.py](../scripts/59b_origin.py)　1 核 · 9G · 00:25:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 08_sample_audit/step59/scripts/59b_origin.py 08_sample_audit/inputs/atlas rice
```

**独立复检**　[check_origin.py](../scripts/check_origin.py)　1 核 · 7G · 00:30:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_origin.py 08_sample_audit/inputs/atlas rice
```

## 59C　器官均值与入图名单

分解两份重复的平均活性差异，核对权重变化如何影响第 35 步的名单。查看 `activity/rice/activity.tsv` 和 `selection.tsv`。

**处理**　[59c_activity.R](../scripts/59c_activity.R)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step59/scripts/59c_activity.R rice
```

**独立复检**　[check_activity.py](../scripts/check_activity.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_activity.py rice
```

## 59D　分重复 RSS 排名

按重复分别计算 RSS，对照第 39 步全榜。查看 `rss/rice/overlap.tsv` 和 `top10.tsv`。

**处理**　[59d_rss.R](../scripts/59d_rss.R)　1 核 · 6G · 00:25:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step59/scripts/59d_rss.R rice
```

**独立复检**　[check_rss.py](../scripts/check_rss.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_rss.py rice
```

## 59E1　权重与范围对照

比较不同权重和样本范围下的器官均值、入图名单及 RSS。先看 `sensitivity/rice/scenarios.tsv`，再查 `scores.tsv`。

**处理**　[59e_sensitivity.R](../scripts/59e_sensitivity.R)　1 核 · 7G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step59/scripts/59e_sensitivity.R rice
```

**独立复检**　[check_sensitivity.py](../scripts/check_sensitivity.py)　1 核 · 6G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_sensitivity.py rice
```

## 59E2　前 5 和前 10 的保留情况

前面各项复检完成后，按分组核对是否可比及是否保留。先看 `review/rice/summary.tsv` 和 `by_group.tsv`，再查 `top10.tsv`。

**处理**　[59e_review.R](../scripts/59e_review.R)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step59/scripts/59e_review.R rice
```

**独立复检**　[check_review.py](../scripts/check_review.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step59/scripts/check_review.py rice
```
