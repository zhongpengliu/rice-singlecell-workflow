# 58 · 逐项运行与独立复检

[本步输入和输出](../README.md) · [样本核查总览](../../README.md)

在含 `pixi.toml` 的根目录执行。使用已安装的环境，每个命令只运行一个任务。下面的资源为参考申请量。请在合适的计算节点执行，或将单条命令交给调度器。

首次完整运行统一用 `rice`。确认处理正常退出，再逐一运行对应的复检。已有结果时直接选复检，保留原目录。遇到失败请先核对输入和日志。

58B 的四种设计分别提交。每种设计有两次复检，R 重新拟合，Python 独立复算受限似然。汇总复检无法代替数值核查。

## 58A　配对一致性

按器官和原始细胞类型配对，区分整体活性谱的相关与单个 Regulon 跨组的一致性。先看 `pairs/rice/pairs.tsv` 和 `regulons.tsv`。

**处理**　[58a_pairs.R](../scripts/58a_pairs.R)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58a_pairs.R rice
```

**独立复检**　[check_pairs.py](../scripts/check_pairs.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/step58/scripts/check_pairs.py rice
```

## 58B　labels　原重复编号

在 `fits/labels/rice/fits.tsv` 中按跨器官复用的重复标签重拟第 38 步，保留默认设置和更换优化器的诊断。

**处理**　[58b_fit.R](../scripts/58b_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58b_fit.R labels rice
```

**R 复拟**　[check_fit.R](../scripts/check_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/check_fit.R labels rice
```

**Python 数值复检**　[check_reml.py](../scripts/check_reml.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e database python -I -B 08_sample_audit/step58/scripts/check_reml.py labels rice
```

## 58B　samples　16 个样本 ID

主模型用 16 个唯一的样本 ID 替换两个编号，查看 `fits/samples/rice/fits.tsv`。注意检查每个近零的方差项。

**处理**　[58b_fit.R](../scripts/58b_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58b_fit.R samples rice
```

**R 复拟**　[check_fit.R](../scripts/check_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/check_fit.R samples rice
```

**Python 数值复检**　[check_reml.py](../scripts/check_reml.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e database python -I -B 08_sample_audit/step58/scripts/check_reml.py samples rice
```

## 58B　nested　器官内细胞类型

在 `fits/nested/rice/fits.tsv` 查看用器官内细胞类型分组时样本方差的变化。

**处理**　[58b_fit.R](../scripts/58b_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58b_fit.R nested rice
```

**R 复拟**　[check_fit.R](../scripts/check_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/check_fit.R nested rice
```

**Python 数值复检**　[check_reml.py](../scripts/check_reml.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e database python -I -B 08_sample_audit/step58/scripts/check_reml.py nested rice
```

## 58B　no_flag　去掉两份旗叶样本

对去掉两份旗叶样本的模型做敏感性检查，查看 `fits/no_flag/rice/fits.tsv`。保留全部样本的主模型结果。

**处理**　[58b_fit.R](../scripts/58b_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58b_fit.R no_flag rice
```

**R 复拟**　[check_fit.R](../scripts/check_fit.R)　4 核 · 10G · 00:30:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/check_fit.R no_flag rice
```

**Python 数值复检**　[check_reml.py](../scripts/check_reml.py)　1 核 · 5G · 00:15:00

```bash
pixi run --locked --no-install --offline -e database python -I -B 08_sample_audit/step58/scripts/check_reml.py no_flag rice
```

## 58C　固定边界分量

先完成 `samples` 的拟合和复检。对边界项固定零值后复拟，再用另一种优化方法核对，查看 `boundary/rice/boundary.tsv`。

**处理**　[58c_boundary.R](../scripts/58c_boundary.R)　1 核 · 6G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58c_boundary.R rice
```

**独立复检**　[check_boundary.R](../scripts/check_boundary.R)　1 核 · 6G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/check_boundary.R rice
```

## 58D　整合与验收

58A、四种设计和 58C 均通过后再汇总。查看 `review/rice/variance.tsv`、`counts.tsv`、`warnings.tsv` 和 `sensitivity.tsv`。

**处理**　[58d_review.R](../scripts/58d_review.R)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/step58/scripts/58d_review.R rice
```

**独立复检**　[check_review.py](../scripts/check_review.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/step58/scripts/check_review.py rice
```
