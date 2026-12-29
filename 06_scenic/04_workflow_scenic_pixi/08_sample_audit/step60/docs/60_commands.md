# 60 · 逐项运行与独立复检

[本步输入和输出](../README.md) · [样本核查总览](../../README.md)

在含 `pixi.toml` 的根目录执行。使用已安装的环境，每个命令只运行一个任务。下面的资源为参考申请量。请在合适的计算节点执行，或将单条命令交给调度器。

首次完整运行统一用 `rice`。确认处理正常退出，再逐一运行对应的复检。已有结果时直接选复检，保留原目录。遇到失败请先核对输入和日志。

先核对[系统程序和字体](../README.md#计算节点依赖)。60A–D 分别读已经完成的各步结果。60E 依赖同一批的四组图表。

## 60A　细胞来源与文库核查

读取第 57 步的样本、文库和旗叶信息以及第 59 步的来源核查。完成后看 `sources/rice/` 的图 A、B。

**处理**　[60a_sources.py](../scripts/60a_sources.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step60/scripts/60a_sources.py rice
```

**独立复检**　[check_sources.py](../scripts/check_sources.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 08_sample_audit/step60/scripts/check_sources.py rice
```

## 60B　重复相关与方差模型

读取第 58 步的 `pairs`、`review` 结果。复检另读第 38 步的原始诊断值及第 58 步分设计拟合。完成后看 `replicates/rice/` 的图 C、D。

**处理**　[60b_replicates.py](../scripts/60b_replicates.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step60/scripts/60b_replicates.py rice
```

**独立复检**　[check_replicates.py](../scripts/check_replicates.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 08_sample_audit/step60/scripts/check_replicates.py rice
```

## 60C　组成、范围与排名

读取第 59 步的组成和各对照汇总。复检另用第 35、39 步原表以及第 58、59 步的配对 AUC 和全榜。完成后看 `robustness/rice/` 的图 E、F、G。

**处理**　[60c_robustness.py](../scripts/60c_robustness.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step60/scripts/60c_robustness.py rice
```

**独立复检**　[check_robustness.py](../scripts/check_robustness.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 08_sample_audit/step60/scripts/check_robustness.py rice
```

## 60D　Regulon 与模型交叉统计

按 Regulon 编号关联第 58 步模型和第 59 步原前 10 的去向。完成后看 `cross/rice/` 的图 H 和 `regulons.tsv`。

**处理**　[60d_cross.py](../scripts/60d_cross.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step60/scripts/60d_cross.py rice
```

**独立复检**　[check_cross.py](../scripts/check_cross.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 08_sample_audit/step60/scripts/check_cross.py rice
```

## 60E　组装十页报告

60A–D 的图件全部通过后再汇编。末尾两个参数依次为图表批次和报告批次。重新汇编已有图件时，可在处理和复检两处都使用 `rice review02`。完成后看 `report/报告批次/sample_audit.pdf` 和同名 HTML。

**处理**　[60e_report.py](../scripts/60e_report.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 08_sample_audit/step60/scripts/60e_report.py rice rice
```

**独立复检**　[check_report.py](../scripts/check_report.py)　1 核 · 4G · 00:15:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 08_sample_audit/step60/scripts/check_report.py rice rice
```
