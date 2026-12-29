# 57 · 逐项运行与独立复检

[样本核查总览](../README.md) · [第 57 步输出与读法](../README.md#第-57-步输出与读法)

在含 `pixi.toml` 的根目录执行。使用已安装的环境，每个命令只运行一个任务。下面的资源为参考申请量。请在合适的计算节点执行，或将单条命令交给调度器。

首次完整运行统一用 `rice`。确认处理正常退出，再逐一运行对应的复检。已有结果时直接选复检，保留原目录。遇到失败请先核对输入和日志。

本页的 `08_sample_audit/inputs/atlas` 是上游图谱根目录，可以统一改成实际路径。先准备[输入文件](../README.md#准备第-57-步输入)。

## 57A　作者对象与注释

从原 RDS 的 RNA 稀疏矩阵按列求 UMI，对照元数据、作者注释和保留名单。复检另读 RDS 副本，按样本切分矩阵，并读回第 25 步输入。

**处理**　[57a_author.R](../scripts/57a_author.R)　2 核 · 80G · 00:45:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/scripts/57a_author.R 08_sample_audit/inputs/atlas rice
```

**独立复检**　[check_author.R](../scripts/check_author.R)　2 核 · 90G · 00:45:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/scripts/check_author.R 08_sample_audit/inputs/atlas rice
```

## 57B　论文与样本来源

从 GEO 和 SRA 记录建立文库表，读取原版补充表。复检从 ENA 的每个 SRR 反查文库和样本，并直接读取原始 ZIP。

**处理**　[57b_sources.py](../scripts/57b_sources.py)　1 核 · 4G · 00:10:00

```bash
pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/scripts/57b_sources.py 08_sample_audit/inputs/atlas rice
```

**独立复检**　[check_sources.py](../scripts/check_sources.py)　1 核 · 3G · 00:10:00

```bash
pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/scripts/check_sources.py 08_sample_audit/inputs/atlas rice
```

## 57C　细胞与重复设计

从保留名单追到第 25、26 步，重建每个样本、每个细胞类型的计数。复检用 R 读取原始计数矩阵，重新汇总映射，并用 QR 分解复核设计矩阵的秩。

**处理**　[57c_coverage.py](../scripts/57c_coverage.py)　2 核 · 8G · 00:15:00

```bash
pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/scripts/57c_coverage.py 08_sample_audit/inputs/atlas rice
```

**独立复检**　[check_coverage.R](../scripts/check_coverage.R)　2 核 · 16G · 00:25:00

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 08_sample_audit/scripts/check_coverage.R 08_sample_audit/inputs/atlas rice
```

## 57D　旗叶交叉核查

直接读取两个 ARC HDF5 矩阵里的 RNA 行。复检另读 Matrix Market 文本，在两个原配对和两个交换配对上重算 UMI 和检出基因数，另将作者 UMI 与 ARC UMI 做秩相关。

**处理**　[57d_flag_leaf.py](../scripts/57d_flag_leaf.py)　2 核 · 10G · 00:20:00

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 08_sample_audit/scripts/57d_flag_leaf.py 08_sample_audit/inputs/atlas rice
```

**独立复检**　[check_flag_leaf.py](../scripts/check_flag_leaf.py)　1 核 · 5G · 00:25:00

```bash
pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/scripts/check_flag_leaf.py 08_sample_audit/inputs/atlas rice
```
