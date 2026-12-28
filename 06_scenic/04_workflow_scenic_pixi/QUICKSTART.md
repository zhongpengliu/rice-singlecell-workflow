# 快速入门 · 在自己的服务器上验证安装

[项目首页](README.md) · [全部步骤](WORKFLOW.md) · [资源与作业](RESOURCES.md) · [复检发布副本](05_tests/53_release.md)

先跑一次模拟数据。你可以在没有水稻原件、Seurat 对象和排名库的情况下，看到一张可查询的候选关系表。按顺序逐个执行代码块，遇到报错先停止。已经安装的步骤直接运行对应测试。

## 找到项目

从下列方式中选一种。已进入含 `pixi.toml` 的项目目录时，直接核对平台和文件。

### 从 GitHub 下载

在有写入权限的 Linux 目录执行。目标目录 `rice-scenic-v4/` 应当不存在。如果已有同名目录，请换一个新目录，并同步调整下一条命令。

```bash
git clone --branch scenic-v4-pixi --single-branch --depth 1 https://github.com/zhongpengliu/rice-singlecell-workflow.git rice-scenic-v4
```

```bash
cd rice-scenic-v4/06_scenic/04_workflow_scenic_pixi
```

没有 Git 时，可下载 [scenic-v4-pixi 分支 ZIP](https://github.com/zhongpengliu/rice-singlecell-workflow/archive/refs/heads/scenic-v4-pixi.zip)，在空目录解压，进入解压目录下的 `06_scenic/04_workflow_scenic_pixi/`。请保留 `.gitignore` 和 `.gitattributes`。使用 GitHub 网页时先确认当前分支是 `scenic-v4-pixi`。

### 已有第 53 步的独立源码包

只有拿到 `workflow_scenic_step53_source.zip` 时才在**空目录**中执行下面两条命令。该包保留发布前的 244 个文件，按包内第 53 步的文件数复检。GitHub 版增加了 [LICENSE.md](LICENSE.md)，导出后应有 245 个文件。

```bash
unzip -n workflow_scenic_step53_source.zip
```

```bash
cd workflow_scenic
```

### 核对平台和文件

以下命令均从工作流项目根目录执行。

```bash
uname -sm
```

```bash
ls pixi.toml pixi.lock 00_environment/01_install_pixi.sh 05_tests/53_release.md
```

预期是 `Linux x86_64` 和四个文件名。若没有最后一个文件，先检查拿到的版本。测试平台为 glibc 2.28。路径中避免空格、其他空白和冒号。需要 Bash、GNU coreutils、tar、gzip、curl 和写入权限。若通过压缩包安装，可在其他机器解压后完整传入源码，包括隐藏文件。

## 准备软件

**只做第 52 步教学练习**时，可以跳过第 04 步，只需 base、pyscenic、r 和 SCopeLoomR。正式建库和全套发布验收需四个环境及两组附加工具。首次安装需要能访问软件源，初次下载缓慢时请看各步的离线说明。

### 01–03 · Pixi 和 base

[安装 Pixi](00_environment/README.md)。已有可执行文件时只报告位置和版本。

```bash
bash 00_environment/01_install_pixi.sh
```

把个人安装目录加到当前终端路径。每个新终端或计算节点都要能找到 Pixi。

```bash
export PATH="$HOME/.pixi/bin:$PATH"
```

```bash
pixi --version
```

本版实测 Pixi 0.82.0。执行[项目核对](00_environment/02_init_pixi.md)，确认项目名 `workflow_scenic`、平台 `linux-64`。源码已配好锁文件，无需重新初始化空清单。

```bash
bash 00_environment/02_init_pixi.sh
```

安装 [base](00_environment/03_base.md)。运行和测试分开进行。

```bash
bash 00_environment/03_install_base.sh
```

```bash
bash 00_environment/03_test_base.sh
```

应看到 pyBigWig 0.3.24 和末行 `PASS`。若缺少该模块，先确认使用本版的清单、锁文件和项目内环境。第 52 步的旧环境缺少这项直接依赖。

### 04 · 数据库环境和建库工具

正式建库需要三条命令。先安装环境，再安装固定版本的建库脚本及 Cluster-Buster，最后用四条模拟序列测试。外部工具可用[原始文件离线安装](00_environment/04_database.md#安装建库工具)。

```bash
bash 00_environment/04_install_database.sh
```

```bash
bash 00_environment/04_install_database_tools.sh
```

```bash
bash 00_environment/04_test_database.sh
```

### 05 · pySCENIC

[安装 pySCENIC](00_environment/05_pyscenic.md) 后，模拟数据依次经过 GRN、ctx、AUCell。每次看到测试通过后再继续。

```bash
bash 00_environment/05_install_pyscenic.sh
```

```bash
bash 00_environment/05_test_pyscenic.sh grn
```

```bash
bash 00_environment/05_test_pyscenic.sh ctx
```

```bash
bash 00_environment/05_test_pyscenic.sh aucell
```

这里只检验原版软件能否运行。正式分析请用[第 32 步修正入口](04_network/docs/32_ctx.md)。另有[可选的 Dask 对照](00_environment/05_pyscenic.md#可选的-dask-对照)。

### 06 · R 和跨环境文件交换

[R 软件包](00_environment/06_r.md)由锁文件安装。SCopeLoomR 需单独安装，可提供[本地源码压缩包](00_environment/06_r.md#用本地文件安装)。

```bash
bash 00_environment/06_install_r.sh
```

```bash
bash 00_environment/06_install_scopeloomr.sh
```

```bash
bash 00_environment/06_test_r.sh
```

在 pySCENIC 环境中读回上一步生成的模拟 Loom。若使用不同运行名，把 `run_01` 换成同一名称。

```bash
bash 00_environment/07_test.sh loom run_01
```

### 07 · 检查安装

四个环境都已安装时执行下列命令。预期每个环境显示一行 `OK`。若仅为教学安装了三个环境，分别运行 `bash 00_environment/07_status.sh base`、`bash 00_environment/07_status.sh pyscenic`、`bash 00_environment/07_status.sh r`。完整状态检查会如实报告未安装的 database。

```bash
bash 00_environment/07_status.sh
```

## 选择一项练习

| 练习 | 从哪里开始 | 如何确认 |
| --- | --- | --- |
| 小矩阵和候选网络 | [验证 Loom](05_tests/README.md#验证-loom)和[验证 GRNBoost2](05_tests/README.md#验证-grnboost2) | 表达值读回一致，模拟 GRN 有 178 条边 |
| 调控子活性和下游 | [33–44 模拟练习](05_tests/README.md#练习-aucell-和下游分析) | 144 个 metacell × 9 个调控子，复检 1,296 个活性值 |
| DAP-seq 结合证据 | [52A 开始](05_tests/validation/README.md#52a) | 25 条候选中 4 条通过全部设置，另有 1 条只在 64 种可评估设置下全部命中 |

第 52 步的第一条命令在项目根目录执行，随后进入 `05_tests/results/validation52/`。在该目录完成 52C 后，打开 `07_validation/report/demo52/report.html`。如果服务器没有浏览器，只需把这一份教学网页传到本机打开。使用随附的结果包时，请按[练习说明](05_tests/validation/README.md)区分源码目录和结果目录。

## 换成自己的数据

1. 先读[资源表](RESOURCES.md)，根据目标决定是否建库、是否做 DAP-seq 验证。
2. [第 08、11、15 步](01_reference/README.md#正式建库所需的原件)准备同版原件。RAP–MSU 返回公告网页时请停止在线下载，使用已核验的同版原件或等待恢复。不要把公告改成压缩包文件名。
3. 按[流程手册](WORKFLOW.md#步骤依赖)做数据库和表达准备。先检查 Seurat 原始计数、基因编号、器官名称、PCA 及重复信息。
4. 用同一批次的输入和运行名衔接各步。正式命令常以 `rice` 为例，练习用的 `demo52` 只在教学目录中使用。

**确认软件和示例正常以后再提交正式计算。** 重跑示例时换新运行名，避免覆盖原有输出。安装或环境异常先看[维护说明](00_environment/07_management.md#遇到问题)。
