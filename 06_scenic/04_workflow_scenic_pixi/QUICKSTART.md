# 快速入门 · 在自己的服务器上验证安装

[项目首页](README.md) · [全部步骤](WORKFLOW.md) · [资源与作业](RESOURCES.md) · [复检发布副本](05_tests/53_release.md)

先跑一次模拟数据。你可以在没有水稻原件、Seurat 对象和排名库的情况下，看到一张可查询的候选关系表。按顺序逐个执行代码块，遇到报错先停止。已经安装的步骤直接运行对应测试。

## 找到项目

**先核对版本。** 本页对应第 67 步整合候选。若只有第 52 步教学需要，以下版本均可使用。若需要完整的 00–09，请使用含 `09_candidate_prioritization/v2/` 的源码。原标签与原发布附件不会随分支更新。

### 本次独立源码包

已取得 `workflow_scenic_step67_candidate_source.zip` 时，在新的空目录依次执行。该包是发布前候选，不是 v4.0.0 原版附件。先确认当前目录下不存在 `workflow_scenic/`，防止混入旧文件。

```bash
unzip -n workflow_scenic_step67_candidate_source.zip
```

```bash
cd workflow_scenic
```

```bash
python3 -I -B 05_tests/check_public_source.py
```

看到 `PASS 67` 后跳到[核对平台和文件](#核对平台和文件)。这一步只对未安装过的源码目录执行。已有环境与输出时请看[先导出再核对](05_tests/67_integration.md#已安装或已经有结果)。

### 下载含样本核查的维护分支

在可写目录运行，确保 `rice-scenic-audit/` 尚不存在。

```bash
git clone --branch scenic-v4-pixi --single-branch --depth 1 https://github.com/zhongpengliu/rice-singlecell-workflow.git rice-scenic-audit
```

```bash
cd rice-scenic-audit/06_scenic/04_workflow_scenic_pixi
```

记录当前提交，确认能看到核查模块，然后跳到[核对平台和文件](#核对平台和文件)。

```bash
git rev-parse HEAD
```

```bash
ls 08_sample_audit/README.md 08_sample_audit/step60/README.md
```

若需要第 61–66 步，先核对以下文件。若分支仍停在第 60 步，它们不会存在。此时请使用已取得的第 67 步候选包，原分支仍可用于第 57–60 步。

```bash
ls 09_candidate_prioritization/v2/README.md 05_tests/check_public_source.py
```

首次安装仍按下方四个环境逐项测试。准备正式分析时先查看[第 57 步输入表](08_sample_audit/README.md#准备第-57-步输入)。已保存的 v4.0.0 项目请保留在原处。不要把新分支直接覆盖到原目录。

### 从 GitHub 下载

以下方法获取原正式版，包含第 01–53 步。打开 [v4.0.0 发布页](https://github.com/zhongpengliu/rice-singlecell-workflow/releases/tag/v4.0.0)，从 Assets 下载 **`workflow_scenic_v4.0.0_source.zip`**。把文件放进服务器上新建的空目录，进入该目录。确认里面没有 `workflow_scenic/` 后再解压。需要 `unzip`，也可在本机解压后连同隐藏文件完整上传。

```bash
unzip -n workflow_scenic_v4.0.0_source.zip
```

```bash
cd workflow_scenic
```

v4.0.0 的独立源码包含 245 个文件。`example.zip` 结尾的附件是模拟练习结果，另两个 HTML 和 PDF 附件可直接查看。GitHub 自动生成的 Source code 压缩包包含仓库其他项目，解压后请进入其中的 `06_scenic/04_workflow_scenic_pixi/`。

### 使用 Git 固定版本

也可以在有写入权限的目录中克隆标签。确认 `rice-scenic-v4/` 尚不存在。标签检出时提示 `detached HEAD` 属于正常现象，可以直接运行。

```bash
git clone --branch v4.0.0 --single-branch --depth 1 https://github.com/zhongpengliu/rice-singlecell-workflow.git rice-scenic-v4
```

```bash
cd rice-scenic-v4/06_scenic/04_workflow_scenic_pixi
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
2. [第 08、11、15 步](01_reference/README.md#正式建库所需的原件)准备同版原件。如果 RAP–MSU 下载返回维护公告，按[第 08 步离线导入和单独复检](01_reference/docs/08_reference.md#离线导入)使用同版 `RAP-MSU.txt.gz`。没有同版原件时，暂缓第 17 步，仍可运行第 52 步。
3. 按[流程手册](WORKFLOW.md#步骤依赖)做数据库和表达准备。[第 25 步](03_expression/docs/25_single_cell.md#输入要求)的模拟输入和真实输入都需要第 16、17、24 步的四份参考表。另请检查 Seurat 原始计数、基因编号、器官名称、PCA 及重复信息。
4. 用同一批次的输入和运行名衔接各步。正式命令常以 `rice` 为例，练习用的 `demo52` 只在教学目录中使用。

**确认软件和示例正常以后再提交正式计算。** 重跑示例时换新运行名，避免覆盖原有输出。安装或环境异常先看[维护说明](00_environment/07_management.md#遇到问题)。

## 已有本批图谱结果时

先看[第 57 步的来源材料](08_sample_audit/README.md#准备第-57-步输入)与[第 61–66 步的 27 份输入表](09_candidate_prioritization/v2/docs/inputs.md)。如果这些文件已经过验收，只做 09 时使用 `base`、`pyscenic`、`r` 和规定的系统绘图工具与字体，不要求重新建立数据库或重新计算 GRN。

先确认当前终端能调用 `pixi`，在工作流目录执行这一条检查。

```bash
python3 -I -B 09_candidate_prioritization/v2/step66_review/scripts/check_inputs.py
```

确认 `PASS 66 inputs` 后，按[逐项命令](09_candidate_prioritization/v2/docs/commands.md)手动运行。若还没有上游表，按[步骤依赖](WORKFLOW.md#步骤依赖)补齐。原始单细胞对象、公开参考数据的原件、正式数据库和真实结果都不随本源码包分发。

第 67 步的发布检查与目录对照见[整合说明](05_tests/67_integration.md)。
