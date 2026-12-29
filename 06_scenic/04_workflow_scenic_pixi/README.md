# 水稻单细胞调控网络分析 · Rice SCENIC

**日本晴 MSU7 · Linux x86_64 · 基于 [v4.0.0](https://github.com/zhongpengliu/rice-singlecell-workflow/releases/tag/v4.0.0) · `scenic-v4-pixi`**

从已注释的水稻单细胞 Seurat 对象出发，构建 metacell 表达矩阵，推断 TF–靶基因网络，计算调控子活性，用公开 DAP-seq 数据检查候选关系的体外结合证据。也可以从日本晴基因组、基因注释和 motif 原件开始构建 cisTarget 排名库。

[快速入门](QUICKSTART.md)　·　[完整操作手册](WORKFLOW.md)　·　[服务器资源](RESOURCES.md)　·　[版本变化](CHANGELOG.md)　·　[发布复检](05_tests/53_release.md)

## 从这里开始

**本分支增加了[第 57–60 步样本核查](08_sample_audit/README.md)。** 需要核对 GSE232863 的细胞来源、样本间方差或 RSS 稳健性时，请[下载维护分支](QUICKSTART.md#下载含样本核查的维护分支)，进入 `06_scenic/04_workflow_scenic_pixi/`。原 v4.0.0 标签与发布附件仍保留首次发布时的内容。

仅使用原版时，按[下载说明](QUICKSTART.md#找到项目)在新目录解压 `workflow_scenic_v4.0.0_source.zip`，进入 `workflow_scenic/`。也可检出 `v4.0.0` 标签，进入 `06_scenic/04_workflow_scenic_pixi/`。两种方式都应看到 `pixi.toml`、`pixi.lock`、`LICENSE.md` 和 `05_tests/53_release.md`。

**如果 RAP–MSU 返回维护公告**，已有同版原件时按[离线方法](01_reference/docs/08_reference.md#离线导入)导入并单独复检。缺少该表时，可先完成第 52 步教学示例。

| 你想做什么 | 先做什么 | 完成后看哪里 |
| --- | --- | --- |
| 第一次使用，手头没有水稻数据 | [安装并运行模拟示例](QUICKSTART.md) | [25 条模拟候选的答案与练习](05_tests/validation/README.md) |
| 自建 MSU7 数据库 | [准备 11 组原件](01_reference/README.md#正式建库所需的原件)，再做 [16–24](02_database/README.md) | 筛选版排名库、注释表、可用 TF 名单 |
| 分析自己的数据 | [核对 Seurat 对象和四份参考表](03_expression/docs/25_single_cell.md#输入要求)，再做 [25–29](03_expression/README.md)、[30–34](04_network/README.md) | Loom、GRN、调控子和活性矩阵 |
| 比较器官、细胞类型或 TF | [35–44 下游分析](06_downstream/README.md) | 目标基因、活性分布、RSS、CSI、相关性 |
| 检查体外结合证据 | [补齐实验附件](01_reference/README.md#可选-dap-seq-证据)，再做 [45–51](07_validation/README.md) | 逐条证据、筛选名单、网页与图册 |
| 核对图谱的样本来源、重复和排名 | [57 追溯细胞数](08_sample_audit/README.md) → [58 复核方差](08_sample_audit/step58/README.md) → [59 检查稳健性](08_sample_audit/step59/README.md) | [60 交叉表、8 张图及综合报告](08_sample_audit/step60/README.md) |
| 交付给另一位用户 | [53 创建独立副本和复检](05_tests/53_release.md) | 可单独分发的源码，另存模拟结果 |

每个命令只做一项工作。处理成功后单独复检，确认通过再继续。输出目录已存在时先检查结果，重做请换新目录。源码包不包含个人数据、真实表达矩阵、原始附件、正式排名库或已安装的软件。

## 数据如何流转

```mermaid
flowchart TD
  A["00 · 01–07 安装和测试"] --> B["01 · 08、11、15 模型组"]
  B --> C["02 · 16–24 构建排名库"]
  D["已注释 Seurat 对象"] --> E["03 · 25–29 制作 Loom"]
  C --> E
  C --> F["04 · 30–34 网络与活性"]
  E --> F
  F --> G["06 · 35–44 下游分析"]
  A --> H["01 · 09、10、12–14、15 重复序列"]
  G -->|"第 42 步候选表"| I["07 · 45–51 结合验证及报告"]
  C --> I
  E --> I
  F --> I
  H --> I
  E --> K["08 · 57–60 样本与重复核查"]
  F --> K
  G --> K
  L["作者对象、文库元数据与 ARC 矩阵"] --> K
  A --> J["05 · 52 从模拟输入练习 45–51"]
```

第 52 步在独立目录里生成输入，直接调用正式验证脚本。第 53 步检查发布副本。两步都不会改写正式网络。各步骤的文件依赖见[手册](WORKFLOW.md#步骤依赖)。

## 正式分析前请核对

- **软件**　用[第 01–07 步](QUICKSTART.md#准备软件)安装。四个环境共用锁文件。第 45、47、52 步的 bigWig 命令使用新版 `base`。外部建库工具和 SCopeLoomR 分别按第 04、06 步安装。
- **编号与输入**　表达对象应有 RNA 原始计数，构建 metacell 时需同器官 PCA。若使用外部参考表，须与 MSU7 基因编号、启动子范围、motif 标识和正式注释表配套。第 38 步另需有意义的重复编号。
- **ctx 入口**　请用 [run_ctx.py 和独立复检](04_network/docs/32_ctx.md)。直接运行原版 `pyscenic ctx` 会绕过本项目针对 0.12.1 注释行序的修正。
- **参考文件**　建库不需要 DAP-seq 原件。完整验证需要指定的 81 张实验峰表、对照、信号轨道及重复序列。第 08 步下载站维护时见[同版原件导入方法](01_reference/docs/08_reference.md#离线导入)。

## 本批水稻结果该怎样理解

从 19,424 条非自身候选中，有 1,999 条覆盖同一 TF 的可比实验，约占 10.29%。另外 17,425 条没有匹配实验，不能算作阴性。628 条同时获得多个样本峰顶和同板信号支持，其中 364 条为 P1，333 条满足主位置条件。

187 条在全部 96 种参数设置下均命中，来自 7 个 TF。另有 4 条仅在可评估的 64 种设置下均命中，单列统计。96 种设置复用了同一批输入。628 条的 TF–motif 配对均为[推断或转移的 C 级](02_database/docs/20_motif_selection.md)，与 DAP-seq 的 P1–P4 等级分别解读。上述证据用于排序候选，不能单独确定体内调控、作用方向或细胞类型特异性。

详见[整合结果及适用范围](07_validation/docs/50_evidence_integration.md)和[分步测试范围](05_tests/README.md#本版复测范围)。模拟示例中的 4 条全条件稳健关系只用于验证程序。

## 引用与版本

使用维护分支时请另记 `git rev-parse HEAD` 的提交号。环境版本仍为 `4.0.0`，仅凭它无法区分第 55 步的正式包与新增的样本核查代码。[第 56 步](05_tests/56_analysis.md)仅供已有两套迁移归档的维护者使用。

引用本工作流时请保留[作者与版本信息](CITATION.cff)，并按各步骤说明分别引用实际使用的算法、数据库和实验研究。外部软件和数据的使用与分发按各自的原始条款执行。

[MIT 许可及适用范围](LICENSE.md)仅涵盖本工作流中 `zhongpengliu` 有权授权的原创代码。第三方代码、数据和仓库内其他目录均不在本次授权范围内。
