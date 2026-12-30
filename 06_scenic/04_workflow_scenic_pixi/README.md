# Rice SCENIC · 日本晴单细胞调控网络分析

**第 67 步整合候选，尚未单独发布**　·　日本晴 MSU7　·　Linux x86_64　·　Pixi 锁定环境 4.0.0

[快速入门](QUICKSTART.md)　·　[完整操作手册](WORKFLOW.md)　·　[资源与作业](RESOURCES.md)　·　[版本变化](CHANGELOG.md)　·　[发布前检查](05_tests/67_integration.md)

从已注释的水稻 Seurat 对象构建 metacell 表达矩阵、推断 TF 与靶基因网络、计算 Regulon 活性。若要复核这批日本晴图谱，可进一步结合 DAP-seq 和样本设计，按证据分级并生成可查询的网络报告。

## 从这里开始

| 手头的材料 | 建议入口 | 完成后检查 |
|---|---|---|
| 只有源码，想验证安装 | [00 安装软件](QUICKSTART.md#准备软件) → [05 用 25 条模拟关系练习](05_tests/validation/README.md) | 模拟 45–51 的 HTML 和 PDF。无需正式图谱 |
| 参考基因组、注释和 motif 原件 | [01 准备建库文件](01_reference/README.md#正式建库所需的原件) → [02 构建和验收 cisTarget](02_database/README.md) | 筛选版排名库、注释表、可用 TF 名单 |
| 已注释的 Seurat 对象及配套数据库 | [03 表达矩阵与 Loom](03_expression/README.md) → [04 网络、ctx 与 AUCell](04_network/README.md) → [06 下游分析](06_downstream/README.md) | 调控子、活性、RSS、网络成员与表达相关 |
| 正式网络和实验资料 | [07 结合验证](07_validation/README.md)与[08 样本核查](08_sample_audit/README.md) | 第 50 步逐对证据、第 57–60 步样本核查表和两个模块各自的报告 |
| 已核查的日本晴图谱结果 | [09 检查输入](09_candidate_prioritization/v2/docs/inputs.md) → [第 61–66 步](09_candidate_prioritization/v2/docs/commands.md) | [候选分级](09_candidate_prioritization/v2/step64_integration/README.md)、[网络图与报告](09_candidate_prioritization/v2/step65_visualization/README.md)、[逐项验收](09_candidate_prioritization/v2/step66_review/README.md) |
| 需要独立分发源码 | [第 07 步导出](00_environment/07_management.md#在新目录维护) → [第 53 步复检](05_tests/53_release.md) → [第 67 步检查](05_tests/67_integration.md) | 仅包含源码、说明、必要清单与小型测试输入的干净副本 |

请在含 `pixi.toml` 的工作流根目录执行命令。每次只运行一项，确认退出码为 0 并通过对应复检再继续。已有输出时直接复检，重算请换新名称或新目录。第 54–55 步是原仓库的发布记录。第 56 步只供保留特定迁移目录的维护者使用。

## 版本与数据边界

- [v4.0.0 原发布附件](https://github.com/zhongpengliu/rice-singlecell-workflow/releases/tag/v4.0.0)只包含第 01–53 步。[维护提交 5d7d36b](https://github.com/zhongpengliu/rice-singlecell-workflow/commit/5d7d36bb8d0a56f42b059c072ef7957acaa9df3b)已加入 08。要运行 09，先按[快速入门](QUICKSTART.md#找到项目)检查副本中是否有 `09_candidate_prioritization/v2/` 和第 67 步入口。
- 08、09 的样本对应关系、部分规模检查和图注针对本批日本晴图谱。模拟练习不能代替正式数据。自有图谱需重审样本结构、标识与阈值。
- [09 V2](09_candidate_prioritization/README.md)沿用第 02、03、04、06、07、08 模块的 27 份上游输入。09 内各步统一使用同一运行名。完整重算可从第 61 步另起新名字，避免混入其他批次的结果。
- 若 RAP–MSU 下载站维护，已有同版原件时按[离线方法](01_reference/docs/08_reference.md#离线导入)导入并复检。缺少该表时仍可先跑第 52 步。正式 ctx 请用[第 32 步修正入口](04_network/docs/32_ctx.md)。

## 数据如何流转

```mermaid
flowchart TD
  A["00 · Pixi 环境"] --> B["01 · 参考原件"]
  B --> C["02 · cisTarget 与 TF 名单"]
  C --> D["03 · 表达与 metacell"]
  S["已注释 Seurat 对象"] --> D
  C --> E["04 · 网络与 AUCell"]
  D --> E
  E --> F["06 · 下游分析"]
  B --> G["07 · DAP-seq 证据"]
  C --> G
  D --> G
  E --> G
  F --> G
  D --> H["08 · 样本核查"]
  E --> H
  F --> H
  L["作者对象、文库和 ARC 文件"] --> H
  G --> I["09 · 候选分级与报告"]
  H --> I
  C --> I
  D --> I
  E --> I
  F --> I
  A --> J["05 · 独立测试与模拟练习"]
```

07 和 08 可分别开展，09 需要两边的结果。第 52 步在独立的教学目录里复用正式脚本，不修改正式网络。每个模块的输入依赖详见[操作手册](WORKFLOW.md#步骤依赖)。

## 正式分析前请核对

- **软件**　用[第 01–07 步](QUICKSTART.md#准备软件)安装。四个环境共用锁文件。第 45、47、52 步的 bigWig 命令使用新版 `base`。外部建库工具和 SCopeLoomR 分别按第 04、06 步安装。
- **编号与输入**　表达对象应有 RNA 原始计数，构建 metacell 时需同器官 PCA。若使用外部参考表，须与 MSU7 基因编号、启动子范围、motif 标识和正式注释表配套。第 38 步另需有意义的重复编号。
- **ctx 入口**　请用 [run_ctx.py 和独立复检](04_network/docs/32_ctx.md)。直接运行原版 `pyscenic ctx` 会绕过本项目针对 0.12.1 注释行序的修正。
- **参考文件**　建库不需要 DAP-seq 原件。完整验证需要指定的 81 张实验峰表、对照、信号轨道及重复序列。第 08 步下载站维护时见[同版原件导入方法](01_reference/docs/08_reference.md#离线导入)。

## 本批水稻结果该怎样理解

从 19,424 条非自身候选中，有 1,999 条覆盖同一 TF 的可比实验，约占 10.29%。另外 17,425 条没有匹配实验，不能算作阴性。628 条同时获得多个样本峰顶和同板信号支持，其中 364 条为 P1，333 条满足主位置条件。

187 条在全部 96 种参数设置下均命中，来自 7 个 TF。另有 4 条仅在可评估的 64 种设置下均命中，单列统计。96 种设置复用了同一批输入。628 条的 TF–motif 配对均为[推断或转移的 C 级](02_database/docs/20_motif_selection.md)，与 DAP-seq 的 P1–P4 等级分别解读。上述证据用于排序候选，不能单独确定体内调控、作用方向或细胞类型特异性。

详见[整合结果及适用范围](07_validation/docs/50_evidence_integration.md)和[分步测试范围](05_tests/README.md#本版复测范围)。模拟示例中的 4 条全条件稳健关系只用于验证程序。

[候选分级与报告](09_candidate_prioritization/v2/step64_integration/README.md)保留 19,424 条关系。重点集合中 8 条满足全部 27 项表达设置，另有 6 条在加严达标的同一组中获两套 RSS 支持。其中 11 条有同层参考且未见强反向，10 条来自同一个 TF。第 63 步没有发现明确的整体表达富集。此清单仅用于安排查阅和后续研究。

## 引用与版本

使用 Git 副本时请同时记录 `git rev-parse HEAD`，使用独立包时记录完整文件名。项目环境版本仍是 `4.0.0`，只看版本号无法区分原附件和维护快照。第 56 步只供持有原归档的维护者使用。

引用本工作流时请保留[作者与版本信息](CITATION.cff)，并按各步骤说明分别引用实际使用的算法、数据库和实验研究。外部软件和数据的使用与分发按各自的原始条款执行。

[MIT 许可及适用范围](LICENSE.md)仅涵盖本工作流中 `zhongpengliu` 有权授权的原创代码。第三方代码、数据和仓库内其他目录均不在本次授权范围内。
