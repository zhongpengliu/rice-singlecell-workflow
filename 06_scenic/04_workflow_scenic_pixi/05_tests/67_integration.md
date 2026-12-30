# 第 67 步 · 发布前整合与源码检查

[工作流首页](../README.md)　·　[快速入门](../QUICKSTART.md)　·　[第 53 步独立副本复检](53_release.md)　·　[第 66 步结果验收](../09_candidate_prioritization/v2/step66_review/README.md)

本步面向准备分发代码的维护者。分析用户不必按数字顺序执行第 53、54、55、56 或 67 步。以下检查只读本地文件，不向 GitHub 提交、推送或发布。

## 确认拿到哪一版

| 版本 | 怎么识别 | 适用范围 |
|---|---|---|
| `v4.0.0` 原标签及独立附件 | 独立包 245 个文件，保留原项目根目录和锁文件 | 01–53。能运行模拟示例，不含 08、09 模块 |
| 维护提交 [5d7d36b](https://github.com/zhongpengliu/rice-singlecell-workflow/commit/5d7d36bb8d0a56f42b059c072ef7957acaa9df3b) | 307 个文件，已包含 `08_sample_audit/` | 可做第 56 步历史归档复检及第 57–60 步正式样本核查 |
| 第 67 步整合候选 | 单独导出 368 个文件，包含本页及 `09_candidate_prioritization/v2/` | 增加 61–66 的候选排序、表达支持、分层匹配、最终分级、可视化与结果验收 |

环境与引用文件仍沿用 `4.0.0`。这次没有另设发布标签。请同时记录仓库提交号或独立包名。旧标签的压缩包不会因维护分支更新而增加文件。已有正式目录请原样保留，不要把旧源码和新版脚本逐个混装。

## 拿到源码，还没有安装

进入干净的工作流根目录。仓库副本中为 `06_scenic/04_workflow_scenic_pixi/`，独立源码包中为 `workflow_scenic/`。用 Linux Python 3.6 或更高版本和 Bash 执行下方检查，该检查不依赖 Pixi，也不需要真实数据。

```bash
python3 -I -B 05_tests/check_public_source.py
```

预期显示 `PASS 67`。检查会读取[显式导出清单](../00_environment/07_new_version.sh)，核对目录与文件、符号链接和硬链接、常见本机路径与凭据特征、Bash 语法、文档相对链接及章节、09 的 32 条命令及上游输入映射。它不运行正式分析，也不能代替人工检查授权、隐私和数据来源。遇到 `.pixi/`、结果、额外文件或解压工具生成的隐藏文件时会停止。请保留原目录，换空目录重新解压或按下一节导出。

## 已安装或已经有结果

先在原项目中查看拟导出文件。`--list` 只输出路径，不创建目录。

```bash
bash 00_environment/07_new_version.sh --list
```

在**原项目**运行下列导出命令。示例中的同级目录 `workflow_scenic_check` 必须不存在。

```bash
bash 00_environment/07_new_version.sh workflow_scenic_check
```

继续在原项目运行第 53 步。它按文件类型及目录独立查找源码，并逐文件对比内容与执行权限，核对 Python、Bash、引用版本和四个锁定环境。

```bash
pixi run --locked --no-install --offline -e base python -I -B 05_tests/check_release.py ../workflow_scenic_check
```

确认输出 `PASS  53  4.0.0  368 个文件。` 后，进入未安装过的新目录。

```bash
cd ../workflow_scenic_check
```

```bash
python3 -I -B 05_tests/check_public_source.py
```

## 功能和结果怎样分开验收

1. **软件**　按[快速入门](../QUICKSTART.md#准备软件)安装四个环境和两组外部工具。检查安装记录后，独立运行数据库、GRN、ctx、AUCell、R 和 Loom 测试。第 05 步的原版 CLI 测试仅检查软件可用性。正式 ctx 必须使用[修正入口](../04_network/docs/32_ctx.md)。
2. **无数据练习**　按[第 52 步](validation/README.md)生成模拟输入，在指定目录逐项运行 45–51 和复检。确认 25 条模拟候选中有 4 条全部命中。该练习没有生成 08 所需的作者对象与文库元数据，也不能直接进入 09。
3. **正式样本与候选**　核对[样本来源](../08_sample_audit/README.md)与[27 份输入及产生它们的脚本](../09_candidate_prioritization/v2/docs/inputs.md)。07 和 08 需要各自的上游，09 从两边取证据。用[同一运行名](../09_candidate_prioritization/v2/docs/commands.md)逐项计算并复检。所有 09 内部步骤只读同名批次，早期模块用固定图谱路径。
4. **跨版本**　按[第 66 步](../09_candidate_prioritization/v2/step66_review/README.md)独立核对 69 个输出。旧 09 只在显式选择 `--legacy` 时提供比较基准。原 `v4.0.0` 源码不含这批参考结果。
5. **交付**　仅分发干净副本。不能从已运行项目直接递归打包。不要将正式分析结果、临时图件、内部验收记录、缓存、输入原件、用户路径、密钥或作业日志加入源码。仓库历史目录和原归档 `MANIFEST.tsv` 不属于独立工作流包。许可范围见 [LICENSE.md](../LICENSE.md)。
