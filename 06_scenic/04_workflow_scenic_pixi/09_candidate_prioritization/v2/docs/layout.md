# 09 V2 目录对照与迁移

[返回总览](../README.md)　·　[独立验收](../step66_review/README.md)

## 路径变化

以下路径相对 `09_candidate_prioritization/`，示例使用 `rice`。V2 是本模块新目录。旧版各目录、已有结果、图件及日志原位保留，旧脚本仍配合旧目录使用。

| 步骤 | 原目录 | V2 目录 | 结果数 |
|---|---|---|---:|
| 61 | `scripts/`、`ranking/` 和 `docs/` | `v2/step61_ranking/` | 5 张表 |
| 62 | `expression_support/` | `v2/step62_expression_support/` | 13 张表 |
| 63 | `expression_robustness/` | `v2/step63_robustness/` | 15 张表 |
| 64 | `final_grading/` | `v2/step64_integration/` | 10 张表 |
| 65 | `candidate_report/` | `v2/step65_visualization/` | 8 张图 × 3 格式，另有 PDF、HTML 各 1 份 |
| 66 | 新增 | `v2/step66_review/` | 输入、整体验收和版本比较，均只读 |

切换新版无需移动旧结果。旧版的第 61 步位于模块顶层，后面各步分散在不同目录，部分脚本在使用新输出名时依旧读取旧的 `rice`。V2 顶层统一提供指引，所有内部读写使用同一个运行名。第 65 步报告允许把已生成的图件单独重新汇编到另一个报告名，这个报告副本不参与完整批次比较。

## 结构

```text
09_candidate_prioritization/v2/
├── README.md
├── docs/
│   ├── commands.md
│   ├── inputs.md
│   └── layout.md
├── step61_ranking/              ranking/
├── step62_expression_support/  global/  organ/  cell_type/  review/
├── step63_robustness/          sensitivity/  matching/  comparison/  permutation/
├── step64_integration/         evidence/  graded/
├── step65_visualization/       selection/  evidence/  networks/  contexts/  report/
└── step66_review/              scripts/  README.md
```

前五个目录各有独立的 `README.md`、`scripts/`、`docs/`。上图右侧列出执行时新增的结果目录，每个目录下一层为运行名。源码包只提供脚本、网页模板、说明和忽略规则，不包含样本数据、正式输出、Pixi 缓存、作业日志或自动提交脚本。

## 需要保持的区别

- 统一运行名只作用于 09。不要把 `07_validation/integration/rice` 等早期模块的路径一并替换。
- `review_order` 是第 61 步的展示顺序。`priority` 是原结合及 RSS 档位，`final_grade` 是第 64 步的分级，`first_review` 是优先查阅提示。三者不能互换。
- 第 47 步的基因背景与第 63 步的表达背景含义不同。第 64 步保留 `dap_match_status` 和 `expr_match_status` 两列。
- 第 61 至 65 步只整理位置和运行名传递，延续原有计算、统计阈值和随机种子。逐步复检和第 66 步跨版本比较分开执行。
