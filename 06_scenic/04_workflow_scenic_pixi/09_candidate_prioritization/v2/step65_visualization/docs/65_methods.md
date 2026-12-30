# 第 65 步　输入、方法与图例

V2 中，09 目录下的 `rice` 代表所选运行名，早期模块使用已验收的 `rice` 图谱。

[运行和复检命令](../README.md)

## 运行条件

本步用含 09 V2 且完成第 64 步验收的日本晴维护版项目。源码包中的 `09_candidate_prioritization/v2/step65_visualization/` 是独立模块。解压到一个空目录检查内容，再把整个模块置于尚无同名目录的项目副本中。不要覆盖旧项目。

- 绘图与报告汇编用现有 Pixi `base` 环境的 Python 标准库。复检用 `pyscenic` 环境中的 Python、Pillow 与 NumPy，仅用其图像读取和数值功能，不运行 pySCENIC 推断。
- 计算节点还需要 `/usr/bin/rsvg-convert`、`pdfunite`、`pdfinfo`、`pdffonts`、`pdftotext`、`pdftoppm` 和 Fontconfig。后五个 PDF 工具均在 `/usr/bin/` 下。中文用 Noto Sans CJK SC，数字用 Liberation Sans，基因编号用 Liberation Mono。系统图形工具和字体不由现有 Pixi 锁文件管理。迁移前先在计算节点检查，有所缺失请按集群规则补齐或选择具备这些依赖的节点。
- 使用已安装的软件和字体可全程离线。以下是只读检查示例。`fc-match` 可能返回替代字体，应核对返回名称。若工具装在不同前缀，请在独立副本中改清楚实际程序路径并重做版面复检。

```bash
ls -l /usr/bin/{rsvg-convert,pdfunite,pdfinfo,pdffonts,pdftotext,pdftoppm}
```

```bash
fc-match "Noto Sans CJK SC"
fc-match "Liberation Sans"
fc-match "Liberation Mono"
```

## 输入表

以下路径均相对含 `pixi.toml` 的项目根目录。65A 至 D 直接读同名运行的第 64 步数据。各自的独立检查会另外读取较早的结果。65E 读取四项已完成的图件和原表，只做报告汇编，不代替 A 至 D 的复检。

| 来源 | 相对路径 | 用途 |
|---|---|---|
| 第 64 步分级 | `09_candidate_prioritization/v2/step64_integration/graded/rice/` 下的 `all_edges.tsv`、`robust.tsv`、`review.tsv`、`by_tf.tsv`、`by_group.tsv`、`strict_contexts.tsv` | 全集和重点集合、两条路径、逐 TF 计数与命中组别 |
| 第 64 步整合 | 同一模块 `evidence/rice/` 下的 `all_edges.tsv`、`robust_contexts.tsv` 和 `cohort_tests.tsv` | 结合筛选、两份样本、RSS 及总体置换对照 |
| 第 50 步 | `07_validation/integration/rice/all_edges.tsv` | 独立复算 9 层筛选分母 |
| 第 57 步 | `08_sample_audit/coverage/rice/flow.tsv` | 复核细胞、metacell 和样本规模 |
| 第 62 步 | `09_candidate_prioritization/v2/step62_expression_support/` 下的 `cell_type/rice/robust.tsv` 和 `review/rice/robust_contexts.tsv` | 从两份样本的系数与背景差重建组别和点位 |
| 第 63 步 | `09_candidate_prioritization/v2/step63_robustness/` 下的 `sensitivity/rice/robust_contexts.tsv`、`comparison/rice/robust.tsv`、`comparison/rice/contrasts.tsv`、`permutation/rice/tests.tsv` | 分档、阈值、强反向以及匹配比较的独立核对 |

本次查阅的 14 条关系恰好有 14 个不同靶基因，因此网页允许用目标编号联动。其他图谱若出现多个 TF 共用一个靶基因，须改用 `TF + target` 联合标识并调整画布。脚本会在当前设计条件不满足时停止。文字解读、分组名称、坐标范围和数量核查都针对这次图谱，不能将改动运行名当作更换数据集。

## 读图口径

### 图 A 至 D　筛选、分档与证据分布

图 A 每行只保留上行的子集，保留率分母是上一行的关系数。第 1 行没有保留率。缺实验、实测未见相交、信号条件不足要分开看。体外结合、信号对照、峰顶附近的共同 motif 位点及 96 种参数命中均沿用既有门槛。

图 B 一点对应一条稳健关系，实心与空心分别表示有、无同层参考。红色实心叉与空心叉也遵循这一规则。短线为没有可比类型。强反向要求在某个可比类型中两份样本各自两种相关同号、样本间异号，四个相关系数绝对值均至少 0.30，且每份有至少 3 个共同检出的 metacell。不能据此判断激活或抑制。

图 C 条长按实际关系数绘制，档位分段与颜色对应。G1 为表达设置 27/27，G2 为其他加严支持，G3 为仅基础支持，G4 有可比组但基础未命中，GU 无可比组。TF 层面的 P1 位置检验和模型状态供回查，不按靶基因重复计分。

图 D 左边按关系计，右边按关系与组别计。参数稳定路径要求同一组通过全部 27 项。双榜路径要求同一条关系在同一组加严达标，且该 Regulon 在对应器官榜与跨器官合并类型榜的八项主对照下都保留前 10。路径按集合取并集。这两条路径在本批没有重叠，不能假设其他图谱也如此。

### 图 E 至 H　关系与细胞类型

- 图 E、F 中箭头从 TF 指向预测靶基因，连线宽度不表示效应大小。用参数稳定的绿色和双榜保留的蓝色区分查阅依据。图 E 用橙色虚线标出待核关系，图 F 的右侧连线只表示出现该组别证据。图上的字母数字均为 MSU7 基因编号。
- 先按查阅状态、同一 TF 的关系数量和路径分组，组内按类型清单及原查阅顺序排列，让连线尽量不交叉。没有改写第 64 步的 `review_order` 或 `final_grade`。每个靶基因在同一网络只出现一次。
- 图 G 的 12 列包含这 14 条关系中出现加严命中或强反向的所有组别，右侧计数覆盖全部 56 个组合。网页补充图保留原器官和原始类型标签。单元格为 27 项全满足、加严且双榜、其他加严、仅基础、强反向、可比未中、不可比七种互斥显示状态。“可比未中”也可能包含普通的方向分歧，不表示证伪。
- 图 H 仅画进入查阅路径的 15 个记录。每份样本取 Pearson、Spearman 中较小的有符号系数。圆点表示 Rep1，方点表示 Rep2。横条取两份样本中按 metacell 等权和按其余类型等权计算的四个共同检出率差的最小值。虚线为 10 个百分点。计数取每个指标在两份样本间的较小值，不能用这些最小值互相相除。
- 基础条件要求在同一器官、同一原始类型中两份样本均达到可比、正相关、共同检出以及相对本样本其他类型表达偏高的要求。加严条件使用 `M10_R30_D10`，最严组合为 `M20_R40_D15`。各门槛的精确定义沿用 `09_candidate_prioritization/v2/step63_robustness/docs/63_rules.md`。原始标签与中文释义的对应保留在作图脚本里。

## 复检和适用范围

单图采用同一份 SVG 导出 PDF 和 PNG，保留可选择的文字。复检共用 [verify65.py](../scripts/verify65.py)，不导入绘图函数。每组检查独立读取上游、重算关键数量，并核对 SVG 中标记 ID、条长、节点、连线、方格或点位。单图 PDF 检查页数、尺寸、字体嵌入和文字。PNG 校验尺寸，与同页 PDF 缩放到 960 × 679 后比较平均 RGB 绝对差，须小于 9（0 至 255），允许两种渲染器的抗锯齿差异。

报告复检逐页渲染和提取文字，检查 10 个页码、11 个目录链接、文字越界和明显重叠。正文 8 页须与原单图 PDF 像素一致。HTML 内嵌 SVG 与原图的 ID 前缀不同，去掉前缀后应完全一致。另核对 784 个格子的分类、封面样本数和末页的两套加权结果。网页不依赖外部资源，若浏览器禁用脚本，静态图仍可读，但无法联动高亮。

聚合表达和网络推断复用了原始图谱。不同设置和同一 TF 的多个靶基因不构成新的独立样本。末页的范围是同层置换的零分布分位数，不是效应的置信区间。没有新增筛选门槛或实验结论。
