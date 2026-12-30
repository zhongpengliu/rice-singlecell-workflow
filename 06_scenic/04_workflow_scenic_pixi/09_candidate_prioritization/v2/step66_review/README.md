# 第 66 步 · 09 模块独立验收

[模块首页](../README.md)　·　[逐项运行顺序](../docs/commands.md)　·　[输入清单](../docs/inputs.md)

本目录提供三项只读检查。命令从项目根目录执行。每个脚本完成后停止，不触发其他计算。检查失败时有非零退出码，原结果不变。

## 1　开始前检查输入

[check_inputs.py](scripts/check_inputs.py) 验证上游 27 份输入是否存在、是否非空，检查必要列、Loom 文件标识、系统绘图工具和字体，并在锁定环境测试 Python、R 依赖是否能加载。这里不扫描整个矩阵。第 62 步另从原始计数与 Loom 独立计算。

```bash
python3 -I -B 09_candidate_prioritization/v2/step66_review/scripts/check_inputs.py
```

## 2　核对整个运行

[check_module.py](scripts/check_module.py) 对 [layout66.py](scripts/layout66.py) 中的 69 份输出检查存在性、运行名及实际路径，拒绝缺失、空文件或链接路径。由第 50 步重新建立 19,424 条全量主键与 187 条稳健主键。再检查下面三层关系。

1. 按 `TF + target` 联合主键核对 61–64 步的全量、重点、顺序、原档位和表达分母。核对 G1、G2、G3、G4、GU 五档与其他参考关系。
2. 按 `TF + target + organ + cell_type` 交叉检查第 62–64 步 10,472 条组别记录。从原判据、RSS 双榜状态和第 63 步的匹配、反向条件恢复 8 条参数稳定关系、6 条双榜关系和 11 条优先关系。
3. 核对图 E、F 的 SVG、HTML 内嵌图与查阅名单。网页补充矩阵需要 784 个单元格。

这项检查验证跨步骤的一致性。Loom 与 UMI 的逐值复算、置换重放、逐图数值检查、网页状态分类及 PDF 版面检查仍由各步骤自己的独立复检负责。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step66_review/scripts/check_module.py rice
```

## 3　独立结果比较

[compare_results.py](scripts/compare_results.py) 明确指定要比对的项目根目录和批次。只有该命令在选择 `--legacy` 时需要旧 09，完整重算不需要旧 09。

**同项目中 V2 的 rice 与原版 09 的 rice 对照。** 末尾的点表示当前项目根目录。若原版位于另一处，把点替换为其项目根目录，目录下应有 `09_candidate_prioritization/ranking/rice/` 等原路径。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step66_review/scripts/compare_results.py rice --legacy .
```

**两份 V2 对照。** 以下示例要求当前项目中已分别生成 `rice` 和 `repeat66`。若第二份在另一项目，用其项目根目录替换点。不能用同一个文件与自身比对。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step66_review/scripts/compare_results.py rice --other . repeat66
```

比较依据如下。

- 43 张表逐字节比对，`.gz` 先解压再比较，不受压缩头时间影响。
- 8 张 SVG、8 张 PNG 和 1 份 HTML 直接比对文件内容。
- 8 份单图 PDF 及 1 份报告 PDF 同时核对页数、提取文字和全部 18 页在同一工具下的渲染像素，长边取 1,024 像素。不因 PDF 内部对象编号或创建时间不同而误报。
- 仅比较本批 69 份分析结果，不比较日志、脚本、文档或系统目录。跨系统若字体、图形库版本或浮点输出不同，严格比较可能报差异，应查看报错文件，不能略过。

完整验收时先分别通过各步复检，再运行模块核查。如有第二份完整结果，再做对照。无对照版本时，只能报告该批自身核查的结果。验收作业日志可另存至 `step66_review/logs/`。
