# 从第 61 步到第 66 步

[模块首页](../README.md)　·　[所需输入](inputs.md)　·　[新旧目录对照](layout.md)　·　[独立验收说明](../step66_review/README.md)

本页的命令均从含 `pixi.toml` 的**项目根目录**执行。每一块只执行一个命令，彼此不自动调用。已有正式输出时只选对应的复检命令。不要把本页整段交给 Shell 运行。

- 下列正式运行名为 `rice`。在同一项目中新开一批时，请从第 61 步开始只替换命令**末尾的运行名参数**，例如 `repeat66`。65E 处理与复检各有两个运行名。所有 V2 内部输入必须有同名结果。不要全局替换上游固定路径。
- 每项处理的退出码应为 0 并出现 `DONE`，对应复检应退出 0 并显示 `PASS`。检查通过再决定是否进入下一项。若中断，请保留现场。缺少上游时先补同名输入。某一输出目录已经存在时，处理脚本会停止。
- 在计算节点上运行。若需使用 Slurm，按本页末尾的例子分别提交，保存各项标准输出和退出状态。65A 至 D 可分别计算，所有子项通过复检后再组装报告。

## 开始前

```bash
python3 -I -B 09_candidate_prioritization/v2/step66_review/scripts/check_inputs.py
```

## 01　61　候选关系排序

01A 和 01B 合计 187 条，原始优先级与展示顺序分列。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step61_ranking/scripts/61_prioritize.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step61_ranking/scripts/check_prioritization.R rice
```

## 02　62A　全局表达

19,424 条关系，另存 187 条重点关系。

处理

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62a_expression.py global rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R global rice
```

## 03　62A　按器官统计

8 个器官，155,392 行。

处理

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62a_expression.py organ rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R organ rice
```

## 04　62A　按器官内细胞类型统计

56 个组合，1,087,744 行。三个 62A 范围各自处理和复检，可分别提交。

处理

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62a_expression.py cell_type rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R cell_type rice
```

## 05　62B　合并表达证据

三个 62A 范围均通过后执行，核对 1,243,136 个分组记录。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62b_review.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_review.R rice
```

## 06　63A　参数敏感性

基础判据和 27 种设置，共 543,872 行。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63a_sensitivity.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_sensitivity.R rice
```

## 07　63B　同 TF 匹配

6 种设计。主设计 156 条重点与 916 条参考进入相同分层。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63b_match.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_match.R rice
```

## 08　63C　总体与分 TF 对照

68 项总体比较，单列逐个移除 TF 的变化。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63c_compare.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_compare.R rice
```

## 09　63D　分层置换

每种设计 19,999 次，16 个原判据对照。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63d_permute.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/check_permutation.py rice
```

## 10　64A　多层证据对齐

核对关系、器官内类型和队列三个层次。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step64_integration/scripts/64a_integrate.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step64_integration/scripts/check_integration.R rice
```

## 11　64B　候选分档

14 条查阅关系，11 条优先。保留未匹配和不可比行。

处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step64_integration/scripts/64b_grade.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step64_integration/scripts/check_grades.R rice
```

## 12　65A　筛选过程与证据分级

图 A 和 B。65A 至 65D 的处理可各自提交。

处理

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65a_selection.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_selection.py rice
```

## 13　65B　TF 与查阅路径

图 C 和 D。

处理

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65b_evidence.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_evidence.py rice
```

## 14　65C　查阅网络

图 E 和 F。检查箭头与组别连线。

处理

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65c_networks.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_networks.py rice
```

## 15　65D　细胞类型特征

图 G 和 H。核对方格状态和样本值。

处理

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65d_contexts.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_contexts.py rice
```

## 16　65E　中文报告

四组图都通过复检后再执行。末尾两个参数依次选择图件运行名和报告运行名。完整验收时二者相同。

处理

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/65e_report.py rice rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 09_candidate_prioritization/v2/step65_visualization/scripts/check_report.py rice rice
```

## 17　模块验收

读 69 个输出，按主键比较分档、分组与图中成员。它不重新提交前面的任务。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step66_review/scripts/check_module.py rice
```

如有旧版正式结果或另一份完整的 V2，可以再按[版本比较](../step66_review/README.md)逐文件核对。完成后停止。

## 单项 Slurm 示例

从项目根目录执行。示例只复检已有的第 61 步。根据集群要求添加账户和分区，确认计算节点能找到 `pixi`。V2 各步骤中的说明也给出该步的提交示例。

```bash
mkdir -p 09_candidate_prioritization/v2/step66_review/logs
```

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=8G --time=00:30:00 \
  --output=09_candidate_prioritization/v2/step66_review/logs/check61-%j.out \
  --wrap='umask 077 && pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step61_ranking/scripts/check_prioritization.R rice'
```

提交其他单项时更换 `umask 077 &&` 后面的整条命令与日志前缀。第 62 步处理可用 8G、R 复检用 12G，第 65 步每项 4G，其他单项 8G 是本次可用的申请量。资源申请量不等于实际峰值。不要将处理和复检自动串联。
