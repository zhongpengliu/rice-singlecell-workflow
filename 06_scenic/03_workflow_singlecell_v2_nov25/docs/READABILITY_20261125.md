# 源码可读性整理验收（2026-11-25，Asia/Shanghai）

## 范围与实际部署

真实新根：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2`。修改38个源码文件：modules 28、workflow.py 1、tools自有5、tests 4；另更新README格式约定，共39个已有文件。新增本验收说明及验证证据，不新增科学流程包装。第三方tools/create_cisTarget_databases、inputs/reference/resources/legacy与旧工程均未格式化或改动。

优先手工精整理06，再以Black 26.10.1及受AST比较约束的R格式整理处理其它压缩代码。已经清楚的5份R绘图/描述性脚本保留原文；10份shell/Slurm完全不改，仅bash -n和逐字节比较，因此逻辑diff为空。

## 06示例与行数

- `01_prepare_metacells.R`：60 → 230行。
- `makeMetaCells.R`：54 → 155行。
- 现在按配置/原始counts与分组/RNA几何/组内聚合/训练筛选/导出分段，并说明边界；变量名和调用顺序不改。

```r
  k <- max(1L, ceiling(n / target))
  caps <- rep(n %/% k, k)
  caps[seq_len(n %% k)] <- caps[seq_len(n %% k)] + 1L
  left <- seq_len(n)
  ans <- integer(n)

  for (j in seq_len(k)) {
    z <- coords[left, , drop = FALSE]
    center <- colMeans(z)
    seed <- left[which.max(rowSums(sweep(z, 2, center)^2))]
    distance <- rowSums(sweep(z, 2, coords[seed, ])^2)
    take <- left[order(distance, left)[seq_len(caps[j])]]
    ans[take] <- j
    left <- setdiff(left, take)
  }
```

## 等价性、语法与重新测试

- 33份Python：格式前后`ast.dump(..., include_attributes=False)`精确相同；部署后再次比较，通过。没有把添加docstring当注释，原字符串AST保留。
- 10份R：`parse(..., keep.source=FALSE)`的表达式对象`identical()`通过；含手工整理的06，部署后再次parse/比较，通过。不为外观给原单语句分支加花括号；字符串分号没有盲拆。
- 10份shell/Slurm：字节完全相同、实际bash -n通过；未执行或提交这些脚本。
- 格式后服务器实际重新运行：23项Python合同测试、18项R合成检查及tiny motif全链通过。日志在readability_20261125/tests_after_format/。
- preflight仍退出1：唯一报告项为生物学重复独立性未证实；不是格式失败，也不是全流程验收。
- 未读真实RDS、未建rankings/GRN/ctx、未跑真实AUCell、未提交/取消Slurm、未操作RStudio。results仍为空。增强13评分测试此前timeout没有被抹去。

## 备份、部署与源码指纹

格式前55文件快照（含config/README）在：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/_archive/readability_before_20261125_001526/before_code.tar.gz`，同目录有before_manifest.json；box亦保存原始压缩包。部署前先核对55项原始hash，逐文件发布前再核对，未发现同期改动；39项部署后hash及55项当前hash再次核对一致。

- `modules/06_metacells/01_prepare_metacells.R` SHA256：`07e0ead248df909317190322ca9be7ae13915ae63a1702e402a13955b68c1f6e`
- `modules/06_metacells/makeMetaCells.R` SHA256：`24981c0855a69414af7c8deb9e0aa7a49eadc9f76a848ee21423d16d229d4af1`

完整当前hash见readability_20261125/owned_source_after_sha256.json，改动清单见changed_files.json。历史迁移清单中的数据hash仍是原数据保全证据；其中旧代码hash、旧测试及旧_SUCCESS若有，均保留历史身份，不伪造覆盖本次改过字节的源码。以后正式阶段仍按当前代码生成真实manifest。

## 不变的未验收边界

总RDS与单器官对象的等价性、内部外置指针、assay/PCA来源、生物重复定义、真实网络/评分质量均未因此解决；本轮仅是可读性与语法/合成等价性验收。
