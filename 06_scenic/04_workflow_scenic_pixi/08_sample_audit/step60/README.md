# 60 · 日本晴水稻样本核查图表与综合报告

[样本核查](../README.md) · [第 58 步](../step58/README.md) · [第 59 步](../step59/README.md) · [逐项绘图、汇编和复检](docs/60_commands.md)

使用第 57–59 步的 `rice` 结果整理 8 张图、1 张按 Regulon 编号汇总的交叉表和 10 页中文报告。独立复检还读取第 35、38、39 步等原表。标题、部分解读和验收断言针对这批图谱。更换输入时须逐项核对正文、样本范围、阈值及分母。

[下一项可选分析](../../09_candidate_prioritization/README.md)使用本步 `cross/rice/regulons.tsv` 和前面的分组结果。只读报告时无须继续。

## 计算节点依赖

使用已有 Pixi 环境和节点上的图形工具。绘图、交叉统计与报告汇编用 `base` 的 Python 和 pandas。独立复检用 `pyscenic` 的 Python、pandas、NumPy 和 Pillow，只用其中的图像和表格处理包。全程离线，不调用推断网络的命令。

- 绘图依赖 `/usr/bin/rsvg-convert`、`/usr/bin/pdfunite` 和服务器字体 Noto Sans CJK SC、Liberation Sans。复检使用 `/usr/bin/pdfinfo`、`pdffonts`、`pdftotext` 和 `pdftoppm`。系统程序不包含在 Pixi 锁文件中。迁移时请在实际计算节点核对。
- 请保留 `python -E -s -B` 以导入同目录的绘图与复检工具，不要加 `-O`。

在实际计算节点上先确认这些路径可执行。用 `fc-match` 时请核对返回的字体族，留意替代字体。

```bash
ls -l /usr/bin/{rsvg-convert,pdfunite,pdfinfo,pdffonts,pdftotext,pdftoppm}
```

```bash
fc-match 'Noto Sans CJK SC'
```

```bash
fc-match 'Liberation Sans'
```

## 输出与图件索引

所有相对路径均从 `08_sample_audit/step60/` 开始。每图生成 SVG、PDF 和 PNG。`cross/rice/regulons.tsv` 按唯一编号汇总。查单个分组的原榜位置时，回到 `08_sample_audit/step59/review/rice/top10.tsv`。`report/rice/sample_audit.pdf` 适合打印，`report/rice/sample_audit.html` 可离线查看。第 1 页是概览，第 10 页给出方法与来源。

| 页 | 文件 | 看图时要回答的问题 |
|---|---|---|
| 2 | `sources/rice/A_samples` | 每份样本实际有多少细胞，旗叶差额出现在哪一层 |
| 3 | `sources/rice/B_libraries` | 交换文库后，短条码与两项计数的吻合是否一致 |
| 4 | `replicates/rice/C_pairs` | 整体活性谱与单个 Regulon 的重复一致性有何不同 |
| 5 | `replicates/rice/D_variance` | 原来的 77 个奇异拟合和 7 个警告在样本模型中如何分布 |
| 6 | `robustness/rice/E_composition` | 哪些器官组成差异大，等权后重复活性差值怎样变化 |
| 7 | `robustness/rice/F_settings` | 权重和排除条件对原入图名单、RSS 排名有何影响 |
| 8 | `robustness/rice/G_ranks` | 39 个分组原前 10 的每个位置在八项对照下是否保留 |
| 9 | `cross/rice/H_regulons` | 去重到 Regulon ID 后，哪些结论只在部分组成立 |

## 复检范围

分别运行 60A–D 并复检。四组图件通过后再单独运行 60E。60E 依次接受图表运行名和报告运行名，复检时必须传入同一对名称。60E 核对报告页、嵌入图件、文字与排版。数值、分组和图元另由 60A–D 对照上游文件检查。详见[全部命令](docs/60_commands.md)。
