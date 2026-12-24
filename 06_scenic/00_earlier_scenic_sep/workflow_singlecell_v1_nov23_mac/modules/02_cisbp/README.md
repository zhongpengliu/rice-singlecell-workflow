# 02_cisbp：整理 CIS-BP 3.10

在项目根目录激活 singlecell 环境后运行，统一使用根目录的 config.yaml。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. 01_extract_CISBP_motif_TF_records.py

提取 D/I、有 motif 的关系；查看 01_summary.txt。

```bash
python3 modules/02_cisbp/01_extract_CISBP_motif_TF_records.py --config "$PWD/config.yaml"
```

## 2. 02_map_CISBP_TFs_to_MSU7.py

映射到 MSU7，保留一对多全部候选；查看 02_unresolved_TFs.tsv 和 candidate_assignment。

```bash
python3 modules/02_cisbp/02_map_CISBP_TFs_to_MSU7.py --config "$PWD/config.yaml"
```

## 3. 03_check_CISBP_motifs_and_PWM.py

合并完全重复关系并检查 PWM；查看 03_excluded_motifs.tsv。

```bash
python3 modules/02_cisbp/03_check_CISBP_motifs_and_PWM.py --config "$PWD/config.yaml"
```

## 4. 04_build_CISBP_cb_and_annotations.py

生成 .cb 和 motif_annotations.tbl；查看 final 的 summary.txt。

```bash
python3 modules/02_cisbp/04_build_CISBP_cb_and_annotations.py --config "$PWD/config.yaml"
```
