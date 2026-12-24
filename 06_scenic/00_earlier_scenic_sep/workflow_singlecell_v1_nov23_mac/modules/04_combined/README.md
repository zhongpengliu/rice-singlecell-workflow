# 04_combined：合并两套参考

在项目根目录激活 singlecell 环境后运行，统一使用根目录的 config.yaml。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. 01_check_CISBP_PlantTFDB_finals.py

清点两库 .cb 和注释；查看 01_summary.txt。

```bash
python3 modules/04_combined/01_check_CISBP_PlantTFDB_finals.py --config "$PWD/config.yaml"
```

## 2. 02_compare_CISBP_PlantTFDB_motifs.py

按原 8 位舍入规则比较矩阵及反向互补矩阵；查看等价组。

```bash
python3 modules/04_combined/02_compare_CISBP_PlantTFDB_motifs.py --config "$PWD/config.yaml"
```

## 3. 03_build_CISBP_PlantTFDB_combined_reference.py

合并矩阵、TF 注释与来源；查看 summary.txt。

```bash
python3 modules/04_combined/03_build_CISBP_PlantTFDB_combined_reference.py --config "$PWD/config.yaml"
```

## 4. 04_validate_CISBP_PlantTFDB_combined_reference.py

验证矩阵、注释和来源一致性；查看独立 validation_report.txt。

```bash
python3 modules/04_combined/04_validate_CISBP_PlantTFDB_combined_reference.py --config "$PWD/config.yaml"
```

解读单条关系时，查看来源表中的 D/I、跨物种转移和一对多候选标记。注释中的 motif_similarity_qvalue 和 orthologous_identity 是本流程写入的兼容值，不能当作实测显著性或序列一致率。
