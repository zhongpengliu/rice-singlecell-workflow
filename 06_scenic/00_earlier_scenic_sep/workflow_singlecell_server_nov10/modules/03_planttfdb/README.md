# 03_planttfdb：整理 PlantTFDB v5

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. 01_extract_PlantTFDB_motif_TF_records.py

读取 motif 信息表和 TF 目录；查看 01_summary.txt。

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/03_planttfdb/01_extract_PlantTFDB_motif_TF_records.py --config /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml
```

## 2. 02_extract_PlantTFDB_motif_matrices.py

提取 MEME 概率矩阵；查看共用 Matrix_id 的核对结果。

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/03_planttfdb/02_extract_PlantTFDB_motif_matrices.py --config /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml
```

## 3. 03_check_PlantTFDB_MSU7_inputs.py

核对 MSU7、矩阵和关系；查看 03_excluded_records.tsv。

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/03_planttfdb/03_check_PlantTFDB_MSU7_inputs.py --config /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml
```

## 4. 04_build_PlantTFDB_cb_and_annotations.py

生成 .cb、motif 列表和注释；查看 summary.txt。

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/03_planttfdb/04_build_PlantTFDB_cb_and_annotations.py --config /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml
```
