# 04_combined：合并多个 motif 数据库（模块化版本）

把 `config.yaml` 里 `motif_sources` 列出的所有来源合成**一套** motif 参考，交给 05 建排序库、ctx 做注释。
来源数量不限；现在是 CIS-BP 3.10（rank 1）+ PlantTFDB v5（rank 2）。

## 运行

```bash
sbatch scripts/04_combined/run_04_combined.slurm                       # 用 scripts/config.yaml
sbatch --export=ALL,CONFIG=/path/to/test.yaml scripts/04_combined/run_04_combined.slurm   # 测试配置
```

4 个小步骤依次运行，任一步报错即停止；输出目录（outputs.combined_*）已存在时停止，不覆盖。

| 脚本 | 做什么 | 输出 |
|---|---|---|
| `01_check_motif_sources.py` | 按“标准输出约定”逐个检查来源，汇总 | `01_sources/` |
| `02_compare_motif_sources.py` | 完全相同（8 位，含反向互补）合并；选项 B 容差合并；近似重复只记录 | `02_matrices/` |
| `03_build_combined_reference.py` | 写合并 .cb、注释表、列表、来源清单 | `03_final/` |
| `04_validate_combined_reference.py` | 独立验证 + slurm 里用 pySCENIC 0.12.1 读取注释 | `04_validation/` |
| `motif_sources.py` | 读取并检查 `motif_sources` 与 `parameters.combined` | — |

## config.yaml 写法

```yaml
motif_sources:            # 列表顺序 = 输出表里的行顺序；合并优先级只看 rank
  - key: CISBP_3.10       # 来源键：写进注释 description（[CISBP_3.10] …）和追踪表，用过就不要改
    label: CIS-BP         # 人读名称，只用于摘要
    final_dir: /…/02_cistarget_db/02_cisbp/04_final
    rank: 1               # 1 最高：容差合并时做代表矩阵 → 把小数精度高、可靠的库排前面
  - key: PlantTFDB_v5
    label: PlantTFDB
    final_dir: /…/02_cistarget_db/03_planttfdb/04_final
    rank: 2
parameters:
  combined:
    round_digits: 8       # “完全相同”的小数位数
    tolerance: 1.0e-4     # 选项 B：逐格差 < 此值视为同一矩阵
    near_threshold: 0.02  # 近似重复情景（只记录，不执行）
```

key 只能用字母、数字、`_`、`.`；merge_rule 里用 key 第一个 `_` 前的部分（`tolerance_1e-4_into_CISBP`）。key / rank / 短名都不能重复。

## 合并规则

1. **完全相同**：每行归一化为概率，四舍五入到 8 位；正向与反向互补取字典序小者为标准方向；相同即合并。合并 ID = `RiceCombined_` + 标准矩阵 SHA-256 前 16 位。
2. **选项 B 容差合并**（用户决定）：如果一个等价组里优先级最高的成员是 rank r，那么组里每个 motif m 都去 rank < r 的来源里找 motif t。t 要满足四个条件：
   - 与 m 注释到同一个 TF；
   - 长度相同；
   - 正向或反向互补后，每格差都 < tolerance；
   - m 与 t 所在组代表矩阵的每格差也 < tolerance。

   找到后，把 m 并入 t 所在的组，代表矩阵沿用 t 那一组（也就是高优先级的来源）。有多个候选时，先取每格差最小的，再按 (rank, ID) 排序。处理顺序是先按组的 rank，再按 ID。
3. **注释**：所有 motif–TF 都保留。同一个合并 motif 加同一个 TF 只留一行，identity 取最大，q 取最小，来源和 description 拼接保留。
4. **候选 TF**：有 motif 支持的 TF，并上各来源的 `all_TF_catalog_MSU7.txt`（可选文件）。

## 每个来源的标准输出约定（final_dir 里必须有）

| 文件 | 要求 |
|---|---|
| `motifs_list.txt` | 每行一个 motif ID，不重复；**ID 必须带来源前缀**（如 `CISBP_`、`PlantTFDB_`），不能与其他来源撞名 |
| `motifs_cb_format/<ID>.cb` | 与 motifs_list 一一对应；第一行 `><ID>`；之后每行 4 列 A C G T（非负，行和 1000） |
| `motif_annotations.tbl` | pySCENIC 13 列，顺序固定：`#motif_id motif_name motif_description source_name source_version gene_name motif_similarity_qvalue similar_motif_id similar_motif_description orthologous_identity orthologous_gene_name orthologous_species description`。gene_name 为 `LOC-OsXXgXXXXX` 且在 01 TSS 基因集合里；identity 只能 1.0（直接证据）或 0.5（推断/跨物种）；q 为有限数（现在都是 0）；motif–TF 不重复；motif 集合 = motifs_list |
| `motif_supported_TF_list.txt` | = 注释表里的 TF 集合 |
| `motif_source_manifest.tsv` | 至少有 `motif_id` 列，集合 = motifs_list（建议再写原始文件路径等来源信息） |
| `motif_TF_relationships.tsv` | 来源追踪明细（本步只检查存在；列可按数据库自定） |
| `all_TF_catalog_MSU7.txt` | 可选：该库全部 TF（无 motif 的也算），进 GRN 候选 TF |

## 加一个新数据库（例如 JASPAR）

1. 新建一个来源模块 `scripts/0X_<db>/`（参考 02_cisbp、03_planttfdb）：读取原始文件 → 把 TF 映射到 MSU7 → 检查 → 按上表写出 `02_cistarget_db/0X_<db>/04_final/`。在 `00_notes/` 写审查记录。
2. 在 `config.yaml` 的 `motif_sources` 加一条（key、label、final_dir、rank）。rank 的选法：数据库精度更高、更可靠就排前面。
3. 在 config 的 `outputs.combined_*` 里指定**新的** 04 输出目录（旧结果不覆盖；需要时先移到 `_archive/`），再提交 `run_04_combined.slurm`。04 的脚本不用改。
4. 之后 05 的排序库、ctx 都要重跑，因为 motif 集合变了。

已用 3 个来源的模拟数据测试过：第 3 个来源的 motif 能按 rank 并入 PlantTFDB 组，结果正确。
