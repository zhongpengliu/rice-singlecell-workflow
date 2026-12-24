# 当前 metacell pySCENIC：GRN、ctx 与 AUCell

这份说明对应当前手工制作的 `00-2.mc_mat_for_step1.loom` 和 Singularity 运行路线，用来解释每一步能回答什么问题。它与本目录中使用单个细胞的论文复现路线是两套独立输入；这里算出的活动分数属于 **metacell**，不能直接当作每个原始细胞的分数。

## 先分清三个数字

- **55,986 个基因**：MSU7 GTF 中用于制作 TSS ±3 kb FASTA 的基因。cisTarget 排名库覆盖这些基因，其中许多可能没有在本次 metacell 表达矩阵中检出。
- **269 个 motif**：当前从 PlantTFDB 准备、用于扫描上述 DNA 序列的结合模式。现有 `rice_plantTFDB_motif.tbl` 将它们对应到约 269 个 TF。motif 数量不是 loom 的基因数。
- **1,862 个候选 TF**：`Rice_plantTFDB_TF_list.txt` 中的水稻 TF 基因。它包含上述有 motif 注释的 TF；其余 TF 目前没有被这套注释表覆盖。

`mc.mat` 的行是过滤后的**表达基因**，列是 **metacell**；可以用 `dim(mc.mat)` 查看实际大小。它不是“269 个 TF × 55,986 个基因”。当前 `makeMetaCells()` 汇总的是原始 RNA counts；对另建的 `seu2` 执行 `NormalizeData()` 只用于作图，不会改变后来保存的 `mc.mat`。

下面的交集只保留“表达矩阵和 cisTarget 排名库**同时收录**”的基因。它不按 269 或 1,862 个 TF 筛选，非 TF 的目标基因也应保留：

```r
genes.use <- intersect(colnames(cisdb), rownames(mc.mat))
mc.mat <- mc.mat[genes.use, , drop = FALSE]
```

## 三步分别做什么

```text
metacell 表达 loom + TF 名单
              │
              ▼
1. grn：根据共同表达推断候选 TF → 目标基因关系
              │  01-step1_adj.tsv
              ▼
2. ctx：用基因附近的 motif 排名与 motif–TF 注释筛选候选关系
              │  01-step2_reg.tsv；可另导出 01-step2_reg.gmt
              ▼
3. AUCell：给每个 metacell 的每个 regulon 计算活动分数
```

**`grn`：提出假设。** GRNBoost2 比较 metacell 中 TF 与其他基因的表达变化，输出带权重的候选关系。两个基因一起升高，也可能只是因为它们同属一种细胞状态；`grn` 不使用 DNA motif，不能单独证明 TF 直接结合目标基因。如果研究问题仅是探索共表达候选网络，可以停在这一步，并把结果明确称为“候选关系”。

**`ctx`：增加序列支持。** 它从 `grn` 的候选关系形成 TF 模块，再看目标基因在 `Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather` 中是否呈现相应 motif 富集，并用 `rice_plantTFDB_motif.tbl` 把 motif 对应回 TF。通过筛选的目标基因组成 regulon。这里得到的是*潜在直接调控*的序列证据，仍不是 TF 实际结合 DNA 的实验验证。`01-step2_reg.gmt` 只是同一结果的基因集格式，不是另一次分析。

**`AUCell`：评估活动。** 对每个 metacell，先把基因按表达量排序，再看某个 regulon 的目标基因是否集中排在前面；越集中，活动分数通常越高。分数反映的是**目标基因集合的表达状态**，不是 TF 自身表达量，也不是 DNA 结合强度。当前 Singularity 脚本只运行 `grn`、`ctx` 和 GMT 转换；**尚未运行 AUCell**。

例如，`grn` 同时提出 `TF-A → 基因 X` 与 `TF-B → 基因 X`。若 A 有 motif 且其目标基因得到富集支持，A 的一部分目标可进入 regulon。若当前注释表没有 B 的 motif，`ctx` 无法用这套数据库评价 B；B 的关系仍可保留在 `grn` 邻接表中作为待验证候选。“没有 motif 注释”不等于“证明 B 不调控 X”。

## 为什么案例同时使用短窗口和长窗口数据库

案例中的 `f_db_500bp` 和 `f_db_10kb` 都是 **DNA motif 排名库**，不是两份表达矩阵，也不代表要分别重做 `grn`。它们采用不同的基因附近序列范围建库：短窗口侧重 TSS 附近，长窗口覆盖更广的候选调控序列。若两库使用相同的基因位置定义，短窗口的 DNA 序列可能包含在长窗口内，但**一个库的 motif 排名不会直接包含在另一个库的排名中**。

原因是每套库都重新扫描指定范围，并将所有基因按某个 motif 的匹配得分**分别排序**。排名回答的是“哪些基因相对更突出”，不是“这段 DNA 里有没有这个 motif”。例如，一个 motif 在基因 A 的 TSS 附近很突出，短窗口中 A 排第 50；长窗口增加了其他基因远处的匹配后，A 可能排到第 5,000。这里的数字只是帮助理解，**不是本项目的计算结果**。因此，即使短区域在长区域内，两种窗口的富集结论仍可能不同。

`ctx` 用同一份 `grn` 候选关系，分别在两套库上检查 motif 富集和目标基因，然后汇总：

```text
同一份 grn 候选 TF–基因关系
       ├─ 短窗口库：检查 TSS 附近的 motif 富集
       └─ 长窗口库：检查较广范围的 motif 富集
                    ↓
             一次 ctx 的汇总结果
```

若在**一条** `pyscenic ctx` 命令中传入两个 `.feather`，程序会按两个库分别计算，随后写入 `--output` 指定的**一个结果文件**。TSV/CSV 结果的 `Context` 可标明证据来自哪个库；导出 GMT 等 regulon 基因集时，同一 TF 获得支持的目标基因会合并，**不要求两库都支持**。如需清楚比较两种窗口各自发现了什么，可让同一份 `grn` 结果分别运行两次 `ctx`，并使用不同的输出文件名。两套窗口提供的是不同搜索范围下的分析结果，不等于两个独立实验重复，也不能据此证明 TF 实际结合 DNA。[SCENIC 的窗口选择说明](https://github.com/aertslab/SCENIC/blob/master/vignettes/detailedStep_2_createRegulons.Rmd)、[pySCENIC 0.12.1 的 `ctx` 实现](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/prune.py)、[regulon 合并实现](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/transform.py)。

### 对当前水稻项目的选择

目前只有 **TSS ±3 kb** 这一套水稻排名库。它可以单独供 `ctx` 使用，代表一种序列搜索范围；当前先用它完成分析即可。将来如果想专门区分紧靠 TSS 的信号，可以用**相同的基因注释、基因 ID 和 269 个 motif**另建短窗口库，再用现有 `grn` 结果运行 `ctx` 作比较；这一步不需要重做 metacell 或 `grn`。比较时保留各自的结果文件，再决定是否还需要合并分析。

第二套窗口可能改变哪些目标基因获得 motif 支持，但**不会新增 motif 注释**：269 个 motif 不会因为扫描两种窗口就变成 1,862 个具有 motif 证据的 TF。当前主要的 TF 覆盖限制仍是 motif 及其 TF 注释的数量。

## 为什么当前使用 1,862 个 TF

`grn` 实际采用哪个候选名单，取决于运行脚本传给 `f_tfs` 的文件：

```bash
# 当前较完整的候选网络
f_tfs="/scenic/reference/Rice_plantTFDB_TF_list.txt"

# 仅限现有 motif 注释覆盖的 TF：另一套、较窄的分析
# f_tfs="/scenic/input_metacells/Rice_TFs_from_motif.txt"
```

**当前建议保留已经启动的 1,862-TF 运行。** 这样 `01-step1_adj.tsv` 可保存较完整的表达关联候选网络；之后 `ctx` 只会报告通过现有 motif 证据筛选的子集。额外 TF 增加运行时间，但其候选关系仍有探索价值。若未来希望没有 motif 注释的 TF 也接受同类筛选，需要补充 motif、motif–TF 对应关系并重新建立相应排名库；只换 TF 名单不能补出缺失的 motif 证据。

把名单改成约 269 个再跑，属于**改变模型输入**：每个目标基因面对的候选 TF 集合变了，共有 TF 的推断权重也可能变化。这不是“相同分析每次随机得到不同结果”。选定路线后，应固定 loom、TF 名单、软件版本、参数和随机种子，并分别保存不同路线的结果；不要混用两次的邻接表与 `ctx` 结果。

## 当前文件的位置和解读

- `scenic/input_metacells/00-2.mc_mat_for_step1.loom`：metacell 表达输入，基因 × metacell。
- `scenic/reference/Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather`：269 个 motif 对参考基因的序列匹配排名；不是表达矩阵。
- `scenic/reference/rice_plantTFDB_motif.tbl`：motif 与 TF 的对应关系。
- `scenic/results_metacells/01-step1_adj.tsv`：`grn` 的候选 TF–基因关联。
- `scenic/results_metacells/01-step2_reg.tsv` 和 `.gmt`：`ctx` 后的 motif 支持结果及其基因集格式。最终 regulon 数不保证等于 269。
- AUCell 输出：当前脚本尚未生成；未来若使用同一个 metacell loom，活动分数对应 metacell。

参考：[SCENIC 原始论文](https://www.nature.com/articles/nmeth.4463)、[pySCENIC 0.12.1 命令说明](https://github.com/aertslab/pySCENIC/blob/0.12.1/docs/installation.rst)、[Arboreto 的 GRNBoost2 说明](https://github.com/aertslab/arboreto)。
