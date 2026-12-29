"""57C 核对上游保留名单、第 25 步与第 26 步。只评估重复设计，不拟合新模型。"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

if len(sys.argv)!=3 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",sys.argv[2]):
    sys.exit("用法  57c_coverage.py 上游根目录 运行名")
atlas, run = Path(sys.argv[1]), sys.argv[2]
base = Path("08_sample_audit")
out = base / "coverage" / run
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，停止。")
up = atlas / "results/analysis_2026/step13_author_cells_arc_raw"
expr = Path("03_expression")
meta = expr / "metacells/rice"


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


def same(a, b, key, columns):
    # 先检查键唯一，再按键排序逐值比较。顺序变化不算丢细胞。
    x = a.set_index(key,verify_integrity=True)[columns].sort_index()
    y = b.set_index(key,verify_integrity=True)[columns].sort_index()
    pd.testing.assert_frame_equal(x,y,check_dtype=False,check_exact=True)


samples = read(base / "sources" / run / "samples.tsv")
author = read(base / "author" / run / "samples.tsv")
retained = pd.read_csv(up / "retained_cell_annotations.csv",keep_default_na=False).rename(
    columns={"tissue":"organ","nCount_RNA":"total_umi","nFeature_RNA":"n_genes"})
cells = read(expr / "single_cell/rice/cells.tsv")
links = read(meta / "cell_to_metacell.tsv")
mc = read(meta / "metacells.tsv")
group = ["organ","cell_type","sample","replicate"]
same(retained, cells, ["sample","author_cell_id"],
     ["cell_id","organ","cell_type","replicate","author_sample","barcode","total_umi","n_genes"])
same(cells, links, "cell_id", group)
if not (cells["sample"] == cells.organ+"_"+cells.replicate).all():
    sys.exit("样本与器官或重复标签不符")
if not (cells.cell_id == cells["sample"]+"_"+cells.barcode).all():
    sys.exit("细胞编号与样本或条形码不符")

# 每个细胞恰好归属一次，各 metacell 内不得跨器官、细胞类型或样本。
linked = links.merge(cells[["cell_id","total_umi"]],on="cell_id",validate="1:1")
counts = linked.groupby(["metacell_id"]+group,as_index=False).agg(
    n_cells=("cell_id","size"),total_umi=("total_umi","sum"))
same(counts,mc,"metacell_id",group+["n_cells","total_umi"])
groups = mc.groupby(group,as_index=False).agg(
    n_cells=("n_cells","sum"),n_metacells=("metacell_id","size"),total_umi=("total_umi","sum"))
same(groups,read(meta/"group_summary.tsv"),group,["n_cells","n_metacells","total_umi"])
summary = cells.groupby(["sample","organ","author_sample","replicate"],as_index=False).agg(
    step25=("cell_id","size"),arc_UMI=("total_umi","sum"))
stats = mc.groupby("sample",as_index=False).agg(
    step26=("n_cells","sum"),metacells=("metacell_id","size"),cell_types=("cell_type","nunique"))
same(summary.rename(columns={"step25":"n_cells","arc_UMI":"total_umi"}),
     read(expr/"single_cell/rice/sample_summary.tsv"),"sample",["organ","n_cells","total_umi"])
same(samples,summary,"sample",["organ","author_sample","replicate"])
same(summary.rename(columns={"step25":"step26"}),stats,"sample",["step26"])
same(summary.rename(columns={"step25":"retained"}),author,"sample",["retained"])
flow = samples.merge(author[["sample","retained"]],on="sample",validate="1:1")
flow = flow.merge(summary,on=["sample","organ","author_sample","replicate"],validate="1:1")
flow = flow.merge(stats,on="sample",validate="1:1")
flow["lost_after_author"] = flow.author_cells-flow.step26
if (flow.lost_after_author != 0).any():
    sys.exit("作者对象与第 26 步不符")

# 覆盖表保留原标签，Unknown 不并入已知类型。按器官内重复展示数量。
wide = groups.pivot(index=["organ","cell_type"],columns="replicate",values=["n_cells","n_metacells"])
wide.columns = ["_".join(pair) for pair in wide.columns]
wide = wide.fillna(0).astype(int).reset_index()
wide["samples_present"] = (wide[["n_cells_Rep1","n_cells_Rep2"]]>0).sum(axis=1)
flag = mc.groupby(["organ","cell_type"],as_index=False).is_unknown_cell_type.max()
wide = wide.merge(flag,on=["organ","cell_type"],validate="1:1")

# 同一个器官的日龄不变时，给器官设计矩阵加日龄列不会增加秩。
o = pd.get_dummies(flow.organ,dtype=float)
stage = pd.get_dummies(flow.stage,dtype=float)
variance = read("06_downstream/variance/rice/variance.tsv")
design = pd.DataFrame([dict(
    samples=len(flow),organs=flow.organ.nunique(),replicate_labels=flow.replicate.nunique(),
    stages=flow.stage.nunique(),organ_rank=np.linalg.matrix_rank(o),
    organ_stage_rank=np.linalg.matrix_rank(np.column_stack([o,stage])),
    groups=len(groups),organ_types=len(wide),paired=(wide.samples_present==2).sum(),
    unknown_metacells=mc.is_unknown_cell_type.sum(),below_min=mc.below_min.sum(),
    variance_models=(variance.status=="OK").sum(),singular=(variance.singular=="TRUE").sum(),
    nonconverged=(variance.converged=="FALSE").sum(),constant=(variance.status=="ZERO_VARIANCE").sum())])
out.mkdir(parents=True)
for name,df in [("flow",flow),("replicates",wide),("design",design)]:
    df.to_csv(out / (name+".tsv"),sep="\t",index=False,mode="x")
print(design.to_string(index=False))
print("PASS  57C  cells",len(cells),"metacells",len(mc),"ARC UMI",cells.total_umi.sum(),
      "  查看 flow.tsv 和 replicates.tsv。")
