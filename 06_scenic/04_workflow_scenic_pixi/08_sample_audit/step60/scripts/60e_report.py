"""60E  只汇编已完成的图件。参数为图表运行名、报告运行名。查看 report/报告运行名。"""
from html import escape
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
import subprocess
import sys
import pandas as pd
from panel import Page, ROOT, table, output, INK, MUTED, TEAL, BLUE, RED, PALE, GRAY

out = output("report", names=2)
run = sys.argv[1]
figures = [("sources","A_samples"),("sources","B_libraries"),
           ("replicates","C_pairs"),("replicates","D_variance"),
           ("robustness","E_composition"),("robustness","F_settings"),
           ("robustness","G_ranks"),("cross","H_regulons")]
paths = [ROOT / folder / run / name for folder,name in figures]
for stem in paths:
    for ext in [".pdf",".svg",".png"]:
        if not stem.with_suffix(ext).is_file():
            sys.exit(f"缺少图件 {stem}{ext}。请先核对对应作业。")

# 这份中文解读仅针对本次在第 57 至 59 步验收的 rice 数据。
flow = table("coverage/rice/flow.tsv")
v = table("step58/review/rice/variance.tsv")
z = pd.read_table(ROOT / "cross" / run / "regulons.tsv")
groups = table("step59/review/rice/by_group.tsv")
assert len(flow)==16 and flow.organ.nunique()==8 and flow.step26.sum()==115395
assert flow.metacells.sum()==3522 and flow.paper_minus_author.sum()==1169
assert z.regulon.nunique()==len(z)==140 and (z.n_retained>0).sum()==105
assert z.n_evaluable.sum()==groups.evaluable10.sum()==360
assert z.n_retained.sum()==groups.kept10.sum()==277 and groups.both10.sum()==337
assert v.status.value_counts().to_dict()=={"REGULAR":68,"BOUNDARY":71,"CONSTANT":1}
assert z.set_index("regulon").status.sort_index().equals(v.set_index("regulon").status.sort_index())

cover = Page(1, "综合核查报告     /     第 57–59 步", "日本晴水稻单细胞样本核查",
             "八个器官各有两份样本。核查从论文和作者对象追踪到实际入组细胞，再比较调控子活性、模型状态与排名。")
cover.box(62,228,1316,176,INK)
for j,(n,label) in enumerate([("115,395","实际纳入的细胞"),("3,522","聚合后的 metacell"),("16","主图谱样本"),("56","器官与细胞类型配对")]):
    x = 97+j*327
    if j:
        cover.line(x-30,263,x-30,367,"#497079",2)
    cover.text(x,316,n,57,"#ffffff",True,key=f"metric-{j}",latin=True)
    cover.text(x,367,label,20,"#d3e9e4")
cover.text(62,474,"哪些结论可以保留",27,INK,True)
cover.text(1378,471,"GSE232863     /     Nipponbare",20,MUTED,True,"end",latin=True)
rows = [("02–03", "样本来源", "旗叶差额为 1,169 个细胞，作者对象到本地分析之间未发现额外丢失。"),
        ("04–05", "重复设计", "采用 16 个样本 ID 的主模型。68 个常规拟合和 71 个边界拟合分别报告。"),
        ("06–08", "组成与排名", "原前 10 的 390 个条目中，277 个始终入榜，83 个曾跌出，30 个无法比较。"),
        ("09–10", "候选解读", "共 105 个 Regulon 至少在一组始终入榜。应连同分组、名次和模型状态一起解读。")]
for j,(pages,title,answer) in enumerate(rows):
    y = 551+73*j
    cover.line(62,y-45,1378,y-45)
    cover.text(62,y,pages,21,TEAL,True,latin=True)
    cover.text(209,y,title,23,INK,True)
    cover.text(411,y,answer,21,INK)
cover.note("保留现有分析结果。引用时列出实际细胞数、样本单位和可比分母，对冠根组成差异及边界拟合单独说明。",
           "本次汇总使用既有数据和模型。每个器官只有两份样本，不能把细胞、metacell 或 56 个配对作为独立生物学重复。")

back = Page(10, "方法与来源     /     阅读说明", "怎样复核这些结论",
            "本报告只汇总已完成的分析。所有路径均相对 08_sample_audit，表内的 rice 表示正式数据批次。")
topics = [
    ("01", "核对样本 ID，保留原始分母",
     "按样本匹配 RNA 和 ATAC 文库。每种器官仅有一个日龄，二者的效应无法分开估计，现有记录也无法确认跨器官的植株配对。",
     "coverage/rice/flow.tsv     ·     flag_leaf/rice/trace.tsv     ·     step59/origins/rice/cross.tsv"),
    ("02", "把重复相关与方差模型分开解释",
     "主模型以器官、合并未知标签后的细胞类型和样本为随机截距。样本项方差与残差方差之比小于 10⁻⁸ 时记为边界。",
     "step58/pairs/rice/pairs.tsv     ·     step58/review/rice/variance.tsv     ·     step58/review/rice/sensitivity.tsv"),
    ("03", "先查可比性，再查原始名次",
     "沿用第 39 步的 RSS = 1 − JSD，以 2 为对数底。8 个器官与 31 类细胞分别排名。八项都有名次才判断是否始终入榜。",
     "step59/activity/rice/by_organ.tsv     ·     step59/review/rice/summary.tsv     ·     step59/review/rice/top10.tsv"),
    ("04", "按 Regulon 编号回查组别",
     "先查交叉表，再用编号回到原前 10 表，查看各分组的具体名次。保留边界与不可比记录，未对调控关系重新定级。",
     f"step60/cross/{run}/regulons.tsv     ·     step59/review/rice/top10.tsv     ·     step58/review/rice/variance.tsv")]
for i,(num,label,line,source) in enumerate(topics):
    y = 249+i*150
    back.text(62,y,num,25,TEAL,True,latin=True)
    back.text(143,y,label,25,INK,True)
    back.text(143,y+43,line,20,INK)
    back.text(143,y+82,source,19,MUTED,latin=True)
    if i<3:
        back.line(143,y+109,1378,y+109)
back.note("资料来源    Wang 等，Nature（2025）图 1b、补充表 1    /    DOI 10.1038/s41586-025-09251-0",
          "项目记录    GEO GSE232863、PRJNA974167 及第 57–59 步复检结果。未重跑网络推断、AUCell、模型拟合或外部验证。")

# 网页内嵌矢量图。页面间给图形 ID 加前缀，可脱机打开和打印。
style = """
*{box-sizing:border-box}html{background:#e8eeec;color:#13323c;scroll-padding-top:66px}
body{margin:0;font-family:'Noto Sans CJK SC','PingFang SC','Microsoft YaHei',sans-serif}
nav{position:sticky;top:0;display:flex;gap:1.5em;align-items:center;background:#13323c;
    color:white;padding:15px max(16px,(100vw - 1320px)/2);overflow:auto;white-space:nowrap;z-index:2}
a{color:#e4f5f1;text-decoration:none;font-size:15px}a:hover,a:focus{text-decoration:underline}
section{max-width:1320px;margin:24px auto;background:white;box-shadow:0 4px 18px #17393112}
svg{display:block;width:100%;height:auto}.mobile{display:none}
@media screen and (max-width:900px){
  section{margin:16px auto}.mobile{display:block;padding:14px 20px 0;line-height:1.65}
  .mobile h2{font-size:21px}.mobile p{font-size:16px}.graphic{overflow-x:auto}svg{min-width:1150px}}
@page{size:A4 landscape;margin:0}
@media print{
  html,body{background:white}nav,.mobile{display:none}
  section{margin:0;box-shadow:none;break-after:page;break-inside:avoid}
  section:last-child{break-after:auto}svg{height:209.7mm;width:296.8mm}}
"""
labels = ["概览","样本","文库","相关","模型","组成","权重","排名","交叉核对","方法"]
def html_page(path, index):
    svg = path.read_text(encoding="utf-8")
    root = ET.fromstring(svg)
    text = {el.get("id"): el.text for el in root if el.get("id")}
    assert text["page"].split()[0]==f"{index:02d}"
    svg = svg.replace(' id="', f' id="s{index}-')
    intro = "".join("<p>"+escape(text[k])+"</p>" for k in ["subtitle","finding","limit"])
    return (f'<section id="p{index}" aria-label="{labels[index-1]}">'
            f'<div class="mobile"><h2>{escape(text["headline"])}</h2>{intro}<small>图表可向左滑动查看</small></div>'
            f'<div class="graphic" tabindex="0">{svg}</div></section>')

out.mkdir(parents=True)
with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    cover.save(folder,"cover",png=False)
    back.save(folder,"methods",png=False)
    pages = [folder/"cover",*paths,folder/"methods"]
    subprocess.run(["/usr/bin/pdfunite",*[p.with_suffix(".pdf") for p in pages],
                    out/"sample_audit.pdf"],check=True)
    links = "".join(f'<a href="#p{i}">{i:02d} {txt}</a>' for i,txt in enumerate(labels,1))
    body = "".join(html_page(p.with_suffix(".svg"),i) for i,p in enumerate(pages,1))
    html = ('<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            '<title>日本晴水稻单细胞样本核查</title><style>'+style+'</style></head>'
            '<body><nav aria-label="目录">'+links+'</nav><main>'+body+'</main></body></html>')
    with (out/"sample_audit.html").open("x",encoding="utf-8") as f:
        f.write(html)
print("PASS 60E",out,"10 pages, HTML and PDF. 请单独执行报告复检。")
