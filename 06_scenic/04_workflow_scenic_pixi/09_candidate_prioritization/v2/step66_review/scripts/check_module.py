"""第 66 步模块验收。运行 check_module.py rice，检查一份 V2 的完整性与跨步骤关系。
仅依赖 Python 标准库、同目录的输出清单和项目内数据。只读，不调用处理脚本。
"""
import csv
from collections import Counter
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from layout66 import directory, expected, valid

if len(sys.argv)!=2:
    sys.exit("用法  check_module.py rice")
run = valid(sys.argv[1])


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


def table(step, area, name):
    return directory(Path.cwd(), step, area, run)/name


def records(file):
    with file.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def key(row):
    return row["TF"], row["target"]


def unique(file):
    data = records(file)
    index = {key(x):x for x in data}
    require(len(index)==len(data) and all(a and b and a!=b for a,b in index), str(file)+" 联合主键")
    return index


paths = [table(*item) for item in expected()]
require(len(set(paths))==69, "文件清单")
for p in paths:
    require(p.is_file() and p.stat().st_size>0 and p.resolve()==p, str(p)+" 缺失、为空或指向链接")

# 不借用旧 09 结果，直接由第 50 步重建全集与 96/96 重点名单。
original = unique(Path("07_validation/integration/rice/all_edges.tsv"))
focus = {k for k,row in original.items() if row["grade"]=="P1" and row["near50"]=="1"
         and row["included"]==row["evaluable"]==row["hits"]=="96"}
rank = unique(table(61,"ranking","ranked_edges.tsv"))
require(len(rank)==19424 and set(rank)==set(original) and len(focus)==187,"第 50、61 步候选范围")
require([int(v["review_order"]) for v in rank.values()]==list(range(1,19425)),"第 61 步行序")
require({k for k,x in rank.items() if x["binding"]=="P1_ALL_96"}==focus,"结合证据")
order = [(k,v["review_order"],v["priority"]) for k,v in rank.items()]
subset = [x for x in order if x[0] in focus]
for step,area,name in [(61,"ranking","robust.tsv"),(62,"review","robust_edges.tsv"),
                       (63,"sensitivity","robust.tsv"),(63,"comparison","robust.tsv"),
                       (64,"graded","robust.tsv")]:
    data = unique(table(step,area,name))
    require([(k,r["review_order"],r["priority"]) for k,r in data.items()]==subset, f"{step} {area} 重点名单")

def all_rows(step,area):
    data = unique(table(step,area,"all_edges.tsv"))
    ids = [(k,r["review_order"],r["priority"]) for k,r in data.items()]
    require(ids==order,f"{step} {area} 全集、顺序或原档位")
    return data


# 逐对核对组数、分母和档位；相同计数而成员错位也会失败。
x62 = all_rows(62,"review")
x63 = all_rows(63,"sensitivity")
evidence = all_rows(64,"evidence")
graded = all_rows(64,"graded")
for k,e in graded.items():
    x,y,z = x62[k],x63[k],evidence[k]
    require(e["binding"]==rank[k]["binding"]==z["binding"]==y["binding"]==x["binding"],"结合类别 "+str(k))
    for old,new in (("cell_type_comparable","eligible_10"),("cell_type_localized","base_groups"),
                    ("cell_type_sensitivity","strict_groups")):
        require(x[old]==y[new]==z[new]==e[new],"分组计数 "+str(k))
    for name in ("settings_tested","settings_hit","all_27","opposite_groups","strong_opposite_groups"):
        require(e[name]==z[name]==y[name],"敏感性 "+name+" "+str(k))
    if k in focus:
        code = ("GU" if y["eligible_10"]=="0" else "G1" if y["settings_tested"]==y["settings_hit"]=="27"
                else "G2" if int(y["strict_groups"]) else "G3" if int(y["base_groups"]) else "G4")
        require(e["final_grade"]==code,"重点档位 "+str(k))
    else:
        require(e["final_grade"].startswith("REF_"),"参考集合 "+str(k))
counts = Counter(graded[k]["final_grade"] for k in focus)
require(counts=={"G1":8,"G2":33,"G3":112,"G4":33,"GU":1},"187 条关系的分档")

# 交叉读取 62、63 两份组别表，独立恢复两条查阅路径和优先条件。
def contexts(step,area):
    data = [x for x in records(table(step,area,"robust_contexts.tsv")) if x["cell_type"]!="ALL"]
    items = {(key(x),x["organ"],x["cell_type"]):x for x in data}
    require(len(items)==len(data)==187*56 and {k[0] for k in items}==focus,f"{step} 分组主键")
    return items


old = contexts(62,"review")
sensitivity = contexts(63,"sensitivity")
report = contexts(64,"evidence")
require(old.keys()==sensitivity.keys()==report.keys(),"组别对应关系")
for k,r in report.items():
    require(r["strict"]==old[k]["sensitivity"]==sensitivity[k]["strict"]
            and r["settings_hit"]==sensitivity[k]["settings_hit"]
            and r["strong_opposite"]==sensitivity[k]["strong_opposite"]
            and r["rss_organ"]==old[k]["rss_organ"] and r["rss_type"]==old[k]["rss_type"],"组别证据 "+str(k))
stable = {k[0] for k,r in sensitivity.items() if r["settings_hit"]=="27"}
rss = {k[0] for k,r in old.items() if r["sensitivity"]=="1" and r["rss_organ"]==r["rss_type"]=="KEPT"}
strong = {k[0] for k,r in sensitivity.items() if r["strong_opposite"]=="1"}
both = stable | rss
comparison = unique(table(63,"comparison","robust.tsv"))
first = {k for k in both-strong if comparison[k]["match_status"]=="MATCHED"}
selection = unique(table(64,"graded","review.tsv"))
require((len(stable),len(rss),len(both),len(first))==(8,6,14,11),"两条路径或优先规模")
require(set(selection)==both and first=={k for k,r in selection.items() if r["first_review"]=="1"},
        "查阅名单不一致")
for k,r in selection.items():
    require(r["path"]==("PARAMETER" if k in stable else "RSS") and
            r["final_grade"]==graded[k]["final_grade"],"查阅路径 "+str(k))

# 单图和离线网页都必须包含同一批 TF、靶基因与优先标记。
html = table(65,"report","candidates.html").read_text(encoding="utf-8")
pages = re.findall(r"<svg .*?</svg>",html,re.S)
require(len(pages)==10,"第 65 步报告页数")
for number,name,keys in [(6,"E_review",both),(7,"F_first",first)]:
    text = table(65,"networks",name+".svg").read_text(encoding="utf-8")
    require(pages[number-1].replace(f' id="p{number}-',' id="')==text,name+" 网页内嵌图")
    groups = ET.fromstring(text).findall("{*}g")
    ids = [(node.get("data-tf"),node.get("data-target")) for node in groups]
    require(len(ids)==len(keys) and set(ids)==keys,name+" 网络主键")
    for pair,node in zip(ids,groups):
        require(node.get("data-first")==str(int(pair in first)) and
                pair[1] in {item.text for item in node.findall("{*}text")},name+" 优先标记或标签")
require(html.count("<td class=")==14*56,"补充矩阵")
print("PASS 66 module",run,"69 files, 19424 candidates, 187 focus, 14 review, 11 first, 784 cells")
