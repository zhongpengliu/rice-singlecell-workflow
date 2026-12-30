"""复检 65C。以 187 条关系及严格达标的组别重建两张网络，不读 review.tsv。"""
import re
from collections import Counter, defaultdict
from verify65 import Figure, ROOT, R, args, rows

dest = ROOT/"networks"/args()
kept = defaultdict(set)
stable = defaultdict(set)
for r in rows(R/"strict_contexts.tsv"):
    pair = (r["TF"],r["target"])
    label = (r["organ"],r["cell_type"])
    if r["rss_both_kept"]=="1":
        kept[pair].add(label)
    if r["all_27_here"]=="1":
        stable[pair].add(label)
assert not kept.keys() & stable.keys()
pairs = dict(kept)
pairs.update(stable)
evidence = {(r["TF"],r["target"]):r for r in rows(R/"robust.tsv")}
first = {p for p in pairs if evidence[p]["expr_match_status"]=="MATCHED" and
         evidence[p]["strong_opposite_groups"]=="0"}
assert len(pairs)==14 and len(first)==11
zh = {"Root":"冠根","Culm":"茎秆","Vascular_cylinder":"维管柱","Exodermis":"外皮层",
      "Procambium":"原形成层","Root_cap":"根冠"}
for stem,page,keys in [("E_review",6,set(pairs)),("F_first",7,first)]:
    plot = Figure(dest,stem,page)
    layers = plot.root.findall("{*}g")
    ids = [(el.get("data-tf"),el.get("data-target")) for el in layers]
    assert len(ids)==len(keys) and set(ids)==keys
    plot.count("link-",len(keys))
    plot.count("arrow-",len(keys))
    tf_counts = Counter(tf for tf,g in keys)
    sources = {}
    for i in range(len(tf_counts)):
        t = plot.items[f"tf-{i}"]
        plot.text(f"tf-n-{i}",f"{tf_counts[t.text]} 条关系")
        sources[t.text] = float(t.get("y"))+3
    assert set(sources)==set(tf_counts)
    count = Counter()
    for i,p in enumerate(ids):
        tf,target = p
        direct = p in first
        assert int(layers[i].get("data-first"))==int(direct)
        plot.text(f"gene-{i}",target)
        color = "#b34421" if not direct else "#007567" if p in stable else "#3859a0"
        plot.attr(f"link-{i}","stroke",color)
        plot.attr(f"link-{i}","stroke-dasharray","none" if direct else "9 6")
        plot.attr(f"arrow-{i}","fill",color)
        coords = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?",plot.items[f"link-{i}"].get("d"))]
        end = float(plot.items[f"gene-{i}"].get("y"))-(8 if page==6 else 9)
        assert coords[0]==333 and abs(coords[1]-sources[tf])<=27 and coords[-1]==end
        assert plot.items[f"gene-{i}"] in list(layers[i]) and plot.items[f"link-{i}"] in list(layers[i])
        if page==6:
            plot.text(f"tag-{i}","先查" if direct else "待核")
            plot.text(f"path-{i}","参数稳定" if p in stable else "双榜保留")
            plot.text(f"refs-{i}",int(evidence[p]["expr_n_reference"]))
            cells = sorted(pairs[p])
            plot.text(f"where-{i}",zh[cells[0][0]]+" · "+"、".join(zh[x[1]] for x in cells))
        else:
            # 由连线的实际终点反查器官与类型节点，避免只核对边数。
            observed = set()
            for line in layers[i]:
                if not line.get("id","").startswith(f"where-{i}-"):
                    continue
                j = int(line.get("id").split("-")[-1])
                cell = plot.items[f"cell-{j}"]
                label = plot.items[f"raw-{j}"].text
                tissue = next(o for o in ("Root","Culm") if cell.text==zh[o]+" · "+zh[label])
                coords = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?",line.get("d"))]
                assert coords[:2]==[874,end] and coords[-2]==1150
                assert abs(coords[-1]-5-float(cell.get("y")))<=21
                observed.add((tissue,label))
                count[j] += 1
            assert observed==pairs[p]
    if page==7:
        plot.count("where-",12)
        assert len(count)==4
        for j,n in count.items():
            plot.text(f"cell-n-{j}",n)
print("PASS 65C 14 review, 11 priority, 12 target-to-context connections")
