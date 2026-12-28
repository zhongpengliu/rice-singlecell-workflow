"""51B 读取已复检的八张绘图表、SVG 和图册，生成可离线阅读的中文报告。
用法  51_validation_report.py 07_validation/report/rice 07_validation/report/rice/report.html [--demo]
完成后用浏览器打开报告，核对摘要、图注和稳健关系表，再运行完整复检。
"""
import base64
import csv
from collections import Counter
from html import escape
from pathlib import Path
from sys import argv, exit

names = "A_selection B_coverage C_grades D_enrichment E_distance F_sensitivity G_exclusion H_network".split()
fields = "TF target motif_id chrom site_start0 site_end0 max_bp tf_pos_p1_pass".split()
status = {"1": "q ≤ 0.05", "0": "q > 0.05", "NA": "未检验"}


def read(folder, name):
    with (folder / "data" / (name + ".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def embed(file):
    return base64.b64encode(file.read_bytes()).decode("ascii")


def number(key, value):
    label = f"{int(value):,}" if str(value).isdigit() else str(value)
    return f'<b data-key="{key}">{escape(label)}</b>'


def fold(value):
    return "NA" if value == "NA" else f"{float(value):.2f} 倍"


# 每行保留图 H 中的一条关系。坐标直接来自第 50 步，不在报告中换算。
def details(rows, demo=False):
    assembly = "模拟参考" if demo else "MSU7"
    lines = []
    for row in rows:
        values = [row[key] for key in fields[:-1]] + [status[row["tf_pos_p1_pass"]]]
        cells = "".join(f"<td>{escape(v)}</td>" for v in values)
        lines.append(f"<tr data-edge>{cells}</tr>")
    return f"""
<section id="lookup"><small>H　/　稳健关系明细</small><h2>按基因查找代表位点</h2>
<p>{assembly} 正向坐标从 0 开始，包含起点，不含终点。距离为同一位点中心到两峰顶的较大值。最后一列是 TF 层面的 P1 位置检验。</p>
<label>搜索 TF、靶基因或 motif　<input id="query" type="search" placeholder="输入编号或其中一段"></label>
<output id="shown" aria-live="polite">共 {len(rows)} 条</output>
<div class="scroll"><table><thead><tr><th>TF</th><th>靶基因</th><th>motif</th><th>序列</th>
<th>起点</th><th>终点</th><th>距离 (bp)</th><th>TF 位置检验</th></tr></thead>
<tbody>{"".join(lines)}</tbody></table></div></section>
<script>
const field = document.querySelector('#query'), rows = document.querySelectorAll('[data-edge]');
field.addEventListener('input', () => {{
  const q = field.value.trim().toLowerCase();
  let n = 0;
  for (const row of rows) {{
    row.hidden = ![0,1,2].some(i => row.cells[i].textContent.toLowerCase().includes(q));
    if (!row.hidden) n++;
  }}
  document.querySelector('#shown').textContent = n + ' / ' + rows.length + ' 条';
}});
</script>"""


style = """
:root{--ink:#132f40;--green:#006f60;--faint:#f2f6f3;--line:#cbd8d5;--grey:#4a626e}
*{box-sizing:border-box}
body{margin:0;color:var(--ink);font:16px/1.8 system-ui,"PingFang SC","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main,header,.inside{width:min(1190px,91%);margin:auto}
header,footer,nav,.hero{display:flex;justify-content:space-between;align-items:center;gap:14px;flex-wrap:wrap}
header{padding:20px 0;font-size:14px}
a,small,b{color:var(--green)}
a{text-decoration-thickness:1px;text-underline-offset:5px}
a:hover{color:#a74019}
small{font:bold 13px/1.6 system-ui,sans-serif;letter-spacing:1.4px}
h1,h2,p{margin:0}h1,h2{text-wrap:balance}
h1{font-size:clamp(30px,3.4vw,49px);line-height:1.4;letter-spacing:-.03em}
h2{font-size:clamp(23px,2vw,30px);line-height:1.45;margin:10px 0 18px}
.lead{background:var(--faint);padding:50px 0 34px}
.hero{margin:36px 0 24px;gap:28px}
.score{font-weight:600;font-size:30px;line-height:1.25;color:var(--grey)}
.score b:first-child{font-size:clamp(68px,7vw,99px);line-height:1}
.score b:last-child{color:var(--grey)}
.hero p{flex:1 1 480px;max-width:820px;font-size:18px}
.note{color:var(--grey);border-top:1px solid var(--line);padding-top:20px}
nav{justify-content:flex-start;gap:8px 26px;padding:16px 0;font-size:15px}
section,footer{border-top:1px solid var(--line);padding:44px 0}
.panel{display:grid;grid-template-columns: minmax(240px,1fr) 2.85fr;gap:4%;align-items:start}
.panel p:nth-of-type(2){margin-top:17px;color:var(--grey);font-size:15px}
.panel a{display:inline-block;margin-top:18px;font-size:14px}
figure{margin:0;overflow:auto;min-width:0;background:white}
figure img{width:100%;display:block}
.z{display:none}
footer{color:var(--grey);font-size:14px}
label,output{display:inline-block;margin:20px 0}
input,button{color:var(--ink);background:white;border:1px solid #849a9e;padding:9px 12px;border-radius:5px;font:inherit;line-height:1.5}
output{padding-left:12px;color:var(--green)}
.scroll{overflow:auto;max-height:66vh}
table{font-size:14px;border-collapse:collapse;white-space:nowrap;width:100%;text-align:left}
td,th{border-bottom:1px solid var(--line);padding:9px}
th{background:var(--faint);position:sticky;top:0}
tbody tr:hover{background:#ecf8f6}
@media(max-width:990px){
 .panel{display:block}figure{margin-top:12px}.lead{padding-top:32px}.hero{margin-top:23px;gap:14px}
 .hero p{font-size:16px}section{padding:30px 0}.panel p:nth-of-type(2){margin-top:8px}
}
@media(max-width:760px){
 .z{display:block;margin-top:16px;cursor:pointer}figure.large img{width:900px;max-width:none}
 input{display:block;margin-top:5px;max-width:74vw}nav{gap:9px 17px}label{margin-bottom:5px}
}
@page{size:A4 portrait;margin:16mm;@bottom-right{content:counter(page)" / "counter(pages);font:10pt sans-serif;color:#4a626e}}
@media print{
 body{font-size:12pt}main,header,.inside{width:100%}.hero p{font-size:14pt}
 header a,.panel a,footer a,.z,label,output{display:none}
 .lead{padding:32px 24px}.hero{margin:18px 0;gap:12px}
 nav{display:grid;grid-template-columns:1fr 1fr;gap:12px 20px;margin-top:12px}
 nav a{border-top:1px solid var(--line);text-decoration:none;font-weight:bold;padding-top:6px}
 nav a:after{display:block;content:attr(data-title);color:var(--ink);font-weight:400}
 .panel{display:block}.panel p:nth-of-type(2){font-size:12pt}
 section{break-before:page;padding-top:22px}figure{margin:20px 0;overflow:visible}
 figure.large img{width:100%}.scroll{max-height:none;overflow:visible}table{font-size:8pt}
 td,th{padding:3px;position:static}tr{break-inside:avoid}tr[hidden]{display:table-row}
}
"""


def report(folder, tf_counts, appendix, demo=False):
    # 所有数字来自同一批次的图表。两个富集倍数的分母不同，不能相乘。
    a, b, c, d, e, f, g = [read(folder, name) for name in names[:7]]
    n = {r["set"]: int(r["edges"]) for r in a+b}
    stable = next(r for r in a if r["set"] == "robust")
    if sum(tf_counts.values()) != n["robust"] or sum(int(r["edges"]) for r in c) != n["supported"]:
        exit("A、C、H 的关系数不一致，请核对 51A。")
    share = f'{n["robust"]/n["motif_supported"]:.1%}' if n["motif_supported"] else "NA"
    leaders = ""
    if len(tf_counts) >= 2:
        combined = sum(sorted(tf_counts.values(), reverse=True)[:2])
        leaders = f'稳健关系最多的两个 TF 合计有 {number("top", combined)} 条。'
    by_flag = Counter()
    for (tf, flag), size in tf_counts.items():
        by_flag[flag] += size
    tested = [r for r in d if r["q_BH"] != "NA"]
    passed = sum(float(r["q_BH"]) < .05 and int(r["observed"]) > float(r["background_expected"]) for r in tested)
    all_dist = next(r for r in e if r["grade"] == "ALL")
    near = sum(int(all_dist[k]) for k in ("le10", "bp10_25", "bp25_50"))
    grid = {(r["pair_mode"], r["p_limit"]): r for r in f
            if r["rule"] == "max" and r["scope"] == "all" and r["radius_bp"] == "50"}
    loose, main, strict = [grid["any", p] for p in ("1e-3", "1e-4", "1e-5")]
    full = next(r for r in g if r["scenario"] == "full")
    top = next((r for r in g if r["scenario"] == "leave_top2"), None)
    omitted = "本批没有同时排除两个 TF 的结果。"
    if top:
        omitted = (f'去掉近峰顶 P1 关系最多的两个 TF 后，两项分别为 {number("drop_bg", fold(top["background_fold"]))}'
                   f'和 {number("drop_pos", fold(top["position_fold"]))}。')
    outside = f'{n["out_of_scope"]} 条超出实验范围。' if demo and n["out_of_scope"] else ""
    # 每图一段结果、一段读图提示，逐项对应 A–H。
    captions = [
        ("候选筛选", "哪些关系经得起参数变化？",
         f'从 {number("all", n["all"])} 条非自身候选中得到 {number("primary", n["motif_supported"])} 条近峰顶 P1 关系。'
         f'除稳健集外，另有 {number("limited", n["limited"])} 条只能评估 64 种设置，全部命中，单独列出。',
         "每行条长表示相对上一层的保留率。各层相互包含，不能相加。"),
        ("实验覆盖", "哪些候选有可比实验？",
         f'{number("assayed", n["assayed"])} 条有可比实验，其中 {number("miss", n["no_overlap"])} 条未见峰区间重叠。'
         f'另有 {number("absent", n["no_assay"])} 条缺少对应 TF 的实验，结合情况未知。{outside}',
         "下方五类以有可比实验的关系为分母。冷响应数据只比较区间，单独列出。"),
        ("证据等级", "同板对照如何改变优先级？",
         f'{number("graded", n["supported"])} 条关系在至少两个样本中兼有启动子内峰顶和高于同板中位数的信号。'
         f'其中 {number("p1", n["priority"])} 条为 P1，跨板峰顶互相支持且唯一归属，信号都超过各自本板最高对照。',
         "P1–P4 是互斥的 DAP-seq 等级。峰与信号来自同批测序。分级不改变 TF–motif 证据等级。"),
        ("背景富集", "相近的背景中也常见 P1 吗？",
         f'匹配成功的 {number("matched", sum(int(r["matched"]) for r in d))} 条中有 '
         f'{number("observed", sum(int(r["observed"]) for r in d))} 条 P1。'
         f'{number("passed", passed)} / {number("tested", len(tested))} 个可检验 TF 的观察值高于背景期望且 BH q < 0.05。',
         "横线是组内置换比例的中央 95% 范围。倍数以背景组的期望数为分母，期望为零时记 NA。q 经四项指标共同校正。"),
        ("位点距离", "同一位点靠近两个峰顶吗？",
         f'四个等级中有 {number("near", near)} 条满足两段距离都 ≤ 50 bp。'
         f'{number("missing", int(all_dist["no_shared"]))} 条缺少共同位点，保留在分母中。'
         f'只看 P1，事先固定峰对时有 {number("fixed", grid["fixed","1e-4"]["hits"])} 条命中。',
         "距离分组使用两段距离的较大值。主名单允许任一合格峰对，要求同一完整 motif 位点，单窗口、单方向名义 P ≤ 1e−4。"),
        ("参数敏感性", "收紧位点阈值后还剩多少？",
         f'按本板最大对照、任一合格峰对、全部参考序列和 50 bp 比较。将 P 阈值从 1e−3 经 1e−4 收紧到 1e−5，'
         f'命中数依次为 {number("loose", loose["hits"])}、{number("main", main["hits"])}、{number("strict", strict["hits"])}。',
         f'最严一档能评估 {number("scan", strict["evaluable"])} / {number("eligible", strict["eligible"])} 条。色深表示命中数除以纳入数。96 种设置复用同批数据。'),
        ("排除检验", "富集是否依赖少数 TF？",
         f'P1 数为匹配背景期望的 {number("bg", fold(full["background_fold"]))}。固定峰对后，'
         f'50 bp 命中数为峰内位置期望的 {number("pos", fold(full["position_fold"]))}。{omitted}',
         "两列的参照模型和横轴范围不同。逐行排除 TF 时沿用原匹配组和阈值。"),
        ("稳健网络", "稳健候选分别来自哪些 TF？",
         f'{leaders}按 TF 的 P1 位置检验分组，{number("yes", by_flag["1"])} 条来自 q ≤ 0.05 的 TF，'
         f'{number("no", by_flag["0"])} 条来自 q > 0.05 的 TF，{number("na", by_flag["NA"])} 条无法检验。',
         "中心数字为该 TF 的靶基因数。每条辐线连一个靶基因。q 属于整个 TF，不能作为单条关系的显著性。")
    ]
    nav, figures = [], []
    for name, (short, title, result, note) in zip(names, captions):
        letter = name[0]
        nav.append(f'<a href="#{letter}" data-title="{title}">{letter}　{short}</a>')
        image = embed(folder / "figures" / (name + ".svg"))
        figures.append(f"""
<section class="panel" id="{letter}"><div><small>图 {letter}　/　{short}</small><h2>{title}</h2>
<p>{result}</p><p>{note}</p><a href="#top">返回目录 ↑</a></div>
<div style="min-width:0"><button class="z" type="button" aria-pressed="false">放大图表</button>
<figure><img data-panel="{letter}" alt="{title}" src="data:image/svg+xml;base64,{image}"></figure></div></section>""")
    pdf = embed(folder / "validation.pdf")
    title = "日本晴候选调控关系的结合证据"
    label = "日本晴 MSU7"
    note = "DAP-seq 提供体外结合证据，可用于排列候选优先级。体内调控、激活或抑制方向及细胞类型特异性仍需其他证据。"
    if demo:
        title = "模拟数据练习 · 从候选关系到稳健名单"
        label = "第 52 步　/　仅供教学"
        note = "全部序列、信号、表达量和网络均为人工构造。研究编号只标识文件格式，图表和检验结果没有生物学含义。"
    return f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} · Rice SCENIC</title><style>{style}</style></head>
<body id="top"><header><small>RICE SCENIC　 /　 {label}</small>
<a download="validation.pdf" href="data:application/pdf;base64,{pdf}">下载九页图册 ↓</a></header>
<div class="lead"><div class="inside"><h1>{title}</h1>
<div class="hero"><div class="score">{number("stable", n["robust"])} / {number("total", n["motif_supported"])}</div>
<p>在同一 motif 位点距两个峰顶都不超过 50 bp 的 P1 候选中，{number("share", share)} 在全部 96 种参数设置下都命中。
稳健关系涉及 {number("tfs", int(stable["TFs"]))} 个转录因子和 {number("targets", int(stable["targets"]))} 个不同靶基因。</p></div>
<p class="note">{note}</p>
</div></div>
<main><nav aria-label="报告目录">{"".join(nav)}<a href="#lookup">查看名单 ↓</a></nav>
{"".join(figures)}
{appendix}
<footer>Rice SCENIC　/　07_validation　/　第 45–51 步<a href="#top">返回目录 ↑</a></footer></main>
<script>
for (const button of document.querySelectorAll('.z')) {{
  button.addEventListener('click', () => {{
    const big = button.nextElementSibling.classList.toggle('large');
    button.setAttribute('aria-pressed', String(big));
    button.textContent = big ? '还原图表' : '放大图表';
  }});
}}
</script></body></html>"""


if __name__ == "__main__":
    demo = argv[3:] == ["--demo"]
    if len(argv) != 3 and not demo:
        exit(__doc__)
    folder, out = map(Path, argv[1:3])
    if folder.name == "demo52" and not demo:
        exit("教学目录请在命令末尾加 --demo。")
    if out.exists() or out.is_symlink():
        exit(f"{out} 已存在，请直接复检或换用新文件。")
    rows = read(folder, names[7])
    counts = Counter((r["TF"], r["tf_pos_p1_pass"]) for r in rows)
    html = report(folder, counts, details(rows, demo), demo)
    with out.open("x", encoding="utf-8") as f:
        f.write(html)
    print("DONE  51B  panels 8 edges", len(rows), out)
