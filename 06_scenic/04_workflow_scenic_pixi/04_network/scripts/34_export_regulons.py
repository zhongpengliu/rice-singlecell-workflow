"""第 34 步。保留全部调控子及其成员。仅 GMT/TXT 导出应用 10 个成员的门槛。"""
import csv
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from read_regulons import parse_targets, read_regulons

if len(sys.argv) != 4:
    sys.exit("用法：34_export_regulons.py ctx_main.tsv auc.csv 04_network/regulons/rice")
ctx, auc, out = map(Path, sys.argv[1:])
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，请复检或换目录。")

regs = read_regulons(ctx)
with auc.open() as f:
    if next(csv.reader(f)) != ["Cell"] + [r.name for r in regs]:
        sys.exit("ctx 与 AUCell 的 regulon 名称或顺序不符。")
# 每个成员保留对应的 motif 及该 TF–motif 的等级，跨模块出现多次只记一次。
support = defaultdict(set)
csv.field_size_limit(16 * 1024 * 1024)
with ctx.open() as f:
    rows = csv.reader(f, delimiter="\t")
    for _ in range(3):
        next(rows)
    for row in rows:
        grade = row[6].split()[0].removeprefix("grade=")
        for gene, _ in parse_targets(row[8]):
            support[row[0], gene].add(row[1] + ":" + grade)

out.parent.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(dir=out.parent) as tmp:
    dest = Path(tmp) / "result"
    dest.mkdir()
    with (dest / "regulons.tsv").open("w") as summary, (dest / "members.tsv").open("w") as members, \
            (dest / "regulons.gmt").open("w") as gmt, (dest / "regulons.txt").open("w") as txt:
        summary.write("regulon\tTF\tn_members\tn_nonself\tin_gmt\tgenes\n")
        members.write("regulon\tTF\ttarget\tweight\tis_self\tmotif_grade\n")
        for r in regs:
            tf = r.transcription_factor
            genes = sorted(r.genes, key=lambda g: (-r[g], g))
            n = len(genes)
            summary.write(f"{r.name}\t{tf}\t{n}\t{n - int(tf in genes)}\t{int(n >= 10)}\t{','.join(genes)}\n")
            for gene in genes:
                motifs = ",".join(sorted(support[tf, gene]))
                members.write(f"{r.name}\t{tf}\t{gene}\t{r[gene]}\t{int(tf == gene)}\t{motifs}\n")
            if n >= 10:
                label = f"{tf}({n}g)\tSCENIC_activating\t"
                gmt.write(label + "\t".join(genes) + "\n")
                txt.write(label + ",".join(genes) + "\n")
    subprocess.run(["mv", "-nT", "--", dest, out], check=True)
    if dest.exists():
        sys.exit("同名结果已存在。")
print(f"完整集合 {len(regs)}，GMT/TXT {sum(len(r) >= 10 for r in regs)}。请复检 {out}。")
