# 汇总完整 regulon 成员：分别记录成员数、非自身靶数和是否包含 TF。
# 此处只整理输出，不为命名方便删除任何成员。

from pathlib import Path
import sys, csv

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir
from regulon_contract import summarize
from pyscenic.cli.utils import load_signatures

c = load_config()
out = new_output_dir(c['outputs']['summary'])
regs = load_signatures(c['inputs']['ctx_regulons'])
if not regs or len({r.name for r in regs}) != len(regs):
    raise ValueError('No/duplicate regulon IDs')
with (
    (out / '04_regulon_summary.tsv').open('w') as f,
    (out / '04_regulon_TF_target_pairs.tsv').open('w') as g,
):
    w = csv.DictWriter(
        f,
        fieldnames=[
            'regulon',
            'TF',
            'n_members',
            'n_nonself_targets',
            'contains_TF',
            'target_genes',
        ],
        delimiter='\t',
    )
    w.writeheader()
    p = csv.writer(g, delimiter='\t')
    p.writerow(['regulon', 'TF', 'target_gene', 'is_self'])
    for r in regs:
        w.writerow(summarize(r.name, r.transcription_factor, r.genes))
        for gene in sorted(r.genes):
            p.writerow(
                [r.name, r.transcription_factor, gene, gene == r.transcription_factor]
            )
