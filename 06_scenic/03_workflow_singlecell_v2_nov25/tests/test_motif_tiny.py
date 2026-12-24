# 廉价合成/合同测试：不以小数据通过替代真实流程验收。

"""Synthetic source-contract + exact/RC merge + ambiguous exclusion integration, no real inputs."""

from pathlib import Path
import tempfile, csv, sys, os, subprocess, yaml, json

ROOT = Path(__file__).resolve().parents[1]
(ROOT / '_scratch/tests').mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=ROOT / '_scratch/tests') as td:
    d = Path(td)
    c = yaml.safe_load((ROOT / 'config.yaml').read_text())
    c['project_root'] = str(ROOT)
    c['_runtime_transaction'] = True
    c['_runtime_outputs'] = {k: str(d / k) for k in c['outputs']}
    fasta = d / 'tiny.fa'
    fasta.write_text('>LOC-Os01g00010\nACGTACGT\n>LOC-Os01g00020\nACGTACGT\n')
    c['reuse_inputs'] = {'tss_fasta': str(fasta)}
    fields = [
        '#motif_id',
        'motif_name',
        'motif_description',
        'source_name',
        'source_version',
        'gene_name',
        'motif_similarity_qvalue',
        'similar_motif_id',
        'similar_motif_description',
        'orthologous_identity',
        'orthologous_gene_name',
        'orthologous_species',
        'description',
    ]
    for key, mid, gene, desc in [
        (
            'cisbp_final',
            'CISBP_test',
            'LOC-Os01g00010',
            'evidence_level=D; candidate_assignment=unique_mapping',
        ),
        (
            'plant_final',
            'PlantTFDB_test',
            'LOC-Os01g00020',
            'all_ambiguous_candidates; inferred',
        ),
    ]:
        p = d / key
        (p / 'motifs_cb_format').mkdir(parents=True)
        (p / 'motifs_cb_format' / f'{mid}.cb').write_text(
            '>' + mid + '\n900\t50\t25\t25\n25\t25\t50\t900\n'
        )
        (p / 'motifs_list.txt').write_text(mid + '\n')
        (p / 'motif_supported_TF_list.txt').write_text(gene + '\n')
        (p / 'all_TF_catalog_MSU7.txt').write_text(gene + '\n')
        (p / 'motif_TF_relationships.tsv').write_text(
            'motif_id\tgene\n' + mid + '\t' + gene + '\n'
        )
        (p / 'motif_source_manifest.tsv').write_text('motif_id\n' + mid + '\n')
        row = {f: 'None' for f in fields}
        row.update(
            {
                '#motif_id': mid,
                'motif_name': mid,
                'gene_name': gene,
                'source_name': key,
                'source_version': 'test',
                'motif_similarity_qvalue': '0',
                'orthologous_identity': '1',
                'description': desc,
            }
        )
        with (p / 'motif_annotations.tbl').open('w') as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
            w.writeheader()
            w.writerow(row)
    config = d / 'tiny.yaml'
    config.write_text(yaml.safe_dump(c))
    env = os.environ.copy()
    env.update(
        SCENIC_STAGE='1', SCENIC_PROJECT_ROOT=str(ROOT), PYTHONDONTWRITEBYTECODE='1'
    )
    scripts = [
        '01_check_CISBP_PlantTFDB_finals.py',
        '02_compare_CISBP_PlantTFDB_motifs.py',
        '03_build_CISBP_PlantTFDB_combined_reference.py',
        '04_validate_CISBP_PlantTFDB_combined_reference.py',
    ]
    for script in scripts:
        subprocess.run(
            [
                sys.executable,
                str(ROOT / 'modules/04_combined' / script),
                '--config',
                str(config),
            ],
            cwd=d,
            env=env,
            check=True,
        )
    p = d / 'combined_final'
    rows = list(csv.DictReader((p / 'motif_annotations.tbl').open(), delimiter='\t'))
    exc = list(
        csv.DictReader(
            (p / 'excluded_ambiguous_relationships.tsv').open(), delimiter='\t'
        )
    )
    assert len(rows) == 1 and rows[0]['gene_name'] == 'LOC-Os01g00010'
    assert len(exc) == 1
    assert rows[0]['orthologous_identity'] == '1'
    assert len(list((p / 'motifs_cb_format').glob('*.cb'))) == 1
    print(
        'PASS: generic first-flow source contracts + exact/RC equality + neutral encoding + ambiguous primary exclusion + full source retention'
    )
