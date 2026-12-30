#!/usr/bin/env bash
# 用法：bash 00_environment/07_new_version.sh workflow_scenic_v2
# --list 只列公开文件。给出新目录名时复制到同级目录，完成后单独复检。
set -euo pipefail
if (( $# != 1 )) || [[ $1 != --list && ! $1 =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]; then
    echo "用法  bash 00_environment/07_new_version.sh --list 或 新目录名" >&2
    exit 2
fi
cd -P "$(dirname "$0")/.."

# 只复制下列源码和模拟输入。以后扩充项目时，在这里补充需要带走的文件。
files=(
    .gitattributes .gitignore README.md pixi.toml pixi.lock
    QUICKSTART.md WORKFLOW.md RESOURCES.md CHANGELOG.md CITATION.cff LICENSE.md
    00_environment/{README.md,01_install_pixi.sh,02_init_pixi.md,02_init_pixi.sh}
    00_environment/03_{base.md,install_base.sh,test_base.sh}
    00_environment/04_{database.md,install_database.sh,install_database_tools.sh,test_database.sh}
    00_environment/05_{pyscenic.md,install_pyscenic.sh,test_pyscenic.sh}
    00_environment/06_{r.md,install_r.sh,install_scopeloomr.sh,test_r.sh}
    00_environment/07_{management.md,status.sh,check_updates.sh,new_version.sh,test.sh}
    01_reference/README.md
    01_reference/docs/{08_reference,08_rice_experiments,09_GSE299004,10_GSE299004_controls}.md
    01_reference/docs/{11_gene_protein_ids,12_GSE266156,13_GSE207402,14_rice_cold_regulome}.md
    01_reference/docs/15_msu7_models_repeats.md
    01_reference/scripts/{08,09,10,11,12,13,14,15}_download.py
    01_reference/scripts/check_{reference,dap,controls,ids,wrky11,gse207402,cold,msu7}.py
    01_reference/scripts/{reference_common,geo_download}.py
    01_reference/tables/{08_jaspar_core,08_rice_evidence,08_GSE299004_rice}.tsv
    01_reference/tables/{09_GSE299004_samples,10_GSE299004_controls,10_GSE299004_sample_controls}.tsv
    01_reference/tables/{11_jaspar_ids,12_GSE266156_samples,13_GSE207402_samples,14_rice_cold_regulome}.tsv
    02_database/README.md
    02_database/docs/{16_msu7_annotation,17_tf_ids,18_promoters,19_motifs,20_motif_selection,21_clusterbuster,22_motif_annotations,23_cistarget,24_database_validation}.md
    02_database/scripts/{16_standardize,check_annotation,msu7_inputs}.py
    02_database/scripts/{17_tf_ids,check_tf_ids,tf_inputs}.py
    02_database/scripts/{18_extract_promoters,check_promoters}.py
    02_database/scripts/{19_standardize_motifs,check_motifs,motif_inputs}.py
    02_database/scripts/{20_select_motifs,check_motif_selection,selection_inputs}.py
    02_database/scripts/{21_convert_clusterbuster,check_clusterbuster}.py
    02_database/scripts/{22_build_motif_annotations,check_motif_annotations}.py
    02_database/scripts/{23_build_cistarget,23_filter_cistarget,check_cistarget,check_cistarget_score}.py
    02_database/scripts/{24_prepare_tf_lists,24_test_pyscenic_ctx,check_database_validation}.py
    02_database/tables/20_pbm_samples.tsv
    03_expression/README.md
    03_expression/docs/{25_single_cell,26_metacells,27_gene_filter,28_normalization}.md
    03_expression/scripts/{25_prepare_expression,check_expression}.R
    03_expression/scripts/{26_build_metacells,check_metacells}.R
    03_expression/scripts/{27_filter_genes,check_gene_filter}.R
    03_expression/scripts/{28_normalize_metacells,check_normalization}.R
    03_expression/docs/29_loom.md
    03_expression/scripts/{29_export_loom.R,check_loom.R,check_loom_reader.py}
    04_network/README.md
    04_network/docs/{30_tfs,31_grnboost2,32_ctx,33_aucell,34_regulons}.md
    04_network/scripts/{30_prepare_tfs,check_tfs,31_grnboost2,check_grn}.py
    04_network/scripts/{read_regulons,33_score_aucell,check_aucell,34_export_regulons,check_regulons}.py
    04_network/docs/ctx.md
    04_network/scripts/{run_ctx,check_ctx,check_experimental_support}.py
    05_tests/{README.md,53_release.md,check_release.py}
    05_tests/network/make_downstream_example.py
    05_tests/validation/{README.md,expected.tsv,52_make_example.py,52_make_expression.R}
    05_tests/validation/{check_example_inputs.py,check_example_expression.R,check_example_results.py}
    05_tests/expression/{make_example,make_metacell_example,make_gene_filter_example,make_normalization_example}.R
    05_tests/database/{check_database.py,genes.fa,motifs.txt,motifs/motif_A.cb,motifs/motif_B.cb}
    05_tests/pyscenic/{check_result.py,make_example.py,motifs.tbl,tfs.txt}
    05_tests/r/{check_loom.py,test_r.R}
    06_downstream/README.md
    06_downstream/docs/{35_organ_activity,36_network,37_embedding,38_variance,39_rss}.md
    06_downstream/docs/{40_csi,41_modules,42_importance,43_correlations,44_pair}.md
    06_downstream/scripts/{io,expression_io,figures}.R
    06_downstream/scripts/{35_organ_activity,check_organ_activity,36_network,check_network}.R
    06_downstream/scripts/{37_embedding,check_embedding,38_variance,check_variance}.R
    06_downstream/scripts/{39_rss,check_rss,40_csi,check_csi,41_modules,check_modules}.R
    06_downstream/scripts/{42_importance.py,check_importance.R,43_correlations.R,check_correlations.py}
    06_downstream/scripts/{44_pair.R,check_pair.py}
    07_validation/{README.md,docs/45_dap_validation.md}
    07_validation/scripts/{45_validate_dap.py,check_dap_validation.R,check_cold_coordinates.py}
    07_validation/scripts/{45_control_signal.py,check_control_signal.py}
    07_validation/docs/46_dap_grades.md
    07_validation/scripts/{46_grade_dap.py,check_dap_grades.R}
    07_validation/docs/47_enrichment.md
    07_validation/scripts/{47_match_background.R,check_background_match.py}
    07_validation/scripts/{47_score_background.py,check_background_dap.py}
    07_validation/scripts/{47_permute.R,check_enrichment.R}
    07_validation/docs/48_motif_position.md
    07_validation/scripts/{48_scan_motifs.py,check_motif_sites.R}
    07_validation/scripts/{48_summit_positions.py,check_summit_positions.R}
    07_validation/scripts/{48_test_centrality.py,check_centrality.R}
    07_validation/docs/49_robustness.md
    07_validation/scripts/{49_scan_thresholds.py,check_scan_thresholds.R}
    07_validation/scripts/{49_parameter_grid.py,check_parameter_grid.R}
    07_validation/scripts/{49_fixed_peak_chance.py,check_fixed_peak_chance.R}
    07_validation/scripts/{49_leave_tf_out.py,check_leave_tf_out.R}
    07_validation/docs/50_evidence_integration.md
    07_validation/scripts/{50_integrate_evidence.py,check_evidence_integration.R}
    07_validation/docs/51_validation_report.md
    07_validation/scripts/{51_validation_plots.R,validation_panels.R}
    07_validation/scripts/{51_validation_report.py,check_validation_report.py}
    05_tests/{56_analysis.md,check_analysis_copy.py}
    08_sample_audit/{.gitignore,README.md,docs/57_commands.md,tables/organ_map.tsv}
    08_sample_audit/scripts/{57a_author.R,57b_sources.py,57c_coverage.py}
    08_sample_audit/scripts/{57d_flag_leaf.py,check_author.R,check_coverage.R}
    08_sample_audit/scripts/{check_flag_leaf.py,check_sources.py}
    08_sample_audit/step58/{.gitignore,README.md,docs/58_commands.md}
    08_sample_audit/step58/scripts/{58a_pairs.R,58b_fit.R,58c_boundary.R}
    08_sample_audit/step58/scripts/{58d_review.R,check_boundary.R,check_fit.R}
    08_sample_audit/step58/scripts/{check_pairs.py,check_reml.py}
    08_sample_audit/step58/scripts/{check_review.py,read_rice.R}
    08_sample_audit/step59/{.gitignore,README.md,docs/59_commands.md}
    08_sample_audit/step59/scripts/{59a_composition.R,59b_differences.R,59b_origin.py}
    08_sample_audit/step59/scripts/{59c_activity.R,59d_rss.R,59e_review.R}
    08_sample_audit/step59/scripts/{59e_sensitivity.R,audit_tables.py,check_activity.py}
    08_sample_audit/step59/scripts/{check_composition.py,check_differences.py,check_origin.py}
    08_sample_audit/step59/scripts/{check_review.py,check_rss.py,check_sensitivity.py}
    08_sample_audit/step59/scripts/{rss_functions.R,rss_math.py}
    08_sample_audit/step60/{.gitignore,README.md,docs/60_commands.md}
    08_sample_audit/step60/scripts/{60a_sources.py,60b_replicates.py,60c_robustness.py}
    08_sample_audit/step60/scripts/{60d_cross.py,60e_report.py,check_cross.py}
    08_sample_audit/step60/scripts/{check_replicates.py,check_report.py,check_robustness.py}
    08_sample_audit/step60/scripts/{check_sources.py,inspect_figures.py,panel.py}
    05_tests/{67_integration.md,check_public_source.py}
    09_candidate_prioritization/{.gitignore,README.md}
    09_candidate_prioritization/v2/{.gitignore,README.md,docs/{commands,inputs,layout}.md}
    09_candidate_prioritization/v2/step61_ranking/{.gitignore,README.md,docs/61_rules.md}
    09_candidate_prioritization/v2/step61_ranking/scripts/{61_prioritize.py,check_prioritization.R}
    09_candidate_prioritization/v2/step62_expression_support/{.gitignore,README.md,docs/62_rules.md}
    09_candidate_prioritization/v2/step62_expression_support/scripts/{62a_expression,62b_review}.py
    09_candidate_prioritization/v2/step62_expression_support/scripts/{check_expression,check_review}.R
    09_candidate_prioritization/v2/step63_robustness/{.gitignore,README.md,docs/63_rules.md}
    09_candidate_prioritization/v2/step63_robustness/scripts/{63a_sensitivity,63b_match,63c_compare,63d_permute}.py
    09_candidate_prioritization/v2/step63_robustness/scripts/{check_sensitivity.R,check_match.R,check_compare.R,check_permutation.py}
    09_candidate_prioritization/v2/step64_integration/{.gitignore,README.md,docs/64_rules.md}
    09_candidate_prioritization/v2/step64_integration/scripts/{64a_integrate,64b_grade}.py
    09_candidate_prioritization/v2/step64_integration/scripts/{check_integration,check_grades}.R
    09_candidate_prioritization/v2/step65_visualization/{.gitignore,README.md,docs/65_methods.md}
    09_candidate_prioritization/v2/step65_visualization/scripts/{65a_selection,65b_evidence,65c_networks,65d_contexts,65e_report}.py
    09_candidate_prioritization/v2/step65_visualization/scripts/{check_selection,check_evidence,check_networks,check_contexts,check_report}.py
    09_candidate_prioritization/v2/step65_visualization/scripts/{graphics65.py,verify65.py,report65.html}
    09_candidate_prioritization/v2/step66_review/{.gitignore,README.md}
    09_candidate_prioritization/v2/step66_review/scripts/{check_inputs,check_module,compare_results,layout66}.py
)
if [[ $1 == --list ]]; then
    printf '%s\n' "${files[@]}"
    exit 0
fi
target="../$1"
if [[ -e "$target" || -L "$target" ]]; then
    echo "$target 已存在，请换新名称。原目录未改动。" >&2
    exit 1
fi
for file in "${files[@]}"; do
    if [[ ! -f "$file" || ! -r "$file" || -L "$file" || $(realpath -e -- "$file") != "$PWD/$file" ]]; then
        echo "请先检查源码文件 $file。新目录尚未创建。" >&2
        exit 1
    fi
done
mkdir "$target"
cp -p --parents "${files[@]}" "$target/"
echo "已准备 $target/。尚未安装或更新软件。"
