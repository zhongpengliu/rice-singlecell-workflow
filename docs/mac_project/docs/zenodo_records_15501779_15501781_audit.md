# Zenodo records 15501779 and 15501781 audit

Retrieved from the official Zenodo Records API on 2026-09-07. The downloaded
archives matched the MD5 checksums published by Zenodo. The Zenodo-linked
GitHub `v1.0` files cited below were also compared byte-for-byte with the
downloaded archives.

## Record metadata and deposited files

### Record 15501779

- Record: [Zenodo record](https://zenodo.org/records/15501779) · [official API metadata](https://zenodo.org/api/records/15501779) · DOI [10.5281/zenodo.15501779](https://doi.org/10.5281/zenodo.15501779)
- Concept DOI: [10.5281/zenodo.15501778](https://doi.org/10.5281/zenodo.15501778)
- Title: `dongwei-2023/Rice-Root-Cell-Type-Prediction-Tool: v1.0`
- Type/status/access: Software; published; open; CC BY 4.0
- Creator: `dongwei-2023`
- Publication/creation date: 2025-05-24
- Description: `Rice-Root-Cell-Type-Prediction-Tool is a machine learning based approach to predict cell type of cells in root of rice`
- Related identifier: [GitHub v1.0 tag](https://github.com/dongwei-2023/Rice-Root-Cell-Type-Prediction-Tool/tree/v1.0), resolved to immutable commit [`7364af418d7c35c04a1f5048e3f41e75de9c7b27`](https://github.com/dongwei-2023/Rice-Root-Cell-Type-Prediction-Tool/commit/7364af418d7c35c04a1f5048e3f41e75de9c7b27)
- Deposited file: `dongwei-2023/Rice-Root-Cell-Type-Prediction-Tool-v1.0.zip`, 4,799,770 bytes, `md5:810f578f643315250c8f4dacaf7c92ac`; [official API download](https://zenodo.org/api/records/15501779/files/dongwei-2023/Rice-Root-Cell-Type-Prediction-Tool-v1.0.zip/content)

The ZIP has 16 entries under
`dongwei-2023-Rice-Root-Cell-Type-Prediction-Tool-7364af4/`: `README.md`,
`rice_root_cellType_model.ipynb`, two images, and `test/` containing
`predict_cellType.py`, `run_predict_cellType.sh`, a test expression matrix,
an example result, and `Rice-Root-Cell-Type-Prediction-Tool_Best_Model.tar.xz`.
The nested XZ archive contains one file,
`Rice-Root-Cell-Type-Prediction-Tool_Best_Model.pkl`.

No `FindClusters`, `resolution`, Leiden, Louvain, or other clustering-resolution
setting occurs in the text/source files. A strings search of the nested model
file also found no such setting. This record is a supervised cell-type
prediction tool and does not supply per-sample clustering resolutions.

### Record 15501781

- Record: [Zenodo record](https://zenodo.org/records/15501781) · [official API metadata](https://zenodo.org/api/records/15501781) · DOI [10.5281/zenodo.15501781](https://doi.org/10.5281/zenodo.15501781)
- Concept DOI: [10.5281/zenodo.15501780](https://doi.org/10.5281/zenodo.15501780)
- Title: `dongwei-2023/Single_Cell_Multiomics_in_Rice: v1.0`
- Type/status/access: Software; published; open; CC BY 4.0
- Creators: `dongwei-2023`; `myibm369`
- Publication/creation date: 2025-05-24
- Description: `Single Cell Multiomics in Rice analysis code`
- Related identifier: [GitHub v1.0 tag](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/tree/v1.0), resolved to immutable commit [`6020ed1525997a3aff964c521caec6c4a2f67ca4`](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/commit/6020ed1525997a3aff964c521caec6c4a2f67ca4)
- Deposited file: `dongwei-2023/Single_Cell_Multiomics_in_Rice-v1.0.zip`, 7,752,015 bytes, `md5:ead18feb342b69f9b64bf169a30afc08`; [official API download](https://zenodo.org/api/records/15501781/files/dongwei-2023/Single_Cell_Multiomics_in_Rice-v1.0.zip/content)

The ZIP has 24 entries under
`dongwei-2023-Single_Cell_Multiomics_in_Rice-6020ed1/`: `README.md`,
`00.R_requirements.txt`, numbered scripts `01` through `16` (13 R files,
3 shell scripts, and 1 notebook), `data/double_rate.txt`,
`data/rice.motif.pfmList2.Rds`, and `img/pipeline.png`.

Neither Zenodo record's metadata contains the Nature DOI
`10.1038/s41586-025-09251-0`; each metadata record relates only to its GitHub
repository/tag. Record 15501781's README describes the rice atlas and links its
GEO accessions.

## Resolution evidence in record 15501781

All paths below are paths inside the deposited ZIP. GitHub links use the full
immutable commit and are byte-identical to those ZIP members.

### Main per-sample QC scan

`02.QC_removes_doublet_cells_and_determines_resolution.R`

- [Lines 37–38](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/02.QC_removes_doublet_cells_and_determines_resolution.R#L37-L38) define 13 sample IDs: `leaf_1`, `leaf_2`, `Root_1`, `Root_2`, `Bud_2`, `Flag_1`, `Flag_2`, `Seed_31`, `Seed_32`, `SAM_1`, `SAM_2`, `Bud_21`, and `Bud_22`.
- [Lines 55–59](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/02.QC_removes_doublet_cells_and_determines_resolution.R#L55-L59) test six UMI cutoffs: `0, 1000, 2000, 3000, 4000, 5000`.
- [Lines 83–87](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/02.QC_removes_doublet_cells_and_determines_resolution.R#L83-L87) run UMAP with `dims=1:50`, `n.neighbors=30`, `min.dist=0.001`, build neighbors with `dims=1:50`, then run `FindClusters` over `seq(0.1, 2, 0.2)`. In R that sequence is **10** values: `0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9` (2.0 is not reached).
- [Lines 88–95](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/02.QC_removes_doublet_cells_and_determines_resolution.R#L88-L95) make a clustree and save `data.<i>.Rdata` only after the inner loop. At that point `i` is its terminal value, 1.9, so the encoded filename is `data.1.9.Rdata`; the object contains all candidate metadata columns but its active identity is the final 1.9 clustering.
- [Line 98](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/02.QC_removes_doublet_cells_and_determines_resolution.R#L98) says `stop to select suitable resolution`. It does not encode the result of that manual selection.

### What the next script actually loads

`03.Merging_duplicate_samples_within_the_same_tissue.R`

- [Lines 10–14](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/03.Merging_duplicate_samples_within_the_same_tissue.R#L10-L14) set `UMI <- 1000`, repeat the same 13-sample list, and unconditionally load `<sample>/data.1.9.Rdata` for every sample.
- [Lines 36–44](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/03.Merging_duplicate_samples_within_the_same_tissue.R#L36-L44) merge replicates and then define eight tissues: `Bud`, `Flag`, `leaf`, `Root`, `SAM`, `Seed`, `SP`, `ST`.
- [Lines 45–54](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/03.Merging_duplicate_samples_within_the_same_tissue.R#L45-L54) perform scaling, variable-feature selection, PCA, and UMAP on merged objects, but do **not** rebuild neighbors or rerun clustering.

Therefore this archive has no 11-value vector, no 13-value per-sample vector,
and no eight-value per-tissue vector of selected resolutions. The only common
single-sample handoff encoded from script 02 to script 03 is the `data.1.9.Rdata`
filename. Treating that as 13 independently optimized values would overstate
the source; the comment says a suitable resolution still needs manual selection,
and the chosen results are not committed.

### Other explicit clustering resolutions

- `04.Integration_based_on_ATAC_and_RNA_data.R`: [lines 76–93](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/04.Integration_based_on_ATAC_and_RNA_data.R#L76-L93) construct a WNN graph from RNA PCA dimensions 1–50 and ATAC LSI dimensions 2–50, then call `FindClusters(graph.name="wsnn", algorithm=3, resolution=0.1)`.
- `11.Comparison_of_the_differences_between_Leaf_and_Flag.R`: [line 19](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/11.Comparison_of_the_differences_between_Leaf_and_Flag.R#L19) uses `0.5`; [line 34](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/11.Comparison_of_the_differences_between_Leaf_and_Flag.R#L34), [line 133](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/11.Comparison_of_the_differences_between_Leaf_and_Flag.R#L133), and [line 265](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/11.Comparison_of_the_differences_between_Leaf_and_Flag.R#L265) use `0.3` for separate downstream leaf/flag or mesophyll analyses.
- `13.Trajactory_analysis_of_Epidermis_and_Vascular_with_Monocle3.R`: [line 23](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/13.Trajactory_analysis_of_Epidermis_and_Vascular_with_Monocle3.R#L23) calls `cluster_cells(cds)` without an explicit resolution.
- `15.Analyzing_scRNA_of_LTPL120.R`: [lines 221–229](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/15.Analyzing_scRNA_of_LTPL120.R#L221-L229) use `resolution=0.8` while preparing data for doublet detection; [line 390](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/15.Analyzing_scRNA_of_LTPL120.R#L390) scans `0.1` through `1.0` by `0.1`; [lines 411–427](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/6020ed1525997a3aff964c521caec6c4a2f67ca4/15.Analyzing_scRNA_of_LTPL120.R#L411-L427) explicitly select `RNA_snn_res.0.5` for marker discovery, plotting, and final cluster identity.
- `05.Integration_of_single-cell_data_with_Harmony.R` builds multimodal neighbors and a joint UMAP but contains no `FindClusters` call; it uses pre-existing `cluster_names` labels.

## Conclusion for the local 11-group workflow

The official Zenodo snapshots do not provide author-selected resolution values
for 11 local analysis groups. A uniform local vector such as eleven `0.5`
values is therefore a new candidate-setting choice, not a value recoverable
from these deposits. The most source-faithful approach is to retain the
candidate grid and choose each group's resolution from clustree plus marker
evidence, recording those choices as analysis decisions.
