# HCCceR primary analysis

This R project reproduces the primary analyses of the revised HCCceR manuscript using paired profiles from 32 HCC cells (GSA CRA001133). The primary networks use window 1.0. Complete-linkage clustering of network overlap at K = 2 defines the exploratory partition.

The [data manifest](data_manifest.tsv) identifies the data sources, exact input filenames, and checksums of the study files. The [software manifest](software_versions.tsv) records the reference R and package versions. The full-network batch implementation supports up to 32 cells.

## Code

| File | Analysis |
| --- | --- |
| [Case_study.R](Case_study.R) | Run the revised HCC case study from the precomputed network through clustering and gene screening |
| [01_prepare_inputs.R](R/01_prepare_inputs.R) | RPKM-like and RPM-like normalization, detection filtering and prior alignment |
| [02_build_networks.R](R/02_build_networks.R) | The author's Scene and ccsn_edge workflow, with a readable single-pair calculation |
| [02_import_precomputed.R](R/02_import_precomputed.R) | Read the corrected window-1.0 archive and create the input for the downstream network analysis |
| [02_network_batches.R](R/02_network_batches.R) | Batched base R calculations for all mRNA pairs |
| [03_network_summary_and_grouping.R](R/03_network_summary_and_grouping.R) | Edge recurrence, per-cell overlap, top hubs, clustering and PCoA |
| [04_degree_and_dark_genes.R](R/04_degree_and_dark_genes.R) | Scaled-degree tests and the separate relative-degree and expression screen |
| [05_enrichment.R](R/05_enrichment.R) | GO BP and KEGG default backgrounds and study-background enrichment |
| [06_survival.R](R/06_survival.R) | Nested patient-level validation, record-level survival, single-gene OS and LIRI-JP |
| [07_immune_associations.R](R/07_immune_associations.R) | Bindea ssGSEA and Spearman tests, plus the separate Pearson analysis |
| [08_main_figures.R](R/08_main_figures.R) | R rendering of analytical Figures 2–6 |

## Prepare the network input

Supply feature-by-cell count matrices and a named vector of exon-union lengths in bases. The two matrices must use the same cell IDs. The per-cell normalization denominators are the sums of all available counts in the respective modality before filtering. Where several exon lengths were recorded for one feature, the study used the largest length. The prior has columns named `mirna` and `gene`.

    source("run_primary.R")
    normalized <- normalize_hcccer_counts(mrna_counts, mirna_counts, exon_bp)
    inputs <- prepare_hcccer(normalized$mrna, normalized$mirna, prior, detected = 16L)
    dir.create("data", showWarnings = FALSE)
    saveRDS(inputs, "data/network_inputs.rds")
    scene_pair(inputs, "FKBP10", "PRSS56", boxsize = 1)

The study's prepared `network_inputs.rds` contains the normalized matrices and matched interaction prior in the order used to build the networks. If you have the three archived logged input files, call `prepare_hcccer_archive("data/mrna.RData", "data/mirna.RData", "data/prior.RData")` and save its result as `data/network_inputs.rds`.

The reference input yields 7,322 mRNAs, 73 miRNAs and 191,009 miRNA–target pairs. P1 uses the upper hypergeometric tail for shared miRNAs. P2 uses the upper normal tail of the unconditioned local statistic in the focal cell. P3 is `pnorm(-abs(M6 - M7))`, where M7 averages the scores conditioned on each measured shared miRNA. Each conditional score uses the counts in its own miRNA neighbourhood. If any required conditional score is undefined, the pair is ineligible in that cell. All three screening values must be strictly below 0.05.

## Run the primary analyses

To run the revised case study, put `SceneceRInt_corrected_RPKM_RPM_window1.RData` and `network_inputs.rds` in `data/`. From the repository root, run `Rscript Case_study.R data results`. In RStudio, source `Case_study.R` and call `run_case_study()`. The case study imports the network, then runs recurrence analysis, clustering, differential degree, and candidate dark-gene screening. This is equivalent to running `import_network` followed by `degree` in `run_primary.R`.

The archive described in the data manifest supplies the network and paired inputs for the revised manuscript. To reconstruct the network from the prepared expression and prior matrices, run the `network` stage before `degree`.

Run from this folder. In RStudio, source `run_primary.R` and call `run_primary("data", "results", "network")`. The terminal stages are:

    Rscript run_primary.R data results network
    Rscript run_primary.R data results degree
    Rscript run_primary.R data results enrichment
    Rscript run_primary.R data results survival
    Rscript run_primary.R data results immune
    Rscript run_primary.R data results figures

The `all` stage runs this sequence. Full construction uses several GB of memory and disk. Each cell gets an RDS edge table with one-based gene indices pointing to `index.rds`. For the window comparison, call `Scene()` at 1.0, 1.5 and 2.0 in different folders, summarize each with `summarize_networks()`, then call `window_partitions()` with a list named by window. Top-hub ties are resolved by gene symbol.

## Downstream inputs

| Stage | Archive files to supply in the input folder |
| --- | --- |
| Enrichment | Human KEGG snapshots `hsa_gene_pathway.tsv` and `hsa_pathway_names.tsv`; study-background `term_membership.csv.gz` with columns `database`, `term_id`, `term`, `gene` |
| Survival and immune | `LIHC_tpm.Rdata` with the `tpm_matrix` object, sample-barcode row names, `Cancer`, `Group` and expression columns |
| TCGA survival | `os.csv` with sample ID first and `OS.time` and `OS`; `clinical.csv` with GDC patient ID, age, sex, pathologic stage, grade and vital status; `out_of_fold_predictions_and_endpoints.csv` with endpoint, oof, days, event, and risk; `oof_predictions_with_sample_id.rds` and `TCGA_116_gene_expression_archive.Rdata` for input-scale single-gene models |
| LIRI-JP survival | `HCCDB18_mRNA_level3.zip`, `HCCDB18.sample.zip`, `HCCDB18.patient.zip`, and `hgnc_complete_set.txt` |
| Immune | `bindea_24_signatures.tsv` with one signature followed by its marker genes per row; `immune_regulatory_source_gene_sets.csv` with gene and category columns |

The primary TCGA result uses five repeats of five outer and four inner folds in 333 patients, one tumour per patient. The original fold IDs for the record-level analysis are unavailable. The four endpoint displays use the archived out-of-fold scores and labels. Single-gene hazard ratios use one unit of archived model input expression. The locked LIRI-JP model uses within-sample expression ranks. Its 1-SE training scores are near zero on the unscaled scale. The minimum-deviance fit is evaluated alongside it.

Each downstream stage requires the corresponding source files and study snapshots listed above. The data manifest distinguishes public source links from the formatted archive inputs needed for an exact rerun. Figure 1 is the authors' workflow illustration. Figures 2–6 generated by the scripts are analytical plots, with the submission layout supplied separately with the manuscript.

## Environment and attribution

The checks used R 4.4.1, cluster 2.1.8, vegan 2.7.1, limma 3.62.2, glmnet 4.1.8, survival 3.8.3, clusterProfiler 4.14.6 and org.Hs.eg.db 3.19.1. Plotting also uses ggplot2, patchwork, ggdendro, survminer, ComplexHeatmap and circlize. Install Bioconductor packages with BiocManager.

The neighbourhood calculation is adapted from the author's original Scene.R and Li et al., *c-CSN: Single-cell RNA Sequencing Data Analysis by Conditional Cell-specific Network*. [DOI 10.1016/j.gpb.2020.05.005](https://doi.org/10.1016/j.gpb.2020.05.005)
