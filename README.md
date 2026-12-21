# HCCceR

HCCceR identifies candidate competitive mRNA–mRNA relationships in individual cells using paired measurements of mRNA and miRNA expression. This repository contains the R code for the revised analysis of 32 hepatocellular carcinoma (HCC) cells from GSA CRA001133.

## Workflow

![Figure 1. HCCceR workflow for constructing and analyzing cell-specific candidate ceRNA networks.](HCCceR_schematic.png)

*Figure 1. Paired mRNA and miRNA profiles and an interaction prior are used to build candidate ceRNA networks for individual HCC cells. The resulting networks support cell grouping and downstream analyses.*

1. **Prepare paired inputs.** Normalize the two modalities, retain features with a positive count in at least 16 of 32 cells, and align the retained features with the miRNA–target prior.
2. **Construct candidate networks.** Calculate shared-miRNA enrichment (P1), local positive association in the focal cell (P2), and sensitivity to conditioning on the measured shared miRNAs (P3). Retain a pair when all required conditional statistics are defined and all three screening values are below 0.05.
3. **Summarize and group cells.** Measure edge recurrence and network overlap, then use complete-linkage clustering to define exploratory cell groups. The primary analysis uses window 1.0 and two groups.
4. **Analyze genes downstream.** Use the genes with differential scaled network degree for GO, KEGG, and Reactome enrichment. A separate screen combining relative degree and observed expression differences identifies candidate dark genes for bulk survival and immune association analyses.

## Data and software

- The [data manifest](data_manifest.tsv) lists source identifiers, exact input filenames, and the checksums of the study files. The original paired profiles are from [GSA CRA001133](https://ngdc.cncb.ac.cn/gsa/browse/CRA001133), and the study used the reprocessed counts from the [Velut et al. source data](https://doi.org/10.1038/s41467-025-60274-7).
- The [software version list](software_versions.tsv) records the reference packages and versions. The checks were run with R 4.4.1 and Bioconductor 3.20. Install the CRAN and Bioconductor packages listed there before running the corresponding stages.
-  The revised case study uses `SceneceRInt_corrected_RPKM_RPM_window1.RData` and its matching input file, `network_inputs.rds`. Both files are publicly available on [Zenodo (DOI 10.5281/zenodo.25442165)](https://doi.org/10.5281/zenodo.25442165).

## Quick start from the precomputed network

Place `SceneceRInt_corrected_RPKM_RPM_window1.RData` and `network_inputs.rds` in `data/` under the repository root. Run the case study from the repository root:

```bash
Rscript Case_study.R data results
```

In RStudio, run the same workflow with:

```r
source("Case_study.R")
run_case_study("data", "results")
```

The script imports the window-1.0 network, summarizes edge recurrence and network overlap, and runs clustering, differential scaled-degree analysis, and candidate dark-gene screening. To import the network and run the comparisons separately, use the `import_network` and `degree` stages of `run_primary.R`.

The reference output comprises 32 networks with 26,469,074 cell–edge records, a 20/12 grouping, 1,312 genes passing the scaled-degree criteria, and 116 candidate dark genes. Outputs include `results/per_cell_network_sizes.csv`, `results/cell_groups.csv`, `results/differential_degree.csv`, and `results/candidate_dark_genes.csv`.

## Rebuild the network from the prepared input

With `network_inputs.rds` in `data/`, replace the import step with:

```bash
Rscript run_primary.R data results network
Rscript run_primary.R data results degree
```

To prepare the matrices from counts, supply feature-by-cell matrices with matching cell IDs, a named vector `exon_bp` of merged exon lengths in bases, and a table `prior` with `mirna` and `gene` columns:

```r
source("run_primary.R")
normalized <- normalize_hcccer_counts(mrna_counts, mirna_counts, exon_bp)
inputs <- prepare_hcccer(normalized$mrna, normalized$mirna, prior, detected = 16L)
dir.create("data", showWarnings = FALSE)
saveRDS(inputs, "data/network_inputs.rds")
scene_pair(inputs, "FKBP10", "PRSS56", boxsize = 1)
```

For the study's archived logged matrices and interaction prior, `prepare_hcccer_archive()` reads the original RData inputs. The reference prepared input contains 7,322 mRNAs, 73 miRNAs, and 191,009 matched miRNA–target interactions. For P3, the conditional statistic is computed separately within the neighborhood of each shared miRNA. The batch implementation supports up to 32 cells.

## Run enrichment, survival, immune analyses, and plots

After `degree`, place the corresponding files from the [data manifest](data_manifest.tsv) in `data/`. Run each stage from the repository root:

```bash
Rscript run_primary.R data results enrichment
Rscript run_primary.R data results survival
Rscript run_primary.R data results immune
Rscript run_primary.R data results figures
```

The `all` stage rebuilds the networks before running the remaining stages and uses all listed inputs. The plotting stage produces the analytical plots for Figures 2–6 in `results/figures/`.

The primary TCGA-LIHC survival validation reruns nested cross-validation at the patient level. The supplementary record-level analyses use archived out-of-fold scores, since the original fold assignments are unavailable. The external LIRI-JP analysis uses a separately trained, fixed-coefficient model based on within-sample expression ranks. The manifest marks the archived expression, annotation, and prediction snapshots required for an exact rerun.

## R source files

| Analysis | Script |
| --- | --- |
| Input normalization and prior alignment | [01_prepare_inputs.R](R/01_prepare_inputs.R) |
| Neighborhoods, edge screens, and full-network calculation | [02_build_networks.R](R/02_build_networks.R), [02_network_batches.R](R/02_network_batches.R) |
| Import of the revised network archive | [02_import_precomputed.R](R/02_import_precomputed.R) |
| Network summary, clustering, and PCoA | [03_network_summary_and_grouping.R](R/03_network_summary_and_grouping.R) |
| Differential scaled degree and candidate dark genes | [04_degree_and_dark_genes.R](R/04_degree_and_dark_genes.R) |
| Enrichment | [05_enrichment.R](R/05_enrichment.R) |
| Survival and immune analyses | [06_survival.R](R/06_survival.R), [07_immune_associations.R](R/07_immune_associations.R) |
| Analytical plots | [08_main_figures.R](R/08_main_figures.R) |

The neighborhood calculation adapts the authors' original `Scene.R` and the c-CSN method. [Li et al., c-CSN](https://doi.org/10.1016/j.gpb.2020.05.005)
