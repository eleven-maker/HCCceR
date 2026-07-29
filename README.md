# :hammer: HCCceR
**Identifying Cell-Specific ceRNA Networks and Characterizing Network Heterogeneity in Hepatocellular Carcinoma**

## Background

Competing endogenous RNA (ceRNA) networks play a critical role in post-transcriptional gene regulation through miRNA-mediated crosstalk among RNAs. In hepatocellular carcinoma (HCC), characterizing the heterogeneity of ceRNA regulation at the single-cell level is essential for understanding tumor biology and identifying novel therapeutic targets.

To address this, we developed **HCCceR**, a computational framework that:

1. **Infers cell-specific ceRNA networks** from single-cell miRNA-mRNA co-expression data using the conditional Cell-Specific Network (c-CSN) algorithm, identifying sample-specific miRNA-mediated sponge interactions.
2. **Characterizes network heterogeneity** through cell-cell crosstalk analysis, network similarity computation, and conserved versus rewired edge classification.
3. **Identifies molecular subtypes** via hierarchical clustering of network similarity matrices, enabling patient stratification based on regulatory network topology.
4. **Performs differential network analysis** using limma-based testing on gene-level network degrees, followed by GO and KEGG pathway enrichment for functional interpretation.
5. **Discovers "dark genes"** — genes exhibiting significant network degree changes but stable expression across subtypes — and evaluates their clinical relevance through risk score modeling, survival analysis, and immune infiltration correlation.

## Schematic Illustration

<p align="center">
  <img src="HCCceR_schematic.png" alt="HCCceR analytical framework" width="800">
</p>

## Description of Each File

| File | Description |
|------|-------------|
| `HCCceR.R` | **Core network inference**: `ccsn_edge()` — conditional cell-specific network edge statistic; `Scene()` — infer sample-specific ceRNA networks; `Sim.network()` — network similarity matrix; `Averg_Duplicate()` — average duplicate gene expression |
| `HCCceR_analysis.R` | **Downstream analysis** (17 functions in 4 modules): (A) NDM construction and visualization, (B) heterogeneity analysis, (C) differential network analysis, (D) dark gene identification and clinical analysis |
| `Case_study.R` | Complete pipeline demonstrating the full HCCceR workflow |
| `Data/` | Example input data: `cell_HCC_miRNA.RData`, `cell_HCC_mRNA.RData`, `miRTarBase_v10.0+TarBase_v9.0.RData` |
| `HCCceR_schematic.png` | Method overview figure |

## Analysis Pipeline

```
miRNA expression + mRNA expression + miRNA-target interactions
       |
       v
  Scene()  -->  SceneceRInt (cell-specific ceRNA networks)
       |
       +--> build_crosstalk_network()  -->  Cell-cell crosstalk
       |
       v
  build_degree_matrix()  -->  NDM (gene x cell network degree matrix)
       |
       +--> plot_boxplot() + plot_tsne_pdf()  -->  NDM/GEM visualization
       |
       +--> Sim.network() --> plot_Cluster() --> Subtype classification
       |         |
       |         +--> limma_differential_analysis() --> Volcano plots
       |         +--> run_GO_enrichment() + run_KEGG_enrichment()
       |
       +--> diff_test_fun() + merge_expr_network_dark()  -->  Dark genes
       |         |
       |         +--> Overlap_net_fast() + classify_conserved_rewired()
       |
       +--> compute_risk_score() + moduleSurvival()  -->  Clinical validation
       +--> plot_immune_correlation_heatmap()
```

## Usage

Place all files in a single folder and set it as the R working directory. Install the required dependencies, then run:

```r
source("HCCceR.R")
source("HCCceR_analysis.R")
source("Case_study.R")
```

## Quick Example

```r
# Load dependencies
library(pracma)
library(igraph)
library(dplyr)
library(ggplot2)

# Source HCCceR functions
source("HCCceR.R")
source("HCCceR_analysis.R")

# Load example single-cell data
load("Data/cell_HCC_miRNA.RData")
load("Data/cell_HCC_mRNA.RData")

# Preprocess
miR <- log2(cell_HCC_miRNA + 1)
mR  <- log2(cell_HCC_mRNA + 1)
miR <- Averg_Duplicate(miR)
mR  <- Averg_Duplicate(mR)
miR <- miR[, apply(miR, 2, sd) > 0]
mR  <- mR[, apply(mR, 2, sd) > 0]

# Infer cell-specific ceRNA networks
# NOTE: Pre-computed result (~500 MB) available at [Google Drive / Zenodo link]
# load("SceneceRInt_0.5.RData")
# SceneceRInt <- Scene(miR, mR, miRTarget)

# Construct Network Degree Matrix
degree_matrix <- build_degree_matrix(SceneceRInt)
ndm_norm <- normalize_degree_matrix(degree_matrix)

# Network similarity and subtype clustering
SimceRInt <- Sim.network(SceneceRInt)
cluster_res <- plot_Cluster(SimceRInt, k = 3, pdf_file = "HCC_Cluster.pdf")

# Cell-cell crosstalk network
crosstalk <- build_crosstalk_network(SceneceRInt)

# t-SNE visualization
plot_tsne_pdf(as.data.frame(t(ndm_norm)), metadata, "NDM_tSNE.pdf")

# Identify dark genes
expr_res <- diff_test_fun(mR, metadata$Subtype, "expr")
network_res <- diff_test_fun(ndm_norm, metadata$Subtype, "network")
dark_genes <- merge_expr_network_dark(expr_res, network_res)

# Survival analysis
Modulelist <- list(DarkModule = dark_genes$Gene)
surv_res <- moduleSurvival(Modulelist, bulk_expression, SurvData, plot = TRUE)
```

## Dependencies

**CRAN packages:**
`igraph`, `ggplot2`, `dplyr`, `tidyr`, `survival`, `survminer`, `psych`, `corrplot`, `dendextend`, `ggrepel`, `patchwork`, `Rtsne`, `FSA`, `tidygraph`, `ggraph`, `rlang`, `RColorBrewer`, `pracma`

**Bioconductor packages:**
`limma`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`, `ComplexHeatmap`, `circlize`

## Data Availability

- Example single-cell miRNA/mRNA expression data are provided in `Data/`
- Pre-computed `SceneceRInt_0.5.RData` is available at: [Google Drive / Zenodo link]
- Bulk TCGA-LIHC validation data can be obtained from [TCGA](https://portal.gdc.cancer.gov/projects/TCGA-LIHC)

## License

This project is licensed under the GNU Affero General Public License v3.0 — see [LICENSE](LICENSE).

## Reference

Li L, Dai H, Fang Z, Chen L. **c-CSN: Single-cell RNA Sequencing Data Analysis by Conditional Cell-specific Network**. *Genomics Proteomics Bioinformatics*. 2021. doi: [10.1016/j.gpb.2020.05.005](https://doi.org/10.1016/j.gpb.2020.05.005)

Dai H, Li L, Zeng T, Chen L. **Cell-specific network constructed by single-cell RNA sequencing data**. *Nucleic Acids Res*. 2019. doi: [10.1093/nar/gkz172](https://doi.org/10.1093/nar/gkz172)
