##########################################################################################
############## Case study: Complete HCCceR analysis pipeline for HCC ################
##########################################################################################
## 1.Load data -> 2.Scene -> 3.NDM -> 4.Heterogeneity -> 5.Differential
## 6.Dark genes -> 7.Clinical (risk, survival, immune)

# 0. Load required packages
library(pracma); library(igraph); library(dplyr); library(tidyr)
library(ggplot2); library(ggrepel); library(patchwork); library(corrplot)
library(dendextend); library(FSA); library(rlang)
library(limma); library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
library(survival); library(survminer); library(grid)
library(psych); library(circlize); library(ComplexHeatmap)

# 1. Load utility functions
source("HCCceR.R")
source("HCCceR_analysis.R")

# 2. Load and preprocess single-cell miRNA/mRNA data
load("Data/cell_HCC_miRNA.RData")
load("Data/cell_HCC_mRNA.RData")
miR <- log2(cell_HCC_miRNA + 1); mR <- log2(cell_HCC_mRNA + 1)
miR <- Averg_Duplicate(miR); mR <- Averg_Duplicate(mR)
miR <- miR[, apply(miR, 2, sd) > 0]
mR <- mR[, apply(mR, 2, sd) > 0]

# 3. Infer cell-specific ceRNA networks (Scene)
# NOTE: Scene is computationally intensive. Pre-computed result available at:
# [Google Drive / Zenodo link] - SceneceRInt_0.5.RData (~500MB)
load("SceneceRInt_0.5.RData")  # Download from link above first
# Or compute: SceneceRInt <- Scene(miR, mR, miRTarget)

# 4. Network Degree Matrix (NDM)
degree_matrix <- build_degree_matrix(SceneceRInt)
ndm_norm <- normalize_degree_matrix(degree_matrix)
plot_boxplot(degree_matrix, "NDM_boxplot.pdf")

# 5. Network Heterogeneity Analysis
SimceRInt <- Sim.network(SceneceRInt)
plot_net_sim_corr(SimceRInt, "network_similarity.pdf")
crosstalk_res <- build_crosstalk_network(SceneceRInt)
cluster_res <- plot_Cluster(SimceRInt, k = 3, pdf_file = "HCC_Cluster.pdf")

# 5b. Conserved vs rewired edges
cell_net_list <- split(SceneceRInt[, c("sponge_1","sponge_2")], SceneceRInt.index)
edge_class <- classify_conserved_rewired(cell_net_list)

# 6. Differential Network Analysis (requires subtype metadata)
# metadata <- read.csv("metadata.csv")
# limma_res <- limma_differential_analysis(ndm_norm, metadata)
# run_GO_enrichment(limma_res)
# run_KEGG_enrichment(limma_res)

# 7. Dark Gene Identification
# expr_res <- diff_test_fun(mR, metadata, "expr")
# net_res <- diff_test_fun(ndm_norm, metadata, "network")
# dark_genes <- merge_expr_network_dark(expr_res, net_res)

# 8. Clinical Analysis (requires bulk TCGA expression + survival data)
# risk <- compute_risk_score(bulk_expr, bulk_survival, dark_genes)
# Modulelist <- list(DarkModule = dark_genes)
# surv_res <- moduleSurvival(Modulelist, bulk_expr, SurvData, plot = TRUE)
# plot_immune_correlation_heatmap(bulk_pan_cancer, "ssgsea_immucells.Rdata")

cat("\nHCCceR analysis pipeline completed.\n")
