#############################################################################################
########## HCCceR_analysis: Downstream analysis functions ##########
#############################################################################################
## 
## MODULE A -- Network Degree Matrix (NDM)
##   A1. build_degree_matrix()         Gene-by-cell degree matrix
##   A2. normalize_degree_matrix()     Column-sum normalization
##   A3. plot_boxplot()                Boxplot visualization
## 
## MODULE B -- Network Heterogeneity
##   B1. build_crosstalk_network()     Cell-cell crosstalk
##   B2. Sim.hub.self()                Hub gene similarity
##   B3. plot_net_sim_corr()           Similarity heatmap
##   B4. plot_Cluster()                Hierarchical clustering
##   B5. Overlap_net_fast()            Edge overlap detection
##   B6. classify_conserved_rewired()  Conserved vs rewired
## 
## MODULE C -- Differential Analysis
##   C1. limma_differential_analysis() limma + volcano
##   C2. run_GO_enrichment()           GO enrichment + dotplots
##   C3. run_KEGG_enrichment()         KEGG enrichment + dotplots
## 
## MODULE D -- Dark Genes & Clinical
##   D1. diff_test_fun()               KW + Dunn test
##   D2. merge_expr_network_dark()     Dark gene identification
##   D3. compute_risk_score()          Cox risk score
##   D4. moduleSurvival()              KM survival analysis
##   D5. plot_immune_correlation_heatmap() Immune correlation
#############################################################################################
# ---------------------------------------------------------------------------
# A1. build_degree_matrix
#   Constructs a gene-by-cell network degree matrix from Scene output.
#   Input:  SceneceRInt -- from Scene(); columns sponge_1, sponge_2, cell.index
#   Output: matrix (genes x cells), entry = degree of gene in cell
# ---------------------------------------------------------------------------

build_degree_matrix <- function(SceneceRInt) {
    SceneceRInt <- SceneceRInt[, c("sponge_1", "sponge_2", "cell.index")]
    SceneceRInt <- as.data.frame(SceneceRInt)
    cell_ids <- unique(SceneceRInt[["cell.index"]])
    all_genes <- unique(c(SceneceRInt[["sponge_1"]], SceneceRInt[["sponge_2"]]))
    degree_matrix <- matrix(0, nrow = length(all_genes), ncol = length(cell_ids),
        dimnames = list(all_genes, paste0("Cell_", cell_ids)))
    for (cell in cell_ids) {
        sub_net <- SceneceRInt[SceneceRInt[["cell.index"]] == cell, ]
        if (nrow(sub_net) > 0) {
            g <- igraph::graph_from_data_frame(
                sub_net[, c("sponge_1", "sponge_2")], directed = FALSE)
            deg <- igraph::degree(g)
            degree_matrix[names(deg), paste0("Cell_", cell)] <- deg
        }
    }
    return(degree_matrix)
}

SceneceRInt<-SceneceRInt[,-c(3,4,5,6)]
SceneceRInt<-as.data.frame(SceneceRInt)
library(igraph)
library(dplyr)
library(tidyr)

cell_ids <- unique(SceneceRInt$cell.index)
all_genes <- unique(c(SceneceRInt$sponge_1, SceneceRInt$sponge_2))

degree_matrix <- matrix(0, nrow = length(all_genes), ncol = length(cell_ids),
                        dimnames = list(all_genes, paste0("Cell", cell_ids)))

for (cell in cell_ids) {
  sub_SceneceRInt <- SceneceRInt %>% filter(cell.index == !!cell)
  
  if (nrow(sub_SceneceRInt) > 0) {
    g <- graph_from_data_frame(sub_SceneceRInt[, c("sponge_1", "sponge_2")], directed = FALSE)
    deg <- degree(g)
    
    degree_matrix[names(deg), paste0("Cell", cell)] <- deg
  }
}
colnames(degree_matrix) <- gsub("^Cell", "Cell_", colnames(degree_matrix))
degree_SceneceRInt <- as.data.frame(degree_matrix)
save(degree_matrix,file = "degree_matrix.RData")


#degree_SceneceRInt$Gene <- rownames(degree_SceneceRInt)
#degree_SceneceRInt <- degree_SceneceRInt %>% relocate(Gene)


normalize_degree_matrix <- function(mat) {
  
  col_sums <- colSums(mat)
  mat_norm <- sweep(mat, 2, col_sums, FUN = "/")
  
  non_zero_counts <- colSums(mat != 0)
  
  scaling_factor <- (mean(non_zero_counts))^2 / 2000
  
  mat_scaled <- mat_norm * scaling_factor
  
  return(mat_scaled)
}
mat <- as.matrix(degree_matrix)
rownames(mat) <- degree_matrix$Gene

degree_matrix_norm <- normalize_degree_matrix(mat)
save(degree_matrix_norm,file = "ndm_norm.RData")

plot_boxplot <- function(network, filename) {
  network <- data.frame(t(network))
  network$DepMap_ID <- rownames(network)
  long_data <- tidyr::gather(network, feature, value, -DepMap_ID)
  long_data$DepMap_ID <- factor(long_data$DepMap_ID, levels = unique(long_data$DepMap_ID))
  box_color <- "#56B4E9"
  pdf(filename, width = 5.58, height = 4.17)
  print(
    ggplot(long_data, aes(x = DepMap_ID, y = value)) +
      geom_boxplot(fill = box_color, outlier.size = 0.5) +
      labs(title = "",
           x = "Cell",
           y = "network degree") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
  )
  dev.off()
}
library(ggplot2)

# ---------------------------------------------------------------------------
# B1. build_crosstalk_network
#   Builds cell-cell crosstalk network: edges connect cells with above-median
#   similarity of shared ceRNA edges.
#   Input:  SceneceRInt -- from Scene(); columns sponge_1, sponge_2, cell.index
#   Output: list($edges = data.frame, $sim_matrix = matrix, $threshold = numeric)
# ---------------------------------------------------------------------------

build_crosstalk_network <- function(SceneceRInt) {
    df <- SceneceRInt[, c("sponge_1", "sponge_2", "cell.index")]
    colnames(df) <- c("gene1", "gene2", "cell")
    df <- as.data.frame(df)
    network_list <- split(df, df$cell)
    get_edge_set <- function(subnet_df) {
        edges <- apply(subnet_df[, 1:2], 1,
            function(x) paste(sort(x), collapse = "_"))
        unique(edges)
    }
    edge_sets <- lapply(network_list, get_edge_set)
    cells <- names(edge_sets)
    n <- length(cells)
    sim_matrix <- matrix(0, n, n, dimnames = list(cells, cells))
    for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
            inter <- length(intersect(edge_sets[[i]], edge_sets[[j]]))
            min_len <- min(length(edge_sets[[i]]), length(edge_sets[[j]]))
            sim_matrix[i, j] <- ifelse(min_len == 0, 0, inter / min_len)
            sim_matrix[j, i] <- sim_matrix[i, j]
        }
    }
    diag(sim_matrix) <- 1
    threshold <- stats::median(sim_matrix[upper.tri(sim_matrix)])
    idx <- which(sim_matrix > threshold & upper.tri(sim_matrix), arr.ind = TRUE)
    crosstalk_edges <- data.frame(
        cell1 = rownames(sim_matrix)[idx[, 1]],
        cell2 = colnames(sim_matrix)[idx[, 2]])
    return(list(edges = crosstalk_edges, sim_matrix = sim_matrix,
        threshold = threshold))
}

# ---------------------------------------------------------------------------
# B2. Sim.hub.self
#   Computes pairwise hub gene similarity between cells (Jaccard-like).
#   Input:  hub_list -- named list of character vectors (one per cell)
#   Output: square similarity matrix (intersection / min size)
# ---------------------------------------------------------------------------

Sim.hub.self <- function(hub_list) {
    if (!is.list(hub_list)) stop("Input must be a list!")
    n <- length(hub_list)
    Sim <- matrix(NA, n, n)
    for (i in seq_len(n)) {
        for (j in seq_len(n)) {
            overlap <- length(intersect(hub_list[[i]], hub_list[[j]]))
            Sim[i, j] <- overlap / min(length(hub_list[[i]]),
                length(hub_list[[j]]))
        }
    }
    rownames(Sim) <- names(hub_list)
    colnames(Sim) <- names(hub_list)
    return(Sim)
}

library(igraph)
Sim.network <- function(net, directed = FALSE){
  
  m <- length(unique(net[, ncol(net)]))
  n <- ncol(net)
  Sim <- matrix(NA, m, m)
  for (i in 1:(m-1)){
    for (j in (i+1):m){
      net1 <- net[which(net[, n] %in% i), 1:2]
      net2 <- net[which(net[, n] %in% j), 1:2]
      net1_graph_interin <- make_graph(c(t(net1)), directed = directed)
      net2_graph_interin <- make_graph(c(t(net2)), directed = directed)
      overlap_interin <- nrow(as_data_frame(net1_graph_interin %s% net2_graph_interin))
      Sim[i, j] <- overlap_interin/min(nrow(net1), nrow(net2))
      Sim[j, i] <- Sim[i, j]
    }
  }
  diag(Sim) <- 1
  return(Sim)
}
SimceRInt <- Sim.network(SceneceRInt)
n <- nrow(SimceRInt)
new_names <- paste0("Cell_", seq_len(n))
rownames(SimceRInt) <- new_names
colnames(SimceRInt) <- new_names
save(SimceRInt,file="HCCceR_net_SimceRInt.RData")

Sim.hub.self <- function(hub_list){
  if(class(hub_list) != "list"){
    stop("Input must be a list!")
  }
  n <- length(hub_list)
  Sim <- matrix(NA, n, n)
  
  for(i in seq_len(n)){
    for(j in seq_len(n)){
      A <- hub_list[[i]]
      B <- hub_list[[j]]
      overlap <- length(intersect(A, B))
      Sim[i, j] <- overlap / min(length(A), length(B))
    }
  }
  rownames(Sim) <- names(hub_list)
  colnames(Sim) <- names(hub_list)
  return(Sim)
}
Sim_matrix <- Sim.hub.self(HCCceR_hub_genes)
n <- nrow(Sim_matrix)
new_names <- paste0("Cell_", seq_len(n))
rownames(Sim_matrix) <- new_names
colnames(Sim_matrix) <- new_names
save(Sim_matrix,file="HCCceR_hub1000_SimceRInt.RData")


plot_net_sim_corr <- function(
    mat,
    pdf_file = "corrplot.pdf",
    pdf_width = 14,
    pdf_height = 14,
    col_range = colorRampPalette(c("blue", "white", "red"))(200),
    top_cex = 1.2,
    diag_cex = 1.2,
    top_srt = 90,
    top_y = 0.6,
    diag_x_shift = 0.6,
    diag_y_shift = 0
){
  
  library(corrplot)
  M <- as.matrix(mat)
  M <- round(M, 2)
  pdf(pdf_file,
      width = pdf_width,
      height = pdf_height)
  par(oma = c(0.5, 0.5, 0.5, 1))
  n <- nrow(M)
  corrplot(M,order = "original",type = "upper",
           tl.pos = "n",col = col_range,cl.cex = 1.2,is.corr = FALSE
  )
  text(x = 1:n,y = rep(n + top_y, n),labels = colnames(M),cl.cex = 1.3,
       srt = top_srt,adj = c(0, 0.5),xpd = NA,cex = top_cex
  )
  for(i in seq_len(n)){
    text(x = i - diag_x_shift,y = n - i + 1 + diag_y_shift,labels = rownames(M)[i],cl.cex = 1.3,
         adj = c(1, 0.5),cex = diag_cex,xpd = NA
    )
  }
  dev.off()
}
plot_net_sim_corr(
  SimceRInt,
  pdf_file = "HCCceR_net_htcorrplot.pdf"
)
plot_net_sim_corr(
  Sim_matrix,
  pdf_file = "HCCceR_hub_htcorrplot.pdf"
)

tri_vals <- Sim_matrix[upper.tri(Sim_matrix)]


tri_vals <- SimceRInt[upper.tri(SimceRInt)]

plot_Cluster <- function(
    sim_mat,
    k = 3,
    method = "complete",
    pdf_file = "dendrogram.pdf",
    pdf_width = 12,
    pdf_height = 8
){
  library(dendextend)
  hc <- hclust(
    as.dist(1 - sim_mat),
    method = method
  )
  cluster_labels <- cutree(hc, k = k)
  dend <- as.dendrogram(hc)
  dend <- color_branches(
    dend,
    k = k,
    col = c("red", "blue", "green3")[1:k]
  )
  
  pdf(
    pdf_file,
    width = pdf_width,
    height = pdf_height
  )
  
  plot(
    dend,
    main = "Dendrogram for Hierarchical Clustering",
    xlab = "Sample Index (Truncated)",
    ylab = "Height",
    ylim = c(0, 1)
  )
  dev.off()
  return(
    list(
      hclust = hc,
      cluster = cluster_labels,
      dendrogram = dend
    )
  )
}
res <- plot_Cluster(
  sim_mat = SimceRInt,
  pdf_file = "HCC_Cluster.pdf"
)

﻿# ============================================================================
# Conserved and Rewired Edge Analysis
# ============================================================================
# Identifies edges that are conserved across many cells (conserved)
# vs. edges unique to a single cell (rewired), revealing network heterogeneity.
# ============================================================================

#' Identify overlapping edges across cell-specific networks
#'
#' Given a list of per-cell edge data.frames, returns edges that appear in at
#' least a specified number of cells.
#'
#' @param Netlist A list of data.frames, each representing one cell network
#'   with two columns for gene pairs (e.g., sponge_1, sponge_2).
#' @param intersect_num Minimum number of cells an edge must appear in.
#' @return A data.frame with columns: Gene1, Gene2, CellCount.
#'
#' @examples
#' cell_networks <- split(SceneceRInt[, c("sponge_1", "sponge_2")],
#'                         SceneceRInt$cell.index)
#' conserved <- Overlap_net_fast(cell_networks, intersect_num = 3)
#'
#' @export
Overlap_net_fast <- function(Netlist, intersect_num) {
  net_df <- dplyr::bind_rows(lapply(seq_along(Netlist), function(i) {
    df_sub <- Netlist[[i]]
    df_sub$CellID <- i
    df_sub
  }))

  col1 <- names(net_df)[1]
  col2 <- names(net_df)[2]

  net_df <- net_df %>%
    dplyr::mutate(
      edge = ifelse(!!rlang::sym(col1) < !!rlang::sym(col2),
                    paste(!!rlang::sym(col1), !!rlang::sym(col2), sep = "-"),
                    paste(!!rlang::sym(col2), !!rlang::sym(col1), sep = "-"))
    )

  edge_count <- net_df %>%
    dplyr::distinct(edge, CellID) %>%
    dplyr::count(edge, name = "CellCount")

  keep_edges <- edge_count %>%
    dplyr::filter(CellCount >= intersect_num)

  res <- keep_edges %>%
    dplyr::mutate(
      Gene1 = sub("-.*", "", edge),
      Gene2 = sub(".*-", "", edge)
    ) %>%
    dplyr::select(Gene1, Gene2, CellCount)

  return(res)
}

#' Classify edges as conserved or rewired and visualize
#'
#' Splits edges into conserved (appearing in >= conserved_threshold cells)
#' and rewired (appearing in exactly 1 cell), then plots a bar chart.
#'
#' @param Netlist A list of per-cell edge data.frames.
#' @param conserved_threshold Minimum cells for an edge to be conserved (default 3).
#' @return Invisibly returns a list with: conserved (data.frame), rewired (data.frame),
#'   union (data.frame), and the ggplot object.
#'
#' @examples
#' res <- classify_conserved_rewired(cell_networks)
#'
#' @export
classify_conserved_rewired <- function(Netlist, conserved_threshold = 3) {
  union_edges <- Overlap_net_fast(Netlist, intersect_num = 1)
  conserved <- Overlap_net_fast(Netlist, intersect_num = conserved_threshold)
  rewired <- union_edges %>% dplyr::filter(CellCount == 1)

  total <- nrow(union_edges)
  cons_n <- nrow(conserved)
  rewi_n <- nrow(rewired)

  plot_data <- data.frame(
    Type = c("Conserved", "Rewired"),
    Count = c(cons_n, rewi_n)
  )
  plot_data$Percentage <- plot_data$Count / total * 100
  plot_data$Label <- paste0(plot_data$Count, " (", round(plot_data$Percentage, 1), "%)")

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = Type, y = Count, fill = Type)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = Label), vjust = -0.5, size = 5) +
    ggplot2::scale_fill_manual(values = c("Conserved" = "blue", "Rewired" = "red")) +
    ggplot2::labs(title = "Conserved vs Rewired Edges", x = NULL, y = "Number of Edges") +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(legend.position = "none")

  print(p)
  cat(sprintf("Total edges (union): %d\n", total))
  cat(sprintf("Conserved (>= %d cells): %d (%.2f%%)\n",
              conserved_threshold, cons_n, cons_n / total * 100))
  cat(sprintf("Rewired (1 cell): %d (%.2f%%)\n",
              rewi_n, rewi_n / total * 100))

  invisible(list(
    union = union_edges,
    conserved = conserved,
    rewired = rewired,
    plot = p
  ))
}

# ---------------------------------------------------------------------------
# C1. limma_differential_analysis
#   Performs limma-based differential degree analysis between subtypes
#   and generates volcano plots for pairwise comparisons.
#   Input:  ndm_norm     -- normalized gene x cell degree matrix
#           group_info   -- data.frame(DepMap_ID, Subtype)
#           logFC_cutoff -- |log2FC| threshold (default 1)
#           p_cutoff     -- adj.P.Val threshold (default 0.05)
#           output_dir   -- directory for volcano PDFs (default ".")
#   Output: list($diff_list, $fit2, $contrast.matrix)
# ---------------------------------------------------------------------------

limma_differential_analysis <- function(ndm_norm, group_info,
    logFC_cutoff = 1, p_cutoff = 0.05, output_dir = ".") {
    expr <- as.matrix(ndm_norm)
    common <- intersect(colnames(expr), group_info$DepMap_ID)
    expr <- expr[, common]
    group_info <- group_info[match(common, group_info$DepMap_ID), ]
    group <- factor(group_info$Subtype)
    design <- stats::model.matrix(~0 + group)
    colnames(design) <- levels(group)
    fit <- limma::lmFit(expr, design)
    contrast.matrix <- limma::makeContrasts(
        contrasts = paste0(utils::combn(levels(group), 2,
            FUN = function(x) paste0(x[1], "-", x[2]))),
        levels = design)
    fit2 <- limma::contrasts.fit(fit, contrast.matrix)
    fit2 <- limma::eBayes(fit2)
    diff_list <- list()
    for (coef_name in colnames(contrast.matrix)) {
        res <- limma::topTable(fit2, coef = coef_name, number = Inf,
            adjust.method = "fdr")
        res$Gene <- rownames(res)
        diff_genes <- res[res$adj.P.Val < p_cutoff &
            abs(res$logFC) > logFC_cutoff, ]
        diff_list[[coef_name]] <- diff_genes
    }
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    for (coef_name in colnames(contrast.matrix)) {
        res <- limma::topTable(fit2, coef = coef_name, number = Inf)
        res$Gene <- rownames(res)
        res$threshold <- "NotSig"
        res$threshold[res$adj.P.Val < p_cutoff &
            res$logFC > logFC_cutoff] <- "Up"
        res$threshold[res$adj.P.Val < p_cutoff &
            res$logFC < -logFC_cutoff] <- "Down"
        p <- ggplot2::ggplot(res,
            ggplot2::aes(x = logFC, y = -log10(adj.P.Val))) +
            ggplot2::geom_point(ggplot2::aes(color = threshold),
                alpha = 0.6, size = 1.2) +
            ggplot2::scale_color_manual(values = c("Up" = "red",
                "Down" = "blue", "NotSig" = "grey")) +
            ggplot2::geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),
                linetype = "dashed") +
            ggplot2::geom_hline(yintercept = -log10(p_cutoff),
                linetype = "dashed") +
            ggplot2::theme_bw(base_size = 14) +
            ggplot2::labs(title = paste0("Volcano: ", coef_name),
                x = "log2 Fold Change", y = "-log10(FDR)")
        ggplot2::ggsave(file.path(output_dir,
            paste0("Volcano_", coef_name, ".pdf")), p, width = 6, height = 5)
    }
    return(list(diff_list = diff_list, fit2 = fit2,
        contrast.matrix = contrast.matrix))
}

# ---------------------------------------------------------------------------
# C2. run_GO_enrichment
#   Runs GO Biological Process enrichment on differential genes.
#   Saves dotplot PDFs and CSV result tables.
#   Input:  diff_list  -- from limma_differential_analysis()$diff_list
#           output_dir -- base directory (subfolder GO_Results created)
#   Output: files written to disk (no return value)
# ---------------------------------------------------------------------------

run_GO_enrichment <- function(diff_list, output_dir = ".") {
    go_dir <- file.path(output_dir, "GO_Results")
    plot_dir <- file.path(go_dir, "Plots")
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
    for (comp in names(diff_list)) {
        res <- diff_list[[comp]]
        sig_genes <- res$Gene[res$adj.P.Val < 0.05 & abs(res$logFC) > 1]
        gene_entrez <- tryCatch(
            clusterProfiler::bitr(sig_genes, fromType = "SYMBOL",
                toType = "ENTREZID", OrgDb = org.Hs.eg.db),
            error = function(e) NULL)
        if (is.null(gene_entrez) || nrow(gene_entrez) < 5) next
        ego <- clusterProfiler::enrichGO(
            gene = unique(gene_entrez$ENTREZID),
            OrgDb = org.Hs.eg.db, ont = "BP",
            pAdjustMethod = "BH", pvalueCutoff = 0.05,
            qvalueCutoff = 0.05, readable = TRUE)
        if (is.null(ego) || nrow(as.data.frame(ego)) == 0) next
        utils::write.csv(as.data.frame(ego),
            file.path(go_dir, paste0(comp, "_GO_All.csv")),
            row.names = FALSE)
        p <- enrichplot::dotplot(ego, showCategory = 15,
            orderBy = "p.adjust", font.size = 10) +
            ggplot2::scale_color_gradient(low = "red", high = "blue") +
            ggplot2::ggtitle(paste0(comp, "\nGO Enrichment")) +
            ggplot2::theme_bw() +
            ggplot2::theme(plot.title = ggplot2::element_text(
                hjust = 0.5, face = "bold", size = 12),
                axis.text.y = ggplot2::element_text(size = 10))
        ggplot2::ggsave(file.path(plot_dir,
            paste0(comp, "_GO_dotplot.pdf")), p, width = 10, height = 8)
    }
}

# ---------------------------------------------------------------------------
# C3. run_KEGG_enrichment
#   Runs KEGG pathway enrichment on differential genes.
#   Saves dotplot PDFs and CSV result tables.
#   Input:  diff_list  -- from limma_differential_analysis()$diff_list
#           output_dir -- base directory (subfolder KEGG_Results created)
#   Output: files written to disk (no return value)
# ---------------------------------------------------------------------------

run_KEGG_enrichment <- function(diff_list, output_dir = ".") {
    kegg_dir <- file.path(output_dir, "KEGG_Results")
    plot_dir <- file.path(kegg_dir, "Plots")
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
    for (comp in names(diff_list)) {
        res <- diff_list[[comp]]
        sig_genes <- res$Gene[res$adj.P.Val < 0.05 & abs(res$logFC) > 1]
        gene_entrez <- tryCatch(
            clusterProfiler::bitr(sig_genes, fromType = "SYMBOL",
                toType = "ENTREZID", OrgDb = org.Hs.eg.db),
            error = function(e) NULL)
        if (is.null(gene_entrez) || nrow(gene_entrez) < 5) next
        ekegg <- clusterProfiler::enrichKEGG(
            gene = unique(gene_entrez$ENTREZID),
            organism = "hsa", pvalueCutoff = 0.05)
        if (is.null(ekegg) || nrow(as.data.frame(ekegg)) == 0) next
        kegg_df <- as.data.frame(ekegg)
        utils::write.csv(kegg_df,
            file.path(kegg_dir, paste0(comp, "_KEGG_All.csv")),
            row.names = FALSE)
        show_n <- min(15, nrow(kegg_df))
        p <- enrichplot::dotplot(ekegg, showCategory = show_n) +
            ggplot2::scale_color_gradient(low = "red", high = "blue") +
            ggplot2::ggtitle(paste0(comp, "\nKEGG Enrichment")) +
            ggplot2::theme_bw() +
            ggplot2::theme(plot.title = ggplot2::element_text(
                hjust = 0.5, face = "bold", size = 12),
                axis.text.y = ggplot2::element_text(size = 10))
        ggplot2::ggsave(file.path(plot_dir,
            paste0(comp, "_KEGG_dotplot.pdf")), p, width = 10, height = 8)
    }
}

cell_HCC_mRNA<-t(cell_HCC_mRNA)
common_genes <- intersect(rownames(cell_HCC_mRNA), rownames(degree_matrix_norm))
cell_HCC_mRNA <- cell_HCC_mRNA[common_genes, , drop = FALSE]
degree_matrix_norm <- degree_matrix_norm[common_genes, , drop = FALSE]
degree_matrix_norm<-as.data.frame(degree_matrix_norm)
colnames(cell_HCC_mRNA)<-colnames(degree_matrix_norm)

library(dplyr)
library(FSA)   # Dunn test


group_vec <- metadata_file$Subtype[match(colnames(cell_HCC_mRNA), metadata_file$DepMap_ID)]

diff_test_fun <- function(matrix_input, group_vec, out_prefix) {
  
  res <- data.frame(
    Gene = rownames(matrix_input),
    logFC = NA,
    pvalue = NA,
    FDR = NA,
    stringsAsFactors = FALSE
  )
  
  pairwise_list <- list()
  group_levels <- unique(group_vec)
  
  for (i in 1:nrow(matrix_input)) {
    gene_name <- rownames(matrix_input)[i]
    gene_val <- as.numeric(matrix_input[i, ])
    
    test <- kruskal.test(gene_val ~ factor(group_vec))
    res$pvalue[i] <- test$p.value
    group_means <- tapply(gene_val, group_vec, mean)
    res$logFC[i] <- log2(max(group_means) + 1) - log2(min(group_means) + 1)
    for (g in group_levels) {
      res[i, paste0("mean_", g)] <- group_means[g]
    }
    dunn_res <- dunnTest(gene_val ~ factor(group_vec), method="bh")$res
    dunn_res$Gene <- gene_name
    pairwise_list[[i]] <- dunn_res
  }
  res$FDR <- p.adjust(res$pvalue, method="BH")
  pairwise_res <- do.call(rbind, pairwise_list)
  write.csv(res, paste0(out_prefix, "_summary.csv"), row.names = FALSE)
  write.csv(pairwise_res, paste0(out_prefix, "_pairwise.csv"), row.names = FALSE)
  
  return(list(summary=res, pairwise=pairwise_res))
}

expr_res <- diff_test_fun(cell_HCC_mRNA, group_vec, "expr")

network_res <- diff_test_fun(degree_matrix_norm, group_vec, "network")


merge_expr_network_dark <- function(expr_res, network_res,
                                    expr_logFC_thresh = 1, expr_FDR_thresh = 0.05,
                                    net_logFC_thresh = 0.3, net_FDR_thresh = 0.05) {
  
  if (is.list(expr_res)) expr_res <- expr_res$summary
  if (is.list(network_res)) network_res <- network_res$summary
  
  expr_df <- expr_res %>%
    select(Gene, expr_logFC = logFC, expr_pvalue = pvalue, expr_FDR = FDR)
  
  net_df <- network_res %>%
    select(Gene, net_logFC = logFC, net_pvalue = pvalue, net_FDR = FDR)
  
  merged_df <- expr_df %>%
    inner_join(net_df, by="Gene")
  
  dark_genes <- merged_df %>%
    filter(abs(net_logFC) >= net_logFC_thresh & net_FDR <= net_FDR_thresh &
             abs(expr_logFC) < expr_logFC_thresh & expr_FDR > expr_FDR_thresh)
  
  return(dark_genes)
}

dark_genes <- merge_expr_network_dark(expr_res, network_res)
head(dark_genes)
write.csv(dark_genes, "dark_genes.csv", row.names = FALSE)
save(dark_genes,file = "dark_genes.RData")
####end####


CONFIG <- list(
  
  
  
  
)

# ============================================================================
# ============================================================================

load_packages <- function() {
  pkgs <- c("dplyr", "tidyr", "ggplot2", "ggrepel", "patchwork", "readxl")
  for (pkg in pkgs) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      install.packages(pkg)
      library(pkg, character.only = TRUE)
    }
  }
}
load_packages()

# ============================================================================
# ============================================================================

ttest_pairwise_gene <- function(expr, subtype) {
  if (length(unique(subtype)) != 3) {
  }
  
  p12 <- t.test(expr[subtype == levels(subtype)[1]],
                expr[subtype == levels(subtype)[2]])$p.value
  p13 <- t.test(expr[subtype == levels(subtype)[1]],
                expr[subtype == levels(subtype)[3]])$p.value
  p23 <- t.test(expr[subtype == levels(subtype)[2]],
                expr[subtype == levels(subtype)[3]])$p.value
  
  c(C2_vs_C1 = p12,
    C3_vs_C1 = p13,
    C3_vs_C2 = p23)
}

run_pairwise_ttest_matrix <- function(mat, subtype) {
  subtype <- factor(subtype)
  results <- lapply(rownames(mat), function(gene) {
    expr <- as.numeric(mat[gene, ])
    pvals <- ttest_pairwise_gene(expr, subtype)
    data.frame(
      Gene = gene,
      p_value_C2_C1 = pvals["C2_vs_C1"],
      p_value_C3_C1 = pvals["C3_vs_C1"],
      p_value_C3_C2 = pvals["C3_vs_C2"],
      all_raw_sig = all(pvals < 0.05),
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(results)
}

add_bh_correction <- function(df) {
  p_long <- df %>%
    tidyr::pivot_longer(
      cols = starts_with("p_value_"),
      names_to = "comparison",
      values_to = "p_raw"
    )
  p_long$p_adj <- p.adjust(p_long$p_raw, method = "BH")
  adj_wide <- p_long %>%
    dplyr::select(Gene, comparison, p_adj) %>%
    tidyr::pivot_wider(
      names_from = comparison,
      values_from = p_adj,
      names_prefix = "adj_"
    )
  df %>% left_join(adj_wide, by = "Gene")
}

calc_group_difference <- function(mat, subtype) {
  subtype <- factor(subtype)
  groups <- levels(subtype)
  
  means <- lapply(groups, function(g) {
    rowMeans(mat[, subtype == g, drop = FALSE])
  })
  names(means) <- groups
  
  is_expr <- max(mat, na.rm = TRUE) > 100
  
  calc_diff <- function(a, b) {
    if (is_expr) {
      log2(a + 1) - log2(b + 1)   # log2 Fold Change
    } else {
    }
  }
  
  data.frame(
    Gene = rownames(mat),
    logFC_C2_C1 = calc_diff(means[[2]], means[[1]]),
    logFC_C3_C1 = calc_diff(means[[3]], means[[1]]),
    logFC_C3_C2 = calc_diff(means[[3]], means[[2]]),
    stringsAsFactors = FALSE
  )
}

save_results <- function(df, filename, output_dir) {
  filepath <- file.path(output_dir, filename)
  write.csv(df, filepath, row.names = FALSE)
}

# ============================================================================
# ============================================================================

run_analysis <- function(config) {
  dir.create(config$output_dir, showWarnings = FALSE, recursive = TRUE)
  
  metadata <- read.csv(config$metadata_file, stringsAsFactors = FALSE)
  subtype <- metadata[[config$group_col]]
  names(subtype) <- metadata[[config$sample_id_col]]
  
  common_genes <- intersect(config$gene_list, rownames(config$expr_matrix))
  expr_mat <- config$expr_matrix[common_genes, , drop = FALSE]
  common_exp <- intersect(colnames(expr_mat), names(subtype))
  expr_mat <- expr_mat[, common_exp, drop = FALSE]
  subtype_exp <- subtype[common_exp]
  
  ttest_exp <- run_pairwise_ttest_matrix(expr_mat, subtype_exp)
  ttest_exp <- add_bh_correction(ttest_exp)
  diff_exp <- calc_group_difference(expr_mat, subtype_exp)
  ttest_exp <- ttest_exp %>% left_join(diff_exp, by = "Gene")
  
  sig_exp <- ttest_exp %>%
    filter(adj_p_value_C2_C1 < config$p_cutoff,
           adj_p_value_C3_C1 < config$p_cutoff,
           adj_p_value_C3_C2 < config$p_cutoff)
  
  save_results(ttest_exp, "ttest_expression_all.csv", config$output_dir)
  save_results(sig_exp, "ttest_expression_significant.csv", config$output_dir)
  
  common_genes_deg <- intersect(config$gene_list, rownames(config$degree_matrix))
  degree_mat <- config$degree_matrix[common_genes_deg, , drop = FALSE]
  common_deg <- intersect(colnames(degree_mat), names(subtype))
  degree_mat <- degree_mat[, common_deg, drop = FALSE]
  subtype_deg <- subtype[common_deg]
  
  ttest_deg <- run_pairwise_ttest_matrix(degree_mat, subtype_deg)
  ttest_deg <- add_bh_correction(ttest_deg)
  diff_deg <- calc_group_difference(degree_mat, subtype_deg)
  ttest_deg <- ttest_deg %>% left_join(diff_deg, by = "Gene")
  
  sig_deg <- ttest_deg %>%
    filter(adj_p_value_C2_C1 < config$p_cutoff,
           adj_p_value_C3_C1 < config$p_cutoff,
           adj_p_value_C3_C2 < config$p_cutoff)
  
  save_results(ttest_deg, "ttest_degree_all.csv", config$output_dir)
  save_results(sig_deg, "ttest_degree_significant.csv", config$output_dir)
  
  invisible(list(
    expression = list(all = ttest_exp, significant = sig_exp),
    degree = list(all = ttest_deg, significant = sig_deg)
  ))
}

# ============================================================================
# ============================================================================

results <- run_analysis(CONFIG)

head(results$expression$significant)
head(results$degree$significant)

# ---------------------------------------------------------------------------
# D3. compute_risk_score
#   Computes multivariate Cox proportional hazards risk score.
#   Input:  rt           -- expression matrix (samples x genes)
#           OS           -- survival data.frame(OS.time, OS)
#           module_genes -- character vector of gene names
#   Output: data.frame with column Risk_score
# ---------------------------------------------------------------------------

compute_risk_score <- function(rt, OS, module_genes) {
    rt_samples <- rownames(rt)
    OS_sub <- OS[rt_samples, ]
    stopifnot(all(rt_samples %in% rownames(OS)))
    SurvData <- data.frame(ID = rownames(OS_sub),
        time = OS_sub$OS.time, status = OS_sub$OS)
    colnames(rt) <- gsub("\\.", "-", colnames(rt))
    Interin_Data <- cbind(SurvData[, 2:3],
        rt[, module_genes, drop = FALSE])
    mm <- survival::coxph(survival::Surv(time, status) ~ .,
        data = data.frame(Interin_Data))
    Risk_score <- stats::predict(mm,
        newdata = data.frame(Interin_Data), type = "risk")
    return(data.frame(Risk_score = Risk_score))
}

library(ggplot2)
library(survival)
rt<-rt[rt$Group=="Tumor",]
my_genes_raw <- colnames(rt)[3:84]
my_genes <- gsub("\\.", "-", my_genes_raw)
Modulelist <- list(MyModule = my_genes)

rt<-rt[rt$Group=="Tumor",]
rt_samples <- rownames(rt)


stopifnot(all(rt_samples %in% rownames(OS)))

stopifnot(all(rownames(OS_sub) == rownames(rt)))

SurvData <- data.frame(
  ID = rownames(OS_sub),
  time = OS_sub$OS.time,
  status = OS_sub$OS,
  row.names = rownames(OS_sub)
)

moduleSurvival <- function(Modulelist, ExpData, SurvData, devidePercentage = 0.5, plot = FALSE) {
  library(survminer)
  library(grid)
  SurvData[, 2] <- SurvData[, 2] / 30.44
  colnames(ExpData) <- gsub("\\.", "-", colnames(ExpData))
  ExpDataNames <- colnames(ExpData)
  
  myfit <- list()
  LogRank <- list()
  
  for (i in seq_along(Modulelist)) {
    Interin_Data <- cbind(SurvData[, seq(2, 3)], ExpData[, which(ExpDataNames %in% Modulelist[[i]])])
    Interin_Data <- na.omit(Interin_Data)
    
    try_mm <- try(coxph(survival::Surv(time, status) ~ ., data = data.frame(Interin_Data)),
                  silent = TRUE)
    if ("try-error" %in% class(try_mm))
      next
    
    mm <- coxph(survival::Surv(time, status) ~ ., data = data.frame(Interin_Data))
    
    Risk_score <- predict(mm, newdata = data.frame(Interin_Data), type = "risk")
    
    group <- rep("NA", dim(Interin_Data)[1])
    group[Risk_score > quantile(Risk_score, probs = devidePercentage)] <- "High"
    group[Risk_score <= quantile(Risk_score, probs = devidePercentage)] <- "Low"
    
    Data <- cbind(Interin_Data[, seq_len(2)], group)
    myfit[[i]] <- survfit(survival::Surv(time, status) ~ group, data = Data)
    
    sdf <- survdiff(survival::Surv(time, status) ~ group, data = Data)
    sdf.p.val <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)
    HR <- (sdf$obs[1]/sdf$exp[1])/(sdf$obs[2]/sdf$exp[2])
    HRlow95 <- exp(log(HR) - qnorm(0.975) * sqrt(1/sdf$exp[1] + 1/sdf$exp[2]))
    HRup95 <- exp(log(HR) + qnorm(0.975) * sqrt(1/sdf$exp[1] + 1/sdf$exp[2]))
    
    LogRank[[i]] <- c(sdf$chisq, sdf.p.val, HR, HRlow95, HRup95)
  }
  
  if (plot) {
    
    for (i in seq_along(myfit)) {
      if (!is.null(LogRank[[i]])) {
        chisq <- LogRank[[i]][1]
        p_val <- LogRank[[i]][2]
        hr <- LogRank[[i]][3]
        hr_low <- LogRank[[i]][4]
        hr_up <- LogRank[[i]][5]
        
        if (p_val < 2.2e-16) {
          p_label <- "P < 2.2e-16"
        } else {
        }
        
        surPlot <- ggsurvplot(
          myfit[[i]],
          data = Data,
          title = paste0("Module ", i),
          legend.title = "Risk group",
          legend.labs = c("High", "Low"),
          xlab = "Time (months)",
          ylab = "Survival probability",
          ggtheme = theme_bw(base_size = 14) +
            theme(plot.title = element_text(hjust = 0.5, size = 16),
                  panel.grid = element_blank(),
                  panel.border = element_rect(colour = "black", linewidth = 1.2, fill = NA)),
        )
        
        hr_text <- grobTree(textGrob(paste("HR:", round(hr, 2)), 
                                     x = 0.15, y = 0.20, 
                                     gp = gpar(fontsize = 11, fontface = "bold")))
        ci_text <- grobTree(textGrob(paste("95% CI:", round(hr_low, 2), "-", round(hr_up, 2)),
                                     x = 0.15, y = 0.14, 
                                     gp = gpar(fontsize = 11)))
        p_text <- grobTree(textGrob(p_label, 
                                    x = 0.15, y = 0.08, 
                                    gp = gpar(fontsize = 11, fontface = "bold")))
        
        surPlot <- surPlot$plot + 
          annotation_custom(hr_text) +
          annotation_custom(ci_text) +
          annotation_custom(p_text)
        
        safeModule <- paste0("Module", i)
        safeP <- ifelse(p_val < 0.001, "p_lt_0.001", paste0("p_", sprintf("%.03f", p_val)))
        
        pdf(file = safeFileName, onefile = FALSE, width = 6, height = 5)
        print(surPlot)
        dev.off()
      }
    }
  }
  
  LogRank_res <- do.call(rbind, LogRank)
  
  if (length(myfit) >= 1) {
    colnames(LogRank_res) <- c("Chi-square", "p-value", "HR", "HRlow95", "HRup95")
    names(LogRank) <- seq_along(Modulelist)
    LogRank[sapply(LogRank, is.null)] <- NULL
    rownames(LogRank_res) <- paste("Module", names(LogRank))
  }
  
  return(LogRank_res)
}
result <- moduleSurvival(
  Modulelist = Modulelist,
  ExpData = rt,
  SurvData = SurvData,
  devidePercentage = 0.5,
)

# ---------------------------------------------------------------------------
# D5. plot_immune_correlation_heatmap
#   Computes Pearson correlation between gene expression and immune cell
#   infiltration (ssGSEA), draws heatmaps per cancer type.
#   Input:  df             -- data.frame with Cancer, Group, gene columns
#           immucells_path -- .RData path with ssGSEA object "immucells"
#           width, height  -- PDF dimensions (auto if NULL)
#           prefix         -- output file prefix
#   Output: heatmap PDF + CSV per cancer type; returns list of results
# ---------------------------------------------------------------------------

plot_immune_correlation_heatmap <- function(df, immucells_path,
    width = NULL, height = NULL, prefix = "immune_correlation_") {
    if (!file.exists(immucells_path))
        stop("File not found: ", immucells_path)
    env <- new.env()
    load(immucells_path, envir = env)
    immucells <- env$immucells
    if (is.null(immucells))
        stop("Object 'immucells' not found in file.")
    gene_cols <- setdiff(colnames(df), c("Cancer", "Group"))
    if (length(gene_cols) == 0)
        stop("No gene columns found.")
    all_results <- list()
    for (cancer in unique(df$Cancer)) {
        df_sub <- df[df$Cancer == cancer & df$Group == "Tumor", ,
            drop = FALSE]
        row_ids <- intersect(rownames(df_sub), rownames(immucells))
        if (length(row_ids) < 3) next
        df_sub <- df_sub[row_ids, , drop = FALSE]
        immu_sub <- immucells[row_ids, , drop = FALSE]
        if (!identical(rownames(df_sub), rownames(immu_sub))) next
        cor_matrix <- matrix(NA, ncol(immu_sub), length(gene_cols),
            dimnames = list(colnames(immu_sub), gene_cols))
        p_matrix <- cor_matrix
        for (i in seq_along(gene_cols)) {
            gene <- gene_cols[i]
            if (sum(!is.na(df_sub[[gene]])) >= 3) {
                cr <- psych::corr.test(df_sub[[gene]], immu_sub,
                    method = "pearson", adjust = "none")
                cor_matrix[, gene] <- cr$r
                p_matrix[, gene] <- cr$p
            }
        }
        all_results[[cancer]] <- list(cor = cor_matrix, p = p_matrix)
    }
    for (cancer in names(all_results)) {
        cor_mat <- all_results[[cancer]]$cor
        p_mat <- all_results[[cancer]]$p
        cor_mat[is.na(cor_mat)] <- 0
        p_mat[is.na(p_mat)] <- 1
        if (nrow(cor_mat) > 1 && ncol(cor_mat) > 1) {
            ro <- order(rowMeans(cor_mat, na.rm = TRUE), decreasing = TRUE)
            co <- order(colMeans(cor_mat, na.rm = TRUE), decreasing = TRUE)
            cor_mat <- cor_mat[ro, co]
            p_mat <- p_mat[ro, co]
        }
        col_fun <- circlize::colorRamp2(
            c(min(cor_mat), 0, max(cor_mat)),
            c("blue", "white", "red"))
        pc <- matrix("grey80", nrow(p_mat), ncol(p_mat))
        pc[p_mat < 0.05 & p_mat >= 0.01] <- "gold"
        pc[p_mat < 0.01 & p_mat >= 0.001] <- "orange"
        pc[p_mat < 0.001] <- "red"
        pw <- if (is.null(width))
            max(min(8 + ncol(cor_mat) * 0.15, 30), 8) else width
        ph <- if (is.null(height))
            max(min(8 + nrow(cor_mat) * 0.15, 30), 6) else height
        pdf(paste0(prefix, cancer, "_immune_correlation.pdf"),
            width = pw, height = ph)
        ht <- ComplexHeatmap::Heatmap(cor_mat, name = "Correlation",
            col = col_fun,
            cluster_rows = FALSE, cluster_columns = FALSE,
            cell_fun = function(j, i, x, y, w, h, fill) {
                grid::grid.circle(x, y, r = w * 0.35,
                    gp = grid::gpar(fill = pc[i, j], col = NA))
            },
            row_title = "Immune Cells",
            column_title = paste(cancer, "Genes"),
            row_names_side = "left",
            column_names_side = "bottom",
            heatmap_legend_param = list(title = "Correlation"),
            rect_gp = grid::gpar(col = "white", lwd = 0.5))
        ComplexHeatmap::draw(ht)
        dev.off()
        utils::write.csv(cor_mat,
            paste0(prefix, cancer, "_correlation_matrix.csv"))
        utils::write.csv(p_mat,
            paste0(prefix, cancer, "_pvalue_matrix.csv"))
    }
    return(all_results)
}# ---------------------------------------------------------------------------
# A4. plot_tsne_pdf
#   t-SNE dimensionality reduction and visualization for NDM or GEM matrices.
#   Input:  mat         -- numeric matrix (samples x features)
#           metadata    -- data.frame with Sample and Subtype columns
#           output_file -- output PDF path (default "tSNE_plot.pdf")
#           perplexity  -- t-SNE perplexity (default 8)
#           seed        -- random seed (default 123)
#   Output: ggplot object; PDF saved to disk
# ---------------------------------------------------------------------------

plot_tsne_pdf <- function(mat, metadata, output_file = "tSNE_plot.pdf",
    perplexity = 8, seed = 123) {
    set.seed(seed)
    tsne_res <- Rtsne::Rtsne(scale(mat), perplexity = perplexity)
    tsne_df <- as.data.frame(tsne_res$Y)
    colnames(tsne_df) <- c("tSNE1", "tSNE2")
    tsne_df$Sample <- rownames(mat)
    colnames(metadata)[1:2] <- c("Sample", "Subtype")
    tsne_df <- merge(tsne_df, metadata, by = "Sample")
    p <- ggplot2::ggplot(tsne_df,
        ggplot2::aes(x = tSNE1, y = tSNE2, color = Subtype)) +
        ggplot2::geom_point(size = 3) +
        ggplot2::theme_light() +
        ggplot2::ggtitle("t-SNE Plot") +
        ggplot2::scale_colour_manual(
            values = c("#DDCC77", "#0072B2", "#D55E00")) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
    ggplot2::ggsave(filename = output_file, plot = p,
        width = 6, height = 5)
    return(p)
}
