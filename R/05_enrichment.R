# Frozen annotations use columns database, term_id, term and gene. Supply
# the database-wide annotation snapshot for default-background calculations.
degree_enrichment <- function(genes, tested, annotation, database,
                              background = c("study", "database"), min_size = 10L, max_size = 500L) {
    background <- match.arg(background)
    stopifnot(all(genes %in% tested))
    annotation <- unique(annotation[annotation$database == database, c("term_id", "term", "gene")])
    universe <- unique(annotation$gene)
    if (background == "study") universe <- intersect(tested, universe)
    foreground <- intersect(genes, universe)
    stopifnot(length(foreground) > 0L)
    term_genes <- split(annotation$gene, annotation$term_id)
    term_genes <- lapply(term_genes, intersect, y = universe)
    size <- lengths(term_genes)
    term_genes <- term_genes[size >= min_size & size <= max_size]
    overlap <- lapply(term_genes, intersect, y = foreground)
    # enrichGO/enrichKEGG include only terms reached by the foreground.
    if (background == "database") overlap <- overlap[lengths(overlap) > 0L]
    size <- lengths(term_genes)[names(overlap)]
    hits <- lengths(overlap)
    ids <- names(overlap)
    n <- length(universe)
    k <- length(foreground)
    p <- phyper(hits - 1L, size, n - size, k, lower.tail = FALSE)
    result <- data.frame(database, background, term_id = ids,
                         term = annotation$term[match(ids, annotation$term_id)],
                         background_size = n, selected_annotated = k, term_size = size,
                         hits = hits, fold_enrichment = (hits / k) / (size / n),
                         p = p, q = p.adjust(p, "BH"),
                         hit_genes = vapply(overlap, function(g) paste(sort(g), collapse = "/"), ""),
                         row.names = NULL)
    result[order(result$q, result$p, result$term_id), ]
}

# Original default GO Biological Process background used for Figure 4c.
default_go_bp <- function(genes, orgdb) {
    ids <- clusterProfiler::bitr(unique(genes), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb)
    fit <- clusterProfiler::enrichGO(gene = unique(ids$ENTREZID), OrgDb = orgdb, keyType = "ENTREZID",
        ont = "BP", pAdjustMethod = "BH", pvalueCutoff = .05, qvalueCutoff = .05,
        minGSSize = 10, maxGSSize = 500, readable = TRUE)
    as.data.frame(fit)
}

# KEGG default-background analysis using the archived human gene-to-pathway
# memberships. Links and names are the two frozen KEGG REST tables.
default_kegg <- function(genes, orgdb, links, pathways) {
    ids <- clusterProfiler::bitr(unique(genes), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb)
    membership <- unique(data.frame(term = sub("^path:", "", links[[2L]]),
                                    gene = sub("^hsa:", "", links[[1L]])))
    labels <- data.frame(term = sub("^path:", "", pathways[[1L]]),
                         label = sub(" - Homo sapiens \\(human\\)$", "", pathways[[2L]]))
    fit <- clusterProfiler::enricher(gene = unique(ids$ENTREZID), TERM2GENE = membership,
        TERM2NAME = labels, pAdjustMethod = "BH", pvalueCutoff = .05, qvalueCutoff = .20,
        minGSSize = 10, maxGSSize = 500)
    as.data.frame(fit)
}
