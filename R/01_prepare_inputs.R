# Input matrices are features by cells. Prior rows contain miRNA and mRNA IDs.
prepare_hcccer <- function(mrna, mirna, prior, detected = 16L) {
    stopifnot(is.matrix(mrna), is.matrix(mirna), is.numeric(mrna), is.numeric(mirna),
              ncol(mrna) >= 2L, ncol(mrna) <= 32L,
              !is.null(rownames(mrna)), !is.null(rownames(mirna)),
              !is.null(colnames(mrna)), !is.null(colnames(mirna)),
              !anyDuplicated(rownames(mrna)), !anyDuplicated(rownames(mirna)),
              !anyDuplicated(colnames(mrna)), !anyDuplicated(colnames(mirna)),
              setequal(colnames(mrna), colnames(mirna)),
              all(is.finite(mrna) & mrna >= 0), all(is.finite(mirna) & mirna >= 0),
              detected >= 1L, detected <= ncol(mrna),
              all(c("mirna", "gene") %in% names(prior)))
    mirna <- mirna[, colnames(mrna), drop = FALSE]
    mrna <- mrna[rowSums(mrna > 0) >= detected, , drop = FALSE]
    mirna <- mirna[rowSums(mirna > 0) >= detected, , drop = FALSE]
    prior <- unique(data.frame(mirna = trimws(prior$mirna), gene = trimws(prior$gene)))
    prior <- prior[prior$gene %in% rownames(mrna) & prior$mirna %in% rownames(mirna), ]
    genes <- unique(prior$gene)
    regulators <- rownames(mirna)[rownames(mirna) %in% prior$mirna]
    stopifnot(length(genes) >= 2L, length(regulators) >= 1L)
    targets <- matrix(0, length(genes), length(regulators), dimnames = list(genes, regulators))
    targets[cbind(match(prior$gene, genes), match(prior$mirna, regulators))] <- 1
    list(mrna = mrna[genes, , drop = FALSE], mirna = mirna[regulators, , drop = FALSE],
         targets = targets)
}

normalize_hcccer_counts <- function(mrna, mirna, exon_bp) {
    stopifnot(!is.null(names(exon_bp)), !anyDuplicated(names(exon_bp)),
              all(is.finite(mrna) & mrna >= 0), all(is.finite(mirna) & mirna >= 0))
    lengths <- exon_bp[rownames(mrna)]
    stopifnot(length(lengths) == nrow(mrna), all(is.finite(lengths) & lengths > 0),
              all(colSums(mrna) > 0), all(colSums(mirna) > 0))
    rpkm <- sweep(sweep(mrna, 2L, colSums(mrna), "/"), 1L, lengths, "/") * 1e9
    rpm <- sweep(mirna, 2L, colSums(mirna), "/") * 1e6
    list(mrna = log2(rpkm + 1), mirna = log2(rpm + 1))
}

prepare_hcccer_archive <- function(mrna_file, mirna_file, prior_file) {
    archived <- new.env(parent = emptyenv())
    load(mrna_file, envir = archived)
    load(mirna_file, envir = archived)
    load(prior_file, envir = archived)
    prior <- data.frame(mirna = archived$cbind_two_RNA[, 1L],
                        gene = archived$cbind_two_RNA[, 2L])
    prepare_hcccer(t(as.matrix(archived$cell_HCC_mRNA)),
                   t(as.matrix(archived$cell_HCC_miRNA)), prior)
}
