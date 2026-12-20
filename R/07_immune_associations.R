read_signatures <- function(path) {
    sets <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
    labels <- vapply(sets, function(x) trimws(x[1L]), "")
    stopifnot(!anyDuplicated(labels), all(nzchar(labels)))
    setNames(lapply(sets, function(x) {
        x <- trimws(x[-1L])
        unique(x[nzchar(x) & x != "NA"])
    }), labels)
}

ssgsea_ranking <- function(x) {
    ranks <- as.integer(rank(x, ties.method = "average"))
    order_index <- order(ranks, decreasing = TRUE, method = "radix")
    distance <- integer(length(ranks))
    distance[order_index] <- rev(seq_along(ranks))
    list(distance = distance, weight = ranks^.25)
}

ssgsea_score <- function(ranking, members) {
    n <- length(ranking$distance)
    weight <- ranking$weight[members]
    distance <- ranking$distance[members]
    sum(weight * distance) / sum(weight) -
        (n * (n + 1) / 2 - sum(distance)) / (n - length(members))
}

immune_signatures <- function(expression, candidates, markers) {
    stopifnot(!anyDuplicated(rownames(expression)))
    variance <- apply(expression, 2L, var)
    keep <- colSums(!is.finite(expression)) == 0 & is.finite(variance) & variance > 0
    expression <- expression[, keep, drop = FALSE]
    candidate <- symbol_columns(candidates, colnames(expression))
    stopifnot(!anyNA(candidate), !anyDuplicated(candidate))
    mapping <- lapply(markers, symbol_columns, columns = colnames(expression))
    members <- lapply(mapping, function(index) unique(unname(index[!is.na(index)])))
    stopifnot(all(lengths(members) > 0L & lengths(members) < ncol(expression)))
    ranks <- lapply(seq_len(nrow(expression)), function(i) ssgsea_ranking(expression[i, ]))
    score <- function(genes) vapply(ranks, ssgsea_score, numeric(1L), members = genes)
    scores <- vapply(members, score, numeric(nrow(expression)))
    rownames(scores) <- rownames(expression)
    range_scores <- diff(range(scores))
    stopifnot(range_scores > 0)
    scores <- scores / range_scores
    result <- do.call(rbind, lapply(names(candidate), function(gene) {
        index <- candidate[[gene]]
        do.call(rbind, lapply(names(members), function(signature) {
            current <- members[[signature]]
            self <- index %in% current
            current <- setdiff(current, index)
            s <- if (self && length(current)) score(current) else scores[, signature]
            if (length(current) == 0L || sd(s) == 0) {
                rho <- p <- NA_real_
            } else {
                test <- cor.test(expression[, index], s, method = "spearman", exact = FALSE)
                rho <- unname(test$estimate)
                p <- test$p.value
            }
            data.frame(candidate_gene = gene, immune_signature = signature,
                       candidate_removed_from_signature = self, n = length(s), rho, p)
        }))
    }))
    valid <- is.finite(result$p)
    result$bh_q <- NA_real_
    result$bh_q[valid] <- p.adjust(result$p[valid], "BH")
    list(scores = scores, correlations = result, marker_map = mapping)
}

# Supply the complete tumour-specimen matrix and the five-category gene list.
# A gene pair is tested once, even if it appears in multiple categories.
immune_regulatory_genes <- function(expression, candidates, regulators) {
    families <- split(regulators$category, regulators$gene)
    regulators <- symbol_columns(names(families), colnames(expression))
    regulators <- regulators[!is.na(regulators)]
    candidates <- symbol_columns(candidates, colnames(expression))
    stopifnot(!anyNA(candidates), !anyDuplicated(candidates), !anyDuplicated(regulators))
    x <- expression[, candidates, drop = FALSE]
    y <- expression[, regulators, drop = FALSE]
    r <- cor(y, x, method = "pearson", use = "pairwise.complete.obs")
    n <- crossprod(is.finite(y), is.finite(x))
    p <- 2 * pt(-abs(r) * sqrt((n - 2) / (1 - r^2)), df = n - 2)
    pairs <- expand.grid(regulatory_gene = names(regulators), candidate_gene = names(candidates),
                         stringsAsFactors = FALSE)
    a <- regulators[pairs$regulatory_gene]
    b <- candidates[pairs$candidate_gene]
    key <- paste(pmin(a, b), pmax(a, b))
    keep <- a != b & !duplicated(key) & is.finite(p)
    pairs$pearson_r <- as.vector(r)
    pairs$nominal_p <- as.vector(p)
    pairs$n <- as.vector(n)
    pairs <- pairs[keep, ]
    pairs$bh_q <- p.adjust(pairs$nominal_p, "BH")
    pairs$categories <- vapply(families[pairs$regulatory_gene], function(x) {
        paste(sort(unique(x)), collapse = ";")
    }, "")
    pairs[order(pairs$bh_q, pairs$nominal_p), ]
}
