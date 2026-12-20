degree_and_dark_genes <- function(raw_degree, mrna, groups) {
    stopifnot(length(unique(groups)) == 2L, !is.null(names(groups)),
              all(colnames(raw_degree) %in% names(groups)), all(colSums(raw_degree) > 0))
    groups <- factor(groups[colnames(raw_degree)], levels = c(1L, 2L))
    keep <- rowSums(raw_degree) > 0
    relative <- sweep(raw_degree[keep, , drop = FALSE], 2L, colSums(raw_degree), "/")
    scaled <- scaled_network_degree(raw_degree)[keep, , drop = FALSE]
    log_expression <- mrna[rownames(relative), colnames(relative), drop = FALSE]
    stopifnot(!anyNA(groups), all(is.finite(log_expression)))
    design <- model.matrix(~ groups)
    moderated <- function(x) {
        fit <- limma::eBayes(limma::lmFit(x, design))
        p <- fit$p.value[, 2L]
        list(t = fit$t[, 2L], p = p, q = p.adjust(p, "BH"))
    }
    means <- function(x, group) rowMeans(x[, groups == group, drop = FALSE])
    log_ratio <- function(x, base) {
        a <- means(x, 1L)
        b <- means(x, 2L)
        result <- (log(b) - log(a)) / log(base)
        result[a == 0 & b == 0] <- 0
        result
    }
    scaled_test <- moderated(scaled)
    difference <- means(scaled, 1L) - means(scaled, 2L)
    degree <- data.frame(gene = rownames(relative), mean_degree_A_minus_B = difference,
                         p = scaled_test$p, q = scaled_test$q)
    degree$selected <- with(degree, is.finite(q) & q < .05 & abs(mean_degree_A_minus_B) > 1)

    degree_test <- moderated(relative)
    expr_test <- moderated(log_expression)
    dark <- data.frame(gene = rownames(relative), degree_log10FC = log_ratio(relative, 10),
                       degree_moderated_t = degree_test$t, degree_q = degree_test$q,
                       expression_log2FC = log_ratio(2^log_expression - 1, 2),
                       expression_moderated_t = expr_test$t, expression_q = expr_test$q)
    dark$selected <- with(dark, is.finite(degree_q) & is.finite(expression_q) &
        degree_q <= .05 & abs(degree_log10FC) >= .3 & expression_q > .05 & abs(expression_log2FC) < 1)
    list(differential = degree, dark_screen = dark, candidates = dark[dark$selected, , drop = FALSE])
}
