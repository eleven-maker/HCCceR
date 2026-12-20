# Adapted from the author's Scene.R and c-CSN (Li et al., 2021;
# doi:10.1016/j.gpb.2020.05.005). Keep the conditional marginals and overlap
# within the same miRNA neighbourhood in Equations (7)-(9).

neighbourhoods <- function(x, window) {
    n <- length(x)
    order_x <- order(x, method = "radix")
    sorted <- x[order_x]
    zero <- sum(x == 0)
    h <- round(window * sqrt(n - zero) + .Machine$double.eps)
    groups <- rle(sorted)$lengths
    end <- cumsum(groups)
    start <- end - groups + 1L
    collapsed <- end - start >= h
    lower <- sorted[ifelse(collapsed, start, pmax(if (zero > h) zero + 1L else 1L, start - h))]
    upper <- sorted[ifelse(collapsed, end, pmin(n, end + h))]
    group <- integer(n)
    group[order_x] <- rep(seq_along(groups), groups)
    outer(x, lower[group], ">=") & outer(x, upper[group], "<=")
}

# Readable pair calculation in the form used in the original Scene.R.
# gx and gy are expression vectors for the same cells. Each column of gz
# is one measured miRNA shared by the two mRNAs.
ccsn_edge <- function(gx, gy, boxsize = 1, gz = NULL) {
    n <- length(gx)
    stopifnot(n >= 2L, length(gy) == n)
    bx <- neighbourhoods(gx, boxsize)
    by <- neighbourhoods(gy, boxsize)
    bxy <- bx & by
    if (is.null(gz)) {
        sx <- colSums(bx)
        sy <- colSums(by)
        sxy <- colSums(bxy)
        return((n * sxy - sx * sy) /
                   sqrt(sx * sy * (n - sx) * (n - sy) / (n - 1L) + .Machine$double.eps))
    }
    gz <- as.matrix(gz)
    stopifnot(nrow(gz) == n, ncol(gz) > 0L)
    conditional <- vapply(seq_len(ncol(gz)), function(z) {
        bz <- neighbourhoods(gz[, z], boxsize)
        sz <- colSums(bz)
        sxz <- colSums(bx & bz)
        syz <- colSums(by & bz)
        sxyz <- colSums(bxy & bz)
        valid <- sz > 1L & sxz > 0 & syz > 0 & sxz < sz & syz < sz
        rho <- rep(NA_real_, n)
        size <- sz[valid]
        ax <- sxz[valid]
        ay <- syz[valid]
        rho[valid] <- (size * sxyz[valid] - ax * ay) /
            sqrt(ax * ay * (size - ax) * (size - ay) / (size - 1L))
        rho
    }, numeric(n))
    # rowMeans propagates NA if any shared-miRNA statistic is undefined.
    rowMeans(conditional)
}

scene_pair <- function(inputs, gene_x, gene_y, boxsize = 1, pvaluecutoff = .05) {
    x <- inputs$targets[gene_x, ] > 0
    y <- inputs$targets[gene_y, ] > 0
    shared <- x & y
    p1 <- phyper(sum(shared) - 1L, sum(y), length(y) - sum(y), sum(x), lower.tail = FALSE)
    gx <- inputs$mrna[gene_x, ]
    gy <- inputs$mrna[gene_y, ]
    m6 <- ccsn_edge(gx, gy, boxsize)
    m7 <- if (any(shared)) ccsn_edge(gx, gy, boxsize, t(inputs$mirna[shared, , drop = FALSE])) else
        rep(NA_real_, length(gx))
    p2 <- pnorm(-m6)
    p3 <- pnorm(-abs(m6 - m7))
    data.frame(cell = colnames(inputs$mrna), p1, p2, p3, M6 = m6, M7 = m7,
               retained = p1 < pvaluecutoff & p2 < pvaluecutoff & !is.na(p3) & p3 < pvaluecutoff)
}

# RStudio entry point. Save one RDS edge table per focal cell and the ID order.
Scene <- function(inputs, output, boxsize = 1, pvaluecutoff = 0.05, block_rows = 128L) {
    stopifnot(block_rows >= 1L, pvaluecutoff > 0, pvaluecutoff < 1)
    ctx <- network_context(inputs, boxsize)
    blocks <- pair_blocks(ctx, block_rows, pvaluecutoff)
    dir.create(output, recursive = TRUE, showWarnings = FALSE)
    n_edges <- integer(length(ctx$cells))
    for (k in seq_along(ctx$cells)) {
        cell <- cell_context(ctx, k)
        edges <- do.call(rbind, lapply(blocks, function(pairs) {
            score_cell_pairs(ctx, cell, pairs, pvaluecutoff, retained_only = TRUE)
        }))
        stopifnot(all(edges$p1 < pvaluecutoff))
        saveRDS(edges, file.path(output, sprintf("cell_%02d.rds", k)), compress = FALSE)
        n_edges[k] <- nrow(edges)
        message(ctx$cells[k], "  ", n_edges[k], " edges")
    }
    index <- list(genes = ctx$genes, cells = ctx$cells, window = boxsize,
                  cutoff = pvaluecutoff, prior_screened_pairs = sum(vapply(blocks, nrow, 0L)),
                  edge_counts = n_edges)
    saveRDS(index, file.path(output, "index.rds"))
    invisible(index)
}
