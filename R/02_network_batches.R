# Batch implementation of the same calculation for a full network.
# Two 16-bit masks encode the neighbourhoods of up to 32 cells and allow
# intersections and sizes to be computed for many pairs at once in base R.
pop16 <- local({
    table <- 0L
    for (bit in seq_len(16L)) table <- c(table, table + 1L)
    function(lo, hi) table[lo + 1L] + table[hi + 1L]
})

pack_neighbourhoods <- function(expression, window) {
    n <- ncol(expression)
    low <- seq_len(min(16L, n))
    high <- setdiff(seq_len(n), low)
    packed <- vapply(seq_len(nrow(expression)), function(gene) {
        b <- neighbourhoods(expression[gene, ], window)
        c(crossprod(2^(seq_along(low) - 1L), b[low, , drop = FALSE]),
          if (length(high)) crossprod(2^(seq_along(high) - 1L), b[high, , drop = FALSE]) else integer(n),
          colSums(b))
    }, numeric(3L * n))
    list(lo = t(matrix(as.integer(packed[seq_len(n), ]), n)),
         hi = t(matrix(as.integer(packed[n + seq_len(n), ]), n)),
         size = t(matrix(as.integer(packed[2L * n + seq_len(n), ]), n)))
}

network_context <- function(inputs, window = 1) {
    stopifnot(length(window) == 1L, is.finite(window), window > 0)
    list(x = pack_neighbourhoods(inputs$mrna, window),
         z = pack_neighbourhoods(inputs$mirna, window),
         target = inputs$targets, target_count = rowSums(inputs$targets),
         genes = rownames(inputs$mrna), cells = colnames(inputs$mrna))
}

pair_prior <- function(ctx, i, j, shared) {
    q <- ncol(ctx$target)
    p <- phyper(shared - 1L, ctx$target_count[j], q - ctx$target_count[j],
                ctx$target_count[i], lower.tail = FALSE)
    p[shared == 0L] <- 1
    p
}

pair_blocks <- function(ctx, rows = 128L, cutoff = 0.05) {
    m <- nrow(ctx$target)
    q <- ncol(ctx$target)
    counts <- rep(0:q, each = q + 1L)
    shared <- rep(0:q, q + 1L)
    # Minimum significant overlap for any two prior degrees.
    min_shared <- matrix(q + 1L, q + 1L, q + 1L)
    for (d in 0:q) {
        p <- phyper(shared - 1L, counts, q - counts, d, lower.tail = FALSE)
        min_shared[d + 1L, ] <- vapply(split(shared[p < cutoff & shared > 0],
            factor(counts[p < cutoff & shared > 0], levels = 0:q)),
            function(k) min(c(k, q + 1L)), 0L)
    }
    lapply(split(seq_len(m - 1L), (seq_len(m - 1L) - 1L) %/% rows), function(i) {
        j <- seq.int(i[1L] + 1L, m)
        shared <- tcrossprod(ctx$target[i, , drop = FALSE], ctx$target[j, , drop = FALSE])
        pass <- shared >= min_shared[ctx$target_count[i] + 1L, ctx$target_count[j] + 1L, drop = FALSE]
        selected <- which(pass & outer(i, j, "<"), arr.ind = TRUE)
        cbind(i = i[selected[, 1L]], j = j[selected[, 2L]],
              shared = as.integer(shared[selected]))
    })
}

cell_context <- function(ctx, k) {
    xlo <- ctx$x$lo[, k]
    xhi <- ctx$x$hi[, k]
    n <- length(ctx$cells)
    zlo <- ctx$z$lo[, k]
    zhi <- ctx$z$hi[, k]
    sz <- ctx$z$size[, k]
    xzlo <- outer(xlo, zlo, bitwAnd)
    xzhi <- outer(xhi, zhi, bitwAnd)
    xz <- matrix(pop16(xzlo, xzhi), nrow(ctx$target))
    valid <- xz > 0 & sweep(xz, 2L, sz, "<")
    # A pair has an undefined conditional statistic if either endpoint has
    # an invalid marginal for a regulator targeting both endpoints.
    regulators <- split(seq_along(sz), (seq_along(sz) - 1L) %/% 16L)
    masks <- lapply(regulators, function(z) {
        weights <- 2^(seq_along(z) - 1L)
        list(target = as.integer(ctx$target[, z, drop = FALSE] %*% weights),
             invalid = as.integer((ctx$target[, z, drop = FALSE] *
                                   !valid[, z, drop = FALSE]) %*% weights))
    })
    list(lo = xlo, hi = xhi, size = as.double(ctx$x$size[, k]), n = n,
         zlo = zlo, zhi = zhi, sz = sz, xz = xz, masks = masks)
}

score_cell_pairs <- function(ctx, cell, pairs, cutoff = 0.05, retained_only = FALSE) {
    i <- pairs[, "i"]
    j <- pairs[, "j"]
    shared <- pairs[, "shared"]
    bothlo <- bitwAnd(cell$lo[i], cell$lo[j])
    bothhi <- bitwAnd(cell$hi[i], cell$hi[j])
    sx <- cell$size[i]
    sy <- cell$size[j]
    n <- cell$n
    unconditional <- (n * pop16(bothlo, bothhi) - sx * sy) /
        sqrt(sx * sy * (n - sx) * (n - sy) / (n - 1L) + .Machine$double.eps)
    p2 <- pnorm(-unconditional)
    evaluate <- which(shared > 0L & (!retained_only | p2 < cutoff))
    for (mask in cell$masks) {
        a <- i[evaluate]
        b <- j[evaluate]
        invalid <- bitwOr(bitwAnd(mask$invalid[a], mask$target[b]),
                          bitwAnd(mask$target[a], mask$invalid[b]))
        evaluate <- evaluate[invalid == 0L]
    }
    a <- i[evaluate]
    b <- j[evaluate]
    alo <- bothlo[evaluate]
    ahi <- bothhi[evaluate]
    sum_conditional <- numeric(length(evaluate))
    for (z in seq_along(cell$sz)) {
        selected <- which(ctx$target[a, z] != 0 & ctx$target[b, z] != 0)
        sxz <- as.double(cell$xz[a[selected], z])
        syz <- as.double(cell$xz[b[selected], z])
        sz <- cell$sz[z]
        sxyz <- pop16(bitwAnd(alo[selected], cell$zlo[z]), bitwAnd(ahi[selected], cell$zhi[z]))
        sum_conditional[selected] <- sum_conditional[selected] +
            (sz * sxyz - sxz * syz) / sqrt(sxz * syz * (sz - sxz) * (sz - syz) / (sz - 1L))
    }
    conditional <- rep(NA_real_, length(i))
    conditional[evaluate] <- sum_conditional / shared[evaluate]
    p3 <- pnorm(-abs(unconditional - conditional))
    keep <- if (retained_only) which(p2 < cutoff & !is.na(p3) & p3 < cutoff) else seq_along(i)
    data.frame(i = i[keep], j = j[keep], shared = shared[keep],
               p1 = pair_prior(ctx, i[keep], j[keep], shared[keep]),
               p2 = p2[keep], p3 = p3[keep], M6 = unconditional[keep], M7 = conditional[keep])
}
