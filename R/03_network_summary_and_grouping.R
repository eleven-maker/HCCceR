summarize_networks <- function(network_dir, top_hubs = 1000L) {
    info <- readRDS(file.path(network_dir, "index.rds"))
    m <- length(info$genes)
    n <- length(info$cells)
    degree <- matrix(0L, m, n, dimnames = list(info$genes, info$cells))
    edge_keys <- vector("list", n)
    for (k in seq_len(n)) {
        d <- readRDS(file.path(network_dir, sprintf("cell_%02d.rds", k)))
        stopifnot(all(d$i < d$j), nrow(d) == info$edge_counts[k])
        edge_keys[[k]] <- (d$i - 1L) * (2L * m - d$i) / 2L + d$j - d$i
        stopifnot(!anyDuplicated(edge_keys[[k]]))
        degree[, k] <- tabulate(c(d$i, d$j), nbins = m)
    }
    recurrences <- tabulate(unlist(edge_keys, use.names = FALSE), nbins = choose(m, 2))
    frequencies <- tabulate(recurrences, nbins = n)
    names(frequencies) <- seq_len(n)
    conserved_key <- which(recurrences >= 29L)
    offsets <- (seq_len(m) - 1) * (2 * m - seq_len(m)) / 2
    first <- findInterval(conserved_key - 1, offsets)
    second <- conserved_key - offsets[first] + first
    conserved_pairs <- data.frame(gene1 = info$genes[first], gene2 = info$genes[second],
                                  cells = recurrences[conserved_key])
    hubs <- lapply(seq_len(n), function(k) {
        top <- order(-degree[, k], info$genes, method = "radix")
        head(top[degree[top, k] > 0], top_hubs)
    })
    intersection_sizes <- function(sets) {
        mat <- diag(lengths(sets), nrow = n, ncol = n)
        for (i in seq_len(n - 1L)) for (j in seq.int(i + 1L, n)) {
            count <- length(intersect(sets[[i]], sets[[j]]))
            mat[i, j] <- mat[j, i] <- count
        }
        dimnames(mat) <- list(info$cells, info$cells)
        mat
    }
    overlap <- function(counts) {
        smaller <- outer(diag(counts), diag(counts), pmin)
        value <- counts / pmax(smaller, 1)
        diag(value) <- 1
        value
    }
    edge_intersections <- intersection_sizes(edge_keys)
    totals <- lengths(edge_keys)
    jaccard <- edge_intersections / pmax(outer(totals, totals, "+") - edge_intersections, 1)
    diag(jaccard) <- 1
    list(raw_degree = degree,
         counts = data.frame(cell = info$cells, edges = totals, active_nodes = colSums(degree > 0L)),
         overlap = overlap(edge_intersections), jaccard = jaccard,
         hub_overlap = overlap(intersection_sizes(hubs)), edge_frequency = frequencies,
         conserved_pairs = conserved_pairs,
         recurrence_classes = c(cell_restricted = frequencies[1L],
             intermediate = sum(frequencies[seq_along(frequencies) %in% 2:28]),
             conserved = sum(frequencies[seq_along(frequencies) >= 29L])))
}

complete_partition <- function(distance, k) {
    groups <- stats::cutree(hclust(distance, method = "complete"), k)
    ordered <- order(-as.integer(table(groups)), as.integer(names(table(groups))))
    setNames(match(groups, ordered), names(groups))
}

window_partitions <- function(summaries, k_values = c(2L, 3L)) {
    do.call(rbind, lapply(names(summaries), function(window) {
        distance <- as.dist(1 - summaries[[window]]$overlap)
        do.call(rbind, lapply(k_values, function(k) {
            groups <- complete_partition(distance, k)
            data.frame(window = as.numeric(window), k = k,
                       sizes = paste(as.integer(table(groups)), collapse = "/"),
                       silhouette = mean(cluster::silhouette(groups, distance)[, "sil_width"]))
        }))
    }))
}

adjusted_rand <- function(a, b) {
    cross <- table(a, b)
    if (identical(unname(as.integer(factor(a))), unname(as.integer(factor(b))))) return(1)
    pairs <- choose(sum(cross), 2)
    sum_a <- sum(choose(rowSums(cross), 2))
    sum_b <- sum(choose(colSums(cross), 2))
    expected <- sum_a * sum_b / pairs
    (sum(choose(cross, 2)) - expected) / ((sum_a + sum_b) / 2 - expected)
}

scaled_network_degree <- function(raw) {
    relative <- sweep(raw, 2L, pmax(colSums(raw), 1), "/")
    relative * mean(colSums(raw > 0))^2 / 2000
}

grouping_analysis <- function(summary, inputs, k = 2L, permutations = 999L, seed = 123L) {
    cells <- colnames(summary$raw_degree)
    groups <- complete_partition(as.dist(1 - summary$overlap), k)
    x <- rbind(inputs$mrna[, cells, drop = FALSE], inputs$mirna[, cells, drop = FALSE])
    variable <- function(x) apply(x, 1L, var) > 0
    distance_for <- function(x) dist(scale(t(x[variable(x), , drop = FALSE])))
    expr_groups <- complete_partition(distance_for(x), k)
    genes <- intersect(rownames(inputs$mrna), rownames(summary$raw_degree)[rowSums(summary$raw_degree) > 0])
    degree <- scaled_network_degree(summary$raw_degree)
    distances <- list(expression = distance_for(inputs$mrna[genes, cells, drop = FALSE]),
                      degree = distance_for(degree[genes, cells, drop = FALSE]))
    set.seed(seed)
    ordination <- lapply(distances, function(distance) {
        fit <- cmdscale(distance, k = 2, eig = TRUE)
        metadata <- data.frame(group = factor(groups), row.names = cells)
        test <- vegan::adonis2(distance ~ group, data = metadata, permutations = permutations)
        list(points = fit$points, eigenvalues = fit$eig, permanova = test)
    })
    list(groups = groups, expression_groups = expr_groups,
         ari = adjusted_rand(groups, expr_groups), ordination = ordination)
}
