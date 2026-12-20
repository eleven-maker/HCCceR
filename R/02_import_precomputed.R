# Convert the corrected window-1.0 archive to the edge tables consumed by
# summarize_networks(). Cell indices follow network_inputs.rds.
import_primary_network <- function(archive_file, inputs, output) {
    archive <- new.env(parent = emptyenv())
    load(archive_file, envir = archive)
    edges <- archive$SceneceRInt
    genes <- rownames(inputs$mrna)
    cells <- colnames(inputs$mrna)
    columns <- c("sponge_1", "sponge_2", "#shared miRNAs", "p.value of shared miRNAs",
                 "p.value of sample-specific positive correlation",
                 "p.value of sample-specific sensitivity correlation", "cell index")
    if (!is.matrix(edges) || !identical(colnames(edges), columns) ||
        nrow(edges) != 26469074L || length(cells) != 32L || length(genes) != 7322L) {
        stop("Use the corrected window-1.0 archive and its matching network_inputs.rds.")
    }
    cell_id <- as.integer(edges[, "cell index"])
    stopifnot(!anyNA(cell_id), identical(sort(unique(cell_id)), seq_along(cells)))
    rows <- split(seq_along(cell_id), cell_id)
    dir.create(output, recursive = TRUE, showWarnings = FALSE)

    for (k in seq_along(cells)) {
        cell_edges <- edges[rows[[k]], , drop = FALSE]
        left <- match(cell_edges[, "sponge_1"], genes)
        right <- match(cell_edges[, "sponge_2"], genes)
        stopifnot(!anyNA(left), !anyNA(right), all(left != right))
        result <- data.frame(i = pmin(left, right), j = pmax(left, right),
                             shared = as.integer(cell_edges[, 3L]),
                             p1 = as.numeric(cell_edges[, 4L]),
                             p2 = as.numeric(cell_edges[, 5L]),
                             p3 = as.numeric(cell_edges[, 6L]))
        stopifnot(all(result$shared > 0), all(result$p1 < 0.05),
                  all(result$p2 < 0.05), all(result$p3 < 0.05))
        saveRDS(result, file.path(output, sprintf("cell_%02d.rds", k)), compress = FALSE)
        message(cells[k], "  ", nrow(result), " edges")
    }

    index <- list(genes = genes, cells = cells, window = 1, cutoff = 0.05,
                  edge_counts = lengths(rows))
    saveRDS(index, file.path(output, "index.rds"))
    invisible(index)
}
