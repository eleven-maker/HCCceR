# R plotting entry points for Figures 2-6. Labels and panels follow the
# manuscript; Figure 1 is the author's workflow illustration.
figure_theme <- function() {
    ggplot2::theme_bw(base_family = "Arial", base_size = 9) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                       legend.position = "bottom", plot.tag = ggplot2::element_text(face = "bold"))
}

write_figure <- function(plot, output, width = 183 / 25.4, height = 6) {
    dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
    tiff_file <- tempfile(fileext = ".tif")
    on.exit(unlink(tiff_file))
    ggplot2::ggsave(paste0(output, ".pdf"), plot, width = width, height = height,
                    device = grDevices::cairo_pdf, bg = "white")
    ggplot2::ggsave(tiff_file, plot, width = width, height = height,
                    dpi = 300, compression = "lzw", bg = "white")
    stopifnot(file.copy(tiff_file, paste0(output, ".tif"), overwrite = TRUE))
}

plot_networks <- function(network, output) {
    similarity <- function(x, title) {
        d <- as.data.frame(as.table(x), stringsAsFactors = FALSE)
        d$row <- match(d$Var1, rownames(x))
        d$column <- match(d$Var2, colnames(x))
        ggplot2::ggplot(d[d$row <= d$column, ], ggplot2::aes(column, row, fill = Freq)) +
            ggplot2::geom_tile() + ggplot2::scale_y_reverse() + ggplot2::coord_equal() +
            ggplot2::scale_fill_gradient(low = "#FDF7F0", high = "#823B39", limits = c(0, 1)) +
            ggplot2::labs(x = "Cell", y = "Cell", title = title, fill = "Overlap") + figure_theme()
    }
    a <- similarity(network$overlap, "Candidate edges")
    b <- similarity(network$hub_overlap, "Top 1,000 hub genes")
    rec <- data.frame(class = c("Cell-\nrestricted", "Intermediate", "Conserved"),
                      count = unname(network$recurrence_classes))
    rec$class <- factor(rec$class, levels = rec$class)
    c <- ggplot2::ggplot(rec, ggplot2::aes(class, count)) +
        ggplot2::geom_col(fill = "#CF7369", width = .65) +
        ggplot2::scale_y_log10() + ggplot2::labs(x = NULL, y = "Distinct pairs") + figure_theme()
    d <- transform(network$conserved_pairs, pair = paste(gene1, gene2, sep = "\u2013"))
    d <- ggplot2::ggplot(d, ggplot2::aes(cells, pair)) +
        ggplot2::geom_col(fill = "#CF7369", width = .65) +
        ggplot2::scale_x_continuous(limits = c(0, 32)) +
        ggplot2::labs(x = "Cells", y = NULL, title = "Conserved pairs") + figure_theme()
    figure <- patchwork::wrap_plots(a, b, c, d, ncol = 2) +
        patchwork::plot_annotation(tag_levels = "a")
    write_figure(figure, output)
}

plot_groups <- function(network, grouping, output) {
    labels <- paste("Group", grouping$groups)
    cells <- names(grouping$groups)
    palette <- c("Group 1" = "#C0392B", "Group 2" = "#2E6DA4")
    clustering <- hclust(as.dist(1 - network$overlap), method = "complete")
    clustering$labels <- as.character(seq_along(cells))
    tree <- ggdendro::dendro_data(as.dendrogram(clustering), type = "rectangle")
    a <- ggplot2::ggplot(ggdendro::segment(tree), ggplot2::aes(x, y, xend = xend, yend = yend)) +
        ggplot2::geom_segment(linewidth = .3) +
        ggplot2::scale_x_continuous(breaks = tree$labels$x, labels = tree$labels$label) +
        ggplot2::labs(x = "Cell", y = "Dissimilarity") + figure_theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
    d <- data.frame(cell = factor(rep(seq_along(cells), each = nrow(network$raw_degree)),
                                  levels = seq_along(cells)),
                    degree = as.vector(network$raw_degree),
                    group = rep(labels, each = nrow(network$raw_degree)))
    b <- ggplot2::ggplot(d, ggplot2::aes(cell, degree, fill = group)) +
        ggplot2::geom_boxplot(outlier.size = .18, linewidth = .25) +
        ggplot2::scale_fill_manual(values = palette) +
        ggplot2::labs(x = "Cell", y = "Raw gene degree", fill = NULL) + figure_theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
    pcoa <- function(result, title) {
        points <- data.frame(x = result$points[, 1L], y = result$points[, 2L], group = labels)
        fraction <- result$eigenvalues[1:2] / sum(result$eigenvalues[result$eigenvalues > 0])
        test <- result$permanova
        ggplot2::ggplot(points, ggplot2::aes(x, y, colour = group)) +
            ggplot2::geom_point(size = 1.9, alpha = .9) +
            ggplot2::stat_ellipse(type = "t", level = .95, linetype = 2, linewidth = .45) +
            ggplot2::scale_colour_manual(values = palette) +
            ggplot2::labs(title = title, x = sprintf("PCoA 1 (%.1f%%)", 100 * fraction[1L]),
                y = sprintf("PCoA 2 (%.1f%%)", 100 * fraction[2L]),
                subtitle = sprintf("PERMANOVA R\u00b2 = %.2f, P = %.3f", test$R2[1L], test[["Pr(>F)"]][1L]),
                colour = NULL) + figure_theme() + ggplot2::theme(legend.position = "none")
    }
    figure <- patchwork::wrap_plots(a, b, pcoa(grouping$ordination$expression, "Gene expression"),
        pcoa(grouping$ordination$degree, "Scaled network degree"), ncol = 2) +
        patchwork::plot_annotation(tag_levels = "a")
    write_figure(figure, output)
}

plot_degree_enrichment <- function(degree, go, kegg, output) {
    d <- degree$differential
    d$group <- ifelse(d$selected, ifelse(d$mean_degree_A_minus_B > 0, "Higher in G1", "Higher in G2"),
                      "Other tested genes")
    colours <- c("Other tested genes" = "grey70", "Higher in G1" = "#C0392B", "Higher in G2" = "#2E6DA4")
    a <- ggplot2::ggplot(d, ggplot2::aes(mean_degree_A_minus_B, -log10(q), colour = group)) +
        ggplot2::geom_point(alpha = .65, size = .9) +
        ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
        ggplot2::geom_hline(yintercept = -log10(.05), linetype = "dashed") +
        ggplot2::scale_colour_manual(values = colours) +
        ggplot2::labs(x = "Difference in scaled mean degree (G1 \u2212 G2)", y = "\u2212log10(BH q)", colour = NULL) +
        figure_theme()
    counts <- as.data.frame(table(d$group[d$selected]), responseName = "genes")
    b <- ggplot2::ggplot(counts, ggplot2::aes(Var1, genes, fill = Var1)) +
        ggplot2::geom_col(width = .65) + ggplot2::geom_text(ggplot2::aes(label = genes), vjust = -.4) +
        ggplot2::scale_fill_manual(values = colours) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .12))) +
        ggplot2::labs(x = NULL, y = "Genes") + figure_theme() +
        ggplot2::theme(legend.position = "none")
    enrichment_panel <- function(terms, label) {
        terms <- terms[is.finite(terms$p.adjust) & terms$p.adjust > 0 & terms$p.adjust < .05, ]
        top <- head(terms[order(terms$p.adjust, terms$pvalue, terms$ID), ], 12L)
        top$ratio <- vapply(strsplit(top$GeneRatio, "/", fixed = TRUE), function(x) {
            as.numeric(x[1L]) / as.numeric(x[2L])
        }, 0.0)
        top$label <- factor(top$ID, levels = rev(top$ID))
        labels <- vapply(top$Description, function(x) paste(strwrap(x, 33), collapse = "\n"), "")
        ggplot2::ggplot(top, ggplot2::aes(ratio, label, size = Count, colour = p.adjust)) +
            ggplot2::geom_point() +
            ggplot2::scale_y_discrete(labels = setNames(labels, top$ID)) +
            ggplot2::scale_colour_gradient(
                low = "#C2544D", high = "#2977AE", transform = "log10",
                breaks = function(limits) 10^seq(log10(limits[1L]), log10(limits[2L]), length.out = 3L),
                labels = function(x) formatC(x, format = "e", digits = 0)
            ) +
            ggplot2::labs(title = label, x = "Gene ratio", y = NULL, colour = "BH q") +
            figure_theme() + ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
    }
    c <- enrichment_panel(go, "GO Biological Process")
    d <- enrichment_panel(kegg, "KEGG")
    figure <- patchwork::wrap_plots(a, b, c, d, design = "AAAB\nCCDD", heights = c(1, 1.65)) +
        patchwork::plot_annotation(tag_levels = "a")
    write_figure(figure, output, width = 10, height = 9)
}

plot_survival <- function(record, external, output) {
    colors <- c("#0073C2", "#EFC000")
    os <- record$endpoints$OS
    # Create formulas here so plotting helpers can inspect the time and event fields.
    Surv <- survival::Surv
    os_fit <- survival::survfit(Surv(time, status) ~ risk, data = os$data)
    km <- survminer::ggsurvplot(os_fit, data = os$data, pval = TRUE, risk.table = TRUE,
        palette = colors, legend.labs = c("Low risk", "High risk"), xlab = "Time (months)",
        break.time.by = 30, xlim = c(0, 120), title = "Overall survival",
        ggtheme = figure_theme())
    a <- patchwork::wrap_elements(full = patchwork::patchworkGrob(
        patchwork::wrap_plots(km$plot, km$table, ncol = 1, heights = c(4, 1))))
    forest <- record$summary
    forest$endpoint <- factor(forest$endpoint, levels = rev(forest$endpoint))
    forest$label <- sprintf("%.2f (%.2f\u2013%.2f)\nP = %.4f", forest$HR, forest$lower, forest$upper, forest$p)
    forest$label_y <- with(forest, paste0(endpoint, "  (", n, "; ", events, ")"))
    b <- ggplot2::ggplot(forest, ggplot2::aes(HR, endpoint)) +
        ggplot2::geom_vline(xintercept = 1, colour = "grey65") +
        ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = .1, orientation = "y") +
        ggplot2::geom_point(colour = "#43A9BC", shape = 15, size = 2.5) +
        ggplot2::geom_text(ggplot2::aes(x = 3.15, label = label), hjust = 0, size = 2.25, lineheight = .9) +
        ggplot2::scale_x_continuous(limits = c(0, 7.5), breaks = 0:4) +
        ggplot2::scale_y_discrete(labels = setNames(forest$label_y, forest$endpoint)) +
        ggplot2::labs(title = "Risk groups by endpoint", x = "High-vs-low HR", y = "Endpoint (N; events)") +
        figure_theme()
    effects <- as.data.frame(rbind(TCGA = record$continuous,
        min = external[["lambda.min"]]$summary, one_se = external[["lambda.1se"]]$summary))
    effects$model <- factor(c("TCGA-LIHC (OOF)", "LIRI-JP (minimum deviance)", "LIRI-JP (1-SE rule)"),
        levels = c("TCGA-LIHC (OOF)", "LIRI-JP (minimum deviance)", "LIRI-JP (1-SE rule)"))
    effect_plot <- function(estimate, low, high, ref, title) {
        d <- transform(effects, estimate = effects[[estimate]], low = effects[[low]], high = effects[[high]])
        d$label <- sprintf("%.3f (%.3f\u2013%.3f)", d$estimate, d$low, d$high)
        p <- ggplot2::ggplot(d, ggplot2::aes(estimate, model, colour = model != "TCGA-LIHC (OOF)")) +
            ggplot2::geom_vline(xintercept = ref, linetype = 2, colour = "grey65") +
            ggplot2::geom_errorbar(ggplot2::aes(xmin = low, xmax = high), width = .15, orientation = "y") +
            ggplot2::geom_point(size = 2.3) + ggplot2::geom_text(ggplot2::aes(label = label), nudge_y = .24, size = 2.4) +
            ggplot2::scale_colour_manual(values = c("grey45", "#1B9E77")) +
            ggplot2::labs(x = title, y = NULL) + figure_theme() + ggplot2::theme(legend.position = "none")
        if (ref == 1) p <- p + ggplot2::scale_x_log10()
        p
    }
    c <- effect_plot("c_index", "c_low", "c_high", .5, "C-index")
    d <- effect_plot("HR", "lower", "upper", 1, "Hazard ratio per SD")
    liri <- external[["lambda.1se"]]
    liri$data$vital <- factor(liri$data$status, labels = c("Alive", "Dead"))
    e <- ggplot2::ggplot(liri$data, ggplot2::aes(vital, score, fill = vital)) +
        ggplot2::geom_boxplot(outlier.shape = NA, width = .5) +
        ggplot2::geom_jitter(width = .13, alpha = .6, size = .9) +
        ggplot2::scale_fill_manual(values = c("grey70", "#D95F02")) +
        ggplot2::labs(x = NULL, y = "Risk score", title = "LIRI-JP by vital status",
                      subtitle = sprintf("Wilcoxon P = %.2g", liri$wilcoxon_p)) +
        figure_theme() + ggplot2::theme(legend.position = "none")
    f_fit <- survival::survfit(Surv(time, status) ~ risk, data = liri$data)
    f <- survminer::ggsurvplot(f_fit, data = liri$data, palette = colors,
        pval = sprintf("Log-rank P = %.2g", liri$logrank_p),
        legend.labs = c("Low risk", "High risk"), xlab = "Time (months)",
        title = "LIRI-JP overall survival", ggtheme = figure_theme())$plot
    figure <- patchwork::wrap_plots(a, b, c, d, e, f, ncol = 2, heights = c(1.25, 1, 1)) +
        patchwork::plot_annotation(tag_levels = "a")
    write_figure(figure, output, height = 10)
}

plot_immune_signatures <- function(result, output) {
    d <- result$correlations
    genes <- unique(d$candidate_gene)
    signatures <- unique(d$immune_signature)
    index <- cbind(match(d$candidate_gene, genes), match(d$immune_signature, signatures))
    rho <- q <- matrix(NA_real_, length(genes), length(signatures), dimnames = list(genes, signatures))
    rho[index] <- d$rho
    q[index] <- d$bh_q
    dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
    draw_cell_heatmap(rho, q, paste0(output, ".pdf"), "Bindea immune cell signatures",
                      8.5, 11.5, correlation_label = "Spearman correlation")
    tiff_file <- tempfile(fileext = ".tif")
    on.exit(unlink(tiff_file))
    draw_cell_heatmap(rho, q, tiff_file, "Bindea immune cell signatures",
        8.5, 11.5, correlation_label = "Spearman correlation",
        device = function(path, width, height) {
            grDevices::tiff(path, width = width, height = height, units = "in", res = 300,
                            compression = "lzw", bg = "white")
        })
    stopifnot(file.copy(tiff_file, paste0(output, ".tif"), overwrite = TRUE))
}

# Adapted from the archived user immune cell and coloured-dot heatmap scripts.
draw_cell_heatmap <- function(cor_matrix, p_matrix, file_name, plot_title, width, height,
                              correlation_label = "Pearson correlation", device = grDevices::cairo_pdf) {
    cor_matrix[is.na(cor_matrix)] <- 0
    p_matrix[is.na(p_matrix)] <- 1
    
    if (nrow(cor_matrix) > 1 && ncol(cor_matrix) > 1) {
      row_means <- rowMeans(cor_matrix, na.rm = TRUE)
      row_order <- order(row_means, decreasing = TRUE)
      col_means <- colMeans(cor_matrix, na.rm = TRUE)
      col_order <- order(col_means, decreasing = TRUE)
      cor_matrix <- cor_matrix[row_order, col_order]
      p_matrix   <- p_matrix[row_order, col_order]
    }
    
    col_fun <- circlize::colorRamp2(
      c(-1, 0, 1),
      c("blue", "white", "red")
    )
    
    point_colors <- matrix("", nrow = nrow(p_matrix), ncol = ncol(p_matrix))
    point_colors[p_matrix >= 0.05] <- "grey80"
    point_colors[p_matrix < 0.05 & p_matrix >= 0.01] <- "gold"
    point_colors[p_matrix < 0.01 & p_matrix >= 0.001] <- "orange"
    point_colors[p_matrix < 0.001] <- "red"
    
    n_rows <- nrow(cor_matrix)
    n_cols <- ncol(cor_matrix)
    
    if (is.null(width)) {
      if (n_cols > n_rows) {
        pdf_width <- 16
      } else if (n_rows > n_cols) {
        pdf_width <- 6 + n_cols * 0.15
      } else {
        pdf_width <- 8 + n_cols * 0.15
      }
      pdf_width <- max(min(pdf_width, 30), 8)
    } else {
      pdf_width <- width
    }
    
    if (is.null(height)) {
      if (n_cols > n_rows) {
        pdf_height <- 6 + n_rows * 0.15
      } else if (n_rows > n_cols) {
        pdf_height <- 16
      } else {
        pdf_height <- 8 + n_rows * 0.15
      }
      pdf_height <- max(min(pdf_height, 30), 6)
    } else {
      pdf_height <- height
    }
    
    device(file_name, width = pdf_width, height = pdf_height)
    on.exit(grDevices::dev.off(), add = TRUE)
    
    p <- ComplexHeatmap::Heatmap(
      cor_matrix,
      name = correlation_label,
      col = col_fun,
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      cell_fun = local({
        pc <- point_colors
        function(j, i, x, y, width, height, fill) {
          r <- grid::unit.pmin(width, height) * 0.21
          grid::grid.circle(x = x, y = y, r = r,
                            gp = grid::gpar(fill = pc[i, j], col = NA))
        }
      }),
      show_row_dend = FALSE,
      show_column_dend = FALSE,
      row_title = "Candidate genes",
      column_title = plot_title,
      row_names_side = "right",
      row_names_gp = grid::gpar(fontsize = 5.5),
      column_names_gp = grid::gpar(fontsize = 8),
      column_names_side = "bottom",
      heatmap_legend_param = list(
        title = correlation_label,
        at = c(-1, -.5, 0, .5, 1),
        title_gp = grid::gpar(fontsize = 10),
        labels_gp = grid::gpar(fontsize = 8)
      ),
      rect_gp = grid::gpar(col = "white", lwd = 0.5)
    )
    
    point_legend <- ComplexHeatmap::Legend(
      title = "BH q",
      at = c("q >= 0.05", "0.01 <= q < 0.05", "0.001 <= q < 0.01", "q < 0.001"),
      legend_gp = grid::gpar(col = c("grey80", "gold", "orange", "red")),
      type = "points",
      pch = 16,
      size = grid::unit(3, "mm")
    )
    
    ComplexHeatmap::draw(p, annotation_legend_list = list(point_legend), merge_legends = TRUE)
}
