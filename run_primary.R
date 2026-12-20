# Run from the repository directory or source in an RStudio project.
invisible(lapply(sort(list.files("R", pattern = "\\.R$", full.names = TRUE)),
                 source, encoding = "UTF-8"))

run_primary <- function(input, output, stage = "all") {
    valid_stages <- c("network", "degree", "enrichment", "survival", "immune", "figures")
    stopifnot(stage %in% c("all", "import_network", valid_stages))
    dir.create(output, recursive = TRUE, showWarnings = FALSE)
    input_path <- function(name) file.path(input, name)
    output_path <- function(name) file.path(output, name)
    write <- function(x, name) write.csv(x, output_path(name), row.names = FALSE)
    done <- function(name) stage == "all" || stage == name
    network_dir <- output_path("networks_w1")
    primary_file <- output_path("single_cell_primary.rds")
    if (done("network") || stage == "import_network" || done("degree")) {
        inputs <- readRDS(input_path("network_inputs.rds"))
        if (done("network")) Scene(inputs, network_dir, boxsize = 1)
        if (stage == "import_network") {
            import_primary_network(input_path("SceneceRInt_corrected_RPKM_RPM_window1.RData"),
                                   inputs, network_dir)
        }
        if (done("degree")) {
            network <- summarize_networks(network_dir)
            group <- grouping_analysis(network, inputs, k = 2L)
            degree <- degree_and_dark_genes(network$raw_degree, inputs$mrna, group$groups)
            saveRDS(list(network = network, group = group, degree = degree), primary_file)
            write(network$counts, "per_cell_network_sizes.csv")
            write(network$conserved_pairs, "conserved_pairs.csv")
            write(data.frame(cell = names(group$groups), network_group = group$groups,
                             expression_group = group$expression_groups), "cell_groups.csv")
            write(degree$differential, "differential_degree.csv")
            write(degree$dark_screen, "dark_gene_screen.csv")
            write(degree$candidates, "candidate_dark_genes.csv")
        }
    }
    if (done("enrichment") || done("survival") || done("immune") || done("figures")) {
        analysis <- readRDS(primary_file)
        genes <- sort(analysis$degree$candidates$gene, method = "radix")
    }
    if (done("enrichment")) {
        d <- analysis$degree$differential
        selected <- d$gene[d$selected]
        tested <- d$gene[is.finite(d$p) & is.finite(d$q)]
        orgdb <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
        go <- default_go_bp(selected, orgdb)
        link <- read.delim(input_path("hsa_gene_pathway.tsv"), header = FALSE, quote = "")
        names <- read.delim(input_path("hsa_pathway_names.tsv"), header = FALSE, quote = "")
        kegg <- default_kegg(selected, orgdb, link, names)
        annotations <- read.csv(input_path("term_membership.csv.gz"), encoding = "UTF-8")
        study <- do.call(rbind, lapply(c("GO_BP", "KEGG", "Reactome"), function(db) {
            degree_enrichment(selected, tested, annotations, db, background = "study")
        }))
        write(go, "go_bp_default.csv")
        write(kegg, "kegg_default.csv")
        write(study, "enrichment_tested_gene_background.csv")
    }
    if (done("survival") || done("immune")) {
        bulk_file <- input_path("LIHC_tpm.Rdata")
        bulk <- read_tcga_tumours(bulk_file)
    }
    if (done("survival")) {
        os <- read.csv(input_path("os.csv"), check.names = FALSE)
        names(os)[1L] <- "sample"
        clinical <- read.csv(input_path("clinical.csv"), fileEncoding = "UTF-8-BOM")
        prepared <- prepare_tcga_clinical(bulk, genes, os, clinical)
        nested <- nested_survival(prepared$cohort, prepared$expression)
        write(nested$c_index_by_repeat, "tcga_cv_c_index.csv")
        write(nested$adjusted_HR, "tcga_clinical_adjusted_HR.csv")
        write(nested$predictions, "tcga_patient_predictions.csv")
        record <- record_survival(read.csv(input_path("out_of_fold_predictions_and_endpoints.csv")))
        write(record$summary, "tcga_record_endpoints.csv")
        ids <- readRDS(input_path("oof_predictions_with_sample_id.rds"))$OS$sample
        archive <- new.env(parent = emptyenv())
        load(input_path("TCGA_116_gene_expression_archive.Rdata"), envir = archive)
        x <- as.matrix(archive$rt[ids, genes, drop = FALSE])
        stopifnot(all(is.finite(x)))
        os <- os[match(ids, os$sample), ]
        gene <- single_gene_os(data.frame(sample = os$sample, time = os$OS.time, status = os$OS), x)
        write(gene, "tcga_single_gene_os.csv")
        liri <- prepare_liri(input_path("HCCDB18_mRNA_level3.zip"), input_path("HCCDB18.sample.zip"),
            input_path("HCCDB18.patient.zip"), read.delim(input_path("hgnc_complete_set.txt")), genes)
        training <- nested$predictions[nested$predictions$repetition == 1L, ]
        external <- external_rank_survival(training, prepared$expression[training$sample, , drop = FALSE],
                                            liri$cohort, liri$expression)
        write(do.call(rbind, lapply(names(external), function(s) {
            fit <- external[[s]]
            data.frame(penalty = s, patients = nrow(fit$data), deaths = sum(fit$data$status),
                       as.list(fit$summary), training_score_sd = fit$training_sd)
        })), "liri_jp_rank_model.csv")
        saveRDS(list(record = record, external = external), output_path("survival_plots.rds"))
    }
    if (done("immune")) {
        markers <- read_signatures(input_path("bindea_24_signatures.tsv"))
        immune <- immune_signatures(bulk, genes, markers)
        specimen <- read_tcga_tumours(bulk_file, one_per_patient = FALSE)
        regulatory <- immune_regulatory_genes(specimen, genes,
            read.csv(input_path("immune_regulatory_source_gene_sets.csv")))
        write(immune$correlations, "immune_bindea_spearman.csv")
        write(regulatory, "immune_regulatory_pearson.csv")
        saveRDS(immune, output_path("immune_plots.rds"))
    }
    if (done("figures")) {
        survival <- readRDS(output_path("survival_plots.rds"))
        plot_networks(analysis$network, output_path("figures/Figure_2"))
        plot_groups(analysis$network, analysis$group, output_path("figures/Figure_3"))
        plot_degree_enrichment(analysis$degree, read.csv(output_path("go_bp_default.csv")),
                               read.csv(output_path("kegg_default.csv")), output_path("figures/Figure_4"))
        plot_survival(survival$record, survival$external, output_path("figures/Figure_5"))
        plot_immune_signatures(readRDS(output_path("immune_plots.rds")), output_path("figures/Figure_6"))
    }
    invisible(output)
}

if (sys.nframe() == 0L && !interactive()) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) != 3L) stop("Usage: Rscript run_primary.R <input-directory> <output-directory> <stage>")
    run_primary(args[1L], args[2L], args[3L])
}
