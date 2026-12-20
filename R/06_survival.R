read_tcga_tumours <- function(file, one_per_patient = TRUE) {
    archive <- new.env(parent = emptyenv())
    load(file, envir = archive)
    bulk <- archive$tpm_matrix
    ids <- sort(rownames(bulk)[bulk$Group == "Tumor"], method = "radix")
    if (one_per_patient) ids <- ids[!duplicated(substr(ids, 1L, 12L))]
    as.matrix(bulk[ids, setdiff(names(bulk), c("Cancer", "Group")), drop = FALSE])
}

symbol_columns <- function(genes, columns) {
    index <- match(genes, columns)
    converted <- gsub(".", "-", columns, fixed = TRUE)
    for (i in which(is.na(index))) {
        hits <- which(converted == genes[i])
        if (length(hits) == 1L) index[i] <- hits
    }
    setNames(index, genes)
}

event_folds <- function(status, k) {
    folds <- integer(length(status))
    for (event in 0:1) {
        index <- which(status == event)
        folds[index] <- sample(rep(seq_len(k), length.out = length(index)))
    }
    folds
}

prepare_tcga_clinical <- function(bulk, candidates, os, clinical) {
    ids <- rownames(bulk)
    patients <- substr(ids, 1L, 12L)
    stopifnot(!anyDuplicated(patients), !anyDuplicated(os$sample))
    stage <- toupper(trimws(clinical$ajcc_pathologic_stage))
    clinical$stage <- NA_character_
    clinical$stage[grepl("^STAGE I[A-C]?$", stage)] <- "I"
    clinical$stage[grepl("^STAGE II[A-C]?$", stage)] <- "II"
    clinical$stage[grepl("^STAGE (III|IV)[A-C]?$", stage)] <- "III_IV"
    clinical$grade <- unname(c(G1 = "G1", G2 = "G2", G3 = "G3_G4", G4 = "G3_G4")[clinical$tumor_grade])
    known_value <- function(x) {
        values <- unique(trimws(as.character(x[!is.na(x)])))
        values <- values[!tolower(values) %in% c("", "unknown", "not reported", "not available")]
        if (length(values) == 1L) values else NA_character_
    }
    fields <- c("age_at_index", "sex_at_birth", "stage", "grade", "vital_status")
    by_patient <- split(clinical, clinical$patient_id)
    clinical <- as.data.frame(t(vapply(by_patient, function(d) {
        vapply(d[fields], known_value, "")
    }, character(length(fields)))))
    covariates <- clinical[patients, , drop = FALSE]
    os <- os[match(ids, os$sample), , drop = FALSE]
    vital <- unname(c(ALIVE = 0L, DEAD = 1L)[toupper(covariates$vital_status)])
    conflict <- !is.na(vital) & !is.na(os$OS) & vital != os$OS
    cohort <- data.frame(patient = patients, sample = ids, time = os$OS.time, status = os$OS,
                         age_10 = suppressWarnings(as.numeric(covariates$age_at_index)) / 10,
                         sex = tolower(covariates$sex_at_birth), stage = covariates$stage, grade = covariates$grade)
    candidates <- sort(unique(candidates), method = "radix")
    columns <- symbol_columns(candidates, colnames(bulk))
    stopifnot(!anyNA(columns), !anyDuplicated(columns))
    x <- bulk[, columns, drop = FALSE]
    colnames(x) <- candidates
    keep <- is.finite(cohort$time) & cohort$time > 0 & cohort$status %in% 0:1 &
        complete.cases(cohort[, c("age_10", "sex", "stage", "grade")]) &
        !conflict & rowSums(!is.finite(x)) == 0L
    list(cohort = cohort[keep, , drop = FALSE], expression = x[keep, , drop = FALSE])
}

continuous_survival <- function(d, ties = "breslow") {
    fit <- survival::coxph(survival::Surv(time, status) ~ score, data = d, ties = ties)
    ctest <- survival::concordance(survival::Surv(time, status) ~ score, data = d, reverse = TRUE)
    ci <- ctest$concordance + c(-1, 1) * qnorm(.975) * sqrt(ctest$var)
    HR <- exp(c(coef(fit), confint(fit)))
    c(c_index = ctest$concordance, c_low = max(0, ci[1L]), c_high = min(1, ci[2L]),
      HR = unname(HR[1L]), lower = HR[2L], upper = HR[3L])
}

# Input must contain one tumour per patient. Use the first repeat's test
# fold order as the original order of the locked external model training set.
nested_survival <- function(d, gene_matrix, seed = 20261119L) {
    stopifnot(!anyDuplicated(d$patient), identical(d$sample, rownames(gene_matrix)),
              all(is.finite(gene_matrix)), all(d$status %in% 0:1))
    d$sex <- factor(d$sex, levels = c("female", "male"))
    d$stage <- factor(d$stage, levels = c("I", "II", "III_IV"))
    d$grade <- factor(d$grade, levels = c("G1", "G2", "G3_G4"))
    clinical_matrix <- model.matrix(~ age_10 + sex + stage + grade, d)[, -1L, drop = FALSE]
    combined <- cbind(clinical_matrix, gene_matrix)
    penalty <- c(rep(0, ncol(clinical_matrix)), rep(1, ncol(gene_matrix)))
    set.seed(seed)
    folds_list <- list()
    predictions <- list()
    adjusted <- list()
    for (repetition in seq_len(5L)) {
        folds <- event_folds(d$status, 5L)
        for (fold in seq_len(5L)) {
            train <- folds != fold
            test <- !train
            inner <- event_folds(d$status[train], 4L)
            y <- survival::Surv(d$time[train], d$status[train])
            clinical <- survival::coxph(survival::Surv(time, status) ~ age_10 + sex + stage + grade,
                                         data = d[train, ], ties = "breslow")
            gene <- glmnet::cv.glmnet(gene_matrix[train, , drop = FALSE], y,
                family = "cox", alpha = 0, foldid = inner, type.measure = "deviance", standardize = TRUE)
            both <- glmnet::cv.glmnet(combined[train, , drop = FALSE], y,
                family = "cox", alpha = 0, foldid = inner, type.measure = "deviance",
                standardize = TRUE, penalty.factor = penalty)
            train_score <- drop(predict(gene, newx = gene_matrix[train, , drop = FALSE], s = "lambda.1se"))
            score <- list(
                clinical = predict(clinical, newdata = d[test, ], type = "lp", reference = "zero"),
                gene_only = drop(predict(gene, newx = gene_matrix[test, , drop = FALSE], s = "lambda.1se")),
                clinical_plus_genes = drop(predict(both, newx = combined[test, , drop = FALSE], s = "lambda.1se")),
                clinical_plus_genes_lambda_min = drop(predict(both, newx = combined[test, , drop = FALSE], s = "lambda.min"))
            )
            part <- d[test, ]
            part$repetition <- repetition
            part$fold <- fold
            part$gene_score <- (score$gene_only - mean(train_score)) / sd(train_score)
            for (model in names(score)) {
                part[[paste0("lp_", model)]] <- score[[model]]
                counts <- survival::concordance(survival::Surv(part$time, part$status) ~ score[[model]],
                                                 reverse = TRUE)$count
                folds_list[[length(folds_list) + 1L]] <- data.frame(
                    repetition, fold, model, concordant = counts[["concordant"]],
                    discordant = counts[["discordant"]], tied_risk = counts[["tied.x"]])
            }
            predictions[[length(predictions) + 1L]] <- part
        }
        current <- do.call(rbind, tail(predictions, 5L))
        stopifnot(nrow(current) == nrow(d), !anyDuplicated(current$patient))
        strata <- survival::strata
        fit <- survival::coxph(survival::Surv(time, status) ~ gene_score + age_10 + sex +
            stage + grade + strata(fold), data = current, ties = "breslow")
        ci <- exp(confint(fit)["gene_score", ])
        adjusted[[repetition]] <- data.frame(repetition, HR = unname(exp(coef(fit)["gene_score"])),
                                              lower = ci[1L], upper = ci[2L])
    }
    by_fold <- do.call(rbind, folds_list)
    pooled <- aggregate(cbind(concordant, discordant, tied_risk) ~ repetition + model, by_fold, sum)
    pooled$c_index <- with(pooled, (concordant + tied_risk / 2) / (concordant + discordant + tied_risk))
    wide <- reshape(pooled[, c("repetition", "model", "c_index")], idvar = "repetition",
                    timevar = "model", direction = "wide")
    wide$increment_combined_vs_clinical <- wide$c_index.clinical_plus_genes - wide$c_index.clinical
    list(c_index_by_repeat = wide, predictions = do.call(rbind, predictions),
         adjusted_HR = do.call(rbind, adjusted))
}

single_gene_os <- function(os, expression, per_sd = FALSE,
                           ties = if (per_sd) "breslow" else "efron") {
    stopifnot(identical(os$sample, rownames(expression)))
    result <- do.call(rbind, lapply(colnames(expression), function(gene) {
        x <- expression[, gene]
        if (per_sd) x <- drop(scale(x))
        model <- survival::coxph(survival::Surv(os$time, os$status) ~ x, ties = ties)
        ci <- exp(confint(model))
        data.frame(gene, HR = unname(exp(coef(model))), lower = ci[1L], upper = ci[2L],
                   p = summary(model)$coefficients[1L, "Pr(>|z|)"])
    }))
    result$q <- p.adjust(result$p, "BH")
    result
}

# TCGA-LIHC archived record-level display. The input provides out-of-fold
# scores and endpoints. Original fold assignments are unavailable.
record_survival <- function(archived) {
    by_endpoint <- split(archived, factor(archived$endpoint, levels = c("OS", "DSS", "PFI", "DFI")))
    res <- lapply(by_endpoint, function(d) {
        d$time <- d$days / (365.25 / 12)
        d$status <- d$event
        d$risk <- factor(d$risk, levels = c("Low risk", "High risk"))
        stopifnot(!anyNA(d$risk), all(d$status %in% 0:1))
        fit <- survival::coxph(survival::Surv(time, status) ~ risk, data = d, x = TRUE)
        km <- survival::survfit(survival::Surv(time, status) ~ risk, data = d, conf.type = "log-log")
        logrank <- survival::survdiff(survival::Surv(time, status) ~ risk, data = d)
        hr <- exp(c(coef(fit), confint(fit)))
        stats <- data.frame(endpoint = d$endpoint[1L], n = nrow(d), events = sum(d$status),
            HR = unname(hr[1L]), lower = hr[2L], upper = hr[3L],
            p = summary(fit)$coefficients[1L, "Pr(>|z|)"],
            ph_p = unname(survival::cox.zph(fit)$table["risk", "p"]),
            logrank_p = pchisq(logrank$chisq, df = 1L, lower.tail = FALSE))
        list(data = d, km = km, statistics = stats)
    })
    os <- res$OS$data
    km <- res$OS$km
    os$score <- os$oof / sd(os$oof)
    c_stats <- continuous_survival(os, ties = "efron")
    rates <- summary(km, rmean = 36)$table
    difference <- rates["risk=High risk", "rmean"] - rates["risk=Low risk", "rmean"]
    rmst_ci <- difference + c(-1, 1) * qnorm(.975) * sqrt(sum(rates[, "se(rmean)"]^2))
    list(endpoints = res, summary = do.call(rbind, lapply(res, function(v) v$statistics)),
         continuous = c_stats, os_36 = summary(km, times = 36),
         rmst_high_minus_low = c(estimate = difference, lower = rmst_ci[1L], upper = rmst_ci[2L]))
}

prepare_liri <- function(expression_zip, sample_zip, patient_zip, hgnc, candidates) {
    read_zip <- function(file, row_names = NULL) {
        member <- unzip(file, list = TRUE)$Name
        stopifnot(length(member) == 1L)
        directory <- tempfile("hcccer_liri_")
        dir.create(directory)
        path <- file.path(directory, basename(member))
        on.exit(unlink(c(path, directory)))
        unzip(file, files = member, exdir = directory, junkpaths = TRUE)
        read.delim(path, check.names = FALSE, quote = "", row.names = row_names)
    }
    sample <- as.data.frame(t(read_zip(sample_zip, 1L)))
    patient <- as.data.frame(t(read_zip(patient_zip, 1L)))
    sample <- sample[sort(rownames(sample)[sample$TYPE == "HCC"], method = "radix"), , drop = FALSE]
    sample <- sample[!duplicated(sample$PATIENT_ID), , drop = FALSE]
    stopifnot(all(sample$PATIENT_ID %in% rownames(patient)))
    expression <- read_zip(expression_zip)
    ids <- vapply(candidates, function(gene) {
        hits <- which(expression$Symbol == gene)
        if (length(hits) != 1L) {
            entrez <- hgnc$entrez_id[match(gene, hgnc$symbol)]
            hits <- which(as.character(expression$Entrez_ID) == as.character(entrez))
        }
        if (length(hits) != 1L) stop("No unique LIRI-JP feature for ", gene)
        hits
    }, integer(1L))
    stopifnot(!anyDuplicated(ids))
    x <- t(as.matrix(expression[ids, rownames(sample), drop = FALSE]))
    colnames(x) <- candidates
    outcomes <- patient[sample$PATIENT_ID, , drop = FALSE]
    cohort <- data.frame(patient = sample$PATIENT_ID, sample = rownames(sample),
        time = as.numeric(outcomes$SUR), status = unname(c(Alive = 0L, Dead = 1L)[outcomes$STATUS]))
    stopifnot(all(is.finite(x)), all(is.finite(cohort$time) & cohort$time > 0), all(cohort$status %in% 0:1))
    list(cohort = cohort, expression = x)
}

external_rank_survival <- function(training, train_x, external, external_x, seed = 20261119L) {
    stopifnot(identical(training$sample, rownames(train_x)),
              identical(external$sample, rownames(external_x)),
              identical(colnames(train_x), colnames(external_x)),
              !anyDuplicated(training$patient), !anyDuplicated(external$patient),
              all(is.finite(train_x)), all(is.finite(external_x)))
    ranks <- function(x) (t(apply(x, 1L, rank, ties.method = "average")) - .5) / ncol(x)
    x <- ranks(train_x)
    z <- ranks(external_x)
    set.seed(seed)
    model <- glmnet::cv.glmnet(x, survival::Surv(training$time, training$status),
        family = "cox", alpha = 0, foldid = event_folds(training$status, 5L),
        type.measure = "deviance", standardize = TRUE)
    penalty <- c("lambda.1se", "lambda.min")
    setNames(lapply(penalty, function(s) {
        train_score <- drop(predict(model, newx = x, s = s))
        test_score <- drop(predict(model, newx = z, s = s))
        training_sd <- sd(train_score)
        stopifnot(training_sd > 0)
        d <- external
        d$score <- (test_score - mean(train_score)) / training_sd
        d$risk <- factor(ifelse(d$score > median(d$score), "High risk", "Low risk"),
                         levels = c("Low risk", "High risk"))
        fit <- survival::survfit(survival::Surv(time, status) ~ risk, data = d)
        logrank <- survival::survdiff(survival::Surv(time, status) ~ risk, data = d)
        list(data = d, km = fit, coefficients = as.matrix(coef(model, s = s)),
             training_mean = mean(train_score), training_sd = training_sd,
             summary = continuous_survival(d),
             wilcoxon_p = wilcox.test(score ~ status, data = d, exact = FALSE)$p.value,
             logrank_p = pchisq(logrank$chisq, df = 1L, lower.tail = FALSE))
    }), penalty)
}
