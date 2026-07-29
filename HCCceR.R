#############################################################################################
############## HCCceR: Core functions for cell-specific ceRNA network inference ##############
#############################################################################################

## The original c-CSN algorithm is written in Matlab at https://github.com/LinLi-0909/c-CSN
## (Li L, Dai H, Fang Z, Chen L. c-CSN: Single-cell RNA Sequencing Data Analysis
## by Conditional Cell-specific Network. Genomics Proteomics Bioinformatics. 2021,
## doi: 10.1016/j.gpb.2020.05.005).
## We reimplement and extend the function in R for single-cell RNA sequencing data.

# ============================================================================
# 1. Conditional Cell-Specific Network edge statistic (ccsn_edge)
# ============================================================================
# gx and gy: Gene expression values of gene x (a vector) and gene y (a vector) in n cells
# boxsize: Size of neighborhood, the value between 1 to 2 is recommended (1.5 in default).
# gz: Gene expression values of common miRNAs z in n cells, rows are cells and cols are miRNAs
# Output: res is a vector, the normalized statistic of edge gx-gy in n cells

ccsn_edge <- function(gx, gy, boxsize = 1.5, gz = NULL) {

    # Define the neighborhood of each plot
    n <- length(gx)
    upper <- zeros(1, n)
    lower <- zeros(1, n)
    a <- zeros(2, n)
    B <- list()

    for (i in seq_len(2)) {
        g <- gx * (i == 1) + gy * (i == 2)
        s1 <- sort(g, index.return = TRUE)[[1]]
        s2 <- sort(g, index.return = TRUE)[[2]]
        n0 <- n - sum(sign(s1))
        h <- round(boxsize * sqrt(sum(sign(s1))) + eps(1))
        k <- 1
        while (k <= n) {
            s <- 0
            while ((n >= k + s + 1) && (s1[k + s + 1] == s1[k])) {
                s <- s + 1
            }
            if (s >= h) {
                upper[s2[k:(k + s)]] <- g[s2[k]]
                lower[s2[k:(k + s)]] <- g[s2[k]]
            } else {
                upper[s2[k:(k + s)]] <- g[s2[min(n, k + s + h)]]
                lower[s2[k:(k + s)]] <- g[s2[max(n0 * (n0 > h) + 1, k - h)]]
            }
            k <- k + s + 1
        }

        B[[i]] <- (do.call(cbind, lapply(seq_len(n), function(i) g <= upper[i]))) &
                  (do.call(cbind, lapply(seq_len(n), function(i) g >= lower[i])))
        a[i, ] <- colSums(B[[i]])
    }

    # Calculate the normalized statistic of edge gx-gy
    if (is.null(gz)) {
        res <- (colSums(B[[1]] & B[[2]]) * n - a[1, ] * a[2, ]) /
               sqrt(a[1, ] * a[2, ] * (n - a[1, ]) * (n - a[2, ]) / (n - 1) + eps(1))
    } else {
        BC <- list()
        res_z <- list()
        for (i in seq_len(ncol(as.matrix(gz)))) {
            gc <- as.matrix(gz)[, i]
            s1 <- sort(gc, index.return = TRUE)[[1]]
            s2 <- sort(gc, index.return = TRUE)[[2]]
            n0 <- n - sum(sign(s1))
            h <- round(boxsize * sqrt(sum(sign(s1)) + eps(1)))
            k <- 1
            while (k <= n) {
                s <- 0
                while ((n >= k + s + 1) && (s1[k + s + 1] == s1[k])) {
                    s <- s + 1
                }
                if (s >= h) {
                    upper[s2[k:(k + s)]] <- gc[s2[k]]
                    lower[s2[k:(k + s)]] <- gc[s2[k]]
                } else {
                    upper[s2[k:(k + s)]] <- gc[s2[min(n, k + s + h)]]
                    lower[s2[k:(k + s)]] <- gc[s2[max(n0 * (n0 > h) + 1, k - h)]]
                }
                k <- k + s + 1
            }

            BC[[i]] <- (do.call(cbind, lapply(seq_len(n), function(i) gc <= upper[i]))) &
                       (do.call(cbind, lapply(seq_len(n), function(i) gc >= lower[i])))

            B_z <- list(BC[[i]] * B[[1]], BC[[i]] * B[[2]])
            a_z <- list(colSums(B_z[[1]]), colSums(B_z[[2]]))
            res_z[[i]] <- (colSums(B_z[[1]] & B_z[[2]]) * n - a_z[[1]] * a_z[[2]]) /
                          sqrt(a_z[[1]] * a_z[[2]] * (n - a_z[[1]]) * (n - a_z[[2]]) / (n - 1) + eps(1))
        }
        res <- Reduce("+", res_z) / ncol(as.matrix(gz))
    }
    return(res)
}


# ============================================================================
# 2. Scene: infer sample-specific ceRNA network
# ============================================================================
# miRExp: miRNA expression matrix (rows = cells, cols = miRNAs)
# TarExp: target mRNA expression matrix (rows = cells, cols = mRNAs)
# miRTarget: putative miRNA-target binding information (two columns: miRNA, mRNA)
# minSharedmiR: minimum number of shared miRNAs (default 1)
# pvaluecutoff: significance threshold (default 0.05)
# Output: SceneceRInt data.frame with columns: sponge_1, sponge_2, #shared miRNAs,
#         p.value of shared miRNAs, p.value of positive correlation,
#         p.value of sensitivity correlation, cell index

Scene <- function(miRExp, TarExp, miRTarget, minSharedmiR = 1, pvaluecutoff = 0.05) {

    miRTarget <- as.matrix(miRTarget)
    miRTargetCandidate <- miRTarget[intersect(which(miRTarget[, 1] %in% colnames(miRExp)),
                              which(miRTarget[, 2] %in% colnames(TarExp))), ]

    miR <- miRTargetCandidate[, 1]
    tar <- miRTargetCandidate[, 2]
    miRSym <- unique(miR)
    targetSym <- unique(tar)
    m2 <- length(targetSym)

    ceRInt <- matrix(NA, m2 * (m2 - 1) / 2, 2)
    C <- matrix(NA, m2 * (m2 - 1) / 2, 2 * nrow(miRExp) + 2)

    for (i in seq_len(m2 - 1)) {
        for (j in seq(i + 1, m2)) {

            Interin1 <- miRTargetCandidate[which(miRTargetCandidate[, 2] %in% targetSym[i]), 1]
            Interin2 <- miRTargetCandidate[which(miRTargetCandidate[, 2] %in% targetSym[j]), 1]

            M1 <- length(Interin1)
            M2 <- length(Interin2)
            M3 <- length(intersect(Interin1, Interin2))
            M4 <- length(miRSym)
            M5 <- 1 - phyper(M3 - 1, M2, M4 - M2, M1)

            if (M3 >= minSharedmiR & M5 < pvaluecutoff) {

                ceRInt[(i - 1) * m2 + j - sum(seq_len(i)), 1] <- targetSym[i]
                ceRInt[(i - 1) * m2 + j - sum(seq_len(i)), 2] <- targetSym[j]

                tarExpIdx1 <- which(colnames(TarExp) %in% targetSym[i])
                tarExpIdx2 <- which(colnames(TarExp) %in% targetSym[j])
                miRExpIdx <- which(colnames(miRExp) %in% intersect(Interin1, Interin2))

                M6 <- ccsn_edge(gx = TarExp[, tarExpIdx1], gy = TarExp[, tarExpIdx2])
                M7 <- ccsn_edge(gx = TarExp[, tarExpIdx1], gy = TarExp[, tarExpIdx2],
                                gz = miRExp[, miRExpIdx])
                M8 <- pnorm(-abs(M6 - M7))

                C[(i - 1) * m2 + j - sum(seq_len(i)), 1] <- M3
                C[(i - 1) * m2 + j - sum(seq_len(i)), 2] <- M5
                C[(i - 1) * m2 + j - sum(seq_len(i)), 3:(nrow(miRExp) + 2)] <- pnorm(-M6)
                C[(i - 1) * m2 + j - sum(seq_len(i)), (nrow(miRExp) + 3):(2 * nrow(miRExp) + 2)] <- M8
            }
        }
    }

    SceneceRInt <- c()

    for (k in seq_len(nrow(miRExp))) {
        ceRInt_interin <- ceRInt[which((C[, 2] < pvaluecutoff & C[, k + 2] < pvaluecutoff &
            C[, k + 2 + nrow(miRExp)] < pvaluecutoff) == "TRUE"), ]

        C_interin <- C[which((C[, 2] < pvaluecutoff & C[, k + 2] < pvaluecutoff &
            C[, k + 2 + nrow(miRExp)] < pvaluecutoff) == "TRUE"), c(1, 2, k + 2, k + 2 + nrow(miRExp))]

        if (is.vector(C_interin)) {
            interin <- c(ceRInt_interin, C_interin, k)
            names(interin) <- c("sponge_1", "sponge_2", "#shared miRNAs",
                "p.value of shared miRNAs",
                "p.value of sample-specific positive correlation",
                "p.value of sample-specific sensitivity correlation", "cell index")
        } else {
            interin <- cbind(ceRInt_interin, C_interin, rep(k, nrow(ceRInt_interin)))
            colnames(interin) <- c("sponge_1", "sponge_2", "#shared miRNAs",
                "p.value of shared miRNAs",
                "p.value of sample-specific positive correlation",
                "p.value of sample-specific sensitivity correlation", "cell index")
        }

        SceneceRInt <- rbind(SceneceRInt, interin)
    }

    return(SceneceRInt)
}


# ============================================================================
# 3. Sim.network: calculate similarity matrix between cell-specific ceRNA networks
# ============================================================================
# net: Input cell-specific ceRNA network (last column = cell index)
# directed: Logical value, network directed (TRUE) or undirected (FALSE)
# Output: Sim is a similarity matrix between cell-specific ceRNA networks

Sim.network <- function(net, directed = FALSE) {

    m <- length(unique(net[, ncol(net)]))
    Sim <- matrix(NA, m, m)
    for (i in 1:(m - 1)) {
        for (j in (i + 1):m) {
            net1 <- net[which(net[, n] %in% i), 1:2]
            net2 <- net[which(net[, n] %in% j), 1:2]
            net1_graph_interin <- make_graph(c(t(net1)), directed = directed)
            net2_graph_interin <- make_graph(c(t(net2)), directed = directed)
            overlap_interin <- nrow(as_data_frame(net1_graph_interin %s% net2_graph_interin))
            Sim[i, j] <- overlap_interin / min(nrow(net1), nrow(net2))
            Sim[j, i] <- Sim[i, j]
        }
    }
    diag(Sim) <- 1
    return(Sim)
}


# ============================================================================
# 4. Averg_Duplicate: compute the average expression values of duplicate genes
# ============================================================================
# Exp_scRNA: Gene expression matrix (rows = cells, cols = genes)
# Output: matrix without duplicate genes (duplicates averaged)

Averg_Duplicate <- function(Exp_scRNA) {

    uniqueNameList <- unique(colnames(Exp_scRNA))
    noOfgenes <- length(uniqueNameList)
    temp <- matrix(0, nrow = nrow(Exp_scRNA), ncol = noOfgenes)
    colnames(temp) <- uniqueNameList
    rownames(temp) <- rownames(Exp_scRNA)
    for (c in seq_len(noOfgenes)) {
        GeneList <- which(colnames(Exp_scRNA) == colnames(temp)[c])
        for (r in seq_len(nrow(temp))) {
            temp[r, c] <- mean(as.numeric(Exp_scRNA[r, GeneList]))
        }
    }
    return(temp)
}