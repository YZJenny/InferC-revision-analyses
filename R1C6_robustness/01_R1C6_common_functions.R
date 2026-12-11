############################################################
## 01_R1C6_common_functions.R
##
## Shared helpers for Reviewer 1 Comment 6 robustness scripts.
## Source 00_R1C6_config.R before this file.
############################################################

`%||%` <- function(x, y) if (is.null(x)) y else x

require_file <- function(path, label = path) {
    if (!file.exists(path)) stop(label, " does not exist: ", path)
}

read_required_rds <- function(path, label = path) {
    require_file(path, label)
    readRDS(path)
}

load_cicero_environment <- function() {
    .libPaths(unique(c(
        "/home/toolkit/local/lib64/R/library",
        "/home/yanzijun/miniconda/envs/r4.2/lib/R/library",
        .libPaths()
    )))
    suppressPackageStartupMessages({
        library(Matrix)
        library(cicero)
    })
    invisible(TRUE)
}

safe_cor <- function(x, y, method = "spearman") {
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 3L) return(NA_real_)
    suppressWarnings(cor(x[ok], y[ok], method = method))
}

norm_rpm <- function(x) {
    x <- as.numeric(x)
    sx <- sum(x, na.rm = TRUE)
    if (!is.finite(sx) || sx == 0) return(x)
    x / sx * 1e6
}

fast_row_scale <- function(mat, scale_max = 100) {
    mat <- as.matrix(mat)
    storage.mode(mat) <- "numeric"
    row_mean <- rowMeans(mat, na.rm = TRUE)
    row_sd <- apply(mat, 1, stats::sd, na.rm = TRUE)
    row_sd[!is.finite(row_sd) | row_sd == 0] <- NA_real_
    out <- sweep(mat, 1, row_mean, "-")
    out <- sweep(out, 1, row_sd, "/")
    out[!is.finite(out)] <- 0
    out[out > scale_max] <- scale_max
    out[out < -scale_max] <- -scale_max
    out
}

sigmoid <- function(x, a = 0.5, b = 10) {
    1 / (1 + exp(-(x - a) * b))
}

as_numeric_matrix <- function(x, label = "object") {
    if (inherits(x, "Matrix")) x <- as.matrix(x)
    if (is.data.frame(x)) {
        keep <- vapply(x, is.numeric, logical(1))
        if (!any(keep)) stop(label, " has no numeric columns.")
        x <- as.matrix(x[, keep, drop = FALSE])
    }
    if (is.numeric(x) && is.null(dim(x))) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x)) stop(label, " cannot be coerced to a numeric matrix.")
    storage.mode(x) <- "numeric"
    x
}

dropout_matrix <- function(mat, rate, seed) {
    if (rate <= 0) return(mat)
    if (rate >= 1) stop("dropout rate must be < 1")
    set.seed(seed)
    mat <- as_numeric_matrix(mat)
    keep <- matrix(runif(length(mat)) >= rate, nrow = nrow(mat), ncol = ncol(mat))
    mat * keep
}

thin_count_matrix <- function(mat, keep_fraction, seed) {
    if (keep_fraction >= 1) return(mat)
    if (keep_fraction <= 0) stop("keep_fraction must be > 0")
    set.seed(seed)
    if (inherits(mat, "sparseMatrix") && "x" %in% slotNames(mat)) {
        out <- mat
        out@x <- as.numeric(stats::rbinom(
            length(mat@x),
            size = round(mat@x),
            prob = keep_fraction
        ))
        return(out)
    }
    mat <- as_numeric_matrix(mat)
    out <- mat
    nz <- mat > 0
    out[nz] <- stats::rbinom(sum(nz), size = round(mat[nz]), prob = keep_fraction)
    out
}

subset_peaks_random <- function(mat, keep_fraction, seed) {
    if (keep_fraction >= 1) return(mat)
    set.seed(seed)
    n_keep <- max(1L, floor(nrow(mat) * keep_fraction))
    keep <- sample(rownames(mat), n_keep)
    mat[keep, , drop = FALSE]
}

subset_peaks_signal <- function(mat, keep_fraction) {
    if (keep_fraction >= 1) return(mat)
    score <- rowSums(as_numeric_matrix(mat), na.rm = TRUE)
    n_keep <- max(1L, floor(length(score) * keep_fraction))
    keep <- names(sort(score, decreasing = TRUE))[seq_len(n_keep)]
    mat[keep, , drop = FALSE]
}

make_lineages <- function(meta) {
    list(
        All = seq_len(nrow(meta)),
        RG_IPC_Astrocytes = which(meta$celltype %in% c("RG", "IPC", "Astrocytes")),
        RG_IPC_OPC_Oligodendrocytes = which(meta$celltype %in% c("RG", "IPC", "OPC", "Oligodendrocytes")),
        RG_IPC_EN = which(meta$celltype %in% c("RG", "IPC", "EN-fetal-early", "EN-fetal-late", "EN")),
        RG_IPC_IN = which(meta$celltype %in% c("RG", "IPC", "IN-fetal", "IN-CGE", "IN-MGE"))
    )
}

evaluate_dev_score <- function(cell_score, age, meta, label_cols = list()) {
    lineages <- make_lineages(meta)
    do.call(rbind, lapply(names(lineages), function(lineage) {
        idx <- lineages[[lineage]]
        base <- data.frame(
            lineage = lineage,
            n_cells = length(idx),
            spearman_score_age = safe_cor(cell_score[idx], age[idx]),
            performance = -safe_cor(cell_score[idx], age[idx]),
            stringsAsFactors = FALSE
        )
        if (length(label_cols) > 0L) {
            base <- cbind(as.data.frame(label_cols, stringsAsFactors = FALSE), base)
        }
        base
    }))
}

evaluate_lls_benchmark <- function(type_ils_mat, conns_all, count_all, label_cols = list()) {
    if (!is.null(rownames(type_ils_mat)) && !is.null(rownames(conns_all)) && !is.null(rownames(count_all))) {
        common_pairs <- Reduce(intersect, list(rownames(type_ils_mat), rownames(conns_all), rownames(count_all)))
        if (length(common_pairs) < 3L) {
            stop("Fewer than three overlapping peak pairs among TYPE_ILS_MAT, CONNS_ALL, and COUNT_ALL.")
        }
        type_ils_mat <- type_ils_mat[common_pairs, , drop = FALSE]
        conns_all <- conns_all[common_pairs, , drop = FALSE]
        count_all <- count_all[common_pairs, , drop = FALSE]
    }

    count_non_all <- as_numeric_matrix(count_all[, seq_len(6), drop = FALSE], "COUNT_ALL")
    count_rpm <- apply(count_non_all, 2, norm_rpm)
    count_rpm_s <- fast_row_scale(count_rpm, scale_max = 100)
    count_rpm_s[!is.finite(count_rpm_s)] <- 0
    used_index <- which(rowSums(count_non_all) > 0)

    type_ils_mat <- as_numeric_matrix(type_ils_mat, "TYPE_ILS_MAT")
    conns_all <- as_numeric_matrix(conns_all, "CONNS_ALL")
    w <- sigmoid(conns_all[used_index, 1])
    mat <- type_ils_mat[used_index, seq_len(6), drop = FALSE] * w
    cor_mat <- suppressWarnings(cor(mat, count_rpm_s[used_index, ], method = "spearman"))
    metric <- diag(cor_mat)
    names(metric) <- colnames(cor_mat)

    out <- data.frame(
        cell_type = names(metric),
        spearman_scHiC = as.numeric(metric),
        stringsAsFactors = FALSE
    )
    out$mean_diag_spearman <- mean(metric, na.rm = TRUE)
    if (length(label_cols) > 0L) {
        out <- cbind(as.data.frame(label_cols, stringsAsFactors = FALSE), out)
    }
    list(summary = out, cor_matrix = cor_mat)
}

rank_average <- function(x) rank(x, ties.method = "average", na.last = "keep")

select_dev_conns <- function(conns, phylop, target_records = 200000L) {
    conns[, 1] <- as.character(conns[, 1])
    conns[, 2] <- as.character(conns[, 2])
    phylop2 <- phylop
    rownames(phylop2) <- stringr::str_replace_all(phylop[, 1], "-", "_")
    peak_rank <- rank_average(phylop2[, 6])
    names(peak_rank) <- rownames(phylop2)
    rr <- rank_average(conns[, 3]) + rank_average(peak_rank[conns[, 1]] + peak_rank[conns[, 2]])
    valid <- which(is.finite(rr))
    idx <- valid[order(rr[valid], decreasing = TRUE)[seq_len(min(target_records, length(valid)))]]
    conns[idx, , drop = FALSE]
}

calc_dev_from_inputs <- function(mat, conns, phylop, agg_clst) {
    conns_used <- select_dev_conns(conns, phylop)
    conns_uniq <- inferloop.getUniqLoop(conns_used)
    net <- apply(conns_uniq[, c(1, 2)], 2, stringr::str_replace_all, "_", "-")
    peak_used <- unique(c(net[, 1], net[, 2]))
    mat <- mat[rownames(mat) %in% peak_used, , drop = FALSE]
    inferc_out <- inferc.calLoopScore(mat, net)
    lls <- inferc_out$lls
    loop <- inferloop.splitLoop(rownames(lls))
    rownames(phylop) <- phylop[, 1]
    p1 <- phylop[loop[, 1], 6]
    p2 <- phylop[loop[, 2], 6]
    abs_lls <- abs(lls)
    cluster_score <- colSums(abs_lls * p1 * p2) / colSums(abs_lls * (abs(p1) + abs(p2)))
    cell_score <- cluster_score[agg_clst]
    list(
        conns_uniq = conns_uniq,
        inferc_out = inferc_out,
        cluster_score = cluster_score,
        cell_score = cell_score
    )
}

sample_dev_state_ratio <- function(meta, ratio, seed) {
    state <- rep(NA_character_, nrow(meta))
    state[meta$celltype %in% DEV_IMMATURE_TYPES] <- "immature"
    state[meta$celltype %in% DEV_MATURE_TYPES] <- "mature"
    valid <- which(!is.na(state))
    immature <- valid[state[valid] == "immature"]
    mature <- valid[state[valid] == "mature"]
    n_total <- length(valid)
    n_immature <- min(length(immature), round(n_total * ratio[["immature"]]))
    n_mature <- min(length(mature), round(n_total * ratio[["mature"]]))
    n_each_total <- n_immature + n_mature
    if (n_each_total == 0) stop("No cells available for developmental-state ratio sampling.")
    set.seed(seed)
    sort(c(sample(immature, n_immature), sample(mature, n_mature)))
}
