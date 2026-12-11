############################################################
## 03_R1C6_devscore_robustness.R
##
## Human brain developmental score robustness for Reviewer 1 Comment 6.
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))
source(file.path(script_dir, "01_R1C6_common_functions.R"))

require_file(INFERC_SOURCE, "InferC source")
source(INFERC_SOURCE)

meta <- read_required_rds(DEV_FILES$meta, "developmental metadata")
age <- read_required_rds(DEV_FILES$age, "developmental age")
agg <- read_required_rds(DEV_FILES$agg, "developmental AGG")
conns <- read_required_rds(DEV_FILES$conns_d, "developmental conns_D")
phylop <- read.table(DEV_FILES$phylop, sep = "\t")
mat <- as_numeric_matrix(agg$agg, "AGG$agg")
atac_raw <- read_required_rds(DEV_FILES$atac, "developmental ATAC matrix")
umap <- read_required_rds(DEV_FILES$umap, "developmental UMAP")

baseline <- calc_dev_from_inputs(mat, conns, phylop, agg$clst)
baseline_summary <- evaluate_dev_score(
    baseline$cell_score,
    age,
    meta,
    label_cols = list(perturbation = "baseline", level = "original", replicate = 0)
)
baseline_summary$stability_vs_original <- NA_real_

summaries <- list(baseline_summary)
objects <- list(baseline = baseline)

## Batch-associated dropout/sparsity.
for (pair_i in seq_along(BATCH_DROPOUT_PAIRS)) {
    pair <- BATCH_DROPOUT_PAIRS[[pair_i]]
    for (rep_i in seq_len(R1C6_N_REP)) {
        seed <- R1C6_SEED + pair_i * 1000L + rep_i
        mat2 <- dropout_matrix(mat, rate = pair[[2]], seed = seed)
        res <- calc_dev_from_inputs(mat2, conns, phylop, agg$clst)
        summary <- evaluate_dev_score(
            res$cell_score,
            age,
            meta,
            label_cols = list(
                perturbation = "batch_dropout",
                level = paste0(pair[[1]], "_vs_", pair[[2]]),
                replicate = rep_i
            )
        )
        summary$stability_vs_original <- safe_cor(baseline$cell_score, res$cell_score)
        summaries[[length(summaries) + 1L]] <- summary
    }
}

## Developmental-state composition perturbation.
## This uses immature:mature sampling ratios rather than a specific
## cell-type abundance shift.
for (ratio_name in names(DEV_STATE_RATIOS)) {
    ratio <- DEV_STATE_RATIOS[[ratio_name]]
    for (rep_i in seq_len(R1C6_N_REP)) {
        idx <- sample_dev_state_ratio(meta, ratio, seed = R1C6_SEED + rep_i)
        cells <- rownames(meta)[idx]
        keep_cols <- intersect(cells, colnames(atac_raw))
        if (length(keep_cols) < 100L) {
            stop("Too few sampled cells for developmental-state composition perturbation: ", ratio_name)
        }
        agg2 <- inferc.aggMat(
            as.matrix(atac_raw[, keep_cols, drop = FALSE]),
            umap[keep_cols, , drop = FALSE],
            clstNum = min(1000L, max(50L, floor(length(keep_cols) / 5L))),
            seed = R1C6_SEED + rep_i
        )
        res <- calc_dev_from_inputs(agg2$agg, conns, phylop, agg2$clst)
        summary <- evaluate_dev_score(
            res$cell_score,
            age[match(keep_cols, rownames(meta))],
            meta[keep_cols, , drop = FALSE],
            label_cols = list(
                perturbation = "developmental_state_composition",
                level = ratio_name,
                replicate = rep_i
            )
        )
        summary$stability_vs_original <- safe_cor(
            baseline$cell_score[match(keep_cols, rownames(meta))],
            res$cell_score
        )
        summaries[[length(summaries) + 1L]] <- summary
    }
}

## Peak-number robustness: random missing peaks and signal-based stringency.
for (keep_fraction in PEAK_RANDOM_KEEP_LEVELS) {
    for (rep_i in seq_len(R1C6_N_REP)) {
        mat2 <- subset_peaks_random(mat, keep_fraction, seed = R1C6_SEED + rep_i)
        res <- calc_dev_from_inputs(mat2, conns, phylop, agg$clst)
        summary <- evaluate_dev_score(
            res$cell_score,
            age,
            meta,
            label_cols = list(
                perturbation = "peak_random_removal",
                level = keep_fraction,
                replicate = rep_i
            )
        )
        summary$stability_vs_original <- safe_cor(baseline$cell_score, res$cell_score)
        summaries[[length(summaries) + 1L]] <- summary
    }
}

for (keep_fraction in PEAK_SIGNAL_KEEP_LEVELS) {
    mat2 <- subset_peaks_signal(mat, keep_fraction)
    res <- calc_dev_from_inputs(mat2, conns, phylop, agg$clst)
    summary <- evaluate_dev_score(
        res$cell_score,
        age,
        meta,
        label_cols = list(
            perturbation = "peak_signal_selection",
            level = keep_fraction,
            replicate = 0
        )
    )
    summary$stability_vs_original <- safe_cor(baseline$cell_score, res$cell_score)
    summaries[[length(summaries) + 1L]] <- summary
}

summary_df <- do.call(rbind, summaries)
write.table(
    summary_df,
    file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
saveRDS(objects, file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_objects.rds"))

message("Wrote developmental robustness summary: ", file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_summary.tsv"))
