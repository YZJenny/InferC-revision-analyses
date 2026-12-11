############################################################
## 03b_R1C6_DEV_composition.R
##
## Recompute developmental composition robustness. The old 03
## composition analysis used developmental-state ratios and is not
## the same perturbation design as the current split 02/common LLS
## composition checks, so this script reruns the DEV calculation
## explicitly through shared common helpers.
############################################################

source("03_DEV_common.R")

dev <- load_dev_inputs(load_single_cell = TRUE)
baseline <- make_dev_baseline(dev)
summaries <- list()

for (ratio_name in names(DEV_STATE_RATIOS)) {
    ratio <- DEV_STATE_RATIOS[[ratio_name]]
    for (rep_i in seq_len(R1C6_N_REP)) {
        seed <- R1C6_SEED + rep_i
        idx <- sample_dev_state_ratio(dev$meta, ratio, seed = seed)
        cells <- rownames(dev$meta)[idx]
        keep_cols <- intersect(cells, colnames(dev$atac_raw))
        if (length(keep_cols) < 100L) {
            stop("Too few sampled cells for developmental-state composition perturbation: ", ratio_name)
        }

        agg2 <- inferc.aggMat(
            as.matrix(dev$atac_raw[, keep_cols, drop = FALSE]),
            dev$umap[keep_cols, , drop = FALSE],
            clstNum = min(1000L, max(50L, floor(length(keep_cols) / 5L))),
            seed = seed
        )
        res <- calc_dev_from_inputs(agg2$agg, dev$conns, dev$phylop, agg2$clst)
        summary <- evaluate_dev_result(
            res,
            age = dev$age[match(keep_cols, rownames(dev$meta))],
            meta = dev$meta[keep_cols, , drop = FALSE],
            baseline_cell_score = baseline$cell_score[match(keep_cols, rownames(dev$meta))],
            label_cols = list(
                perturbation = "developmental_state_composition",
                level = ratio_name,
                replicate = rep_i
            ),
            n_peaks = nrow(agg2$agg),
            total_counts = sum(as_numeric_matrix(agg2$agg), na.rm = TRUE)
        )
        summaries[[length(summaries) + 1L]] <- summary
    }
}

write_dev_summary(
    do.call(rbind, summaries),
    "R1C6_DEV_composition_summary.tsv"
)

