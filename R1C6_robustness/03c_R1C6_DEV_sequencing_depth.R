############################################################
## 03c_R1C6_DEV_sequencing_depth.R
##
## New developmental sequencing-depth robustness. This mirrors
## 02c by using thin_count_matrix(), DEPTH_LEVELS, and the same
## seed rule: R1C6_SEED + 20000L + keep_fraction * 1000L + replicate.
############################################################

source("03_DEV_common.R")

dev <- load_dev_inputs(load_single_cell = TRUE)
baseline <- make_dev_baseline(dev)
out_file <- file.path(DEV_OUT_DIR, "R1C6_DEV_sequencing_depth_summary.tsv")

completed_keys <- character(0)
if (file.exists(out_file)) {
    old <- read.table(out_file, sep = "\t", header = TRUE, check.names = FALSE)
    completed_keys <- unique(paste(old$perturbation, old$level, old$replicate, sep = "\t"))
    message("Found existing output with ", length(completed_keys), " completed condition/replicate keys.")
}

append_dev_result <- function(x) {
    write.table(
        x,
        out_file,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = !file.exists(out_file),
        append = file.exists(out_file)
    )
}

for (keep_fraction in DEPTH_LEVELS) {
    for (rep_i in seq_len(R1C6_N_REP)) {
        key <- paste("sequencing_depth", keep_fraction, rep_i, sep = "\t")
        if (key %in% completed_keys) {
            message("Skipping completed: sequencing_depth ", keep_fraction, " replicate ", rep_i)
            next
        }
        seed <- R1C6_SEED + 20000L + as.integer(keep_fraction * 1000L) + rep_i
        mat2 <- thin_count_matrix(dev$atac_raw, keep_fraction = keep_fraction, seed = seed)
        agg2 <- inferc.aggMat(
            as.matrix(mat2),
            dev$umap[colnames(mat2), , drop = FALSE],
            clstNum = min(1000L, max(50L, floor(ncol(mat2) / 5L))),
            seed = seed
        )
        res <- calc_dev_from_inputs(agg2$agg, dev$conns, dev$phylop, agg2$clst)
        summary <- evaluate_dev_result(
            res,
            age = dev$age,
            meta = dev$meta,
            baseline_cell_score = baseline$cell_score,
            label_cols = list(
                perturbation = "sequencing_depth",
                level = keep_fraction,
                replicate = rep_i
            ),
            n_peaks = nrow(agg2$agg),
            total_counts = sum(as_numeric_matrix(agg2$agg), na.rm = TRUE)
        )
        append_dev_result(summary)
        completed_keys <- c(completed_keys, key)
        message("Completed: sequencing_depth ", keep_fraction, " replicate ", rep_i)
    }
}

message("Wrote: ", out_file)
