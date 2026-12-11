############################################################
## 03d_R1C6_DEV_peak_random_removal.R
##
## Recompute developmental random peak-removal robustness.
## The old 03 used subset_peaks_random(), but its seed rule did
## not include the 02d level-specific offset. This script mirrors
## 02d exactly for the perturbation levels and seed rule.
############################################################

source("03_DEV_common.R")

dev <- load_dev_inputs(load_single_cell = FALSE)
baseline <- make_dev_baseline(dev)
out_file <- file.path(DEV_OUT_DIR, "R1C6_DEV_peak_random_removal_summary.tsv")
completed_keys <- character(0)
if (file.exists(out_file)) {
    old <- read.table(out_file, sep = "\t", header = TRUE, check.names = FALSE)
    completed_keys <- unique(paste(old$perturbation, old$level, old$replicate, sep = "\t"))
}

append_dev_result <- function(x) {
    write.table(x, out_file, sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = !file.exists(out_file), append = file.exists(out_file))
}

for (keep_fraction in PEAK_RANDOM_KEEP_LEVELS) {
    for (rep_i in seq_len(R1C6_N_REP)) {
        key <- paste("peak_random_removal", keep_fraction, rep_i, sep = "\t")
        if (key %in% completed_keys) {
            message("Skipping completed: peak_random_removal ", keep_fraction,
                    " replicate ", rep_i)
            next
        }
        seed <- R1C6_SEED + 30000L + as.integer(keep_fraction * 1000L) + rep_i
        mat2 <- subset_peaks_random(dev$mat, keep_fraction = keep_fraction, seed = seed)
        res <- calc_dev_from_inputs(mat2, dev$conns, dev$phylop, dev$agg$clst)
        summary <- evaluate_dev_result(
            res,
            age = dev$age,
            meta = dev$meta,
            baseline_cell_score = baseline$cell_score,
            label_cols = list(
                perturbation = "peak_random_removal",
                level = keep_fraction,
                replicate = rep_i
            ),
            n_peaks = nrow(mat2),
            total_counts = sum(as_numeric_matrix(mat2), na.rm = TRUE)
        )
        append_dev_result(summary)
        completed_keys <- c(completed_keys, key)
        message("Completed: peak_random_removal ", keep_fraction,
                " replicate ", rep_i)
    }
}

message("Wrote: ", out_file)
