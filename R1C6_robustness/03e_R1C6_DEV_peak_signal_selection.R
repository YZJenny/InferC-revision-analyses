############################################################
## 03e_R1C6_DEV_peak_signal_selection.R
##
## Reuse extracted signal-selection results and append only missing
## peak-retention levels.
############################################################

source("03_DEV_common.R")

out_file <- file.path(DEV_OUT_DIR, "R1C6_DEV_peak_signal_selection_summary.tsv")
if (!file.exists(out_file)) {
    extract_old_dev_perturbations(
        perturbations = "peak_signal_selection",
        output_file = basename(out_file)
    )
}

dev <- load_dev_inputs(load_single_cell = FALSE)
baseline <- make_dev_baseline(dev)
old <- read.table(out_file, sep = "\t", header = TRUE, check.names = FALSE)
completed_keys <- unique(paste(old$perturbation, old$level, old$replicate, sep = "\t"))

append_dev_result <- function(x) {
    write.table(x, out_file, sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = FALSE, append = TRUE)
}

for (keep_fraction in PEAK_SIGNAL_KEEP_LEVELS) {
    key <- paste("peak_signal_selection", keep_fraction, 0, sep = "\t")
    if (key %in% completed_keys) {
        message("Skipping completed: peak_signal_selection ", keep_fraction)
        next
    }
    mat2 <- subset_peaks_signal(dev$mat, keep_fraction = keep_fraction)
    res <- calc_dev_from_inputs(mat2, dev$conns, dev$phylop, dev$agg$clst)
    summary <- evaluate_dev_result(
        res,
        age = dev$age,
        meta = dev$meta,
        baseline_cell_score = baseline$cell_score,
        label_cols = list(
            perturbation = "peak_signal_selection",
            level = keep_fraction,
            replicate = 0
        ),
        n_peaks = nrow(mat2),
        total_counts = sum(as_numeric_matrix(mat2), na.rm = TRUE)
    )
    append_dev_result(summary)
    completed_keys <- c(completed_keys, key)
    message("Completed: peak_signal_selection ", keep_fraction)
}

message("Wrote: ", out_file)
