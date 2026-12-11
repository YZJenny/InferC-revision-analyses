############################################################
## 02e_R1C6_LLS_peak_signal_selection.R
############################################################

source("02_LLS_common.R")

fi <- load_frontal_inputs()
out_file <- file.path(LLS_OUT_DIR, "R1C6_LLS_peak_signal_selection_summary.tsv")
completed_keys <- character(0)
if (file.exists(out_file)) {
    old <- read.table(out_file, sep = "\t", header = TRUE, check.names = FALSE)
    completed_keys <- unique(paste(old$perturbation, old$level, old$replicate, sep = "\t"))
}

append_lls_result <- function(x) {
    write.table(x, out_file, sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = !file.exists(out_file), append = file.exists(out_file))
}

for (keep_fraction in PEAK_SIGNAL_KEEP_LEVELS) {
    key <- paste("peak_signal_selection", keep_fraction, 0, sep = "\t")
    if (key %in% completed_keys) {
        message("Skipping completed: peak_signal_selection ", keep_fraction)
        next
    }
    seed <- R1C6_SEED + 40000L + as.integer(keep_fraction * 1000L)
    mat2 <- subset_peaks_signal(fi$mat, keep_fraction = keep_fraction)
    perturbed_type <- calc_type_ils_from_matrix(mat2, fi$vec, fi$type, seed = seed)
    res <- evaluate_lls_benchmark(
        perturbed_type,
        conns_all,
        count_all,
        label_cols = list(
            perturbation = "peak_signal_selection",
            level = keep_fraction,
            replicate = 0
        )
    )
    common_pairs <- intersect(rownames(type_ils), rownames(perturbed_type))
    res$summary$stability_vs_original <- safe_cor(
        as.numeric(type_ils[common_pairs, , drop = FALSE]),
        as.numeric(perturbed_type[common_pairs, , drop = FALSE])
    )
    append_lls_result(res$summary)
    completed_keys <- c(completed_keys, key)
    message("Completed: peak_signal_selection ", keep_fraction)
}

message("Wrote: ", out_file)
