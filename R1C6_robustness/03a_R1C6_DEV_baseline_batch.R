############################################################
## 03a_R1C6_DEV_baseline_batch.R
##
## Reuse extracted baseline/batch results and append only missing
## perturbation/replicate keys.
############################################################

source("03_DEV_common.R")

out_file <- file.path(DEV_OUT_DIR, "R1C6_DEV_baseline_batch_summary.tsv")
if (!file.exists(out_file)) {
    extract_old_dev_perturbations(
        perturbations = c("baseline", "batch_dropout"),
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

for (pair_i in seq_along(BATCH_DROPOUT_PAIRS)) {
    pair <- BATCH_DROPOUT_PAIRS[[pair_i]]
    level <- paste0(pair[[1]], "_vs_", pair[[2]])
    for (rep_i in seq_len(R1C6_N_REP)) {
        key <- paste("batch_dropout", level, rep_i, sep = "\t")
        if (key %in% completed_keys) {
            message("Skipping completed: batch_dropout ", level, " replicate ", rep_i)
            next
        }
        seed <- R1C6_SEED + pair_i * 1000L + rep_i
        mat2 <- dropout_matrix(dev$mat, rate = pair[[2]], seed = seed)
        res <- calc_dev_from_inputs(mat2, dev$conns, dev$phylop, dev$agg$clst)
        summary <- evaluate_dev_result(
            res,
            age = dev$age,
            meta = dev$meta,
            baseline_cell_score = baseline$cell_score,
            label_cols = list(
                perturbation = "batch_dropout",
                level = level,
                replicate = rep_i
            ),
            n_peaks = nrow(mat2),
            total_counts = sum(as_numeric_matrix(mat2), na.rm = TRUE)
        )
        append_dev_result(summary)
        completed_keys <- c(completed_keys, key)
        message("Completed: batch_dropout ", level, " replicate ", rep_i)
    }
}

message("Wrote: ", out_file)
