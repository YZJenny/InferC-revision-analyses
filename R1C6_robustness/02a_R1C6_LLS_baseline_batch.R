############################################################
## 02a_R1C6_LLS_baseline_batch.R
############################################################

source("02_LLS_common.R")

ils_mat <- read_required_rds(FRONTAL_FILES$ils_mat, "inferloop_ILS_MAT")
tag <- get_default_bin_type_tag()
out_file <- file.path(LLS_OUT_DIR, "R1C6_LLS_baseline_batch_summary.tsv")

if (!file.exists(out_file)) {
    write_lls_summary(get_baseline_summary(), basename(out_file))
}

old <- read.table(out_file, sep = "\t", header = TRUE, check.names = FALSE)
completed_keys <- unique(paste(old$perturbation, old$level, old$replicate, sep = "\t"))

append_lls_result <- function(x) {
    write.table(x, out_file, sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = FALSE, append = TRUE)
}

for (pair_i in seq_along(BATCH_DROPOUT_PAIRS)) {
    pair <- BATCH_DROPOUT_PAIRS[[pair_i]]
    for (rep_i in seq_len(R1C6_N_REP)) {
        level <- paste0(pair[[1]], "_vs_", pair[[2]])
        key <- paste("batch_dropout", level, rep_i, sep = "\t")
        if (key %in% completed_keys) {
            message("Skipping completed: batch_dropout ", level, " replicate ", rep_i)
            next
        }
        seed <- R1C6_SEED + pair_i * 1000L + rep_i
        perturbed_ils <- dropout_matrix(ils_mat, rate = pair[[2]], seed = seed)
        perturbed_type <- make_type_ils_from_ils(perturbed_ils, tag)
        res <- evaluate_lls_benchmark(
            perturbed_type,
            conns_all,
            count_all,
            label_cols = list(
                perturbation = "batch_dropout",
                level = level,
                replicate = rep_i
            )
        )
        res$summary$stability_vs_original <- safe_cor(as.numeric(type_ils), as.numeric(perturbed_type))
        append_lls_result(res$summary)
        completed_keys <- c(completed_keys, key)
        message("Completed: batch_dropout ", level, " replicate ", rep_i)
    }
}

message("Wrote: ", out_file)
