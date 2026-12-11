############################################################
## 02b_R1C6_LLS_celltype_composition.R
############################################################

source("02_LLS_common.R")

fi <- load_frontal_inputs()
out_file <- file.path(LLS_OUT_DIR, "R1C6_LLS_celltype_composition_summary.tsv")

completed_keys <- character(0)
if (file.exists(out_file)) {
    old <- read.table(out_file, sep = "\t", header = TRUE, check.names = FALSE)
    completed_keys <- unique(paste(old$perturbation, old$level, old$replicate, sep = "\t"))
    message("Found existing output with ", length(completed_keys), " completed condition/replicate keys.")
}

append_lls_result <- function(x) {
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

for (target_type in LLS_COMPOSITION_TARGET_TYPES) {
    for (factor in LLS_COMPOSITION_FACTORS) {
        for (rep_i in seq_len(R1C6_N_REP)) {
            seed <- R1C6_SEED + rep_i + as.integer(factor * 1000)
            level <- paste0(target_type, "_", factor, "x")
            key <- paste("cell_type_composition", level, rep_i, sep = "\t")
            if (key %in% completed_keys) {
                message("Skipping completed: ", level, " replicate ", rep_i)
                next
            }
            sampled_cells <- sample_celltype_factor(fi$type, target_type, factor, seed)
            perturbed_type <- calc_type_ils_from_matrix(
                fi$mat[, sampled_cells, drop = FALSE],
                fi$vec[sampled_cells, , drop = FALSE],
                fi$type[sampled_cells],
                seed = seed
            )
            res <- evaluate_lls_benchmark(
                perturbed_type,
                conns_all,
                count_all,
                label_cols = list(
                    perturbation = "cell_type_composition",
                    level = level,
                    replicate = rep_i
                )
            )
            res$summary$stability_vs_original <- safe_cor(as.numeric(type_ils), as.numeric(perturbed_type))
            append_lls_result(res$summary)
            completed_keys <- c(completed_keys, key)
            message("Completed: ", level, " replicate ", rep_i)
        }
    }
}

message("Wrote: ", out_file)
