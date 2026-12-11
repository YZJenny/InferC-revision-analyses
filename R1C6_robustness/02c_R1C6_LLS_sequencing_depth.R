############################################################
## 02c_R1C6_LLS_sequencing_depth.R
############################################################

source("02_LLS_common.R")

fi <- load_frontal_inputs()
summaries <- list()

for (keep_fraction in DEPTH_LEVELS) {
    for (rep_i in seq_len(R1C6_N_REP)) {
        seed <- R1C6_SEED + 20000L + as.integer(keep_fraction * 1000L) + rep_i
        mat2 <- thin_count_matrix(fi$mat, keep_fraction = keep_fraction, seed = seed)
        perturbed_type <- calc_type_ils_from_matrix(mat2, fi$vec, fi$type, seed = seed)
        res <- evaluate_lls_benchmark(
            perturbed_type,
            conns_all,
            count_all,
            label_cols = list(
                perturbation = "sequencing_depth",
                level = keep_fraction,
                replicate = rep_i
            )
        )
        res$summary$stability_vs_original <- safe_cor(as.numeric(type_ils), as.numeric(perturbed_type))
        summaries[[length(summaries) + 1L]] <- res$summary
    }
}

write_lls_summary(do.call(rbind, summaries), "R1C6_LLS_sequencing_depth_summary.tsv")

