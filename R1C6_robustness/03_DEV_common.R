############################################################
## 03_DEV_common.R
##
## Shared setup and helpers for split developmental
## DevScore robustness scripts.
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

load_dev_inputs <- function(load_single_cell = FALSE) {
    out <- list(
        meta = read_required_rds(DEV_FILES$meta, "developmental metadata"),
        age = read_required_rds(DEV_FILES$age, "developmental age"),
        agg = read_required_rds(DEV_FILES$agg, "developmental AGG"),
        conns = read_required_rds(DEV_FILES$conns_d, "developmental conns_D"),
        phylop = read.table(DEV_FILES$phylop, sep = "\t")
    )
    out$mat <- as_numeric_matrix(out$agg$agg, "AGG$agg")
    if (load_single_cell) {
        out$atac_raw <- read_required_rds(DEV_FILES$atac, "developmental ATAC matrix")
        out$umap <- read_required_rds(DEV_FILES$umap, "developmental UMAP")
    }
    out
}

write_dev_summary <- function(summary_df, file_name) {
    out_file <- file.path(DEV_OUT_DIR, file_name)
    write.table(summary_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    message("Wrote: ", out_file)
}

make_dev_baseline <- function(dev) {
    calc_dev_from_inputs(dev$mat, dev$conns, dev$phylop, dev$agg$clst)
}

standardize_dev_summary <- function(summary_df, n_peaks, total_counts, analysis = "DEV") {
    if (!("lineage" %in% colnames(summary_df))) {
        stop("Developmental summary is missing lineage/subset information.")
    }
    if (!("performance" %in% colnames(summary_df))) {
        stop("Developmental summary is missing performance.")
    }
    if (!("stability_vs_original" %in% colnames(summary_df))) {
        summary_df$stability_vs_original <- NA_real_
    }
    out <- data.frame(
        analysis = analysis,
        perturbation = summary_df$perturbation,
        level = as.character(summary_df$level),
        replicate = as.integer(summary_df$replicate),
        subset = summary_df$lineage,
        stability_spearman = as.numeric(summary_df$stability_vs_original),
        performance_spearman = as.numeric(summary_df$performance),
        n_cells = as.integer(summary_df$n_cells),
        n_peaks = as.integer(n_peaks),
        total_counts = as.numeric(total_counts),
        stringsAsFactors = FALSE
    )
    if ("spearman_score_age" %in% colnames(summary_df)) {
        out$spearman_score_age <- as.numeric(summary_df$spearman_score_age)
    }
    out
}

old_dev_summary_file <- function() {
    file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_summary.tsv")
}

read_old_dev_summary <- function() {
    old_file <- old_dev_summary_file()
    require_file(
        old_file,
        paste0(
            "old developmental summary; run/extract from the original 03_R1C6_devscore_robustness.R first, ",
            "or set DEV_OUT_DIR/R1C6_devscore_robustness_summary.tsv"
        )
    )
    read.table(old_file, sep = "\t", header = TRUE, check.names = FALSE)
}

summarize_old_dev_matrix_stats <- function(dev, perturbation, level, replicate) {
    if (perturbation == "baseline") {
        mat2 <- dev$mat
    } else if (perturbation == "batch_dropout") {
        pair_levels <- vapply(
            BATCH_DROPOUT_PAIRS,
            function(x) paste0(x[[1]], "_vs_", x[[2]]),
            character(1)
        )
        pair_i <- match(as.character(level), pair_levels)
        if (is.na(pair_i)) stop("Unknown batch_dropout level in old summary: ", level)
        seed <- R1C6_SEED + pair_i * 1000L + as.integer(replicate)
        mat2 <- dropout_matrix(dev$mat, rate = BATCH_DROPOUT_PAIRS[[pair_i]][[2]], seed = seed)
    } else if (perturbation == "peak_random_removal") {
        seed <- R1C6_SEED + as.integer(replicate)
        mat2 <- subset_peaks_random(dev$mat, keep_fraction = as.numeric(level), seed = seed)
    } else if (perturbation == "peak_signal_selection") {
        mat2 <- subset_peaks_signal(dev$mat, keep_fraction = as.numeric(level))
    } else {
        stop("Unsupported old developmental perturbation for extraction: ", perturbation)
    }
    data.frame(
        n_peaks = nrow(mat2),
        total_counts = sum(as_numeric_matrix(mat2), na.rm = TRUE),
        stringsAsFactors = FALSE
    )
}

extract_old_dev_perturbations <- function(perturbations, output_file) {
    dev <- load_dev_inputs(load_single_cell = FALSE)
    old <- read_old_dev_summary()
    old <- old[old$perturbation %in% perturbations, , drop = FALSE]
    if (nrow(old) == 0L) {
        stop("No matching old developmental rows for: ", paste(perturbations, collapse = ", "))
    }

    keys <- unique(old[, c("perturbation", "level", "replicate"), drop = FALSE])
    stats <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
        k <- keys[i, , drop = FALSE]
        cbind(k, summarize_old_dev_matrix_stats(dev, k$perturbation, k$level, k$replicate))
    }))

    merged <- merge(old, stats, by = c("perturbation", "level", "replicate"), all.x = TRUE, sort = FALSE)
    out <- standardize_dev_summary(
        merged,
        n_peaks = merged$n_peaks,
        total_counts = merged$total_counts
    )
    write_dev_summary(out, output_file)
}

evaluate_dev_result <- function(res, age, meta, baseline_cell_score, label_cols, n_peaks, total_counts) {
    summary <- evaluate_dev_score(
        res$cell_score,
        age,
        meta,
        label_cols = label_cols
    )
    summary$stability_vs_original <- safe_cor(baseline_cell_score, res$cell_score)
    standardize_dev_summary(summary, n_peaks = n_peaks, total_counts = total_counts)
}
