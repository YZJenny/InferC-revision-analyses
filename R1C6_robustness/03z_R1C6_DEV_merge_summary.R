############################################################
## 03z_R1C6_DEV_merge_summary.R
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))

files <- file.path(
    DEV_OUT_DIR,
    c(
        "R1C6_DEV_baseline_batch_summary.tsv",
        "R1C6_DEV_composition_summary.tsv",
        "R1C6_DEV_sequencing_depth_summary.tsv",
        "R1C6_DEV_peak_random_removal_summary.tsv",
        "R1C6_DEV_peak_signal_selection_summary.tsv"
    )
)

missing <- files[!file.exists(files)]
if (length(missing) > 0L) {
    stop("Missing DEV split summary files:\n", paste(missing, collapse = "\n"))
}

out <- do.call(rbind, lapply(files, function(f) {
    read.table(f, sep = "\t", header = TRUE, check.names = FALSE)
}))

required_cols <- c(
    "analysis",
    "perturbation",
    "level",
    "replicate",
    "subset",
    "stability_spearman",
    "performance_spearman",
    "n_cells",
    "n_peaks",
    "total_counts"
)
missing_cols <- setdiff(required_cols, colnames(out))
if (length(missing_cols) > 0L) {
    stop("Merged DEV summary is missing required columns: ", paste(missing_cols, collapse = ", "))
}

write.table(
    out,
    file.path(DEV_OUT_DIR, "R1C6_DEV_robustness_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    out,
    file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_summary.standard_long.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

message("Wrote merged DEV summary: ", file.path(DEV_OUT_DIR, "R1C6_DEV_robustness_summary.tsv"))
