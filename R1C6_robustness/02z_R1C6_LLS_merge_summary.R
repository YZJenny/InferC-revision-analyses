############################################################
## 02z_R1C6_LLS_merge_summary.R
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))

files <- file.path(
    LLS_OUT_DIR,
    c(
        "R1C6_LLS_baseline_batch_summary.tsv",
        "R1C6_LLS_celltype_composition_summary.tsv",
        "R1C6_LLS_sequencing_depth_summary.tsv",
        "R1C6_LLS_peak_random_removal_summary.tsv",
        "R1C6_LLS_peak_signal_selection_summary.tsv"
    )
)

missing <- files[!file.exists(files)]
if (length(missing) > 0L) {
    stop("Missing LLS split summary files:\n", paste(missing, collapse = "\n"))
}

out <- do.call(rbind, lapply(files, function(f) {
    read.table(f, sep = "\t", header = TRUE, check.names = FALSE)
}))

write.table(
    out,
    file.path(LLS_OUT_DIR, "R1C6_LLS_robustness_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

message("Wrote merged LLS summary: ", file.path(LLS_OUT_DIR, "R1C6_LLS_robustness_summary.tsv"))

