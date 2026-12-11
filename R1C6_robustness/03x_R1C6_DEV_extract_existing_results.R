############################################################
## 03x_R1C6_DEV_extract_existing_results.R
##
## Lightweight extraction of developmental DevScore results
## that do not need rerunning. This script intentionally reads
## only the old summary table, not the large DEV RDS objects.
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))
source(file.path(script_dir, "01_R1C6_common_functions.R"))

old_file <- file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_summary.tsv")
require_file(old_file, "old developmental summary")

old <- read.table(old_file, sep = "\t", header = TRUE, check.names = FALSE)

standardize_existing <- function(x) {
    required <- c(
        "perturbation",
        "level",
        "replicate",
        "lineage",
        "n_cells",
        "performance",
        "stability_vs_original"
    )
    missing <- setdiff(required, colnames(x))
    if (length(missing) > 0L) {
        stop("Old DEV summary is missing required columns: ", paste(missing, collapse = ", "))
    }

    out <- data.frame(
        analysis = "DEV",
        perturbation = x$perturbation,
        level = as.character(x$level),
        replicate = as.integer(x$replicate),
        subset = x$lineage,
        stability_spearman = as.numeric(x$stability_vs_original),
        performance_spearman = as.numeric(x$performance),
        n_cells = as.integer(x$n_cells),
        n_peaks = NA_integer_,
        total_counts = NA_real_,
        stringsAsFactors = FALSE
    )
    if ("spearman_score_age" %in% colnames(x)) {
        out$spearman_score_age <- as.numeric(x$spearman_score_age)
    }
    out
}

write_existing <- function(perturbations, file_name) {
    x <- old[old$perturbation %in% perturbations, , drop = FALSE]
    if (nrow(x) == 0L) {
        stop("No rows found for perturbation(s): ", paste(perturbations, collapse = ", "))
    }
    out_file <- file.path(DEV_OUT_DIR, file_name)
    write.table(
        standardize_existing(x),
        out_file,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
    message("Wrote: ", out_file)
}

write_existing(
    perturbations = c("baseline", "batch_dropout"),
    file_name = "R1C6_DEV_baseline_batch_summary.tsv"
)

write_existing(
    perturbations = "peak_signal_selection",
    file_name = "R1C6_DEV_peak_signal_selection_summary.tsv"
)

message("Extracted existing DEV results without loading large DEV RDS objects.")
