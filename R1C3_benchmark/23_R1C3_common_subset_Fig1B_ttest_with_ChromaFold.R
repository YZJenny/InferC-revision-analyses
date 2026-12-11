############################################################
## 23_R1C3_common_subset_Fig1B_ttest_with_ChromaFold.R
##
## Reviewer 1 - Comment 3 benchmark
##
## Purpose:
##   Perform paired t-tests for the Fig. 1B-style Spearman-correlation
##   boxplot on the six-method ChromaFold common subset.
##
## Test:
##   InferC is compared with each other method across rows of the COR matrix.
##   Two scopes are reported:
##     1. all_rows_including_ALL: AS, MG, NE, NI, OD, OP, ALL
##     2. cell_types_only_excluding_ALL: AS, MG, NE, NI, OD, OP
############################################################

suppressPackageStartupMessages({
    ## Base R only.
})


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
out_root <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_OUT_ROOT",
    unset = file.path(work_dir, "R1C3_common_subset_with_ChromaFold")
)

metrics_dir <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_METRICS_OUT_DIR",
    unset = file.path(out_root, "metrics")
)

cor_rds <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_COR_RDS",
    unset = file.path(metrics_dir, "21_common_subset_with_ChromaFold_COR.rds")
)

summary_txt <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_SUMMARY_TXT",
    unset = file.path(metrics_dir, "21_common_subset_with_ChromaFold_metrics_summary.txt")
)

out_dir <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_FIG1B_TTEST_OUT_DIR",
    unset = metrics_dir
)

out_tsv <- file.path(out_dir, "23_common_subset_with_ChromaFold_Fig1B_paired_ttest.tsv")
summary_file <- file.path(out_dir, "23_common_subset_with_ChromaFold_Fig1B_paired_ttest_summary.txt")


############################################################
## 2. Helpers
############################################################

log_section <- function(title) {
    cat("\n")
    cat("============================================================\n")
    cat(title, "\n", sep = "")
    cat("============================================================\n")
}

parse_cor_from_summary <- function(path) {
    if (!file.exists(path)) {
        stop("Neither COR RDS nor summary TXT exists. Missing summary: ", path)
    }

    x <- readLines(path, warn = FALSE)
    start <- grep("^Fig\\. 1B COR matrix:", x)
    end <- grep("^Fig\\. 1D AUC matrix:", x)
    if (length(start) == 0L || length(end) == 0L || end[1L] <= start[1L]) {
        stop("Could not locate Fig. 1B COR matrix in summary: ", path)
    }

    block <- x[(start[1L] + 1L):(end[1L] - 1L)]
    block <- block[nzchar(trimws(block))]
    block <- block[!grepl("^\\s*$", block)]

    header <- strsplit(trimws(block[1L]), "\\s+")[[1L]]
    data_lines <- block[-1L]
    row_names <- character()
    values <- list()
    for (line in data_lines) {
        parts <- strsplit(trimws(line), "\\s+")[[1L]]
        if (length(parts) != length(header) + 1L) {
            next
        }
        row_names <- c(row_names, parts[1L])
        values[[length(values) + 1L]] <- as.numeric(parts[-1L])
    }

    mat <- do.call(rbind, values)
    colnames(mat) <- header
    rownames(mat) <- row_names
    as.data.frame(mat, check.names = FALSE)
}

load_cor_matrix <- function() {
    if (file.exists(cor_rds)) {
        return(as.data.frame(readRDS(cor_rds), check.names = FALSE))
    }
    parse_cor_from_summary(summary_txt)
}

paired_test_row <- function(cor_mat, method, scope_name, row_keep) {
    x <- as.numeric(cor_mat[row_keep, "InferC"])
    y <- as.numeric(cor_mat[row_keep, method])

    tt_two_sided <- t.test(x, y, paired = TRUE, alternative = "two.sided")
    tt_greater <- t.test(x, y, paired = TRUE, alternative = "greater")

    data.frame(
        scope = scope_name,
        compared_method = method,
        n_rows = length(x),
        inferc_mean = mean(x),
        method_mean = mean(y),
        mean_difference_inferc_minus_method = mean(x - y),
        sd_difference = sd(x - y),
        se_difference = sd(x - y) / sqrt(length(x)),
        t_statistic_two_sided = unname(tt_two_sided$statistic),
        df = unname(tt_two_sided$parameter),
        p_value_two_sided = tt_two_sided$p.value,
        p_value_inferc_greater = tt_greater$p.value,
        stringsAsFactors = FALSE
    )
}


############################################################
## 3. Load COR matrix and run tests
############################################################

log_section("01. LOAD FIG. 1B COR MATRIX")

COR <- load_cor_matrix()
method_order <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "ChromaFold")
missing_methods <- setdiff(method_order, colnames(COR))
if (length(missing_methods) > 0L) {
    stop("COR matrix lacks methods: ", paste(missing_methods, collapse = ", "))
}
COR <- COR[, method_order, drop = FALSE]

cat("COR rows:", paste(rownames(COR), collapse = ", "), "\n")
cat("COR columns:", paste(colnames(COR), collapse = ", "), "\n")

other_methods <- setdiff(method_order, "InferC")
all_rows <- rownames(COR)
cell_type_rows <- setdiff(rownames(COR), "ALL")

out <- do.call(
    rbind,
    c(
        lapply(other_methods, paired_test_row,
               cor_mat = COR,
               scope_name = "all_rows_including_ALL",
               row_keep = all_rows),
        lapply(other_methods, paired_test_row,
               cor_mat = COR,
               scope_name = "cell_types_only_excluding_ALL",
               row_keep = cell_type_rows)
    )
)

print(out)


############################################################
## 4. Save
############################################################

log_section("02. SAVE OUTPUTS")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.table(out, out_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)

capture.output(
    {
        cat("Fig. 1B paired t-tests: InferC vs other methods\n")
        cat("================================================\n\n")
        cat("Input COR RDS: ", cor_rds, "\n", sep = "")
        cat("Fallback summary TXT: ", summary_txt, "\n", sep = "")
        cat("Rows in COR matrix: ", paste(rownames(COR), collapse = ", "), "\n", sep = "")
        cat("Methods: ", paste(colnames(COR), collapse = ", "), "\n\n", sep = "")
        print(out)
        cat("\nOutput TSV: ", out_tsv, "\n", sep = "")
    },
    file = summary_file
)

cat("Fig. 1B paired t-test TSV:", out_tsv, "\n")
cat("Summary:", summary_file, "\n")

log_section("23_R1C3_common_subset_Fig1B_ttest_with_ChromaFold.R FINISHED")
