############################################################
## 14_Enhlink_common_subset_Fig1B_ttest.R
##
## Reviewer 1 - Comment 3 benchmark
##
## Purpose:
##   Summarize the Fig. 1B-style Spearman-correlation matrix
##   for the Enhlink common-subset benchmark.
##
## Outputs:
##   1. Mean Fig. 1B value for each method.
##   2. Paired t-tests comparing InferC with each other method
##      across rows of the COR matrix.
##
## Test scopes:
##   - all_rows_including_ALL
##   - cell_types_only_excluding_ALL
############################################################

suppressPackageStartupMessages({
    ## Base R only.
})


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
enhlink_dir <- file.path(work_dir, "Enhlink_benchmark")

benchmark_stamp <- Sys.getenv(
    "ENHLINK_BENCHMARK_STAMP",
    unset = "20260912_132314_226759_v2"
)

metrics_dir <- Sys.getenv(
    "ENHLINK_COMMON_SUBSET_METRICS_OUT_DIR",
    unset = file.path(enhlink_dir, "common_subset_metrics", benchmark_stamp)
)

cor_rds <- Sys.getenv(
    "ENHLINK_COMMON_SUBSET_COR_RDS",
    unset = file.path(metrics_dir, "12_Enhlink_common_subset_COR.rds")
)

summary_txt <- Sys.getenv(
    "ENHLINK_COMMON_SUBSET_METRICS_SUMMARY",
    unset = file.path(metrics_dir, "12_Enhlink_common_subset_metrics_summary.txt")
)

out_dir <- Sys.getenv(
    "ENHLINK_FIG1B_TTEST_OUT_DIR",
    unset = metrics_dir
)

mean_tsv <- file.path(out_dir, "14_Enhlink_common_subset_Fig1B_method_means.tsv")
ttest_tsv <- file.path(out_dir, "14_Enhlink_common_subset_Fig1B_paired_ttest.tsv")
summary_file <- file.path(out_dir, "14_Enhlink_common_subset_Fig1B_ttest_summary.txt")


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

    if (length(values) == 0L) {
        stop("No numeric rows parsed from Fig. 1B COR matrix in: ", path)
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

mean_rows <- function(cor_mat, scope_name, row_keep) {
    data.frame(
        scope = scope_name,
        method = colnames(cor_mat),
        n_rows = length(row_keep),
        mean_value = vapply(cor_mat[row_keep, , drop = FALSE], mean, numeric(1)),
        sd_value = vapply(cor_mat[row_keep, , drop = FALSE], sd, numeric(1)),
        min_value = vapply(cor_mat[row_keep, , drop = FALSE], min, numeric(1)),
        max_value = vapply(cor_mat[row_keep, , drop = FALSE], max, numeric(1)),
        stringsAsFactors = FALSE
    )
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
## 3. Load COR matrix and calculate
############################################################

log_section("01. LOAD FIG. 1B COR MATRIX")

COR <- load_cor_matrix()
method_order <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "Enhlink")
missing_methods <- setdiff(method_order, colnames(COR))
if (length(missing_methods) > 0L) {
    stop("COR matrix lacks methods: ", paste(missing_methods, collapse = ", "))
}
COR <- COR[, method_order, drop = FALSE]

cat("COR rows:", paste(rownames(COR), collapse = ", "), "\n")
cat("COR columns:", paste(colnames(COR), collapse = ", "), "\n")

all_rows <- rownames(COR)
cell_type_rows <- setdiff(rownames(COR), "ALL")
if (length(cell_type_rows) < 2L) {
    stop("Need at least two non-ALL rows for cell-type-only paired t-tests.")
}

means <- rbind(
    mean_rows(COR, "all_rows_including_ALL", all_rows),
    mean_rows(COR, "cell_types_only_excluding_ALL", cell_type_rows)
)

other_methods <- setdiff(method_order, "InferC")
ttests <- do.call(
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

print(means)
print(ttests)


############################################################
## 4. Save
############################################################

log_section("02. SAVE OUTPUTS")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.table(means, mean_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(ttests, ttest_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)

capture.output(
    {
        cat("Enhlink common-subset Fig. 1B means and paired t-tests\n")
        cat("=====================================================\n\n")
        cat("Input COR RDS: ", cor_rds, "\n", sep = "")
        cat("Fallback summary TXT: ", summary_txt, "\n", sep = "")
        cat("Rows in COR matrix: ", paste(rownames(COR), collapse = ", "), "\n", sep = "")
        cat("Methods: ", paste(colnames(COR), collapse = ", "), "\n\n", sep = "")

        cat("Method means:\n")
        print(means)

        cat("\nPaired t-tests, InferC vs other methods:\n")
        print(ttests)

        cat("\nOutput mean TSV: ", mean_tsv, "\n", sep = "")
        cat("Output t-test TSV: ", ttest_tsv, "\n", sep = "")
    },
    file = summary_file
)

cat("Fig. 1B method mean TSV:", mean_tsv, "\n")
cat("Fig. 1B paired t-test TSV:", ttest_tsv, "\n")
cat("Summary:", summary_file, "\n")

log_section("14_Enhlink_common_subset_Fig1B_ttest.R FINISHED")
