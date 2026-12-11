############################################################
## 19_ChromaFold_benchmark_metrics.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: ChromaFold
##
## Purpose:
##   Calculate ChromaFold benchmark metrics after mapping
##   predictions to the InferC candidate-pair universe.
##
## Note:
##   ChromaFold score semantics were audited against the official IMR90 chr19
##   target. Raw ChromaFold predictions are positively oriented relative to
##   official HiC z-scores, so formal benchmark metrics use raw scores only.
############################################################

suppressPackageStartupMessages({
    ## Base R only.
})


############################################################
## 1. Parameters and paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
chromafold_dir <- file.path(work_dir, "ChromaFold_benchmark")

run_stamp <- Sys.getenv(
    "CHROMAFOLD_BENCHMARK_STAMP",
    unset = "chr19_pilot"
)

mapped_dir <- Sys.getenv(
    "CHROMAFOLD_MAPPED_DIR",
    unset = file.path(chromafold_dir, "benchmark_universe", run_stamp)
)

universe_file <- file.path(
    mapped_dir,
    "ChromaFold_candidate_universe_with_scores.tsv.gz"
)

coverage_file <- file.path(
    mapped_dir,
    "18_ChromaFold_benchmark_universe_coverage.tsv"
)

out_dir <- Sys.getenv(
    "CHROMAFOLD_METRICS_OUT_DIR",
    unset = file.path(chromafold_dir, "benchmark_metrics", run_stamp)
)

metric_table_file <- file.path(
    out_dir,
    "19_ChromaFold_benchmark_metrics.tsv"
)

summary_file <- file.path(
    out_dir,
    "19_ChromaFold_benchmark_metrics_summary.txt"
)


############################################################
## 2. Helper functions
############################################################

log_section <- function(title) {
    cat("\n")
    cat("============================================================\n")
    cat(title, "\n", sep = "")
    cat("============================================================\n")
}

require_file <- function(path, label) {
    if (!file.exists(path)) {
        stop(label, " does not exist: ", path)
    }
}

read_tsv <- function(path) {
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
        con <- gzfile(path, open = "rt")
        on.exit(close(con), add = TRUE)
        return(read.delim(
            con,
            stringsAsFactors = FALSE,
            check.names = FALSE,
            quote = "",
            comment.char = ""
        ))
    }

    read.delim(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )
}

as_logical_col <- function(x) {
    if (is.logical(x)) {
        out <- x
    } else {
        out <- tolower(as.character(x)) %in% c("true", "t", "1", "yes")
    }
    out[is.na(out)] <- FALSE
    out
}

safe_spearman <- function(x, y) {
    keep <- !is.na(x) & !is.na(y)
    if (sum(keep) < 3L) {
        return(NA_real_)
    }
    suppressWarnings(cor(x[keep], y[keep], method = "spearman"))
}

auc_rank <- function(labels, scores) {
    keep <- !is.na(labels) & !is.na(scores)
    labels <- as.integer(labels[keep])
    scores <- as.numeric(scores[keep])
    n_pos <- as.numeric(sum(labels == 1L))
    n_neg <- as.numeric(sum(labels == 0L))
    if (n_pos == 0 || n_neg == 0) {
        return(NA_real_)
    }
    ranks <- rank(scores, ties.method = "average")
    (sum(ranks[labels == 1L]) - n_pos * (n_pos + 1) / 2) /
        (n_pos * n_neg)
}

average_precision <- function(labels, scores) {
    keep <- !is.na(labels) & !is.na(scores)
    labels <- as.integer(labels[keep])
    scores <- as.numeric(scores[keep])
    n_pos <- sum(labels == 1L)
    n_neg <- sum(labels == 0L)
    if (n_pos == 0L || n_neg == 0L) {
        return(NA_real_)
    }
    ord <- order(scores, decreasing = TRUE)
    labels <- labels[ord]
    scores <- scores[ord]
    score_groups <- split(seq_along(scores), scores)
    score_values <- as.numeric(names(score_groups))
    score_groups <- score_groups[order(score_values, decreasing = TRUE)]

    tp <- 0L
    fp <- 0L
    recall_prev <- 0
    ap <- 0
    for (idx in score_groups) {
        tp <- tp + sum(labels[idx] == 1L)
        fp <- fp + sum(labels[idx] == 0L)
        recall <- tp / n_pos
        precision <- tp / (tp + fp)
        ap <- ap + precision * (recall - recall_prev)
        recall_prev <- recall
    }
    ap
}

metric_row <- function(metric, label, subset, score_name,
                       n_pairs, n_positive, value, note = "") {
    data.frame(
        metric = metric,
        label = label,
        subset = subset,
        score_name = score_name,
        n_pairs = as.integer(n_pairs),
        n_positive = as.integer(n_positive),
        value = as.numeric(value),
        note = note,
        stringsAsFactors = FALSE
    )
}


############################################################
## 3. Load inputs
############################################################

log_section("01. CHECK INPUTS")

require_file(universe_file, "Mapped ChromaFold candidate-universe table")
require_file(coverage_file, "Coverage table")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Mapped universe file:", universe_file, "\n")
cat("Coverage file:", coverage_file, "\n")
cat("Output directory:", out_dir, "\n")

log_section("02. LOAD MAPPED UNIVERSE")

universe <- read_tsv(universe_file)
coverage <- read_tsv(coverage_file)

required_cols <- c(
    "pair_id",
    "experimental_count",
    "fithic_positive",
    "chromafold_scored",
    "chromafold_score_max",
    "chromafold_score_mean",
    "chromafold_n_bin_pairs"
)

missing_cols <- setdiff(required_cols, colnames(universe))
if (length(missing_cols) > 0L) {
    stop(
        "Mapped universe table is missing required columns: ",
        paste(missing_cols, collapse = ", ")
    )
}

universe$experimental_count <- as.numeric(universe$experimental_count)
universe$fithic_positive <- as_logical_col(universe$fithic_positive)
universe$chromafold_scored <- as_logical_col(universe$chromafold_scored)
universe$chromafold_score_max <- as.numeric(universe$chromafold_score_max)
universe$chromafold_score_mean <- as.numeric(universe$chromafold_score_mean)
universe$chromafold_n_bin_pairs <- as.integer(universe$chromafold_n_bin_pairs)

if (anyDuplicated(universe$pair_id) > 0L) {
    stop("Duplicated pair IDs detected in mapped universe table.")
}

scored <- universe[universe$chromafold_scored, ]

if (nrow(scored) == 0L) {
    stop("No ChromaFold-scored pairs found.")
}

cat("Mapped universe pairs:", nrow(universe), "\n")
cat("ChromaFold-scored pairs:", nrow(scored), "\n")
cat("FitHiC positives in scored pairs:", sum(scored$fithic_positive), "\n")
cat("Pairs with experimental counts:", sum(!is.na(scored$experimental_count)), "\n")


############################################################
## 4. Calculate metrics
############################################################

log_section("03. CALCULATE METRICS")

metrics <- data.frame(
    metric = character(),
    label = character(),
    subset = character(),
    score_name = character(),
    n_pairs = integer(),
    n_positive = integer(),
    value = numeric(),
    note = character(),
    stringsAsFactors = FALSE
)

append_metric <- function(row) {
    metrics <<- rbind(metrics, row)
}

count_thresholds <- c(1, 2, 5, 10, 20)
score_columns <- c(
    chromafold_score_max = "chromafold_score_max",
    chromafold_score_mean = "chromafold_score_mean"
)

subset_name <- "chromafold_scored_pairs_only"

for (score_label in names(score_columns)) {
    score_col <- score_columns[[score_label]]
    score <- scored[[score_col]]

    append_metric(
        metric_row(
            metric = "spearman",
            label = "experimental_count",
            subset = subset_name,
            score_name = score_label,
            n_pairs = sum(!is.na(score) & !is.na(scored$experimental_count)),
            n_positive = NA_integer_,
            value = safe_spearman(score, scored$experimental_count),
            note = "Calculated only on candidate pairs with ChromaFold scores."
        )
    )

    for (thr in count_thresholds) {
        label <- as.integer(scored$experimental_count >= thr)
        label_name <- paste0("experimental_count_ge_", thr)
        append_metric(
            metric_row(
                metric = "roc_auc",
                label = label_name,
                subset = subset_name,
                score_name = score_label,
                n_pairs = sum(!is.na(label) & !is.na(score)),
                n_positive = sum(label == 1L, na.rm = TRUE),
                value = auc_rank(label, score),
                note = "Calculated only on candidate pairs with ChromaFold scores."
            )
        )
        append_metric(
            metric_row(
                metric = "average_precision",
                label = label_name,
                subset = subset_name,
                score_name = score_label,
                n_pairs = sum(!is.na(label) & !is.na(score)),
                n_positive = sum(label == 1L, na.rm = TRUE),
                value = average_precision(label, score),
                note = "Calculated only on candidate pairs with ChromaFold scores."
            )
        )
    }

    fithic_label <- as.integer(scored$fithic_positive)
    append_metric(
        metric_row(
            metric = "roc_auc",
            label = "fithic_positive",
            subset = subset_name,
            score_name = score_label,
            n_pairs = sum(!is.na(fithic_label) & !is.na(score)),
            n_positive = sum(fithic_label == 1L, na.rm = TRUE),
            value = auc_rank(fithic_label, score),
            note = "Calculated only on candidate pairs with ChromaFold scores."
        )
    )
    append_metric(
        metric_row(
            metric = "average_precision",
            label = "fithic_positive",
            subset = subset_name,
            score_name = score_label,
            n_pairs = sum(!is.na(fithic_label) & !is.na(score)),
            n_positive = sum(fithic_label == 1L, na.rm = TRUE),
            value = average_precision(fithic_label, score),
            note = "Calculated only on candidate pairs with ChromaFold scores."
        )
    )
}


############################################################
## 5. Write outputs
############################################################

log_section("04. WRITE OUTPUTS")

write.table(
    metrics,
    file = metric_table_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

sink(summary_file)
cat("ChromaFold benchmark metrics summary\n")
cat(
    "Score semantics: raw ChromaFold scores are used. ",
    "IMR90 official target audit verdict = raw_higher_means_higher_target.\n",
    sep = ""
)
cat("Mapped universe file: ", universe_file, "\n", sep = "")
cat("Coverage file: ", coverage_file, "\n", sep = "")
cat("Output metric table: ", metric_table_file, "\n\n", sep = "")
cat("Mapped universe pairs: ", nrow(universe), "\n", sep = "")
cat("ChromaFold-scored pairs: ", nrow(scored), "\n", sep = "")
cat("FitHiC positives in scored pairs: ", sum(scored$fithic_positive), "\n", sep = "")
cat("Pairs with experimental counts: ", sum(!is.na(scored$experimental_count)), "\n\n", sep = "")
cat("Coverage table:\n")
print(coverage)
cat("\nMetrics:\n")
print(metrics)
sink()

cat("Metric table:", metric_table_file, "\n")
cat("Summary:", summary_file, "\n")
cat("19_ChromaFold_benchmark_metrics.R FINISHED\n")

