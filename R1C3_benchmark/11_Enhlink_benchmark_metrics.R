############################################################
## 11_Enhlink_benchmark_metrics.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: Enhlink
##
## Purpose:
##   Calculate Enhlink benchmark metrics after mapping emitted
##   links to the InferC candidate-pair universe.
##
## Benchmark policy:
##   - Primary score-based ranking metrics are calculated only on
##     Enhlink-emitted candidate pairs, because these are the pairs
##     with an actual continuous Enhlink score.
##   - Non-emitted candidate pairs are not assigned score zero.
##   - A full-universe ranking in which non-emitted pairs are ranked
##     below all emitted pairs is reported only as a sensitivity
##     analysis, not as the primary Enhlink benchmark.
############################################################

suppressPackageStartupMessages({
    ## Base R only.
})


############################################################
## 1. Parameters and paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
enhlink_dir <- file.path(work_dir, "Enhlink_benchmark")

run_stamp <- Sys.getenv(
    "ENHLINK_BENCHMARK_STAMP",
    unset = "20260912_132314_226759_v2"
)

mapped_dir <- Sys.getenv(
    "ENHLINK_MAPPED_DIR",
    unset = file.path(enhlink_dir, "benchmark_universe", run_stamp)
)

universe_file <- file.path(
    mapped_dir,
    "Enhlink_candidate_universe_with_reported_scores.tsv.gz"
)

coverage_file <- file.path(
    mapped_dir,
    "10_Enhlink_benchmark_universe_coverage.tsv"
)

out_dir <- Sys.getenv(
    "ENHLINK_METRICS_OUT_DIR",
    unset = file.path(enhlink_dir, "benchmark_metrics", run_stamp)
)

metric_table_file <- file.path(
    out_dir,
    "11_Enhlink_benchmark_metrics.tsv"
)

classification_file <- file.path(
    out_dir,
    "11_Enhlink_threshold_classification_metrics.tsv"
)

summary_file <- file.path(
    out_dir,
    "11_Enhlink_benchmark_metrics_summary.txt"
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
        x_chr <- tolower(as.character(x))
        out <- x_chr %in% c("true", "t", "1", "yes")
    }
    out[is.na(out)] <- FALSE
    out
}

safe_div <- function(a, b) {
    if (is.na(b) || b == 0) {
        return(NA_real_)
    }
    as.numeric(a) / as.numeric(b)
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

metric_row <- function(metric, label, subset, n_pairs, n_positive,
                       value, recommended_use, note = "") {
    data.frame(
        metric = metric,
        label = label,
        subset = subset,
        n_pairs = as.integer(n_pairs),
        n_positive = as.integer(n_positive),
        value = as.numeric(value),
        recommended_use = recommended_use,
        note = note,
        stringsAsFactors = FALSE
    )
}

classification_metrics <- function(label, predicted, label_name,
                                   threshold_name, subset_name,
                                   recommended_use) {
    label <- as.logical(label)
    predicted <- as.logical(predicted)

    keep <- !is.na(label) & !is.na(predicted)
    label <- label[keep]
    predicted <- predicted[keep]

    tp <- sum(predicted & label)
    fp <- sum(predicted & !label)
    fn <- sum(!predicted & label)
    tn <- sum(!predicted & !label)

    precision <- safe_div(tp, tp + fp)
    recall <- safe_div(tp, tp + fn)
    f1 <- if (is.na(precision) || is.na(recall) || precision + recall == 0) {
        NA_real_
    } else {
        2 * precision * recall / (precision + recall)
    }

    data.frame(
        label = label_name,
        threshold = threshold_name,
        subset = subset_name,
        n_pairs = length(label),
        n_positive = sum(label),
        n_predicted = sum(predicted),
        tp = tp,
        fp = fp,
        fn = fn,
        tn = tn,
        precision = precision,
        recall = recall,
        specificity = safe_div(tn, tn + fp),
        f1 = f1,
        predicted_fraction = safe_div(sum(predicted), length(label)),
        recommended_use = recommended_use,
        stringsAsFactors = FALSE
    )
}


############################################################
## 3. Load inputs
############################################################

log_section("01. CHECK INPUTS")

require_file(universe_file, "Mapped Enhlink candidate-universe table")
require_file(coverage_file, "Coverage table")

cat("Mapped universe file:", universe_file, "\n")
cat("Coverage file:", coverage_file, "\n")
cat("Output directory:", out_dir, "\n")

if (file.exists(out_dir)) {
    cat(
        "Output directory already exists; step-11 metric files will be overwritten.\n",
        sep = ""
    )
}

log_section("02. LOAD MAPPED UNIVERSE")

universe <- read_tsv(universe_file)
coverage <- read_tsv(coverage_file)

required_cols <- c(
    "pair_id",
    "experimental_count",
    "fithic_positive",
    "enhlink_reported",
    "enhlink_min_reported_fdr",
    "enhlink_any_reported_fdr_lt_0.05",
    "enhlink_score_neglog10_fdr"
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
universe$enhlink_reported <- as_logical_col(universe$enhlink_reported)
universe$enhlink_min_reported_fdr <- as.numeric(universe$enhlink_min_reported_fdr)
universe$enhlink_score_neglog10_fdr <- as.numeric(
    universe$enhlink_score_neglog10_fdr
)
universe$enhlink_any_reported_fdr_lt_0.05 <- as.integer(
    universe$enhlink_any_reported_fdr_lt_0.05
)

if (anyDuplicated(universe$pair_id) > 0L) {
    stop("Duplicated pair IDs detected in mapped universe table.")
}

reported <- universe$enhlink_reported
reported_score <- universe$enhlink_score_neglog10_fdr

if (sum(reported) == 0L) {
    stop("No Enhlink-reported pairs found in mapped universe table.")
}

if (any(is.na(reported_score[reported]))) {
    stop("Some Enhlink-reported pairs have NA ranking scores.")
}

cat("Mapped universe pairs:", nrow(universe), "\n")
cat("Enhlink reported pairs:", sum(reported), "\n")
cat("Enhlink non-emitted pairs:", sum(!reported), "\n")
cat("FitHiC positives:", sum(universe$fithic_positive), "\n")
cat("Pairs with experimental counts:", sum(!is.na(universe$experimental_count)), "\n")


############################################################
## 4. Define scores and labels
############################################################

log_section("03. DEFINE SCORES AND LABELS")

min_reported_score <- min(reported_score[reported], na.rm = TRUE)
full_rank_score <- reported_score
full_rank_score[!reported] <- min_reported_score - 1

count_thresholds <- c(1, 2, 5, 10, 20)
fdr_thresholds <- c(0.01, 0.05, 0.10)

cat("Minimum emitted ranking score:", min_reported_score, "\n")
cat("Sensitivity score assigned below emitted scores:", min_reported_score - 1, "\n")
cat("Count thresholds:", paste(count_thresholds, collapse = ", "), "\n")
cat("Enhlink FDR thresholds:", paste(fdr_thresholds, collapse = ", "), "\n")


############################################################
## 5. Ranking metrics
############################################################

log_section("04. CALCULATE RANKING METRICS")

metrics <- data.frame(
    metric = character(),
    label = character(),
    subset = character(),
    n_pairs = integer(),
    n_positive = integer(),
    value = numeric(),
    recommended_use = character(),
    note = character(),
    stringsAsFactors = FALSE
)

append_metric <- function(row) {
    metrics <<- rbind(metrics, row)
}

primary_subset <- "enhlink_emitted_mapped_pairs_only"
sensitivity_subset <- "mapped_universe_nonemitted_ranked_below_emitted"

append_metric(
    metric_row(
        metric = "spearman",
        label = "experimental_count",
        subset = primary_subset,
        n_pairs = sum(reported & !is.na(universe$experimental_count)),
        n_positive = NA_integer_,
        value = safe_spearman(
            reported_score[reported],
            universe$experimental_count[reported]
        ),
        recommended_use = "primary_ranking_benchmark",
        note = "Non-emitted pairs excluded because Enhlink reports no score for them."
    )
)

append_metric(
    metric_row(
        metric = "spearman",
        label = "experimental_count",
        subset = sensitivity_subset,
        n_pairs = sum(!is.na(universe$experimental_count)),
        n_positive = NA_integer_,
        value = safe_spearman(full_rank_score, universe$experimental_count),
        recommended_use = "sensitivity_analysis_only",
        note = paste(
            "Non-emitted pairs ranked below all emitted pairs;",
            "this is not a zero-score imputation."
        )
    )
)

for (thr in count_thresholds) {
    label_name <- paste0("experimental_count_ge_", thr)
    label <- as.integer(universe$experimental_count >= thr)

    append_metric(
        metric_row(
            metric = "roc_auc",
            label = label_name,
            subset = primary_subset,
            n_pairs = sum(reported & !is.na(label)),
            n_positive = sum(label[reported] == 1L, na.rm = TRUE),
            value = auc_rank(label[reported], reported_score[reported]),
            recommended_use = "primary_ranking_benchmark",
            note = "Non-emitted pairs excluded because Enhlink reports no score for them."
        )
    )

    append_metric(
        metric_row(
            metric = "average_precision",
            label = label_name,
            subset = primary_subset,
            n_pairs = sum(reported & !is.na(label)),
            n_positive = sum(label[reported] == 1L, na.rm = TRUE),
            value = average_precision(label[reported], reported_score[reported]),
            recommended_use = "primary_ranking_benchmark",
            note = "AUPRC/average precision over Enhlink-scored pairs only."
        )
    )

    append_metric(
        metric_row(
            metric = "roc_auc",
            label = label_name,
            subset = sensitivity_subset,
            n_pairs = sum(!is.na(label)),
            n_positive = sum(label == 1L, na.rm = TRUE),
            value = auc_rank(label, full_rank_score),
            recommended_use = "sensitivity_analysis_only",
            note = paste(
                "Non-emitted pairs ranked below all emitted pairs;",
                "this is not a zero-score imputation."
            )
        )
    )

    append_metric(
        metric_row(
            metric = "average_precision",
            label = label_name,
            subset = sensitivity_subset,
            n_pairs = sum(!is.na(label)),
            n_positive = sum(label == 1L, na.rm = TRUE),
            value = average_precision(label, full_rank_score),
            recommended_use = "sensitivity_analysis_only",
            note = paste(
                "AUPRC sensitivity analysis with non-emitted pairs ranked",
                "below all emitted pairs."
            )
        )
    )
}

fithic_label <- as.integer(universe$fithic_positive)

append_metric(
    metric_row(
        metric = "roc_auc",
        label = "fithic_positive",
        subset = primary_subset,
        n_pairs = sum(reported & !is.na(fithic_label)),
        n_positive = sum(fithic_label[reported] == 1L, na.rm = TRUE),
        value = auc_rank(fithic_label[reported], reported_score[reported]),
        recommended_use = "primary_ranking_benchmark",
        note = "Non-emitted pairs excluded because Enhlink reports no score for them."
    )
)

append_metric(
    metric_row(
        metric = "average_precision",
        label = "fithic_positive",
        subset = primary_subset,
        n_pairs = sum(reported & !is.na(fithic_label)),
        n_positive = sum(fithic_label[reported] == 1L, na.rm = TRUE),
        value = average_precision(fithic_label[reported], reported_score[reported]),
        recommended_use = "primary_ranking_benchmark",
        note = "AUPRC/average precision over Enhlink-scored pairs only."
    )
)

append_metric(
    metric_row(
        metric = "roc_auc",
        label = "fithic_positive",
        subset = sensitivity_subset,
        n_pairs = sum(!is.na(fithic_label)),
        n_positive = sum(fithic_label == 1L, na.rm = TRUE),
        value = auc_rank(fithic_label, full_rank_score),
        recommended_use = "sensitivity_analysis_only",
        note = paste(
            "Non-emitted pairs ranked below all emitted pairs;",
            "this is not a zero-score imputation."
        )
    )
)

append_metric(
    metric_row(
        metric = "average_precision",
        label = "fithic_positive",
        subset = sensitivity_subset,
        n_pairs = sum(!is.na(fithic_label)),
        n_positive = sum(fithic_label == 1L, na.rm = TRUE),
        value = average_precision(fithic_label, full_rank_score),
        recommended_use = "sensitivity_analysis_only",
        note = paste(
            "AUPRC sensitivity analysis with non-emitted pairs ranked",
            "below all emitted pairs."
        )
    )
)

print(metrics)


############################################################
## 6. Threshold classification metrics
############################################################

log_section("05. CALCULATE THRESHOLD CLASSIFICATION METRICS")

classification <- data.frame()

for (thr in fdr_thresholds) {
    predicted <- reported &
        !is.na(universe$enhlink_min_reported_fdr) &
        universe$enhlink_min_reported_fdr <= thr

    classification <- rbind(
        classification,
        classification_metrics(
            label = universe$fithic_positive,
            predicted = predicted,
            label_name = "fithic_positive",
            threshold_name = paste0("enhlink_fdr_le_", thr),
            subset_name = "mapped_candidate_universe_nonemitted_not_called",
            recommended_use = "threshold_calling_summary"
        )
    )

    classification <- rbind(
        classification,
        classification_metrics(
            label = universe$fithic_positive[reported],
            predicted = predicted[reported],
            label_name = "fithic_positive",
            threshold_name = paste0("enhlink_fdr_le_", thr),
            subset_name = primary_subset,
            recommended_use = "emitted_subset_threshold_summary"
        )
    )

    for (count_thr in count_thresholds) {
        count_label <- universe$experimental_count >= count_thr
        label_name <- paste0("experimental_count_ge_", count_thr)

        classification <- rbind(
            classification,
            classification_metrics(
                label = count_label,
                predicted = predicted,
                label_name = label_name,
                threshold_name = paste0("enhlink_fdr_le_", thr),
                subset_name = "mapped_candidate_universe_nonemitted_not_called",
                recommended_use = "threshold_calling_summary"
            )
        )

        classification <- rbind(
            classification,
            classification_metrics(
                label = count_label[reported],
                predicted = predicted[reported],
                label_name = label_name,
                threshold_name = paste0("enhlink_fdr_le_", thr),
                subset_name = primary_subset,
                recommended_use = "emitted_subset_threshold_summary"
            )
        )
    }
}

print(classification)


############################################################
## 7. Save outputs
############################################################

log_section("06. SAVE OUTPUTS")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.table(
    metrics,
    file = metric_table_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

write.table(
    classification,
    file = classification_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

capture.output(
    {
        cat("Enhlink benchmark metrics summary\n")
        cat("=================================\n\n")
        cat("Mapped universe file: ", universe_file, "\n", sep = "")
        cat("Coverage file: ", coverage_file, "\n", sep = "")
        cat("Output directory: ", out_dir, "\n\n", sep = "")

        cat("Coverage table from step 10:\n")
        print(coverage)

        cat("\nInput counts:\n")
        cat("Mapped universe pairs: ", nrow(universe), "\n", sep = "")
        cat("Enhlink reported pairs: ", sum(reported), "\n", sep = "")
        cat("Enhlink non-emitted pairs: ", sum(!reported), "\n", sep = "")
        cat("FitHiC positives: ", sum(universe$fithic_positive), "\n", sep = "")
        cat(
            "Pairs with experimental counts: ",
            sum(!is.na(universe$experimental_count)),
            "\n",
            sep = ""
        )

        cat("\nRanking metrics:\n")
        print(metrics)

        cat("\nThreshold classification metrics:\n")
        print(classification)

        cat("\nInterpretation notes:\n")
        cat(
            "- primary_ranking_benchmark metrics use only candidate pairs ",
            "for which Enhlink emitted a continuous score.\n",
            sep = ""
        )
        cat(
            "- sensitivity_analysis_only metrics rank non-emitted pairs below ",
            "all emitted pairs; this is not a zero-score imputation and should ",
            "not be used as the primary benchmark.\n",
            sep = ""
        )
        cat(
            "- threshold_calling_summary treats non-emitted pairs as not called ",
            "at the selected Enhlink FDR threshold, which is appropriate for ",
            "binary calling summaries but not for continuous ranking metrics.\n",
            sep = ""
        )

        cat("\nOutput files:\n")
        cat("Ranking metrics TSV: ", metric_table_file, "\n", sep = "")
        cat("Classification metrics TSV: ", classification_file, "\n", sep = "")
    },
    file = summary_file
)

cat("Ranking metrics saved to:\n", metric_table_file, "\n")
cat("Classification metrics saved to:\n", classification_file, "\n")
cat("Summary saved to:\n", summary_file, "\n")


############################################################
## 8. Finished
############################################################

log_section("11_Enhlink_benchmark_metrics.R FINISHED")

