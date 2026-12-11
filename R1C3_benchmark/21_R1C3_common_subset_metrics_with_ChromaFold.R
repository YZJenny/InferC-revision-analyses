############################################################
## 21_R1C3_common_subset_metrics_with_ChromaFold.R
##
## Reviewer 1 - Comment 3 benchmark
##
## Purpose:
##   Compare the original four methods, ArchR, and ChromaFold on the
##   same candidate-pair common subset.
##
## Common subset:
##   Candidate pairs with finite scores for:
##     InferC, Cicero, Pearson, Spearman, ArchR, ChromaFold
##
## ChromaFold score:
##   chromafold_score_mean is used as the primary score because it is the
##   pair-level mean over all mapped 10-kb bin-pair hits. The raw score
##   direction has already been audited against the official IMR90 chr19
##   target; larger raw ChromaFold scores mean stronger predicted contact.
############################################################

suppressPackageStartupMessages({
    ## Base R only.
})

set.seed(1)


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
archr_dir <- file.path(work_dir, "ArchR_benchmark")
chromafold_dir <- file.path(work_dir, "ChromaFold_benchmark")

chromafold_stamp <- Sys.getenv(
    "CHROMAFOLD_BENCHMARK_STAMP",
    unset = "all_benchmark_chromosomes"
)

candidate_file <- Sys.getenv(
    "INFERC_CANDIDATE_FILE",
    unset = file.path(
        "/home/database/data/inferX/frontal_cortex/scATAC",
        "rds",
        "CONNS_ALL.rds"
    )
)

chromafold_universe_file <- Sys.getenv(
    "CHROMAFOLD_UNIVERSE_FILE",
    unset = file.path(
        chromafold_dir,
        "benchmark_universe",
        chromafold_stamp,
        "ChromaFold_candidate_universe_with_scores.tsv.gz"
    )
)

archr_method_rds <- Sys.getenv(
    "ARCHR_FIVE_METHODS_METHOD_RDS",
    unset = file.path(archr_dir, "04_fiveMethods_METHOD.rds")
)

archr_id_rds <- Sys.getenv(
    "ARCHR_FIVE_METHODS_ID_RDS",
    unset = file.path(archr_dir, "04_fiveMethods_ID.rds")
)

archr_count_rds <- Sys.getenv(
    "ARCHR_FIVE_METHODS_COUNT_RDS",
    unset = file.path(archr_dir, "04_fiveMethods_COUNT.rds")
)

archr_standardized_file <- Sys.getenv(
    "ARCHR_STANDARDIZED_FILE",
    unset = file.path(archr_dir, "ArchR_coaccess_standardized.rds")
)

out_root <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_OUT_ROOT",
    unset = file.path(work_dir, "R1C3_common_subset_with_ChromaFold")
)

out_dir <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_METRICS_OUT_DIR",
    unset = file.path(out_root, "metrics")
)

coverage_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_coverage.tsv")
metric_table_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_metric_table.tsv")
spearman_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_Spearman.tsv")
threshold_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_countThreshold.tsv")
fithic_dist_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_FitHiC_distribution.tsv")
fithic_auc_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_FitHiC_AUC.tsv")
count_distribution_tsv <- file.path(out_dir, "21_common_subset_with_ChromaFold_COUNT_ALL_distribution.tsv")
common_data_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_common_data.rds")
method_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_METHOD.rds")
method_rank_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_METHOD_rank01.rds")
count_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_COUNT.rds")
id_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_ID.rds")
cor_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_COR.rds")
auc_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_AUC.rds")
loop_index_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_LOOP_INDEX.rds")
nonloop_index_random_rds <- file.path(out_dir, "21_common_subset_with_ChromaFold_nonLOOP_INDEX_RANDOM.rds")
summary_file <- file.path(out_dir, "21_common_subset_with_ChromaFold_metrics_summary.txt")


############################################################
## 2. Helpers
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
        return(read.delim(con, stringsAsFactors = FALSE, check.names = FALSE,
                          quote = "", comment.char = ""))
    }

    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE,
               quote = "", comment.char = "")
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

clean_name <- function(x) {
    tolower(gsub("[^A-Za-z0-9]+", "", x))
}

find_col <- function(df, candidates, required = TRUE, label = "column") {
    cn <- colnames(df)
    cn_clean <- clean_name(cn)
    candidates_clean <- clean_name(candidates)

    hit <- match(candidates_clean, cn_clean)
    hit <- hit[!is.na(hit)]
    if (length(hit) > 0L) {
        return(cn[hit[1L]])
    }

    for (candidate in candidates_clean) {
        fuzzy_hit <- grep(candidate, cn_clean, fixed = TRUE)
        if (length(fuzzy_hit) > 0L) {
            return(cn[fuzzy_hit[1L]])
        }
    }

    if (required) {
        stop("Could not identify ", label, ". Available columns: ",
             paste(cn, collapse = ", "))
    }

    NA_character_
}

chr_rank <- function(chr) {
    x <- sub("^chr", "", chr, ignore.case = TRUE)
    out <- suppressWarnings(as.integer(x))
    out[is.na(out) & x %in% c("X", "x")] <- 23L
    out[is.na(out) & x %in% c("Y", "y")] <- 24L
    out[is.na(out) & x %in% c("M", "m", "MT", "Mt", "mt")] <- 25L
    out[is.na(out)] <- 1000L + as.integer(factor(x[is.na(out)]))
    out
}

anchor_id_colon <- function(chr, start, end) {
    paste0(chr, ":", as.integer(start), "-", as.integer(end))
}

anchor_id_dash <- function(chr, start, end) {
    paste0(chr, "-", as.integer(start), "-", as.integer(end))
}

parse_anchor_id <- function(x) {
    x <- as.character(x)
    m <- regexec("^(chr[^:-]+)[:-]([0-9]+)-([0-9]+)$", x)
    z <- regmatches(x, m)
    ok <- lengths(z) == 4L
    if (!all(ok)) {
        stop("Could not parse peak coordinate IDs. Example bad values: ",
             paste(head(unique(x[!ok]), 5L), collapse = ", "))
    }

    data.frame(
        chr = vapply(z, `[`, character(1), 2),
        start = as.integer(vapply(z, `[`, character(1), 3)),
        end = as.integer(vapply(z, `[`, character(1), 4)),
        stringsAsFactors = FALSE
    )
}

canonical_pair_from_anchors <- function(a_chr, a_start, a_end,
                                        b_chr, b_start, b_end) {
    a_rank <- chr_rank(a_chr)
    b_rank <- chr_rank(b_chr)
    swap <- (
        a_rank > b_rank |
        (a_rank == b_rank & a_start > b_start) |
        (a_rank == b_rank & a_start == b_start & a_end > b_end)
    )

    left_chr <- ifelse(swap, b_chr, a_chr)
    left_start <- ifelse(swap, b_start, a_start)
    left_end <- ifelse(swap, b_end, a_end)
    right_chr <- ifelse(swap, a_chr, b_chr)
    right_start <- ifelse(swap, a_start, b_start)
    right_end <- ifelse(swap, a_end, b_end)

    paste0(anchor_id_dash(left_chr, left_start, left_end), ".And.",
           anchor_id_dash(right_chr, right_start, right_end))
}

parse_pair_ids <- function(pair_id) {
    pair_id <- as.character(pair_id)
    has_pipe <- grepl("\\|", pair_id)
    has_and <- grepl(".And.", pair_id, fixed = TRUE)

    if (!all(has_pipe | has_and)) {
        stop("Pair IDs must contain either '|' or '.And.'.")
    }

    parts <- vector("list", length(pair_id))
    parts[has_pipe] <- strsplit(pair_id[has_pipe], "\\|")
    parts[has_and] <- strsplit(pair_id[has_and], ".And.", fixed = TRUE)

    if (!all(lengths(parts) == 2L)) {
        stop("Some pair IDs do not contain exactly two anchors.")
    }

    left <- parse_anchor_id(vapply(parts, `[`, character(1), 1))
    right <- parse_anchor_id(vapply(parts, `[`, character(1), 2))

    data.frame(
        peak1_id = anchor_id_colon(left$chr, left$start, left$end),
        peak2_id = anchor_id_colon(right$chr, right$start, right$end),
        pair_id = canonical_pair_from_anchors(
            left$chr, left$start, left$end,
            right$chr, right$start, right$end
        ),
        stringsAsFactors = FALSE
    )
}

standardize_pair_table <- function(df, label) {
    if ("pair_id" %in% colnames(df)) {
        info <- parse_pair_ids(df$pair_id)
        df$pair_id <- info$pair_id
        return(df)
    }

    required <- c("peak1_chr", "peak1_start", "peak1_end",
                  "peak2_chr", "peak2_start", "peak2_end")
    missing <- setdiff(required, colnames(df))
    if (length(missing) > 0L) {
        stop(label, " lacks pair_id and coordinate columns: ",
             paste(missing, collapse = ", "))
    }

    df$pair_id <- canonical_pair_from_anchors(
        df$peak1_chr, as.integer(df$peak1_start), as.integer(df$peak1_end),
        df$peak2_chr, as.integer(df$peak2_start), as.integer(df$peak2_end)
    )
    df
}

deduplicate_numeric_by_pair <- function(df, score_cols, label) {
    if (anyDuplicated(df$pair_id) == 0L) {
        return(df)
    }

    warning(label, " contains duplicated pair_id values; aggregating numeric ",
            "scores by maximum finite value per pair.")
    out <- aggregate(
        df[, score_cols, drop = FALSE],
        by = list(pair_id = df$pair_id),
        FUN = function(x) {
            x <- as.numeric(x)
            if (all(is.na(x))) {
                return(NA_real_)
            }
            max(x, na.rm = TRUE)
        }
    )
    out
}

safe_spearman <- function(x, y) {
    keep <- !is.na(x) & !is.na(y)
    if (sum(keep) < 3L) {
        return(NA_real_)
    }
    suppressWarnings(cor(x[keep], y[keep], method = "spearman"))
}

select_count_all <- function(count) {
    count <- as.data.frame(count)
    cn <- colnames(count)
    cn_clean <- clean_name(cn)
    hit <- which(cn_clean %in% c("all", "combined", "comb"))

    if (length(hit) == 0L) {
        if (ncol(count) >= 7L) {
            hit <- 7L
        } else {
            hit <- ncol(count)
        }
    }

    as.numeric(count[[hit[1L]]])
}

rank01 <- function(x) {
    keep <- !is.na(x)
    out <- rep(NA_real_, length(x))
    if (sum(keep) <= 1L) {
        return(out)
    }
    out[keep] <- (rank(x[keep], ties.method = "average") - 1) /
        (sum(keep) - 1)
    out
}

roc_auc <- function(labels, scores) {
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

calc_auc <- function(labels, scores) {
    keep <- !is.na(labels) & !is.na(scores)
    labels <- as.integer(labels[keep])
    scores <- as.numeric(scores[keep])

    if (length(unique(labels)) < 2L) {
        return(NA_real_)
    }

    if (requireNamespace("pROC", quietly = TRUE)) {
        roc_obj <- pROC::roc(
            response = labels,
            predictor = scores,
            quiet = TRUE,
            direction = "<"
        )
        return(as.numeric(pROC::auc(roc_obj)))
    }

    roc_auc(labels, scores)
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

load_archr_scores <- function() {
    if (file.exists(archr_method_rds) && file.exists(archr_id_rds)) {
        mat <- as.data.frame(readRDS(archr_method_rds))
        ids <- as.character(readRDS(archr_id_rds))
        if (nrow(mat) != length(ids)) {
            stop("ArchR METHOD rows do not match ID length.")
        }
        archr_col <- find_col(
            mat,
            c("ArchR", "archr", "archr_coaccess_score", "coaccessibility"),
            label = "ArchR score column in five-method matrix"
        )
        info <- parse_pair_ids(ids)
        return(data.frame(pair_id = info$pair_id,
                          ArchR = as.numeric(mat[[archr_col]]),
                          stringsAsFactors = FALSE))
    }

    require_file(archr_standardized_file, "ArchR standardized file")
    archr <- standardize_pair_table(
        as.data.frame(readRDS(archr_standardized_file)),
        "ArchR standardized table"
    )
    if (!"archr_coaccess_score" %in% colnames(archr)) {
        stop("ArchR standardized file lacks archr_coaccess_score.")
    }
    data.frame(pair_id = archr$pair_id,
               ArchR = as.numeric(archr$archr_coaccess_score),
               stringsAsFactors = FALSE)
}

load_common_count_matrix <- function(common_ids) {
    require_file(archr_count_rds, "five-method COUNT RDS")
    require_file(archr_id_rds, "five-method ID RDS")

    count <- as.data.frame(readRDS(archr_count_rds))
    original_ids <- as.character(readRDS(archr_id_rds))
    if (nrow(count) != length(original_ids)) {
        stop("COUNT rows do not match ID length.")
    }

    original_info <- parse_pair_ids(original_ids)
    original_pair_ids <- original_info$pair_id
    if (anyDuplicated(original_pair_ids) > 0L) {
        stop("Duplicated pair IDs detected in five-method ID RDS.")
    }

    idx <- match(common_ids, original_pair_ids)
    if (anyNA(idx)) {
        stop("Some common-subset IDs were not found in five-method COUNT/ID RDS. Missing: ",
             sum(is.na(idx)))
    }

    count <- count[idx, , drop = FALSE]
    rownames(count) <- common_ids
    count
}


############################################################
## 3. Load inputs
############################################################

log_section("01. CHECK INPUTS")
require_file(candidate_file, "InferC candidate matrix")
require_file(chromafold_universe_file, "Mapped ChromaFold candidate-universe table")
require_file(archr_count_rds, "five-method COUNT RDS")
require_file(archr_id_rds, "five-method ID RDS")

cat("Candidate file:", candidate_file, "\n")
cat("ChromaFold universe file:", chromafold_universe_file, "\n")
cat("Five-method METHOD RDS:", archr_method_rds, "\n")
cat("Five-method COUNT RDS:", archr_count_rds, "\n")
cat("Output directory:", out_dir, "\n")

log_section("02. LOAD METHOD SCORES")

candidate_obj <- readRDS(candidate_file)
candidate_rownames <- rownames(candidate_obj)
if (is.null(candidate_rownames)) {
    stop("CONNS_ALL.rds has no rownames.")
}

candidate_scores <- as.data.frame(candidate_obj)
required_cols <- c("D", "cicero", "cor", "spearman")
missing_cols <- setdiff(required_cols, colnames(candidate_scores))
if (length(missing_cols) > 0L) {
    stop("CONNS_ALL.rds lacks columns: ", paste(missing_cols, collapse = ", "))
}

candidate_info <- parse_pair_ids(candidate_rownames)
candidate_scores$pair_id <- candidate_info$pair_id
candidate_scores <- candidate_scores[, c("pair_id", required_cols)]
candidate_scores <- deduplicate_numeric_by_pair(
    candidate_scores,
    required_cols,
    "CONNS_ALL.rds"
)
colnames(candidate_scores)[colnames(candidate_scores) == "D"] <- "InferC"
colnames(candidate_scores)[colnames(candidate_scores) == "cicero"] <- "Cicero"
colnames(candidate_scores)[colnames(candidate_scores) == "cor"] <- "Pearson"
colnames(candidate_scores)[colnames(candidate_scores) == "spearman"] <- "Spearman"

archr_scores <- load_archr_scores()
archr_scores <- archr_scores[!duplicated(archr_scores$pair_id), ]

chromafold <- read_tsv(chromafold_universe_file)
chrom_required <- c(
    "pair_id",
    "experimental_count",
    "fithic_positive",
    "chromafold_scored",
    "chromafold_score_mean",
    "chromafold_score_max"
)
chrom_missing <- setdiff(chrom_required, colnames(chromafold))
if (length(chrom_missing) > 0L) {
    stop("ChromaFold mapped universe lacks columns: ",
         paste(chrom_missing, collapse = ", "))
}

chrom_info <- parse_pair_ids(chromafold$pair_id)
chromafold$pair_id <- chrom_info$pair_id
chromafold$experimental_count <- as.numeric(chromafold$experimental_count)
chromafold$fithic_positive <- as_logical_col(chromafold$fithic_positive)
chromafold$chromafold_scored <- as_logical_col(chromafold$chromafold_scored)
chromafold$chromafold_score_mean <- as.numeric(chromafold$chromafold_score_mean)
chromafold$chromafold_score_max <- as.numeric(chromafold$chromafold_score_max)

if (anyDuplicated(chromafold$pair_id) > 0L) {
    warning("ChromaFold universe contains duplicated pair IDs; aggregating.")
    chromafold <- aggregate(
        cbind(
            experimental_count,
            fithic_positive = as.integer(fithic_positive),
            chromafold_scored = as.integer(chromafold_scored),
            chromafold_score_mean,
            chromafold_score_max
        ) ~ pair_id,
        data = chromafold,
        FUN = function(x) {
            if (all(is.na(x))) {
                return(NA_real_)
            }
            if (all(x %in% c(0, 1, NA))) {
                return(max(x, na.rm = TRUE))
            }
            mean(as.numeric(x), na.rm = TRUE)
        }
    )
    chromafold$fithic_positive <- as.logical(chromafold$fithic_positive)
    chromafold$chromafold_scored <- as.logical(chromafold$chromafold_scored)
}


############################################################
## 4. Build common subset
############################################################

log_section("03. BUILD COMMON SIX-METHOD SUBSET")

method_data <- merge(candidate_scores, archr_scores, by = "pair_id",
                     all.x = TRUE, sort = FALSE)
method_data <- merge(
    method_data,
    chromafold[, c("pair_id", "experimental_count", "fithic_positive",
                   "chromafold_scored", "chromafold_score_mean",
                   "chromafold_score_max")],
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)
method_data$ChromaFold <- method_data$chromafold_score_mean

method_order <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "ChromaFold")
score_complete <- complete.cases(method_data[, method_order, drop = FALSE])
common_data <- method_data[score_complete, , drop = FALSE]

common_method <- common_data[, method_order, drop = FALSE]
common_method <- as.data.frame(lapply(common_method, as.numeric),
                               stringsAsFactors = FALSE)
colnames(common_method) <- method_order
rownames(common_method) <- common_data$pair_id

common_method_rank01 <- as.data.frame(
    lapply(common_method, rank01),
    stringsAsFactors = FALSE
)
colnames(common_method_rank01) <- method_order
rownames(common_method_rank01) <- common_data$pair_id

common_count <- load_common_count_matrix(common_data$pair_id)
count_all <- select_count_all(common_count)
common_id <- common_data$pair_id

cat("Candidate universe pairs:", nrow(method_data), "\n")
cat("Common six-method subset pairs:", nrow(common_data), "\n")
cat("FitHiC-positive common-subset pairs:",
    sum(common_data$fithic_positive, na.rm = TRUE), "\n")


############################################################
## 5. Metrics
############################################################

log_section("04. CALCULATE METRICS")

coverage <- data.frame(
    method = method_order,
    n_candidate_universe = nrow(method_data),
    n_scored_in_candidate_universe = vapply(method_order, function(m) {
        sum(!is.na(method_data[[m]]))
    }, integer(1)),
    n_common_subset = nrow(common_data),
    stringsAsFactors = FALSE
)
coverage$coverage_fraction_candidate_universe <-
    coverage$n_scored_in_candidate_universe / coverage$n_candidate_universe
coverage$common_subset_fraction_candidate_universe <-
    coverage$n_common_subset / coverage$n_candidate_universe

spearman <- data.frame(
    method = method_order,
    cell_type = "Common_six_method_candidate_subset",
    n_pairs = vapply(method_order, function(m) {
        sum(!is.na(common_method[[m]]) & !is.na(count_all))
    }, integer(1)),
    spearman = vapply(method_order, function(m) {
        safe_spearman(common_method[[m]], count_all)
    }, numeric(1)),
    stringsAsFactors = FALSE
)

cor_matrix <- cor(
    common_count,
    common_method,
    method = "spearman",
    use = "pairwise.complete.obs"
)

thresholds <- sort(unique(c(1:10, 20)))
threshold_metrics <- data.frame()
for (m in method_order) {
    score <- common_method[[m]]
    for (thr in thresholds) {
        label <- as.integer(count_all >= thr)
        threshold_metrics <- rbind(
            threshold_metrics,
            data.frame(
                method = m,
                threshold = thr,
                metric = "AUROC",
                n_pairs = sum(!is.na(score) & !is.na(label)),
                n_positive = sum(label == 1L & !is.na(score), na.rm = TRUE),
                value = calc_auc(label, score),
                stringsAsFactors = FALSE
            ),
            data.frame(
                method = m,
                threshold = thr,
                metric = "AUPRC",
                n_pairs = sum(!is.na(score) & !is.na(label)),
                n_positive = sum(label == 1L & !is.na(score), na.rm = TRUE),
                value = average_precision(label, score),
                stringsAsFactors = FALSE
            )
        )
    }
}

auc_matrix <- matrix(
    NA_real_,
    nrow = length(method_order),
    ncol = 10L,
    dimnames = list(method_order, as.character(1:10))
)
for (this_cut in 1:10) {
    label <- as.integer(count_all >= this_cut)
    for (m in method_order) {
        auc_matrix[m, as.character(this_cut)] <- calc_auc(
            labels = label,
            scores = common_method[[m]]
        )
    }
}

count_all_clipped <- count_all
count_all_clipped[count_all_clipped > 10] <- 10
count_distribution <- as.data.frame(table(count_all_clipped))
colnames(count_distribution) <- c("COUNT_ALL_clipped", "n_pairs")
count_distribution$COUNT_ALL_clipped <- as.integer(as.character(
    count_distribution$COUNT_ALL_clipped
))
count_distribution$fraction <- count_distribution$n_pairs / nrow(common_data)

loop_index <- which(as.logical(common_data$fithic_positive))
nonloop_index <- which(!as.logical(common_data$fithic_positive))
if (length(loop_index) == 0L) {
    stop("No FitHiC-positive pairs in the common subset.")
}
if (length(nonloop_index) < length(loop_index)) {
    stop("Not enough non-loop pairs to sample for Fig. 1F-style distribution.")
}
nonloop_index_random <- sample(nonloop_index, length(loop_index))

fithic_distribution <- list()
for (m in method_order) {
    score <- common_method[[m]]
    fithic_distribution[[m]] <- data.frame(
        method = m,
        class = rep(c("FitHiC loop", "non-loop"),
                    c(length(loop_index), length(nonloop_index_random))),
        score = c(score[loop_index], score[nonloop_index_random]),
        stringsAsFactors = FALSE
    )
}
fithic_distribution <- do.call(rbind, fithic_distribution)

fithic_auc <- data.frame(
    method = method_order,
    n_pairs = nrow(common_data),
    n_loop = length(loop_index),
    auc = vapply(method_order, function(m) {
        label <- rep(0L, nrow(common_data))
        label[loop_index] <- 1L
        calc_auc(label, common_method[[m]])
    }, numeric(1)),
    loop_median = vapply(method_order, function(m) {
        median(common_method[[m]][loop_index], na.rm = TRUE)
    }, numeric(1)),
    nonloop_median = vapply(method_order, function(m) {
        median(common_method[[m]][nonloop_index], na.rm = TRUE)
    }, numeric(1)),
    sampled_nonloop_median = vapply(method_order, function(m) {
        median(common_method[[m]][nonloop_index_random], na.rm = TRUE)
    }, numeric(1)),
    stringsAsFactors = FALSE
)
fithic_auc$median_difference <- fithic_auc$loop_median - fithic_auc$nonloop_median

threshold_metric_table <- threshold_metrics
threshold_metric_table$label <- paste0(
    "COUNT_ALL>=",
    threshold_metric_table$threshold
)
threshold_metric_table <- threshold_metric_table[
    , c("method", "metric", "label", "threshold", "n_pairs",
        "n_positive", "value"),
    drop = FALSE
]

metric_table <- rbind(
    data.frame(
        method = spearman$method,
        metric = "Spearman_vs_COUNT_ALL",
        label = "COUNT_ALL",
        threshold = NA_integer_,
        n_pairs = spearman$n_pairs,
        n_positive = NA_integer_,
        value = spearman$spearman,
        stringsAsFactors = FALSE
    ),
    threshold_metric_table,
    data.frame(
        method = fithic_auc$method,
        metric = "AUROC",
        label = "FitHiC_positive",
        threshold = NA_integer_,
        n_pairs = fithic_auc$n_pairs,
        n_positive = fithic_auc$n_loop,
        value = fithic_auc$auc,
        stringsAsFactors = FALSE
    )
)

print(coverage)
print(spearman)
print(cor_matrix)
print(auc_matrix)
print(fithic_auc)


############################################################
## 6. Save outputs
############################################################

log_section("05. SAVE OUTPUTS")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.table(coverage, coverage_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(metric_table, metric_table_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(spearman, spearman_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(threshold_metrics, threshold_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(fithic_distribution, fithic_dist_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(fithic_auc, fithic_auc_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(count_distribution, count_distribution_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)

saveRDS(common_data, common_data_rds)
saveRDS(common_method, method_rds)
saveRDS(common_method_rank01, method_rank_rds)
saveRDS(common_count, count_rds)
saveRDS(common_id, id_rds)
saveRDS(cor_matrix, cor_rds)
saveRDS(auc_matrix, auc_rds)
saveRDS(loop_index, loop_index_rds)
saveRDS(nonloop_index_random, nonloop_index_random_rds)

capture.output(
    {
        cat("R1C3 common-subset benchmark with ChromaFold\n")
        cat("============================================\n\n")
        cat("Candidate universe pairs: ", nrow(method_data), "\n", sep = "")
        cat("Common six-method subset pairs: ", nrow(common_data), "\n", sep = "")
        cat("ChromaFold stamp: ", chromafold_stamp, "\n", sep = "")
        cat("Primary ChromaFold score: chromafold_score_mean\n")
        cat("ChromaFold raw score direction: larger raw score means stronger predicted contact\n")
        cat("FitHiC-positive common-subset pairs: ",
            sum(common_data$fithic_positive, na.rm = TRUE), "\n\n", sep = "")

        cat("Coverage:\n")
        print(coverage)
        cat("\nMetric table:\n")
        print(metric_table)
        cat("\nSpearman:\n")
        print(spearman)
        cat("\nFig. 1B COR matrix:\n")
        print(cor_matrix)
        cat("\nFig. 1D AUC matrix:\n")
        print(auc_matrix)
        cat("\nCOUNT_ALL clipped distribution:\n")
        print(count_distribution)
        cat("\nFitHiC loop metrics:\n")
        print(fithic_auc)

        cat("\nOutput files:\n")
        cat("Coverage: ", coverage_tsv, "\n", sep = "")
        cat("Metric table: ", metric_table_tsv, "\n", sep = "")
        cat("Spearman: ", spearman_tsv, "\n", sep = "")
        cat("Threshold metrics: ", threshold_tsv, "\n", sep = "")
        cat("FitHiC distribution: ", fithic_dist_tsv, "\n", sep = "")
        cat("FitHiC AUC: ", fithic_auc_tsv, "\n", sep = "")
        cat("COUNT_ALL distribution: ", count_distribution_tsv, "\n", sep = "")
        cat("Common data RDS: ", common_data_rds, "\n", sep = "")
        cat("METHOD RDS: ", method_rds, "\n", sep = "")
        cat("METHOD rank01 RDS: ", method_rank_rds, "\n", sep = "")
        cat("COUNT RDS: ", count_rds, "\n", sep = "")
        cat("ID RDS: ", id_rds, "\n", sep = "")
        cat("COR RDS: ", cor_rds, "\n", sep = "")
        cat("AUC RDS: ", auc_rds, "\n", sep = "")
    },
    file = summary_file
)

cat("Coverage saved to:", coverage_tsv, "\n")
cat("Metric table saved to:", metric_table_tsv, "\n")
cat("Summary saved to:", summary_file, "\n")

log_section("21_R1C3_common_subset_metrics_with_ChromaFold.R FINISHED")
