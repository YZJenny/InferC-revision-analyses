############################################################
## 12_Enhlink_common_subset_metrics.R
##
## Reviewer 1 - Comment 3 benchmark
##
## Purpose:
##   Calculate method-comparison metrics on the 207,422
##   Enhlink-emitted promoter-associated pairs before plotting.
##
## Outputs:
##   - coverage on the 588,042 promoter-associated universe
##   - common-subset Spearman correlation
##   - common-subset COUNT_ALL threshold AUROC/AUPRC
##   - common-subset FitHiC loop/non-loop score distribution
############################################################

suppressPackageStartupMessages({
    ## Base R only.
})

set.seed(1)


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
enhlink_dir <- file.path(work_dir, "Enhlink_benchmark")
archr_dir <- file.path(work_dir, "ArchR_benchmark")

benchmark_stamp <- Sys.getenv(
    "ENHLINK_BENCHMARK_STAMP",
    unset = "20260912_132314_226759_v2"
)

run_stamp <- Sys.getenv(
    "ENHLINK_RUN_STAMP",
    unset = sub("_v[0-9]+$", "", benchmark_stamp)
)

candidate_file <- Sys.getenv(
    "INFERC_CANDIDATE_FILE",
    unset = file.path(
        "/home/database/data/inferX/frontal_cortex/scATAC",
        "rds",
        "CONNS_ALL.rds"
    )
)

target_metadata_file <- Sys.getenv(
    "ENHLINK_TARGET_METADATA_FILE",
    unset = file.path(
        enhlink_dir,
        "targets",
        "hg19_TSS2kb_promoter_associated_peak_targets.metadata.tsv"
    )
)

mapped_dir <- Sys.getenv(
    "ENHLINK_MAPPED_DIR",
    unset = file.path(enhlink_dir, "benchmark_universe", benchmark_stamp)
)

standardized_dir <- Sys.getenv(
    "ENHLINK_STANDARDIZED_DIR",
    unset = file.path(enhlink_dir, "standardized", run_stamp)
)

universe_file <- file.path(
    mapped_dir,
    "Enhlink_candidate_universe_with_reported_scores.tsv.gz"
)

directed_links_file <- file.path(
    standardized_dir,
    "Enhlink_directed_links.tsv"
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

out_dir <- Sys.getenv(
    "ENHLINK_COMMON_SUBSET_METRICS_OUT_DIR",
    unset = file.path(enhlink_dir, "common_subset_metrics", benchmark_stamp)
)

coverage_tsv <- file.path(out_dir, "12_Enhlink_panelA_coverage.tsv")
spearman_tsv <- file.path(out_dir, "12_Enhlink_panelB_common_subset_Spearman.tsv")
threshold_tsv <- file.path(out_dir, "12_Enhlink_panelD_common_subset_countThreshold.tsv")
fithic_dist_tsv <- file.path(out_dir, "12_Enhlink_panelF_common_subset_FitHiC_distribution.tsv")
fithic_auc_tsv <- file.path(out_dir, "12_Enhlink_loop_common_subset_AUC.tsv")
count_distribution_tsv <- file.path(out_dir, "12_Enhlink_common_subset_COUNT_ALL_distribution.tsv")
common_matrix_rds <- file.path(out_dir, "12_Enhlink_common_subset_score_matrix.rds")
method_rds <- file.path(out_dir, "12_Enhlink_common_subset_METHOD.rds")
method_rank_rds <- file.path(out_dir, "12_Enhlink_common_subset_METHOD_rank01.rds")
count_rds <- file.path(out_dir, "12_Enhlink_common_subset_COUNT.rds")
id_rds <- file.path(out_dir, "12_Enhlink_common_subset_ID.rds")
cor_rds <- file.path(out_dir, "12_Enhlink_common_subset_COR.rds")
auc_rds <- file.path(out_dir, "12_Enhlink_common_subset_AUC.rds")
loop_index_rds <- file.path(out_dir, "12_Enhlink_common_subset_LOOP_INDEX.rds")
nonloop_index_random_rds <- file.path(out_dir, "12_Enhlink_common_subset_nonLOOP_INDEX_RANDOM.rds")
summary_file <- file.path(out_dir, "12_Enhlink_common_subset_metrics_summary.txt")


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

load_enhlink_pair_scores <- function() {
    require_file(directed_links_file, "Enhlink directed-link table")

    directed <- read_tsv(directed_links_file)
    required <- c("pair_id", "score", "adj_score")
    missing <- setdiff(required, colnames(directed))
    if (length(missing) > 0L) {
        stop(
            "Enhlink directed-link table lacks columns: ",
            paste(missing, collapse = ", ")
        )
    }

    info <- parse_pair_ids(directed$pair_id)
    directed$pair_id <- info$pair_id
    directed$enhlink_score <- as.numeric(directed$score)
    directed$enhlink_adj_score <- as.numeric(directed$adj_score)

    aggregate(
        cbind(enhlink_score, enhlink_adj_score) ~ pair_id,
        data = directed,
        FUN = function(x) {
            x <- as.numeric(x)
            if (all(is.na(x))) {
                return(NA_real_)
            }
            max(x, na.rm = TRUE)
        }
    )
}

load_common_count_matrix <- function(common_ids) {
    require_file(archr_count_rds, "five-method COUNT RDS")
    require_file(archr_id_rds, "five-method ID RDS")

    count <- as.data.frame(readRDS(archr_count_rds))
    original_ids <- as.character(readRDS(archr_id_rds))

    if (nrow(count) != length(original_ids)) {
        stop(
            "COUNT rows (",
            nrow(count),
            ") do not match ID length (",
            length(original_ids),
            ")."
        )
    }

    original_info <- parse_pair_ids(original_ids)
    original_pair_ids <- original_info$pair_id

    if (anyDuplicated(original_pair_ids) > 0L) {
        stop("Duplicated pair IDs detected in five-method ID RDS.")
    }

    idx <- match(common_ids, original_pair_ids)
    if (anyNA(idx)) {
        stop(
            "Some Enhlink common-subset IDs were not found in five-method COUNT/ID RDS. Missing: ",
            sum(is.na(idx))
        )
    }

    count <- count[idx, , drop = FALSE]
    rownames(count) <- common_ids
    count
}


############################################################
## 3. Load and build subsets
############################################################

log_section("01. CHECK INPUTS")
require_file(candidate_file, "InferC candidate matrix")
require_file(target_metadata_file, "Target metadata")
require_file(universe_file, "Mapped Enhlink universe")
require_file(archr_count_rds, "five-method COUNT RDS")
require_file(directed_links_file, "Enhlink directed-link table")
cat("Candidate file:", candidate_file, "\n")
cat("Mapped Enhlink universe file:", universe_file, "\n")
cat("Enhlink directed-link table:", directed_links_file, "\n")
cat("Five-method COUNT RDS:", archr_count_rds, "\n")
cat("Output directory:", out_dir, "\n")

log_section("02. BUILD 588,042 AND 207,422 SUBSETS")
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
candidate_scores$peak1_id <- candidate_info$peak1_id
candidate_scores$peak2_id <- candidate_info$peak2_id

target_metadata <- read_tsv(target_metadata_file)
target_peak_ids <- unique(anchor_id_colon(
    target_metadata$peak_chr,
    as.integer(target_metadata$peak_start_1based),
    as.integer(target_metadata$peak_end)
))

candidate_scores$is_promoter_associated <-
    candidate_scores$peak1_id %in% target_peak_ids |
    candidate_scores$peak2_id %in% target_peak_ids

promoter_ids <- candidate_scores$pair_id[candidate_scores$is_promoter_associated]

enh_universe <- read_tsv(universe_file)
enh_universe$enhlink_reported <- as_logical_col(enh_universe$enhlink_reported)
enh_universe$experimental_count <- as.numeric(enh_universe$experimental_count)
enh_universe$fithic_positive <- as_logical_col(enh_universe$fithic_positive)
enh_info <- parse_pair_ids(enh_universe$pair_id)
enh_universe$pair_id <- enh_info$pair_id

enh_pair_scores <- load_enhlink_pair_scores()
enh_pair_scores <- enh_pair_scores[!duplicated(enh_pair_scores$pair_id), ]
enh_universe <- merge(
    enh_universe,
    enh_pair_scores,
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)

if (any(is.na(enh_universe$enhlink_adj_score[enh_universe$enhlink_reported]))) {
    stop("Some Enhlink-reported pairs lack adj_score after directed-link merge.")
}

common_ids <- enh_universe$pair_id[enh_universe$enhlink_reported]

cat("Promoter-associated candidate pairs:", length(promoter_ids), "\n")
cat("Common Enhlink-emitted pairs:", length(common_ids), "\n")

if (length(promoter_ids) != 588042L || length(common_ids) != 207422L) {
    warning("Unexpected subset sizes: promoter=", length(promoter_ids),
            "; common=", length(common_ids))
}


############################################################
## 4. Method score matrix
############################################################

log_section("03. BUILD SIX-METHOD SCORE MATRIX")
method_data <- merge(
    data.frame(pair_id = promoter_ids, stringsAsFactors = FALSE),
    candidate_scores[, c("pair_id", "D", "cicero", "cor", "spearman")],
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)
colnames(method_data)[colnames(method_data) == "D"] <- "InferC"
colnames(method_data)[colnames(method_data) == "cicero"] <- "Cicero"
colnames(method_data)[colnames(method_data) == "cor"] <- "Pearson"
colnames(method_data)[colnames(method_data) == "spearman"] <- "Spearman"

archr_scores <- load_archr_scores()
archr_scores <- archr_scores[!duplicated(archr_scores$pair_id), ]
method_data <- merge(method_data, archr_scores, by = "pair_id",
                     all.x = TRUE, sort = FALSE)

method_data <- merge(
    method_data,
    enh_universe[, c("pair_id", "experimental_count", "fithic_positive",
                     "enhlink_reported", "enhlink_score",
                     "enhlink_adj_score")],
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)
colnames(method_data)[colnames(method_data) == "enhlink_adj_score"] <-
    "Enhlink"
method_data$enhlink_reported <- as_logical_col(method_data$enhlink_reported)

method_order <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "Enhlink")

common_data <- method_data[method_data$pair_id %in% common_ids, ]
if (nrow(common_data) != 207422L) {
    warning("Common-subset rows differ from expected 207,422: ", nrow(common_data))
}

cat("Common-subset rows:", nrow(common_data), "\n")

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


############################################################
## 5. Metrics
############################################################

log_section("04. CALCULATE COVERAGE AND COMMON-SUBSET METRICS")

coverage <- data.frame(
    method = method_order,
    n_universe = nrow(method_data),
    n_scored = vapply(method_order, function(m) {
        sum(!is.na(method_data[[m]]))
    }, integer(1)),
    stringsAsFactors = FALSE
)
coverage$coverage_fraction <- coverage$n_scored / coverage$n_universe

spearman <- data.frame(
    method = method_order,
    cell_type = "Common_Enhlink_emitted_promoter_subset",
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

thresholds <- 1:10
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
    this_resp <- rep(0L, length(count_all))
    this_resp[which(count_all >= this_cut)] <- 1L
    for (m in method_order) {
        auc_matrix[m, as.character(this_cut)] <- calc_auc(
            labels = this_resp,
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

print(coverage)
print(spearman)
print(cor_matrix)
print(threshold_metrics[threshold_metrics$metric == "AUROC", ])
print(auc_matrix)
print(fithic_auc)
cat("FitHiC distribution plotting rows:", nrow(fithic_distribution), "\n")


############################################################
## 6. Save outputs
############################################################

log_section("05. SAVE OUTPUTS")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.table(coverage, coverage_tsv, sep = "\t", quote = FALSE,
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
saveRDS(common_data, common_matrix_rds)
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
        cat("Enhlink common-subset benchmark metrics\n")
        cat("=======================================\n\n")
        cat("Promoter-associated universe pairs: ", length(promoter_ids), "\n", sep = "")
        cat("Enhlink-emitted common-subset pairs: ", nrow(common_data), "\n", sep = "")
        cat("Primary Enhlink score: adj_score from Enhlink_directed_links.tsv\n")
        cat("Pair-level Enhlink score aggregation: maximum signed adj_score per coordinate pair\n")
        cat("FitHiC-positive common-subset pairs: ",
            sum(common_data$fithic_positive), "\n\n", sep = "")

        cat("Coverage:\n")
        print(coverage)
        cat("\nSpearman:\n")
        print(spearman)
        cat("\nFig. 1B COR matrix:\n")
        print(cor_matrix)
        cat("\nCOUNT_ALL threshold metrics:\n")
        print(threshold_metrics)
        cat("\nFig. 1D AUC matrix:\n")
        print(auc_matrix)
        cat("\nCOUNT_ALL clipped distribution:\n")
        print(count_distribution)
        cat("\nFitHiC loop metrics:\n")
        print(fithic_auc)

        cat("\nOutput files:\n")
        cat("Coverage: ", coverage_tsv, "\n", sep = "")
        cat("Spearman: ", spearman_tsv, "\n", sep = "")
        cat("Threshold metrics: ", threshold_tsv, "\n", sep = "")
        cat("FitHiC distribution: ", fithic_dist_tsv, "\n", sep = "")
        cat("FitHiC AUC: ", fithic_auc_tsv, "\n", sep = "")
        cat("COUNT_ALL distribution: ", count_distribution_tsv, "\n", sep = "")
        cat("Common matrix RDS: ", common_matrix_rds, "\n", sep = "")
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
cat("Spearman saved to:", spearman_tsv, "\n")
cat("Threshold metrics saved to:", threshold_tsv, "\n")
cat("FitHiC distribution saved to:", fithic_dist_tsv, "\n")
cat("FitHiC AUC saved to:", fithic_auc_tsv, "\n")
cat("COUNT_ALL distribution saved to:", count_distribution_tsv, "\n")
cat("Common matrix saved to:", common_matrix_rds, "\n")
cat("METHOD saved to:", method_rds, "\n")
cat("METHOD rank01 saved to:", method_rank_rds, "\n")
cat("COUNT saved to:", count_rds, "\n")
cat("ID saved to:", id_rds, "\n")
cat("COR saved to:", cor_rds, "\n")
cat("AUC saved to:", auc_rds, "\n")
cat("Summary saved to:", summary_file, "\n")

log_section("12_Enhlink_common_subset_metrics.R FINISHED")
