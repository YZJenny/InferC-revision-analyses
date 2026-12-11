############################################################
## 10_Enhlink_map_to_benchmark_universe.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: Enhlink
##
## Purpose:
##   Map standardized Enhlink links back to the original InferC
##   candidate-pair universe and attach experimental COUNT_ALL
##   and FitHiC labels. This script is a coverage/mapping step.
##
## Important:
##   Enhlink only emits reported links. Non-emitted candidate pairs
##   are kept with NA Enhlink scores, not score zero.
############################################################

suppressPackageStartupMessages({
    ## Keep dependencies deliberately minimal for the server R environment.
})


############################################################
## 1. Parameters and paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
enhlink_dir <- file.path(work_dir, "Enhlink_benchmark")

run_stamp <- Sys.getenv(
    "ENHLINK_RUN_STAMP",
    unset = "20260912_132314_226759"
)

standardized_dir <- Sys.getenv(
    "ENHLINK_STANDARDIZED_DIR",
    unset = file.path(enhlink_dir, "standardized", run_stamp)
)

candidate_file <- Sys.getenv(
    "INFERC_CANDIDATE_FILE",
    unset = file.path(
        "/home/database/data/inferX/frontal_cortex/scATAC",
        "rds",
        "CONNS_ALL.rds"
    )
)

count_file <- Sys.getenv(
    "INFERC_COUNT_FILE",
    unset = file.path(
        "/home/database/data/inferX/frontal_cortex/scATAC",
        "rds",
        "COUNT_ALL.rds"
    )
)

fithic_file <- Sys.getenv(
    "FITHIC_BEDPE_FILE",
    unset = file.path(
        "/home/database/data/inferX/frontal_cortex/scATAC",
        "scHIC",
        "Merged_loop_within500k_overPeakPair_allinfo.bedpe"
    )
)

pair_summary_file <- file.path(
    standardized_dir,
    "Enhlink_coordinate_pair_summary.tsv"
)

directed_links_file <- file.path(
    standardized_dir,
    "Enhlink_directed_links.tsv"
)

out_dir <- file.path(
    Sys.getenv(
        "ENHLINK_BENCHMARK_OUT_DIR",
        unset = file.path(enhlink_dir, "benchmark_universe", run_stamp)
    )
)

out_full_gz <- file.path(
    out_dir,
    "Enhlink_candidate_universe_with_reported_scores.tsv.gz"
)

out_emitted_tsv <- file.path(
    out_dir,
    "Enhlink_emitted_links_in_benchmark_universe.tsv"
)

out_missing_tsv <- file.path(
    out_dir,
    "Enhlink_emitted_links_not_in_benchmark_universe.tsv"
)

out_metrics_tsv <- file.path(
    out_dir,
    "10_Enhlink_emitted_subset_metrics.tsv"
)

out_summary_tsv <- file.path(
    out_dir,
    "10_Enhlink_benchmark_universe_coverage.tsv"
)

out_summary_txt <- file.path(
    out_dir,
    "10_Enhlink_map_to_benchmark_universe_summary.txt"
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

first_existing_col <- function(df, candidates) {
    cn <- colnames(df)
    idx <- match(tolower(candidates), tolower(cn))
    idx <- idx[!is.na(idx)]
    if (length(idx) == 0L) {
        return(NA_character_)
    }
    cn[idx[1]]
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

parse_anchor_id <- function(x) {
    x <- as.character(x)
    m <- regexec("^(chr[^:-]+)[:-]([0-9]+)-([0-9]+)$", x)
    z <- regmatches(x, m)
    ok <- lengths(z) == 4L
    if (!all(ok)) {
        bad <- unique(x[!ok])
        stop(
            "Could not parse peak coordinate IDs. Example bad values: ",
            paste(head(bad, 5L), collapse = ", ")
        )
    }
    data.frame(
        chr = vapply(z, `[`, character(1), 2),
        start = as.integer(vapply(z, `[`, character(1), 3)),
        end = as.integer(vapply(z, `[`, character(1), 4)),
        stringsAsFactors = FALSE
    )
}

anchor_id_colon <- function(chr, start, end) {
    paste0(chr, ":", as.integer(start), "-", as.integer(end))
}

anchor_id_dash <- function(chr, start, end) {
    paste0(chr, "-", as.integer(start), "-", as.integer(end))
}

canonical_pair_from_anchors <- function(a_chr, a_start, a_end,
                                        b_chr, b_start, b_end,
                                        style = c("dash", "colon")) {
    style <- match.arg(style)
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

    if (style == "dash") {
        left <- anchor_id_dash(left_chr, left_start, left_end)
        right <- anchor_id_dash(right_chr, right_start, right_end)
        return(paste0(left, ".And.", right))
    }

    left <- anchor_id_colon(left_chr, left_start, left_end)
    right <- anchor_id_colon(right_chr, right_start, right_end)
    paste0(left, "|", right)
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

    left_raw <- vapply(parts, `[`, character(1), 1)
    right_raw <- vapply(parts, `[`, character(1), 2)

    left <- parse_anchor_id(left_raw)
    right <- parse_anchor_id(right_raw)

    data.frame(
        pair_id_dash = canonical_pair_from_anchors(
            left$chr, left$start, left$end,
            right$chr, right$start, right$end,
            style = "dash"
        ),
        pair_id_colon = canonical_pair_from_anchors(
            left$chr, left$start, left$end,
            right$chr, right$start, right$end,
            style = "colon"
        ),
        peak1_chr = left$chr,
        peak1_start = left$start,
        peak1_end = left$end,
        peak2_chr = right$chr,
        peak2_start = right$start,
        peak2_end = right$end,
        stringsAsFactors = FALSE
    )
}

auc_rank <- function(labels, scores) {
    keep <- !is.na(labels) & !is.na(scores)
    labels <- as.integer(labels[keep])
    scores <- as.numeric(scores[keep])
    n_pos <- as.numeric(sum(labels == 1L))
    n_neg <- as.numeric(sum(labels == 0L))
    if (n_pos == 0L || n_neg == 0L) {
        return(NA_real_)
    }
    ranks <- rank(scores, ties.method = "average")
    (sum(ranks[labels == 1L]) - n_pos * (n_pos + 1) / 2) /
        (n_pos * n_neg)
}

safe_cor <- function(x, y) {
    keep <- !is.na(x) & !is.na(y)
    if (sum(keep) < 3L) {
        return(NA_real_)
    }
    suppressWarnings(cor(x[keep], y[keep], method = "spearman"))
}

read_tsv <- function(path) {
    read.delim(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )
}


############################################################
## 3. Check inputs
############################################################

log_section("01. CHECK INPUTS")

require_file(pair_summary_file, "Enhlink coordinate-pair summary")
require_file(directed_links_file, "Enhlink directed links")
require_file(candidate_file, "InferC candidate-pair universe")
require_file(count_file, "InferC COUNT_ALL file")
require_file(fithic_file, "FitHiC BEDPE file")

if (file.exists(out_dir)) {
    stop("Output directory already exists: ", out_dir)
}

cat("Standardized Enhlink directory:", standardized_dir, "\n")
cat("Candidate universe file:", candidate_file, "\n")
cat("COUNT_ALL file:", count_file, "\n")
cat("FitHiC BEDPE file:", fithic_file, "\n")
cat("Output directory:", out_dir, "\n")


############################################################
## 4. Load candidate universe
############################################################

log_section("02. LOAD ORIGINAL INFERC CANDIDATE UNIVERSE")

candidate_obj <- readRDS(candidate_file)
candidate_rownames <- rownames(candidate_obj)

if (is.null(candidate_rownames)) {
    stop("CONNS_ALL.rds has no rownames; cannot recover InferC pair IDs.")
}

candidate_info <- parse_pair_ids(candidate_rownames)

candidate <- data.frame(
    original_pair_id = candidate_rownames,
    pair_id = candidate_info$pair_id_dash,
    pair_id_colon = candidate_info$pair_id_colon,
    stringsAsFactors = FALSE
)

candidate_unique <- candidate[!duplicated(candidate$pair_id), ]
rownames(candidate_unique) <- NULL

cat("Candidate rows:", nrow(candidate), "\n")
cat("Candidate unique pairs:", nrow(candidate_unique), "\n")
cat("Duplicated canonical candidate IDs:", nrow(candidate) - nrow(candidate_unique), "\n")

if (nrow(candidate_unique) == 0L) {
    stop("No candidate pairs were recovered.")
}


############################################################
## 5. Attach COUNT_ALL experimental counts
############################################################

log_section("03. LOAD COUNT_ALL EXPERIMENTAL COUNTS")

count_obj <- readRDS(count_file)

extract_counts <- function(x, expected_n) {
    if (is.numeric(x) && is.null(dim(x))) {
        return(as.numeric(x))
    }

    if (inherits(x, "Matrix")) {
        if (!requireNamespace("Matrix", quietly = TRUE)) {
            stop("COUNT_ALL is a Matrix object, but the Matrix package is unavailable.")
        }
        return(as.numeric(Matrix::rowSums(x, na.rm = TRUE)))
    }

    if (is.matrix(x)) {
        storage.mode(x) <- "numeric"
        return(rowSums(x, na.rm = TRUE))
    }

    if (is.data.frame(x)) {
        numeric_cols <- vapply(x, is.numeric, logical(1))
        if (!any(numeric_cols)) {
            stop("COUNT_ALL data.frame has no numeric columns.")
        }
        return(rowSums(x[, numeric_cols, drop = FALSE], na.rm = TRUE))
    }

    if (length(x) == expected_n) {
        return(as.numeric(x))
    }

    stop("Unsupported COUNT_ALL object class: ", paste(class(x), collapse = ", "))
}

raw_counts <- extract_counts(count_obj, nrow(candidate))

if (length(raw_counts) != nrow(candidate)) {
    stop(
        "COUNT_ALL length (", length(raw_counts),
        ") does not match candidate rows (", nrow(candidate), ")."
    )
}

candidate$experimental_count <- raw_counts

count_by_pair <- aggregate(
    experimental_count ~ pair_id,
    data = candidate,
    FUN = function(x) {
        if (all(is.na(x))) {
            return(NA_real_)
        }
        max(as.numeric(x), na.rm = TRUE)
    }
)

candidate_unique <- merge(
    candidate_unique,
    count_by_pair,
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)

cat("COUNT_ALL class:", paste(class(count_obj), collapse = ", "), "\n")
cat("Pairs with non-NA experimental counts:", sum(!is.na(candidate_unique$experimental_count)), "\n")
cat("Experimental count summary:\n")
print(summary(candidate_unique$experimental_count))


############################################################
## 6. Load FitHiC positives
############################################################

log_section("04. LOAD FITHIC BEDPE POSITIVES")

first_line <- readLines(fithic_file, n = 1L, warn = FALSE)
first_fields <- strsplit(first_line, "\t", fixed = TRUE)[[1]]
has_header <- length(first_fields) >= 6L &&
    any(is.na(suppressWarnings(as.numeric(first_fields[c(2, 3, 5, 6)]))))

fithic <- read.delim(
    fithic_file,
    header = has_header,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
)

if (ncol(fithic) < 6L) {
    stop("FitHiC BEDPE file has fewer than 6 columns.")
}

fithic_cols <- colnames(fithic)
if (!has_header) {
    fithic_cols[seq_len(ncol(fithic))] <- paste0("V", seq_len(ncol(fithic)))
    colnames(fithic) <- fithic_cols
}

fithic_fdr_col <- first_existing_col(
    fithic,
    c("fithic_fdr", "fithic_qvalue", "qvalue", "qval", "FDR", "fdr", "padj", "p.adjust")
)

candidate_ids <- unique(candidate_unique$pair_id)

candidate_coords <- parse_pair_ids(candidate_unique$pair_id)
candidate_anchor_ids <- unique(c(
    anchor_id_dash(
        candidate_coords$peak1_chr,
        candidate_coords$peak1_start,
        candidate_coords$peak1_end
    ),
    anchor_id_dash(
        candidate_coords$peak2_chr,
        candidate_coords$peak2_start,
        candidate_coords$peak2_end
    )
))

try_pair_id_columns <- function(df) {
    hits <- list()
    for (nm in colnames(df)) {
        value <- as.character(df[[nm]])
        ok_value <- !is.na(value) & nzchar(value)
        if (!any(ok_value)) {
            next
        }
        marker_rate <- mean(
            grepl(".And.", value[ok_value], fixed = TRUE) |
                grepl("\\|", value[ok_value])
        )
        if (is.na(marker_rate) || marker_rate < 0.8) {
            next
        }
        info <- tryCatch(parse_pair_ids(value[ok_value]), error = function(e) NULL)
        if (is.null(info)) {
            next
        }
        pair_id_full <- rep(NA_character_, length(value))
        pair_id_full[ok_value] <- info$pair_id_dash
        n_match <- sum(unique(pair_id_full) %in% candidate_ids, na.rm = TRUE)
        hits[[length(hits) + 1L]] <- data.frame(
            source = paste0("pair_id_column:", nm),
            pair_id = I(list(pair_id_full)),
            matches = n_match,
            stringsAsFactors = FALSE
        )
    }
    hits
}

try_anchor_id_column_pairs <- function(df, anchor_ids) {
    anchor_cols <- list()
    for (nm in colnames(df)) {
        value <- as.character(df[[nm]])
        ok_value <- !is.na(value) & nzchar(value)
        if (!any(ok_value)) {
            next
        }
        parsed <- tryCatch(parse_anchor_id(value[ok_value]), error = function(e) NULL)
        if (is.null(parsed)) {
            next
        }
        anchor_full <- rep(NA_character_, length(value))
        anchor_full[ok_value] <- anchor_id_dash(parsed$chr, parsed$start, parsed$end)
        n_match <- sum(unique(anchor_full) %in% anchor_ids, na.rm = TRUE)
        if (n_match > 0L) {
            anchor_cols[[length(anchor_cols) + 1L]] <- data.frame(
                col = nm,
                anchor = I(list(anchor_full)),
                anchor_matches = n_match,
                stringsAsFactors = FALSE
            )
        }
    }

    if (length(anchor_cols) < 2L) {
        return(list())
    }

    anchor_table <- do.call(rbind, anchor_cols)
    anchor_table <- anchor_table[order(-anchor_table$anchor_matches), ]
    anchor_table <- anchor_table[seq_len(min(nrow(anchor_table), 30L)), , drop = FALSE]

    hits <- list()
    for (i in seq_len(nrow(anchor_table) - 1L)) {
        for (j in seq((i + 1L), nrow(anchor_table))) {
            left_raw <- anchor_table$anchor[[i]]
            right_raw <- anchor_table$anchor[[j]]
            ok_pair <- !is.na(left_raw) & !is.na(right_raw)
            pair_id <- rep(NA_character_, length(left_raw))
            left <- parse_anchor_id(left_raw[ok_pair])
            right <- parse_anchor_id(right_raw[ok_pair])
            pair_id[ok_pair] <- canonical_pair_from_anchors(
                left$chr, left$start, left$end,
                right$chr, right$start, right$end,
                style = "dash"
            )
            n_match <- sum(unique(pair_id) %in% candidate_ids, na.rm = TRUE)
            hits[[length(hits) + 1L]] <- data.frame(
                source = paste0(
                    "anchor_id_columns:",
                    anchor_table$col[i],
                    "__",
                    anchor_table$col[j]
                ),
                pair_id = I(list(pair_id)),
                matches = n_match,
                stringsAsFactors = FALSE
            )
        }
    }
    hits
}

find_coordinate_triplets <- function(df, anchor_ids) {
    nr <- nrow(df)
    sample_idx <- seq_len(min(nr, 1000L))
    chr_cols <- character()
    numeric_cols <- character()

    for (nm in colnames(df)) {
        value <- df[[nm]][sample_idx]
        value_chr <- as.character(value)
        chr_rate <- mean(grepl("^chr", value_chr[!is.na(value_chr)]))
        if (!is.na(chr_rate) && chr_rate > 0.8) {
            chr_cols <- c(chr_cols, nm)
        }
        value_num <- suppressWarnings(as.integer(as.character(value)))
        num_rate <- mean(!is.na(value_num))
        if (!is.na(num_rate) && num_rate > 0.8) {
            numeric_cols <- c(numeric_cols, nm)
        }
    }

    triplets <- list()
    for (chr_col in chr_cols) {
        for (start_col in numeric_cols) {
            for (end_col in numeric_cols) {
                if (identical(start_col, end_col)) {
                    next
                }
                start_sample <- suppressWarnings(
                    as.integer(as.character(df[[start_col]][sample_idx]))
                )
                end_sample <- suppressWarnings(
                    as.integer(as.character(df[[end_col]][sample_idx]))
                )
                ok <- !is.na(start_sample) & !is.na(end_sample)
                if (sum(ok) < 10L || mean(end_sample[ok] > start_sample[ok]) < 0.95) {
                    next
                }
                width <- end_sample[ok] - start_sample[ok]
                if (median(width, na.rm = TRUE) <= 0 || median(width, na.rm = TRUE) > 1000000) {
                    next
                }

                for (offset in c(0L, 1L)) {
                    anchor <- anchor_id_dash(
                        as.character(df[[chr_col]]),
                        suppressWarnings(as.integer(as.character(df[[start_col]]))) + offset,
                        suppressWarnings(as.integer(as.character(df[[end_col]])))
                    )
                    n_match <- sum(unique(anchor) %in% anchor_ids)
                    if (n_match > 0L) {
                        triplets[[length(triplets) + 1L]] <- data.frame(
                            chr_col = chr_col,
                            start_col = start_col,
                            end_col = end_col,
                            start_offset = offset,
                            anchor_matches = n_match,
                            stringsAsFactors = FALSE
                        )
                    }
                }
            }
        }
    }

    if (length(triplets) == 0L) {
        return(data.frame())
    }

    out <- do.call(rbind, triplets)
    out <- out[order(-out$anchor_matches), ]
    rownames(out) <- NULL
    out
}

build_pairs_from_triplet <- function(df, left, right) {
    canonical_pair_from_anchors(
        as.character(df[[left$chr_col]]),
        suppressWarnings(as.integer(as.character(df[[left$start_col]]))) +
            as.integer(left$start_offset),
        suppressWarnings(as.integer(as.character(df[[left$end_col]]))),
        as.character(df[[right$chr_col]]),
        suppressWarnings(as.integer(as.character(df[[right$start_col]]))) +
            as.integer(right$start_offset),
        suppressWarnings(as.integer(as.character(df[[right$end_col]]))),
        style = "dash"
    )
}

pair_hits <- try_pair_id_columns(fithic)
anchor_pair_hits <- try_anchor_id_column_pairs(fithic, candidate_anchor_ids)
pair_hits <- c(pair_hits, anchor_pair_hits)
best_pair_id <- NULL
best_source <- NA_character_
best_matches <- -1L

if (length(pair_hits) > 0L) {
    pair_hit_table <- do.call(rbind, pair_hits)
    best_idx <- which.max(pair_hit_table$matches)
    best_pair_id <- pair_hit_table$pair_id[[best_idx]]
    best_source <- pair_hit_table$source[best_idx]
    best_matches <- pair_hit_table$matches[best_idx]
}

triplets <- find_coordinate_triplets(fithic, candidate_anchor_ids)
top_triplets <- if (nrow(triplets) > 0L) {
    triplets[seq_len(min(nrow(triplets), 30L)), , drop = FALSE]
} else {
    triplets
}

if (nrow(top_triplets) >= 2L) {
    for (i in seq_len(nrow(top_triplets) - 1L)) {
        for (j in seq((i + 1L), nrow(top_triplets))) {
            pair_id <- build_pairs_from_triplet(
                fithic,
                top_triplets[i, ],
                top_triplets[j, ]
            )
            n_match <- sum(unique(pair_id) %in% candidate_ids)
            if (n_match > best_matches) {
                best_pair_id <- pair_id
                best_source <- paste0(
                    "coordinate_columns:",
                    paste(
                        top_triplets[i, c("chr_col", "start_col", "end_col", "start_offset")],
                        collapse = ","
                    ),
                    "__",
                    paste(
                        top_triplets[j, c("chr_col", "start_col", "end_col", "start_offset")],
                        collapse = ","
                    )
                )
                best_matches <- n_match
            }
        }
    }
}

fithic_pair_id <- best_pair_id
fithic_start_policy <- best_source
fithic_matches <- best_matches

if (is.null(fithic_pair_id) || fithic_matches <= 0L) {
    cat("Top candidate FitHiC coordinate triplets:\n")
    if (nrow(top_triplets) > 0L) {
        print(head(top_triplets, 20L))
    } else {
        cat("No coordinate triplets matched benchmark peak anchors.\n")
    }
    stop(
        "No FitHiC pairs matched the InferC candidate universe. ",
        "Inspect the FitHiC BEDPE columns before continuing."
    )
}

fithic_map <- data.frame(
    pair_id = fithic_pair_id,
    fithic_positive = TRUE,
    stringsAsFactors = FALSE
)

if (!is.na(fithic_fdr_col)) {
    fithic_map$fithic_value <- suppressWarnings(as.numeric(fithic[[fithic_fdr_col]]))
} else {
    fithic_map$fithic_value <- NA_real_
}

fithic_positive_by_pair <- aggregate(
    fithic_positive ~ pair_id,
    data = fithic_map,
    FUN = function(x) any(as.logical(x))
)

if (!is.na(fithic_fdr_col)) {
    fithic_value_by_pair <- aggregate(
        fithic_value ~ pair_id,
        data = fithic_map,
        FUN = function(x) {
            if (all(is.na(x))) {
                return(NA_real_)
            }
            min(as.numeric(x), na.rm = TRUE)
        }
    )
    fithic_map <- merge(
        fithic_positive_by_pair,
        fithic_value_by_pair,
        by = "pair_id",
        all.x = TRUE,
        sort = FALSE
    )
} else {
    fithic_map <- fithic_positive_by_pair
    fithic_map$fithic_value <- NA_real_
}

candidate_unique <- merge(
    candidate_unique,
    fithic_map,
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)

candidate_unique$fithic_positive[is.na(candidate_unique$fithic_positive)] <- FALSE

cat("FitHiC rows:", nrow(fithic), "\n")
cat("FitHiC start-coordinate policy:", fithic_start_policy, "\n")
cat("FitHiC unique pairs matching candidate universe:", fithic_matches, "\n")
cat(
    "FitHiC FDR/q-value column:",
    ifelse(is.na(fithic_fdr_col), "NOT FOUND", fithic_fdr_col),
    "\n"
)
cat("FitHiC positives in candidate universe:", sum(candidate_unique$fithic_positive), "\n")


############################################################
## 7. Load standardized Enhlink pairs
############################################################

log_section("05. LOAD STANDARDIZED ENHLINK LINKS")

enh <- read_tsv(pair_summary_file)

required_enh_cols <- c(
    "pair_id",
    "n_records",
    "n_target_ids",
    "min_reported_fdr",
    "any_reported_fdr_lt_0.05"
)

missing_cols <- setdiff(required_enh_cols, colnames(enh))
if (length(missing_cols) > 0L) {
    stop(
        "Enhlink pair summary is missing required columns: ",
        paste(missing_cols, collapse = ", ")
    )
}

enh_info <- parse_pair_ids(enh$pair_id)

enh_pair <- data.frame(
    pair_id = enh_info$pair_id_dash,
    enhlink_pair_id_colon = enh_info$pair_id_colon,
    enhlink_n_records = as.integer(enh$n_records),
    enhlink_n_target_ids = as.integer(enh$n_target_ids),
    enhlink_min_reported_fdr = as.numeric(enh$min_reported_fdr),
    enhlink_any_reported_fdr_lt_0.05 =
        as.integer(enh$any_reported_fdr_lt_0.05),
    stringsAsFactors = FALSE
)

if (anyDuplicated(enh_pair$pair_id) > 0L) {
    cat(
        "Duplicated Enhlink canonical pairs before collapse:",
        sum(duplicated(enh_pair$pair_id)),
        "\n"
    )
    enh_pair <- aggregate(
        cbind(
            enhlink_n_records,
            enhlink_n_target_ids,
            enhlink_min_reported_fdr,
            enhlink_any_reported_fdr_lt_0.05
        ) ~ pair_id,
        data = enh_pair,
        FUN = function(x) {
            if (all(is.na(x))) {
                return(NA_real_)
            }
            if (all(x %in% c(0, 1), na.rm = TRUE)) {
                return(as.integer(any(x == 1L, na.rm = TRUE)))
            }
            min(as.numeric(x), na.rm = TRUE)
        }
    )
}

positive_fdr <- enh_pair$enhlink_min_reported_fdr[
    !is.na(enh_pair$enhlink_min_reported_fdr) &
        enh_pair$enhlink_min_reported_fdr > 0
]

fdr_floor <- if (length(positive_fdr) > 0L) {
    min(positive_fdr, na.rm = TRUE) / 10
} else {
    .Machine$double.xmin
}

enh_pair$enhlink_score_neglog10_fdr <- -log10(
    pmax(enh_pair$enhlink_min_reported_fdr, fdr_floor)
)

cat("Enhlink unique coordinate pairs:", nrow(enh_pair), "\n")
cat("Enhlink FDR floor for ranking zeros:", format(fdr_floor, scientific = TRUE), "\n")
cat("Enhlink FDR<0.05 coordinate pairs:", sum(enh_pair$enhlink_any_reported_fdr_lt_0.05 == 1L), "\n")


############################################################
## 8. Map Enhlink output to candidate universe
############################################################

log_section("06. MAP ENHLINK LINKS TO ORIGINAL UNIVERSE")

universe <- merge(
    candidate_unique,
    enh_pair,
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)

universe$enhlink_reported <- !is.na(universe$enhlink_min_reported_fdr)

emitted_mapped <- universe[universe$enhlink_reported, ]
emitted_unmapped <- enh_pair[!(enh_pair$pair_id %in% candidate_unique$pair_id), ]

cat("Candidate unique pairs:", nrow(candidate_unique), "\n")
cat("Enhlink emitted unique pairs:", nrow(enh_pair), "\n")
cat("Enhlink emitted pairs mapped to candidate universe:", nrow(emitted_mapped), "\n")
cat("Enhlink emitted pairs not in candidate universe:", nrow(emitted_unmapped), "\n")
cat(
    "Enhlink coverage of candidate universe:",
    signif(nrow(emitted_mapped) / nrow(candidate_unique), 4),
    "\n"
)

if (nrow(emitted_mapped) == 0L) {
    stop("No Enhlink emitted links mapped to the candidate universe.")
}


############################################################
## 9. Emitted-subset diagnostic metrics
############################################################

log_section("07. CALCULATE EMITTED-SUBSET DIAGNOSTIC METRICS")

metrics <- data.frame(
    metric = character(),
    n_pairs = integer(),
    value = numeric(),
    stringsAsFactors = FALSE
)

add_metric <- function(metric, n_pairs, value) {
    metrics <<- rbind(
        metrics,
        data.frame(
            metric = metric,
            n_pairs = as.integer(n_pairs),
            value = as.numeric(value),
            stringsAsFactors = FALSE
        )
    )
}

score <- emitted_mapped$enhlink_score_neglog10_fdr
count <- emitted_mapped$experimental_count

add_metric(
    "emitted_subset_spearman_experimental_count",
    sum(!is.na(score) & !is.na(count)),
    safe_cor(score, count)
)

for (thr in c(1, 2, 5, 10, 20)) {
    label <- as.integer(count >= thr)
    add_metric(
        paste0("emitted_subset_roc_auc_count_ge_", thr),
        sum(!is.na(label) & !is.na(score)),
        auc_rank(label, score)
    )
}

label_fithic <- as.integer(emitted_mapped$fithic_positive)
add_metric(
    "emitted_subset_roc_auc_fithic_positive",
    sum(!is.na(label_fithic) & !is.na(score)),
    auc_rank(label_fithic, score)
)

print(metrics)


############################################################
## 10. Save outputs
############################################################

log_section("08. SAVE OUTPUTS")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.table(
    universe,
    file = gzfile(out_full_gz, open = "wt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

write.table(
    emitted_mapped,
    file = out_emitted_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

write.table(
    emitted_unmapped,
    file = out_missing_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

write.table(
    metrics,
    file = out_metrics_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

coverage <- data.frame(
    item = c(
        "candidate_unique_pairs",
        "candidate_pairs_with_counts",
        "candidate_fithic_positive_pairs",
        "enhlink_emitted_unique_pairs",
        "enhlink_emitted_mapped_pairs",
        "enhlink_emitted_unmapped_pairs",
        "enhlink_mapped_fdr_lt_0.05_pairs",
        "enhlink_mapped_fithic_positive_pairs",
        "enhlink_coverage_of_candidate_universe",
        "enhlink_coverage_of_fithic_positives",
        "fithic_start_coordinate_policy",
        "enhlink_zero_fdr_rank_floor"
    ),
    value = c(
        nrow(candidate_unique),
        sum(!is.na(candidate_unique$experimental_count)),
        sum(candidate_unique$fithic_positive),
        nrow(enh_pair),
        nrow(emitted_mapped),
        nrow(emitted_unmapped),
        sum(emitted_mapped$enhlink_any_reported_fdr_lt_0.05 == 1L, na.rm = TRUE),
        sum(emitted_mapped$fithic_positive, na.rm = TRUE),
        nrow(emitted_mapped) / nrow(candidate_unique),
        sum(emitted_mapped$fithic_positive, na.rm = TRUE) /
            max(1L, sum(candidate_unique$fithic_positive)),
        fithic_start_policy,
        format(fdr_floor, scientific = TRUE)
    ),
    stringsAsFactors = FALSE
)

write.table(
    coverage,
    file = out_summary_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

capture.output(
    {
        cat("Enhlink benchmark-universe mapping summary\n")
        cat("=========================================\n\n")
        cat("Standardized Enhlink directory: ", standardized_dir, "\n", sep = "")
        cat("Candidate universe file: ", candidate_file, "\n", sep = "")
        cat("COUNT_ALL file: ", count_file, "\n", sep = "")
        cat("FitHiC BEDPE file: ", fithic_file, "\n", sep = "")
        cat("Output directory: ", out_dir, "\n\n", sep = "")

        cat("Coverage:\n")
        print(coverage)

        cat("\nEmitted-subset metrics:\n")
        print(metrics)

        cat("\nInterpretation notes:\n")
        cat(
            "- Non-emitted InferC candidate pairs retain NA Enhlink scores; ",
            "they are not treated as score zero.\n",
            sep = ""
        )
        cat(
            "- Metrics in this script are diagnostic metrics over the ",
            "Enhlink-emitted mapped subset only.\n",
            sep = ""
        )
        cat(
            "- Full-universe AUC should only be reported after choosing an ",
            "explicit and justified policy for non-emitted candidate pairs.\n",
            sep = ""
        )
        cat(
            "- Enhlink zero FDR values were preserved; for ranking-only ",
            "diagnostics they were floored at one tenth of the smallest ",
            "positive emitted FDR.\n",
            sep = ""
        )

        cat("\nOutput files:\n")
        cat("Full candidate universe TSV.GZ: ", out_full_gz, "\n", sep = "")
        cat("Mapped emitted links TSV: ", out_emitted_tsv, "\n", sep = "")
        cat("Unmapped emitted links TSV: ", out_missing_tsv, "\n", sep = "")
        cat("Coverage TSV: ", out_summary_tsv, "\n", sep = "")
        cat("Diagnostic metrics TSV: ", out_metrics_tsv, "\n", sep = "")
    },
    file = out_summary_txt
)

cat("Full candidate universe table saved to:\n", out_full_gz, "\n")
cat("Mapped emitted links saved to:\n", out_emitted_tsv, "\n")
cat("Coverage summary saved to:\n", out_summary_tsv, "\n")
cat("Text summary saved to:\n", out_summary_txt, "\n")


############################################################
## 11. Finished
############################################################

log_section("10_Enhlink_map_to_benchmark_universe.R FINISHED")

