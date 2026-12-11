############################################################
## 18_ChromaFold_map_to_benchmark_universe.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: ChromaFold
##
## Purpose:
##   Map ChromaFold 10-kb bin-pair predictions back to the
##   original InferC candidate-pair universe and attach
##   experimental COUNT_ALL and FitHiC labels.
############################################################

suppressPackageStartupMessages({
    ## Keep dependencies minimal for the server R environment.
})


############################################################
## 1. Parameters and paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
chromafold_dir <- file.path(work_dir, "ChromaFold_benchmark")

pair_dir <- Sys.getenv(
    "CHROMAFOLD_PAIR_DIR",
    unset = file.path(chromafold_dir, "prediction_pairs")
)

chroms <- strsplit(
    Sys.getenv("CHROMAFOLD_CHROMS", unset = "19"),
    "[, ]+"
)[[1]]
chroms <- chroms[nzchar(chroms)]
chroms <- ifelse(grepl("^chr", chroms), chroms, paste0("chr", chroms))

cell_type_prefix <- Sys.getenv(
    "CHROMAFOLD_CELL_TYPE_PREFIX",
    unset = "frontal_cortex_hg19_8006"
)

max_distance <- as.integer(
    Sys.getenv("CHROMAFOLD_MAX_DISTANCE", unset = "500000")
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

run_stamp <- Sys.getenv(
    "CHROMAFOLD_MAP_STAMP",
    unset = format(Sys.time(), "%Y%m%d_%H%M%S")
)

out_dir <- Sys.getenv(
    "CHROMAFOLD_BENCHMARK_OUT_DIR",
    unset = file.path(chromafold_dir, "benchmark_universe", run_stamp)
)

out_full_gz <- file.path(
    out_dir,
    "ChromaFold_candidate_universe_with_scores.tsv.gz"
)

out_scored_tsv <- file.path(
    out_dir,
    "ChromaFold_scored_pairs_in_benchmark_universe.tsv"
)

out_coverage_tsv <- file.path(
    out_dir,
    "18_ChromaFold_benchmark_universe_coverage.tsv"
)

out_summary_txt <- file.path(
    out_dir,
    "18_ChromaFold_map_to_benchmark_universe_summary.txt"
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

anchor_id_dash <- function(chr, start, end) {
    paste0(chr, "-", as.integer(start), "-", as.integer(end))
}

anchor_id_colon <- function(chr, start, end) {
    paste0(chr, ":", as.integer(start), "-", as.integer(end))
}

canonical_pair_from_anchors <- function(a_chr, a_start, a_end,
                                        b_chr, b_start, b_end,
                                        style = c("dash", "colon")) {
    style <- match.arg(style)
    a_chr <- as.character(a_chr)
    b_chr <- as.character(b_chr)
    a_start <- as.integer(a_start)
    a_end <- as.integer(a_end)
    b_start <- as.integer(b_start)
    b_end <- as.integer(b_end)

    a_rank <- chr_rank(a_chr)
    b_rank <- chr_rank(b_chr)
    swap <- (a_rank > b_rank) |
        (a_rank == b_rank & a_start > b_start) |
        (a_rank == b_rank & a_start == b_start & a_end > b_end)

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
        pair_id = canonical_pair_from_anchors(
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

read_tsv <- function(path) {
    read.delim(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )
}

extract_counts <- function(x, expected_n) {
    if (is.numeric(x) && is.null(dim(x))) {
        return(as.numeric(x))
    }
    if (inherits(x, "Matrix")) {
        if (!requireNamespace("Matrix", quietly = TRUE)) {
            stop("COUNT_ALL is a Matrix object, but Matrix is unavailable.")
        }
        return(as.numeric(Matrix::rowSums(x, na.rm = TRUE)))
    }
    if (is.matrix(x)) {
        storage.mode(x) <- "numeric"
        return(rowSums(x, na.rm = TRUE))
    }
    if (is.data.frame(x)) {
        numeric_cols <- vapply(x, is.numeric, logical(1))
        if (!any(numeric_cols)) stop("COUNT_ALL data.frame has no numeric columns.")
        return(rowSums(x[, numeric_cols, drop = FALSE], na.rm = TRUE))
    }
    if (length(x) == expected_n) {
        return(as.numeric(x))
    }
    stop("Unsupported COUNT_ALL object class: ", paste(class(x), collapse = ", "))
}

interval_overlap <- function(a_start, a_end, b_start, b_end) {
    as.integer(a_start) < as.integer(b_end) &
        as.integer(b_start) < as.integer(a_end)
}

build_bin_key <- function(chr, start, end) {
    paste(chr, as.integer(start), as.integer(end), sep = ":")
}


############################################################
## 3. Input checks
############################################################

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

require_file(candidate_file, "InferC candidate-pair universe")
require_file(count_file, "InferC COUNT_ALL file")
require_file(fithic_file, "FitHiC BEDPE file")

pair_files <- file.path(
    pair_dir,
    paste0(
        "ChromaFold_", cell_type_prefix, "_", chroms,
        "_bin_pairs_within", max_distance, ".tsv.gz"
    )
)

for (i in seq_along(pair_files)) {
    require_file(pair_files[i], paste("ChromaFold bin-pair file", chroms[i]))
}

cat("ChromaFold pair dir:", pair_dir, "\n")
cat("Chromosomes:", paste(chroms, collapse = ", "), "\n")
cat("Candidate universe file:", candidate_file, "\n")
cat("COUNT_ALL file:", count_file, "\n")
cat("FitHiC BEDPE file:", fithic_file, "\n")
cat("Output directory:", out_dir, "\n")


############################################################
## 4. Load candidate universe and labels
############################################################

log_section("01. LOAD CANDIDATE UNIVERSE")

candidate_obj <- readRDS(candidate_file)
candidate_rownames <- rownames(candidate_obj)
if (is.null(candidate_rownames)) {
    stop("CONNS_ALL.rds has no rownames; cannot recover InferC pair IDs.")
}

candidate_info <- parse_pair_ids(candidate_rownames)
candidate <- data.frame(
    original_pair_id = candidate_rownames,
    pair_id = candidate_info$pair_id,
    pair_id_colon = candidate_info$pair_id_colon,
    peak1_chr = candidate_info$peak1_chr,
    peak1_start = candidate_info$peak1_start,
    peak1_end = candidate_info$peak1_end,
    peak2_chr = candidate_info$peak2_chr,
    peak2_start = candidate_info$peak2_start,
    peak2_end = candidate_info$peak2_end,
    stringsAsFactors = FALSE
)

candidate_unique <- candidate[!duplicated(candidate$pair_id), ]
rownames(candidate_unique) <- NULL

cat("Candidate rows:", nrow(candidate), "\n")
cat("Candidate unique pairs:", nrow(candidate_unique), "\n")

count_obj <- readRDS(count_file)
raw_counts <- extract_counts(count_obj, nrow(candidate))
if (length(raw_counts) != nrow(candidate)) {
    stop("COUNT_ALL length does not match candidate rows.")
}
candidate$experimental_count <- raw_counts

count_by_pair <- aggregate(
    experimental_count ~ pair_id,
    data = candidate,
    FUN = function(x) {
        if (all(is.na(x))) return(NA_real_)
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


############################################################
## 5. Load FitHiC positives
############################################################

log_section("02. LOAD FITHIC POSITIVES")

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

if (ncol(fithic) < 6L) stop("FitHiC BEDPE file has fewer than 6 columns.")
if (!has_header) colnames(fithic) <- paste0("V", seq_len(ncol(fithic)))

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
        if (!any(ok_value)) next
        marker_rate <- mean(
            grepl(".And.", value[ok_value], fixed = TRUE) |
                grepl("\\|", value[ok_value])
        )
        if (is.na(marker_rate) || marker_rate < 0.8) next
        info <- tryCatch(parse_pair_ids(value[ok_value]), error = function(e) NULL)
        if (is.null(info)) next
        pair_id_full <- rep(NA_character_, length(value))
        pair_id_full[ok_value] <- info$pair_id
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
        if (!any(ok_value)) next
        parsed <- tryCatch(parse_anchor_id(value[ok_value]), error = function(e) NULL)
        if (is.null(parsed)) next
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
    if (length(anchor_cols) < 2L) return(list())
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
                source = paste0("anchor_id_columns:", anchor_table$col[i], "__", anchor_table$col[j]),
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
        if (!is.na(chr_rate) && chr_rate > 0.8) chr_cols <- c(chr_cols, nm)
        value_num <- suppressWarnings(as.integer(as.character(value)))
        num_rate <- mean(!is.na(value_num))
        if (!is.na(num_rate) && num_rate > 0.8) numeric_cols <- c(numeric_cols, nm)
    }
    triplets <- list()
    for (chr_col in chr_cols) {
        for (start_col in numeric_cols) {
            for (end_col in numeric_cols) {
                if (identical(start_col, end_col)) next
                start_sample <- suppressWarnings(as.integer(as.character(df[[start_col]][sample_idx])))
                end_sample <- suppressWarnings(as.integer(as.character(df[[end_col]][sample_idx])))
                ok <- !is.na(start_sample) & !is.na(end_sample)
                if (sum(ok) < 10L || mean(end_sample[ok] > start_sample[ok]) < 0.95) next
                width <- end_sample[ok] - start_sample[ok]
                if (median(width, na.rm = TRUE) <= 0 || median(width, na.rm = TRUE) > 1000000) next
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
    if (length(triplets) == 0L) return(data.frame())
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

pair_hits <- c(
    try_pair_id_columns(fithic),
    try_anchor_id_column_pairs(fithic, candidate_anchor_ids)
)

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
            pair_id <- build_pairs_from_triplet(fithic, top_triplets[i, ], top_triplets[j, ])
            n_match <- sum(unique(pair_id) %in% candidate_ids)
            if (n_match > best_matches) {
                best_pair_id <- pair_id
                best_source <- paste0(
                    "coordinate_columns:",
                    paste(top_triplets[i, c("chr_col", "start_col", "end_col", "start_offset")], collapse = ","),
                    "__",
                    paste(top_triplets[j, c("chr_col", "start_col", "end_col", "start_offset")], collapse = ",")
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
            if (all(is.na(x))) return(NA_real_)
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
## 6. Load ChromaFold bin pairs and map to candidate anchors
############################################################

log_section("03. MAP CHROMAFOLD BIN PAIRS")

candidate_chr <- candidate_unique[
    candidate_unique$peak1_chr %in% chroms &
        candidate_unique$peak2_chr %in% chroms &
        candidate_unique$peak1_chr == candidate_unique$peak2_chr,
]

cat("Candidate pairs on requested chromosomes:", nrow(candidate_chr), "\n")

if (nrow(candidate_chr) == 0L) {
    stop("No candidate pairs on requested chromosomes.")
}

anchor_table <- unique(rbind(
    data.frame(
        anchor_id = anchor_id_dash(
            candidate_chr$peak1_chr,
            candidate_chr$peak1_start,
            candidate_chr$peak1_end
        ),
        chr = candidate_chr$peak1_chr,
        start = candidate_chr$peak1_start,
        end = candidate_chr$peak1_end,
        stringsAsFactors = FALSE
    ),
    data.frame(
        anchor_id = anchor_id_dash(
            candidate_chr$peak2_chr,
            candidate_chr$peak2_start,
            candidate_chr$peak2_end
        ),
        chr = candidate_chr$peak2_chr,
        start = candidate_chr$peak2_start,
        end = candidate_chr$peak2_end,
        stringsAsFactors = FALSE
    )
))

anchor_to_bin_rows <- list()

chromafold_pair_hits <- data.frame(
    pair_id = character(),
    chromafold_score = numeric(),
    stringsAsFactors = FALSE
)

for (pair_file in pair_files) {
    bin_pairs <- read_tsv(pair_file)
    required_cols <- c(
        "bin1_chr", "bin1_start", "bin1_end",
        "bin2_chr", "bin2_start", "bin2_end",
        "chromafold_score"
    )
    missing_cols <- setdiff(required_cols, colnames(bin_pairs))
    if (length(missing_cols) > 0L) {
        stop("ChromaFold pair file missing columns: ", paste(missing_cols, collapse = ", "))
    }

    bins <- unique(rbind(
        data.frame(
            bin_chr = bin_pairs$bin1_chr,
            bin_start = as.integer(bin_pairs$bin1_start),
            bin_end = as.integer(bin_pairs$bin1_end),
            stringsAsFactors = FALSE
        ),
        data.frame(
            bin_chr = bin_pairs$bin2_chr,
            bin_start = as.integer(bin_pairs$bin2_start),
            bin_end = as.integer(bin_pairs$bin2_end),
            stringsAsFactors = FALSE
        )
    ))
    bins$bin_key <- build_bin_key(bins$bin_chr, bins$bin_start, bins$bin_end)

    anchor_bin <- merge(
        anchor_table,
        bins,
        by.x = "chr",
        by.y = "bin_chr",
        allow.cartesian = TRUE
    )
    anchor_bin <- anchor_bin[
        interval_overlap(anchor_bin$start, anchor_bin$end,
                         anchor_bin$bin_start, anchor_bin$bin_end),
    ]
    anchor_bin <- unique(anchor_bin[, c("anchor_id", "chr", "start", "end", "bin_key")])

    cat("Anchor-bin overlaps for", basename(pair_file), ":", nrow(anchor_bin), "\n")

    c1 <- data.frame(
        bin1_key = build_bin_key(bin_pairs$bin1_chr, bin_pairs$bin1_start, bin_pairs$bin1_end),
        bin2_key = build_bin_key(bin_pairs$bin2_chr, bin_pairs$bin2_start, bin_pairs$bin2_end),
        chromafold_score = as.numeric(bin_pairs$chromafold_score),
        stringsAsFactors = FALSE
    )

    m1 <- merge(
        c1,
        anchor_bin,
        by.x = "bin1_key",
        by.y = "bin_key"
    )
    colnames(m1)[colnames(m1) == "anchor_id"] <- "anchor1_id"
    colnames(m1)[colnames(m1) == "chr"] <- "anchor1_chr"
    colnames(m1)[colnames(m1) == "start"] <- "anchor1_start"
    colnames(m1)[colnames(m1) == "end"] <- "anchor1_end"
    m1 <- merge(
        m1,
        anchor_bin,
        by.x = "bin2_key",
        by.y = "bin_key"
    )
    colnames(m1)[colnames(m1) == "anchor_id"] <- "anchor2_id"
    colnames(m1)[colnames(m1) == "chr"] <- "anchor2_chr"
    colnames(m1)[colnames(m1) == "start"] <- "anchor2_start"
    colnames(m1)[colnames(m1) == "end"] <- "anchor2_end"

    m1$pair_id <- canonical_pair_from_anchors(
        m1$anchor1_chr,
        m1$anchor1_start,
        m1$anchor1_end,
        m1$anchor2_chr,
        m1$anchor2_start,
        m1$anchor2_end,
        style = "dash"
    )

    m1 <- m1[m1$pair_id %in% candidate_chr$pair_id, c("pair_id", "chromafold_score")]

    chromafold_pair_hits <- rbind(
        chromafold_pair_hits,
        m1
    )

    cat("Candidate pair hits from", basename(pair_file), ":", nrow(m1), "\n")
}

if (nrow(chromafold_pair_hits) == 0L) {
    stop("No ChromaFold bin-pair hits mapped to candidate peak pairs.")
}

score_by_pair <- aggregate(
    chromafold_score ~ pair_id,
    data = chromafold_pair_hits,
    FUN = function(x) max(as.numeric(x), na.rm = TRUE)
)
colnames(score_by_pair)[2] <- "chromafold_score_max"

score_mean <- aggregate(
    chromafold_score ~ pair_id,
    data = chromafold_pair_hits,
    FUN = function(x) mean(as.numeric(x), na.rm = TRUE)
)
colnames(score_mean)[2] <- "chromafold_score_mean"

score_n <- aggregate(
    chromafold_score ~ pair_id,
    data = chromafold_pair_hits,
    FUN = length
)
colnames(score_n)[2] <- "chromafold_n_bin_pairs"

chromafold_pair <- Reduce(
    function(x, y) merge(x, y, by = "pair_id", all = TRUE, sort = FALSE),
    list(score_by_pair, score_mean, score_n)
)

cat("ChromaFold scored candidate pairs:", nrow(chromafold_pair), "\n")


############################################################
## 7. Merge and write outputs
############################################################

log_section("04. WRITE OUTPUTS")

universe <- merge(
    candidate_unique,
    chromafold_pair,
    by = "pair_id",
    all.x = TRUE,
    sort = FALSE
)

universe$chromafold_scored <- !is.na(universe$chromafold_score_max)

coverage <- data.frame(
    metric = c(
        "candidate_unique_pairs",
        "candidate_pairs_requested_chromosomes",
        "chromafold_scored_candidate_pairs",
        "chromafold_scored_fraction_requested_chromosomes",
        "chromafold_scored_fraction_all_candidates",
        "chromafold_bin_pair_hits"
    ),
    value = c(
        nrow(candidate_unique),
        nrow(candidate_chr),
        sum(universe$chromafold_scored),
        sum(universe$chromafold_scored & universe$pair_id %in% candidate_chr$pair_id) /
            nrow(candidate_chr),
        sum(universe$chromafold_scored) / nrow(candidate_unique),
        nrow(chromafold_pair_hits)
    ),
    stringsAsFactors = FALSE
)

gz <- gzfile(out_full_gz, open = "wt")
write.table(
    universe,
    file = gz,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
close(gz)

write.table(
    universe[universe$chromafold_scored, ],
    file = out_scored_tsv,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    coverage,
    file = out_coverage_tsv,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

sink(out_summary_txt)
cat("ChromaFold benchmark-universe mapping summary\n")
cat("Pair dir: ", pair_dir, "\n", sep = "")
cat("Chromosomes: ", paste(chroms, collapse = ", "), "\n", sep = "")
cat("Candidate universe file: ", candidate_file, "\n", sep = "")
cat("COUNT_ALL file: ", count_file, "\n", sep = "")
cat("FitHiC BEDPE file: ", fithic_file, "\n", sep = "")
cat("Output full table: ", out_full_gz, "\n", sep = "")
cat("Output scored subset: ", out_scored_tsv, "\n", sep = "")
cat("\nCoverage:\n")
print(coverage)
cat("\nScore summary:\n")
print(summary(universe$chromafold_score_max))
sink()

cat("Full universe table:", out_full_gz, "\n")
cat("Scored subset:", out_scored_tsv, "\n")
cat("Coverage:", out_coverage_tsv, "\n")
cat("Summary:", out_summary_txt, "\n")
cat("18_ChromaFold_map_to_benchmark_universe.R FINISHED\n")

