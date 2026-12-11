############################################################
## 04_ArchR_missing_pairs_diagnostic.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: ArchR co-accessibility
##
## Purpose:
##   Diagnose the small number of InferC candidate peak pairs
##   that are absent from ArchR full-universe matching.
##
## Usage on the analysis server:
##
##   apptainer exec \
##     --bind /home:/home \
##     /home/yanzijun/container/archr.sif \
##     Rscript /home/yanzijun/ZF/scr/R1C3_benchmark/04_ArchR_missing_pairs_diagnostic.R \
##     > /home/yanzijun/ZF/scr/R1C3_benchmark/ArchR_benchmark/04_ArchR_missing_pairs_diagnostic.log \
##     2>&1
##
## Notes:
##   - This script does not generate plots.
##   - The default candidate universe is CONNS_ALL.rds. Pair IDs are read
##     from rownames(CONNS), matching 04_ArchR_benchmark_fullUniverse.R.
##   - The candidate-pair file can also be supplied as the first Rscript
##     argument, or through INFERC_CANDIDATE_FILE / SCHIC_REFERENCE_FILE.
############################################################

suppressPackageStartupMessages({
    library(GenomicRanges)
})


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"

out_dir <- file.path(
    work_dir,
    "ArchR_benchmark"
)

archr_file <- file.path(
    out_dir,
    "ArchR_coaccess_all_InferC_ID.rds"
)

raw_coacc_file <- file.path(
    out_dir,
    "ArchR_coaccess_raw.rds"
)

peak_file <- file.path(
    work_dir,
    "final_macs2_peaks_115417.rds"
)

rds_dir <- file.path(
    "/home/database/data/inferX/frontal_cortex/scATAC",
    "rds"
)

default_candidate_file <- file.path(
    rds_dir,
    "CONNS_ALL.rds"
)

args <- commandArgs(trailingOnly = TRUE)

candidate_file <- if (length(args) >= 1L && nzchar(args[1])) {
    args[1]
} else {
    Sys.getenv(
    "INFERC_CANDIDATE_FILE",
    unset = Sys.getenv("SCHIC_REFERENCE_FILE", unset = default_candidate_file)
    )
}

missing_tsv <- file.path(
    out_dir,
    "04_ArchR_missing_InferC_candidate_pairs.tsv"
)

summary_file <- file.path(
    out_dir,
    "04_ArchR_missing_pairs_diagnostic_summary.txt"
)


############################################################
## 2. Helper functions
############################################################

read_any_table <- function(path) {

    if (!file.exists(path)) {
        stop("Input file does not exist: ", path)
    }

    if (grepl("\\.rds$", path, ignore.case = TRUE)) {
        return(as.data.frame(readRDS(path)))
    }

    if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
        return(
            read.csv(
                path,
                stringsAsFactors = FALSE,
                check.names = FALSE
            )
        )
    }

    read.delim(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}


canonicalize_pair_id <- function(ids) {

    x <- strsplit(
        ids,
        ".And.",
        fixed = TRUE
    )

    if (!all(lengths(x) == 2L)) {
        stop("Invalid InferC pair ID format.")
    }

    p1 <- vapply(x, `[`, character(1), 1)
    p2 <- vapply(x, `[`, character(1), 2)

    parse_peak <- function(p) {

        z <- regexec(
            "^(chr[^-]+)-([0-9]+)-([0-9]+)$",
            p
        )

        z <- regmatches(p, z)

        if (!all(lengths(z) == 4L)) {
            stop("Peak parsing failed for InferC pair IDs.")
        }

        data.frame(
            chr = vapply(z, `[`, character(1), 2),
            start = as.numeric(vapply(z, `[`, character(1), 3)),
            end = as.numeric(vapply(z, `[`, character(1), 4)),
            stringsAsFactors = FALSE
        )
    }

    A <- parse_peak(p1)
    B <- parse_peak(p2)

    swap <- (
        A$start > B$start |
        (
            A$start == B$start &
            A$end > B$end
        )
    )

    left <- ifelse(swap, p2, p1)
    right <- ifelse(swap, p1, p2)

    paste0(left, ".And.", right)
}


find_first_col <- function(df, candidates, required = FALSE, label = "column") {

    cn <- colnames(df)
    cn_lower <- tolower(cn)
    candidates_lower <- tolower(candidates)

    hit <- match(candidates_lower, cn_lower)
    hit <- hit[!is.na(hit)]

    if (length(hit) > 0) {
        return(cn[hit[1]])
    }

    if (required) {
        stop(
            "Could not identify ",
            label,
            ". Tried: ",
            paste(candidates, collapse = ", "),
            "\nAvailable columns: ",
            paste(cn, collapse = ", ")
        )
    }

    NA_character_
}


make_peak_id <- function(chr, start, end) {
    paste0(chr, "-", as.integer(start), "-", as.integer(end))
}


make_unordered_pair_id <- function(peak_a, peak_b) {
    canonicalize_pair_id(paste0(peak_a, ".And.", peak_b))
}


parse_peak_id <- function(x) {

    x <- gsub(":", "-", x, fixed = TRUE)
    m <- regexec("^(chr[^-]+)-([0-9]+)-([0-9]+)$", x)
    parts <- regmatches(x, m)

    ok <- lengths(parts) == 4L

    out <- data.frame(
        chr = rep(NA_character_, length(x)),
        start = rep(NA_integer_, length(x)),
        end = rep(NA_integer_, length(x)),
        stringsAsFactors = FALSE
    )

    if (any(ok)) {
        out$chr[ok] <- vapply(parts[ok], `[`, character(1), 2)
        out$start[ok] <- as.integer(vapply(parts[ok], `[`, character(1), 3))
        out$end[ok] <- as.integer(vapply(parts[ok], `[`, character(1), 4))
    }

    out
}


split_pair_id <- function(pair_raw, label) {

    pair_raw <- as.character(pair_raw)

    if (all(grepl(".And.", pair_raw, fixed = TRUE))) {
        pair_id <- canonicalize_pair_id(pair_raw)
        parts <- strsplit(pair_id, ".And.", fixed = TRUE)

        return(
            data.frame(
                peak_a = vapply(parts, `[`, character(1), 1),
                peak_b = vapply(parts, `[`, character(1), 2),
                pair_id = pair_id,
                stringsAsFactors = FALSE
            )
        )
    }

    if (all(grepl("\\|", pair_raw))) {
        parts <- strsplit(pair_raw, "\\|")

        if (!all(lengths(parts) == 2L)) {
            stop(label, " has invalid '|' pair IDs.")
        }

        peak_a <- gsub(":", "-", vapply(parts, `[`, character(1), 1), fixed = TRUE)
        peak_b <- gsub(":", "-", vapply(parts, `[`, character(1), 2), fixed = TRUE)

        return(
            data.frame(
                peak_a = peak_a,
                peak_b = peak_b,
                pair_id = make_unordered_pair_id(peak_a, peak_b),
                stringsAsFactors = FALSE
            )
        )
    }

    stop(label, " pair IDs must contain either '.And.' or '|'.")
}


add_pair_id_and_anchors <- function(df, label) {

    pair_col <- find_first_col(
        df,
        c("pair_id", "pairID", "pair", "interaction_id"),
        required = FALSE
    )

    if (!is.na(pair_col)) {

        pair_info <- split_pair_id(df[[pair_col]], label)

        df$peak1_id_for_match <- pair_info$peak_a
        df$peak2_id_for_match <- pair_info$peak_b
        df$pair_id <- pair_info$pair_id

        return(df)
    }

    p1_chr <- find_first_col(
        df,
        c("peak1_chr", "chr1", "chrom1", "seqnames1", "anchor1_chr"),
        required = TRUE,
        label = paste(label, "peak1 chromosome column")
    )

    p1_start <- find_first_col(
        df,
        c("peak1_start", "start1", "anchor1_start", "x1", "bin1_start"),
        required = TRUE,
        label = paste(label, "peak1 start column")
    )

    p1_end <- find_first_col(
        df,
        c("peak1_end", "end1", "anchor1_end", "x2", "bin1_end"),
        required = TRUE,
        label = paste(label, "peak1 end column")
    )

    p2_chr <- find_first_col(
        df,
        c("peak2_chr", "chr2", "chrom2", "seqnames2", "anchor2_chr"),
        required = TRUE,
        label = paste(label, "peak2 chromosome column")
    )

    p2_start <- find_first_col(
        df,
        c("peak2_start", "start2", "anchor2_start", "y1", "bin2_start"),
        required = TRUE,
        label = paste(label, "peak2 start column")
    )

    p2_end <- find_first_col(
        df,
        c("peak2_end", "end2", "anchor2_end", "y2", "bin2_end"),
        required = TRUE,
        label = paste(label, "peak2 end column")
    )

    peak_a <- make_peak_id(
        df[[p1_chr]],
        df[[p1_start]],
        df[[p1_end]]
    )

    peak_b <- make_peak_id(
        df[[p2_chr]],
        df[[p2_start]],
        df[[p2_end]]
    )

    df$peak1_id_for_match <- pmin(peak_a, peak_b)
    df$peak2_id_for_match <- pmax(peak_a, peak_b)
    df$pair_id <- make_unordered_pair_id(peak_a, peak_b)
    df
}


peak_ids_from_granges <- function(gr) {
    paste0(
        as.character(seqnames(gr)),
        "-",
        start(gr),
        "-",
        end(gr)
    )
}


make_diagnostic_table <- function(missing, archr, peak_ids) {

    p1 <- parse_peak_id(missing$peak1_id_for_match)
    p2 <- parse_peak_id(missing$peak2_id_for_match)

    same_chr <- p1$chr == p2$chr
    mid1 <- floor((p1$start + p1$end) / 2)
    mid2 <- floor((p2$start + p2$end) / 2)

    archr_anchor_ids <- unique(c(
        as.character(archr$peak1_id_for_match),
        as.character(archr$peak2_id_for_match)
    ))

    data.frame(
        pair_id = missing$pair_id,
        peak1_id = missing$peak1_id_for_match,
        peak2_id = missing$peak2_id_for_match,
        peak1_chr = p1$chr,
        peak1_start = p1$start,
        peak1_end = p1$end,
        peak2_chr = p2$chr,
        peak2_start = p2$start,
        peak2_end = p2$end,
        same_chr = same_chr,
        midpoint_distance = abs(mid2 - mid1),
        within_500kb = same_chr & abs(mid2 - mid1) <= 500000L,
        peak1_in_final_macs2_peak_set = missing$peak1_id_for_match %in% peak_ids,
        peak2_in_final_macs2_peak_set = missing$peak2_id_for_match %in% peak_ids,
        peak1_seen_in_archr_standardized_pairs =
            missing$peak1_id_for_match %in% archr_anchor_ids,
        peak2_seen_in_archr_standardized_pairs =
            missing$peak2_id_for_match %in% archr_anchor_ids,
        stringsAsFactors = FALSE
    )
}


############################################################
## 3. Load inputs
############################################################

cat("\n")
cat("============================================================\n")
cat("01. LOAD INPUTS\n")
cat("============================================================\n")

if (is.na(candidate_file) || !nzchar(candidate_file)) {
    stop(
        "Please provide the InferC full-universe candidate-pair table ",
        "as the first Rscript argument, or set INFERC_CANDIDATE_FILE / ",
        "SCHIC_REFERENCE_FILE."
    )
}

if (!file.exists(archr_file)) {
    stop("Full-universe ArchR pair file does not exist: ", archr_file)
}

if (!file.exists(peak_file)) {
    stop("Final MACS2 peak file does not exist: ", peak_file)
}

candidate_obj <- if (grepl("\\.rds$", candidate_file, ignore.case = TRUE)) {
    readRDS(candidate_file)
} else {
    read_any_table(candidate_file)
}

candidate <- as.data.frame(candidate_obj)
archr <- readRDS(archr_file)
peak_set <- readRDS(peak_file)

if (!inherits(peak_set, "GRanges")) {
    stop("final_macs2_peaks_115417.rds is not a GRanges object.")
}

if (
    grepl("\\.rds$", candidate_file, ignore.case = TRUE) &&
    !is.null(rownames(candidate_obj))
) {
    pair_info <- split_pair_id(rownames(candidate_obj), "InferC candidate universe")
    candidate$peak1_id_for_match <- pair_info$peak_a
    candidate$peak2_id_for_match <- pair_info$peak_b
    candidate$pair_id <- pair_info$pair_id
} else {
    candidate <- add_pair_id_and_anchors(candidate, "InferC candidate universe")
}

archr <- add_pair_id_and_anchors(as.data.frame(archr), "ArchR full-universe")

if (anyDuplicated(archr$pair_id) > 0L) {
    stop("Duplicated pair_id values detected in ArchR full-universe table.")
}

cat("Candidate rows:", nrow(candidate), "\n")
cat("Candidate unique pairs:", length(unique(candidate$pair_id)), "\n")
cat("ArchR full-universe pairs:", nrow(archr), "\n")


############################################################
## 4. Identify missing pairs
############################################################

cat("\n")
cat("============================================================\n")
cat("02. IDENTIFY MISSING PAIRS\n")
cat("============================================================\n")

candidate_unique <- candidate[
    !duplicated(candidate$pair_id),
]

missing <- candidate_unique[
    !(candidate_unique$pair_id %in% archr$pair_id),
]

rownames(missing) <- NULL

cat("Missing candidate pairs from ArchR:", nrow(missing), "\n")


############################################################
## 5. Diagnose missing pairs
############################################################

cat("\n")
cat("============================================================\n")
cat("03. DIAGNOSE MISSING PAIRS\n")
cat("============================================================\n")

peak_ids <- peak_ids_from_granges(peak_set)

diagnostic <- make_diagnostic_table(
    missing = missing,
    archr = archr,
    peak_ids = peak_ids
)

if (file.exists(raw_coacc_file)) {
    raw_coacc <- readRDS(raw_coacc_file)
    raw_peak_set <- metadata(raw_coacc)$peakSet

    if (inherits(raw_peak_set, "GRanges")) {
        raw_peak_ids <- peak_ids_from_granges(raw_peak_set)
        diagnostic$peak1_in_archr_raw_peak_set <-
            diagnostic$peak1_id %in% raw_peak_ids
        diagnostic$peak2_in_archr_raw_peak_set <-
            diagnostic$peak2_id %in% raw_peak_ids
    }
}

print(diagnostic)


############################################################
## 6. Save outputs
############################################################

cat("\n")
cat("============================================================\n")
cat("04. SAVE OUTPUTS\n")
cat("============================================================\n")

write.table(
    diagnostic,
    file = missing_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

capture.output(
    {
        cat("ArchR missing InferC candidate-pair diagnostic\n")
        cat("=============================================\n\n")

        cat("Candidate universe file: ", candidate_file, "\n", sep = "")
        cat("ArchR full-universe file: ", archr_file, "\n", sep = "")
        cat("Final MACS2 peak file: ", peak_file, "\n", sep = "")
        cat("Raw ArchR co-accessibility file: ", raw_coacc_file, "\n", sep = "")
        cat("ArchR container: /home/yanzijun/container/archr.sif\n\n")

        cat("Candidate rows: ", nrow(candidate), "\n", sep = "")
        cat("Candidate unique pairs: ", nrow(candidate_unique), "\n", sep = "")
        cat("ArchR full-universe pairs: ", nrow(archr), "\n", sep = "")
        cat("Missing candidate pairs from ArchR: ", nrow(diagnostic), "\n\n", sep = "")

        if (nrow(diagnostic) > 0L) {
            cat("Missing-pair diagnostic table:\n")
            print(diagnostic)

            cat("\nDiagnostic counts:\n")
            print(
                data.frame(
                    check = c(
                        "same_chr",
                        "within_500kb",
                        "both_anchors_in_final_macs2_peak_set",
                        "both_anchors_seen_in_archr_standardized_pairs"
                    ),
                    n_true = c(
                        sum(diagnostic$same_chr, na.rm = TRUE),
                        sum(diagnostic$within_500kb, na.rm = TRUE),
                        sum(
                            diagnostic$peak1_in_final_macs2_peak_set &
                            diagnostic$peak2_in_final_macs2_peak_set,
                            na.rm = TRUE
                        ),
                        sum(
                            diagnostic$peak1_seen_in_archr_standardized_pairs &
                            diagnostic$peak2_seen_in_archr_standardized_pairs,
                            na.rm = TRUE
                        )
                    )
                )
            )
        }

        cat("\nOutput TSV: ", missing_tsv, "\n", sep = "")
    },
    file = summary_file
)

cat("Missing-pair table saved to:\n", missing_tsv, "\n")
cat("Summary saved to:\n", summary_file, "\n")


############################################################
## 7. Finished
############################################################

cat("\n")
cat("============================================================\n")
cat("04_ArchR_missing_pairs_diagnostic.R FINISHED\n")
cat("============================================================\n")
