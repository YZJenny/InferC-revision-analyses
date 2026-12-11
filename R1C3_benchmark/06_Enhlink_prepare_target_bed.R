############################################################
## 06_Enhlink_prepare_target_bed.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: Enhlink
##
## Purpose:
##   1. Use hg19 TSS annotation from ArchR.
##   2. Define promoter windows as TSS +/- 2 kb.
##   3. Overlap promoter windows with the 115,415 nuclear
##      benchmark peaks exported by 05_Enhlink_prepare_peak_matrix.R.
##   4. Generate a 4-column Enhlink target BED whose target
##      coordinates are promoter-associated benchmark peak
##      coordinates.
##
## Important:
##   This script prepares the promoter-associated target BED
##   only. It does not run Enhlink.
##
## Inputs:
## /home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/filtered_peak_bc_matrix/peaks.bed
## /home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/annotation/hg19_ArchR_annotation.rds
## Export the annotation first with 06_Enhlink_export_archr_annotation.R.
##
## Outputs:
## /home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/targets/hg19_TSS2kb_promoter_associated_peak_targets.bed
## /home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/targets/hg19_TSS2kb_promoter_associated_peak_targets.metadata.tsv
## /home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/targets/hg19_TSS2kb_promoters.bed
############################################################

.libPaths(c(
    "/home/yanzijun/container/Rlibs_ArchR",
    .libPaths()
))


############################################################
## 0. Load packages
############################################################

suppressPackageStartupMessages({
    library(GenomicRanges)
})


############################################################
## 1. Parameters
############################################################

N_EXPECTED_PEAKS <- 115415L
PROMOTER_UPSTREAM <- 2000L
PROMOTER_DOWNSTREAM <- 2000L


############################################################
## 2. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"

out_dir <- file.path(
    work_dir,
    "Enhlink_benchmark"
)

matrix_dir <- file.path(
    out_dir,
    "filtered_peak_bc_matrix"
)

target_dir <- file.path(
    out_dir,
    "targets"
)

dir.create(
    target_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

peaks_bed_file <- file.path(
    matrix_dir,
    "peaks.bed"
)

promoter_bed_file <- file.path(
    target_dir,
    "hg19_TSS2kb_promoters.bed"
)

target_bed_file <- file.path(
    target_dir,
    "hg19_TSS2kb_promoter_associated_peak_targets.bed"
)

target_metadata_file <- file.path(
    target_dir,
    "hg19_TSS2kb_promoter_associated_peak_targets.metadata.tsv"
)

summary_file <- file.path(
    target_dir,
    "06_Enhlink_prepare_target_bed_summary.txt"
)

session_file <- file.path(
    target_dir,
    "06_Enhlink_prepare_target_bed_sessionInfo.txt"
)


############################################################
## 3. Helper functions
############################################################

section <- function(label) {
    cat("\n")
    cat("============================================================\n")
    cat(label, "\n", sep = "")
    cat("============================================================\n")
}


check_file_exists <- function(path, label) {

    cat(
        sprintf(
            "%-14s : %s\n",
            label,
            path
        )
    )

    if (!file.exists(path)) {
        stop("Required input file does not exist: ", path)
    }
}


read_bed3 <- function(path) {

    bed <- read.delim(
        path,
        header = FALSE,
        stringsAsFactors = FALSE
    )

    if (ncol(bed) < 3L) {
        stop("BED file must contain at least 3 columns: ", path)
    }

    bed <- bed[, 1:3]
    colnames(bed) <- c(
        "chr",
        "start0",
        "end"
    )

    bed$start0 <- as.integer(bed$start0)
    bed$end <- as.integer(bed$end)

    if (anyNA(bed$chr) || anyNA(bed$start0) || anyNA(bed$end)) {
        stop("NA values detected in BED coordinates: ", path)
    }

    if (any(bed$start0 < 0L)) {
        stop("Negative 0-based starts detected in BED file: ", path)
    }

    if (any(bed$end <= bed$start0)) {
        stop("Invalid BED intervals detected in BED file: ", path)
    }

    bed
}


bed_to_granges <- function(bed) {
    GRanges(
        seqnames = bed$chr,
        ranges = IRanges(
            start = bed$start0 + 1L,
            end = bed$end
        )
    )
}


write_bed4 <- function(df, path) {
    write.table(
        df[, 1:4],
        file = path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = FALSE
    )
}


write_bed6 <- function(df, path) {
    write.table(
        df[, 1:6],
        file = path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = FALSE
    )
}


sanitize_id <- function(x) {
    x <- as.character(x)
    x <- gsub(
        "[^A-Za-z0-9_.-]+",
        "_",
        x
    )
    x <- gsub(
        "_+",
        "_",
        x
    )
    x <- gsub(
        "^_|_$",
        "",
        x
    )
    x[!nzchar(x)] <- "unknown"
    x
}


get_symbol_column <- function(gr, label) {

    candidates <- c(
        "symbol",
        "gene_name",
        "geneSymbol",
        "gene_symbol"
    )

    cols <- colnames(mcols(gr))
    hit <- intersect(
        candidates,
        cols
    )

    if (length(hit) == 0L) {
        stop(
            "Could not identify gene symbol column in ",
            label,
            ". Available columns: ",
            paste(cols, collapse = ", ")
        )
    }

    hit[1]
}


peak_id <- function(chr, start0, end) {
    paste0(
        chr,
        ":",
        start0 + 1L,
        "-",
        end
    )
}


############################################################
## 4. Input checks
############################################################

section("01. INPUT CHECK")

check_file_exists(
    peaks_bed_file,
    "peaks.bed"
)


############################################################
## 5. Load benchmark peaks from 05 output
############################################################

section("02. LOAD BENCHMARK PEAKS")

peaks_bed <- read_bed3(
    peaks_bed_file
)

if (nrow(peaks_bed) != N_EXPECTED_PEAKS) {
    stop(
        paste0(
            "peaks.bed contains ",
            nrow(peaks_bed),
            " rows instead of ",
            N_EXPECTED_PEAKS,
            "."
        )
    )
}

peaks_bed$peak_index <- seq_len(
    nrow(peaks_bed)
)

peaks_bed$peak_id <- peak_id(
    peaks_bed$chr,
    peaks_bed$start0,
    peaks_bed$end
)

if (anyDuplicated(peaks_bed$peak_id) > 0L) {
    stop("Duplicated peak coordinates detected in peaks.bed.")
}

peaks_gr <- bed_to_granges(
    peaks_bed
)

mcols(peaks_gr)$peak_index <- peaks_bed$peak_index
mcols(peaks_gr)$peak_id <- peaks_bed$peak_id

cat(
    "Benchmark peaks:",
    length(peaks_gr),
    "\n"
)

cat("\nPeak distribution by chromosome:\n")

print(
    sort(
        table(as.character(seqnames(peaks_gr))),
        decreasing = TRUE
    )
)


############################################################
## 6. Load hg19 TSS annotation from ArchR
############################################################

section("03. LOAD hg19 TSS ANNOTATION")

annotation_file <- file.path(out_dir, "annotation", "hg19_ArchR_annotation.rds")
check_file_exists(annotation_file, "annotation")
annotation <- readRDS(annotation_file)
if (!is.list(annotation) || !identical(annotation$genome, "hg19") ||
    !inherits(annotation$TSS, "GRanges") ||
    !inherits(annotation$genes, "GRanges")) {
    stop("Invalid exported ArchR hg19 annotation: ", annotation_file)
}
cat("Source ArchR version:", annotation$ArchR_version, "\n")
cat("Annotation MD5:", unname(tools::md5sum(annotation_file)), "\n")
tss_gr <- annotation$TSS

cat(
    "TSS object class:",
    paste(class(tss_gr), collapse = ", "),
    "\n"
)

cat(
    "Raw TSS records:",
    length(tss_gr),
    "\n"
)

if (!inherits(
    tss_gr,
    "GRanges"
)) {
    stop("Exported ArchR TSS is not a GRanges object.")
}

symbol_candidates <- c("symbol", "gene_name", "geneSymbol", "gene_symbol")
if (any(symbol_candidates %in% colnames(mcols(tss_gr)))) {
    symbol_col <- get_symbol_column(tss_gr, "ArchR TSS annotation")
    gene_symbol <- as.character(mcols(tss_gr)[[symbol_col]])
} else {
    required <- c("TxDb.Hsapiens.UCSC.hg19.knownGene",
                  "GenomicFeatures", "AnnotationDbi")
    cat("R version:", R.version.string, "\n")
    cat("R home:", R.home(), "\n")
    cat("LD_LIBRARY_PATH:", Sys.getenv("LD_LIBRARY_PATH"), "\n")
    cat("Library paths:\n")
    print(.libPaths())
    loaded <- vapply(required, function(pkg) {
        path <- find.package(pkg, quiet = TRUE)
        cat("Annotation package:", pkg, "path:",
            if (length(path)) path else "NOT FOUND", "\n")
        flush(stdout())
        tryCatch({
            loadNamespace(pkg)
            cat("LOAD_OK:", pkg, as.character(packageVersion(pkg)), "\n")
            TRUE
        }, error = function(e) {
            cat("LOAD_ERROR:", pkg, ":", conditionMessage(e), "\n")
            FALSE
        })
    }, logical(1))
    if (!all(loaded)) {
        stop("Annotation packages could not be loaded: ",
             paste(required[!loaded], collapse = ", "),
             ". See LOAD_ERROR above; a load failure does not necessarily mean a missing package.")
    }
    txdb <- getExportedValue(required[1], required[1])
    tx <- GenomicFeatures::transcripts(txdb, columns = c("tx_id", "tx_name"))
    # Transcript names are portable across TxDb builds; internal numeric IDs are not.
    if (!"tx_name" %in% colnames(mcols(tss_gr))) {
        stop("TSS annotation has neither gene symbols nor tx_name; cannot map safely.")
    }
    tx_names <- as.character(mcols(tx)$tx_name)
    if (anyDuplicated(tx_names)) stop("Duplicate transcript names in hg19 TxDb.")
    idx <- match(as.character(mcols(tss_gr)$tx_name), tx_names)
    if (anyNA(idx)) stop("Some ArchR transcript names are absent from hg19 TxDb.")
    tx_tss <- resize(tx[idx], width = 1L, fix = "start")
    same <- as.character(seqnames(tss_gr)) == as.character(seqnames(tx_tss)) &
        start(tss_gr) == start(tx_tss) & width(tss_gr) == 1L &
        as.character(strand(tss_gr)) == as.character(strand(tx_tss))
    if (!all(same)) {
        stop("ArchR/TxDb TSS coordinate or strand mismatch for ", sum(!same),
             " records. Check hg19 annotation versions.")
    }
    tx_ids <- as.character(mcols(tx)$tx_id[idx])
    mapping <- AnnotationDbi::select(txdb, keys = unique(tx_ids),
                                    keytype = "TXID", columns = "GENEID")
    mapping <- unique(mapping[!is.na(mapping$GENEID), c("TXID", "GENEID")])
    genes_gr <- annotation$genes
    symbol_col <- get_symbol_column(genes_gr, "ArchR gene annotation")
    if (!"gene_id" %in% colnames(mcols(genes_gr))) {
        stop("ArchR gene annotation is missing gene_id.")
    }
    gene_map <- unique(data.frame(
        gene_id = as.character(mcols(genes_gr)$gene_id),
        symbol = as.character(mcols(genes_gr)[[symbol_col]])))
    if (anyDuplicated(gene_map$gene_id)) stop("Conflicting symbols for one gene_id.")
    mapping$symbol <- gene_map$symbol[match(mapping$GENEID, gene_map$gene_id)]
    # Expand genuine transcript-to-multiple-gene mappings instead of choosing one.
    expanded <- merge(data.frame(tss_index = seq_along(tx_ids), TXID = tx_ids),
                      mapping, by = "TXID", all.x = TRUE, sort = FALSE)
    expanded <- expanded[order(expanded$tss_index, expanded$GENEID), ]
    tss_gr <- tss_gr[expanded$tss_index]
    gene_symbol <- expanded$symbol
    gene_symbol[!is.na(gene_symbol) & grepl("^NA_", gene_symbol)] <- NA_character_
    cat("Annotation mapping: hg19 TxDb tx_name -> TXID -> GENEID -> ArchR symbol\n")
    cat("TSS coordinate/strand checks passed:", length(idx), "\n")
    cat("TSS-gene rows after mapping:", length(tss_gr), "\n")
    mcols(tss_gr)$gene_id <- expanded$GENEID
}

if (anyNA(gene_symbol) || any(!nzchar(gene_symbol))) {
    keep_symbol <- !is.na(gene_symbol) & nzchar(gene_symbol)
    cat(
        "Removing TSS records without gene symbols:",
        sum(!keep_symbol),
        "\n"
    )
    tss_gr <- tss_gr[keep_symbol]
    gene_symbol <- gene_symbol[keep_symbol]
}

standard_chr <- paste0(
    "chr",
    c(1:22, "X", "Y")
)

keep_chr <- as.character(seqnames(tss_gr)) %in% standard_chr

cat(
    "Removing non-nuclear/non-standard TSS records:",
    sum(!keep_chr),
    "\n"
)

tss_gr <- tss_gr[keep_chr]
gene_symbol <- gene_symbol[keep_chr]

mcols(tss_gr)$gene_symbol <- gene_symbol

if (!length(tss_gr)) stop("No TSS records remain after annotation filtering.")

cat(
    "TSS records after filtering:",
    length(tss_gr),
    "\n"
)

cat(
    "Unique gene symbols after filtering:",
    length(unique(gene_symbol)),
    "\n"
)


############################################################
## 7. Build TSS +/- 2 kb promoter windows
############################################################

section("04. BUILD TSS +/- 2 kb PROMOTERS")

promoter_gr <- promoters(
    tss_gr,
    upstream = PROMOTER_UPSTREAM,
    downstream = PROMOTER_DOWNSTREAM + 1L
)

start(promoter_gr) <- pmax(
    start(promoter_gr),
    1L
)

mcols(promoter_gr)$gene_symbol <- mcols(tss_gr)$gene_symbol

promoter_bed <- data.frame(
    chr = as.character(seqnames(promoter_gr)),
    start = start(promoter_gr) - 1L,
    end = end(promoter_gr),
    gene_symbol = mcols(promoter_gr)$gene_symbol,
    score = 0L,
    strand = as.character(strand(promoter_gr)),
    stringsAsFactors = FALSE
)

write_bed6(
    promoter_bed,
    promoter_bed_file
)

cat(
    "Promoter windows:",
    length(promoter_gr),
    "\n"
)

cat(
    "Promoter BED:",
    promoter_bed_file,
    "\n"
)


############################################################
## 8. Overlap promoters with benchmark peaks
############################################################

section("05. OVERLAP PROMOTERS WITH BENCHMARK PEAKS")

hits <- findOverlaps(
    query = peaks_gr,
    subject = promoter_gr,
    ignore.strand = TRUE
)

cat(
    "Raw peak-promoter overlaps:",
    length(hits),
    "\n"
)

if (length(hits) == 0L) {
    stop("No overlap was found between benchmark peaks and promoter windows.")
}

q <- queryHits(hits)
s <- subjectHits(hits)

peak_mid <- floor(
    (start(peaks_gr[q]) + end(peaks_gr[q])) / 2
)

tss_pos <- start(tss_gr[s])

overlap_table <- data.frame(
    peak_index = mcols(peaks_gr)$peak_index[q],
    peak_id = mcols(peaks_gr)$peak_id[q],
    peak_chr = as.character(seqnames(peaks_gr[q])),
    peak_start0 = start(peaks_gr[q]) - 1L,
    peak_end = end(peaks_gr[q]),
    gene_symbol = mcols(promoter_gr)$gene_symbol[s],
    promoter_chr = as.character(seqnames(promoter_gr[s])),
    promoter_start0 = start(promoter_gr[s]) - 1L,
    promoter_end = end(promoter_gr[s]),
    tss_chr = as.character(seqnames(tss_gr[s])),
    tss_position_1based = start(tss_gr[s]),
    tss_strand = as.character(strand(tss_gr[s])),
    distance_peak_mid_to_tss = abs(peak_mid - tss_pos),
    stringsAsFactors = FALSE
)

## If the same peak-gene combination is produced by multiple
## transcript-level TSS records, keep the nearest TSS instance.
overlap_table <- overlap_table[
    order(
        overlap_table$peak_index,
        overlap_table$gene_symbol,
        overlap_table$distance_peak_mid_to_tss
    ),
]

dedup_key <- paste(
    overlap_table$peak_index,
    overlap_table$gene_symbol,
    sep = "|"
)

overlap_table <- overlap_table[
    !duplicated(dedup_key),
]

cat(
    "Unique peak-gene targets:",
    nrow(overlap_table),
    "\n"
)

cat(
    "Promoter-associated benchmark peaks:",
    length(unique(overlap_table$peak_id)),
    "\n"
)

cat(
    "Genes with at least one promoter-associated benchmark peak:",
    length(unique(overlap_table$gene_symbol)),
    "\n"
)


############################################################
## 9. Build Enhlink target BED
############################################################

section("06. WRITE ENHLINK TARGET BED")

target_id_base <- paste0(
    sanitize_id(overlap_table$gene_symbol),
    "__peak",
    overlap_table$peak_index
)

if (anyDuplicated(target_id_base) > 0L) {
    target_id <- make.unique(
        target_id_base,
        sep = "__dup"
    )
} else {
    target_id <- target_id_base
}

target_bed <- data.frame(
    chr = overlap_table$peak_chr,
    start = overlap_table$peak_start0,
    end = overlap_table$peak_end,
    target_id = target_id,
    stringsAsFactors = FALSE
)

if (anyDuplicated(target_bed$target_id) > 0L) {
    stop("Duplicated target IDs detected.")
}

write_bed4(
    target_bed,
    target_bed_file
)

target_metadata <- data.frame(
    target_id = target_bed$target_id,
    gene_symbol = overlap_table$gene_symbol,
    peak_index = overlap_table$peak_index,
    peak_id = overlap_table$peak_id,
    peak_chr = overlap_table$peak_chr,
    peak_start0 = overlap_table$peak_start0,
    peak_start_1based = overlap_table$peak_start0 + 1L,
    peak_end = overlap_table$peak_end,
    promoter_chr = overlap_table$promoter_chr,
    promoter_start0 = overlap_table$promoter_start0,
    promoter_end = overlap_table$promoter_end,
    tss_chr = overlap_table$tss_chr,
    tss_position_1based = overlap_table$tss_position_1based,
    tss_strand = overlap_table$tss_strand,
    distance_peak_mid_to_tss = overlap_table$distance_peak_mid_to_tss,
    stringsAsFactors = FALSE
)

write.table(
    target_metadata,
    file = target_metadata_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)

cat(
    "Enhlink target BED rows:",
    nrow(target_bed),
    "\n"
)

cat(
    "Target BED:",
    target_bed_file,
    "\n"
)

cat(
    "Target metadata:",
    target_metadata_file,
    "\n"
)


############################################################
## 10. Read-back checks
############################################################

section("07. READ-BACK CHECKS")

target_bed_readback <- read.delim(
    target_bed_file,
    header = FALSE,
    stringsAsFactors = FALSE
)

target_metadata_readback <- read.delim(
    target_metadata_file,
    header = TRUE,
    stringsAsFactors = FALSE
)

if (ncol(target_bed_readback) != 4L) {
    stop("Target BED read-back does not contain exactly 4 columns.")
}

if (nrow(target_bed_readback) != nrow(target_metadata)) {
    stop("Target BED and metadata row counts do not match.")
}

if (!identical(
    as.character(target_bed_readback[[4]]),
    target_metadata_readback$target_id
)) {
    stop("Target BED IDs do not match metadata target IDs.")
}

if (!all(target_metadata_readback$peak_id %in% peaks_bed$peak_id)) {
    stop("Some target metadata peak IDs are absent from the benchmark peaks.bed.")
}

if (any(
    target_bed_readback[[2]] < 0L |
        target_bed_readback[[3]] <= target_bed_readback[[2]]
)) {
    stop("Invalid coordinates detected in target BED read-back.")
}

cat("Read-back checks passed.\n")


############################################################
## 11. Save summary and session information
############################################################

section("08. SAVE SUMMARY")

capture.output(
    {
        cat("Enhlink target BED preparation summary\n")
        cat("======================================\n\n")

        cat("Genome: hg19\n")
        cat("Promoter definition: TSS +/- 2 kb\n")
        cat("Target BED format: 4-column BED <chr, start0, end, target_id>\n")
        cat("Target coordinates: promoter-associated benchmark peak coordinates\n\n")

        cat("Input peaks.bed:\n")
        cat(peaks_bed_file, "\n\n")

        cat("Benchmark peaks: ", length(peaks_gr), "\n", sep = "")
        cat("Annotation file: ", annotation_file, "\n", sep = "")
        cat("Source ArchR version: ", annotation$ArchR_version, "\n", sep = "")
        cat("Raw TSS records: ", length(annotation$TSS), "\n", sep = "")
        cat("Filtered TSS records: ", length(tss_gr), "\n", sep = "")
        cat("Promoter windows: ", length(promoter_gr), "\n", sep = "")
        cat("Raw peak-promoter overlaps: ", length(hits), "\n", sep = "")
        cat("Unique peak-gene targets: ", nrow(target_bed), "\n", sep = "")
        cat("Promoter-associated benchmark peaks: ", length(unique(overlap_table$peak_id)), "\n", sep = "")
        cat("Genes represented by targets: ", length(unique(overlap_table$gene_symbol)), "\n\n", sep = "")

        cat("Output files:\n")
        cat("Promoter BED: ", promoter_bed_file, "\n", sep = "")
        cat("Enhlink target BED: ", target_bed_file, "\n", sep = "")
        cat("Target metadata: ", target_metadata_file, "\n", sep = "")

        cat("\nNot run in this script:\n")
        cat("Enhlink\n")
    },
    file = summary_file
)

capture.output(
    sessionInfo(),
    file = session_file
)

cat(
    "Summary:",
    summary_file,
    "\n"
)

cat(
    "Session information:",
    session_file,
    "\n"
)


############################################################
## 12. Finished
############################################################

section("06_Enhlink_prepare_target_bed.R FINISHED")

cat(
    "\nOutput directory:\n",
    target_dir,
    "\n"
)

cat("\nKey files:\n")

cat(
    "1. ",
    target_bed_file,
    "\n",
    sep = ""
)

cat(
    "2. ",
    target_metadata_file,
    "\n",
    sep = ""
)

cat(
    "3. ",
    promoter_bed_file,
    "\n",
    sep = ""
)

cat(
    "4. ",
    summary_file,
    "\n",
    sep = ""
)

cat(
    "5. ",
    session_file,
    "\n",
    sep = ""
)

