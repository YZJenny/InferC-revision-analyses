############################################################
## 05_Enhlink_prepare_peak_matrix.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: Enhlink
##
## Purpose:
##   1. Use exactly the same 8,006 frontal-cortex cells
##      used in the InferC / ArchR benchmark.
##   2. Start from the same 115,417 MACS2 peaks and use the
##      115,415 nuclear peaks after removing chrM.
##   3. Generate Enhlink-ready Cell Ranger style inputs:
##        - matrix.mtx
##        - barcodes.tsv
##        - peaks.bed
##
## Important:
##   This script only prepares the ATAC peak matrix input for
##   Enhlink. It does not generate promoter / target BED files
##   and does not run Enhlink.
##
## Output directory:
## /home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/filtered_peak_bc_matrix
############################################################

.libPaths(c(
    "/home/yanzijun/container/Rlibs_ArchR",
    .libPaths()
))


############################################################
## 0. Load packages
############################################################

suppressPackageStartupMessages({
    library(ArchR)
    library(GenomicRanges)
    library(Matrix)
    library(SummarizedExperiment)
})


set.seed(1)


############################################################
## 1. Parameters
############################################################

N_EXPECTED_CELLS <- 8006L
N_ORIGINAL_MACS2_PEAKS <- 115417L
N_EXPECTED_PEAKS <- 115415L

THREADS <- 8L
SEED <- 1L


############################################################
## 2. Paths
############################################################

## ---------------------------------------------------------
## Benchmark working directory
## ---------------------------------------------------------

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"

out_dir <- file.path(
    work_dir,
    "Enhlink_benchmark"
)

matrix_dir <- file.path(
    out_dir,
    "filtered_peak_bc_matrix"
)

dir.create(
    matrix_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


## ---------------------------------------------------------
## Input data
## ---------------------------------------------------------

input_dir <- "/home/database/data/inferX/frontal_cortex/scATAC"

fragment_file <- file.path(
    input_dir,
    paste0(
        "GSM5589415_UMB4540_snATAC_frontal_cortex_",
        "rep2_fragments.hg19.bed.gz.format/sorted.bed.gz"
    )
)

meta_file <- file.path(
    input_dir,
    "scATAC_pbmc_meta.rds"
)

peak_file <- file.path(
    work_dir,
    "final_macs2_peaks_115417.rds"
)


## ---------------------------------------------------------
## Temporary ArchR output directories
## ---------------------------------------------------------

archr_dir <- file.path(
    out_dir,
    "ArchR_peak_matrix_export"
)

arrow_dir <- file.path(
    archr_dir,
    "ArrowFiles"
)

project_dir <- file.path(
    archr_dir,
    "ArchRProject"
)

qc_dir <- file.path(
    archr_dir,
    "QualityControl"
)

dir.create(
    arrow_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    qc_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


## ---------------------------------------------------------
## Enhlink output files
## ---------------------------------------------------------

matrix_file <- file.path(
    matrix_dir,
    "matrix.mtx"
)

barcode_file <- file.path(
    matrix_dir,
    "barcodes.tsv"
)

peak_bed_file <- file.path(
    matrix_dir,
    "peaks.bed"
)

summary_file <- file.path(
    out_dir,
    "05_Enhlink_prepare_peak_matrix_summary.txt"
)

session_file <- file.path(
    out_dir,
    "05_Enhlink_prepare_peak_matrix_sessionInfo.txt"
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


write_lines <- function(x, path) {

    con <- file(
        path,
        open = "wt"
    )

    on.exit(
        close(con),
        add = TRUE
    )

    writeLines(
        x,
        con = con
    )
}


write_bed <- function(gr, path) {

    bed <- data.frame(
        chr = as.character(seqnames(gr)),
        start = start(gr) - 1L,
        end = end(gr),
        stringsAsFactors = FALSE
    )

    if (any(bed$start < 0L)) {
        stop("Negative 0-based BED start detected.")
    }

    write.table(
        bed,
        file = path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = FALSE
    )
}


same_peak_coordinates <- function(a, b) {

    identical(
        as.character(seqnames(a)),
        as.character(seqnames(b))
    ) &&
        identical(
            start(a),
            start(b)
        ) &&
        identical(
            end(a),
            end(b)
        )
}


peak_coord_id <- function(gr) {
    paste(
        as.character(seqnames(gr)),
        start(gr),
        end(gr),
        sep = ":"
    )
}


check_peak_coordinate_set <- function(observed, expected, label) {

    observed_ids <- peak_coord_id(observed)
    expected_ids <- peak_coord_id(expected)

    missing_ids <- setdiff(
        expected_ids,
        observed_ids
    )

    extra_ids <- setdiff(
        observed_ids,
        expected_ids
    )

    if (length(missing_ids) > 0L || length(extra_ids) > 0L) {

        cat(
            label,
            "missing expected peaks:",
            length(missing_ids),
            "\n"
        )

        cat(
            label,
            "extra unexpected peaks:",
            length(extra_ids),
            "\n"
        )

        if (length(missing_ids) > 0L) {
            cat("First missing peaks:\n")
            print(head(missing_ids))
        }

        if (length(extra_ids) > 0L) {
            cat("First extra peaks:\n")
            print(head(extra_ids))
        }

        stop(
            label,
            " peak coordinate set does not match the filtered input peak set."
        )
    }

    if (!same_peak_coordinates(
        observed,
        expected
    )) {
        cat(
            label,
            "contains the expected peak coordinate set, but in a different order.\n"
        )
        cat(
            "The exported peaks.bed will follow the final PeakMatrix row order.\n"
        )
    } else {
        cat(
            label,
            "coordinates and order match the filtered input peak set.\n"
        )
    }
}


############################################################
## 4. Pre-flight input checks
############################################################

section("01. INPUT CHECK")

check_file_exists(
    fragment_file,
    "fragment"
)

check_file_exists(
    meta_file,
    "metadata"
)

check_file_exists(
    peak_file,
    "peak_set"
)

tabix_file <- paste0(
    fragment_file,
    ".tbi"
)

cat(
    "Tabix index   : ",
    ifelse(
        file.exists(tabix_file),
        "FOUND",
        "NOT FOUND"
    ),
    "\n",
    sep = ""
)

if (!file.exists(tabix_file)) {
    warning(
        paste0(
            "No .tbi file was detected for sorted.bed.gz. ",
            "If createArrowFiles() reports a fragment/tabix error, ",
            "index or reformat the fragment file first."
        )
    )
}


############################################################
## 5. Load metadata and benchmark barcodes
############################################################

section("02. LOAD METADATA")

meta <- readRDS(
    meta_file
)

cat(
    "Metadata class:",
    paste(class(meta), collapse = ", "),
    "\n"
)

cat(
    "Metadata dimensions:",
    paste(dim(meta), collapse = " x "),
    "\n"
)

cells_use <- rownames(meta)

if (is.null(cells_use)) {
    stop("Metadata does not contain row names.")
}

if (anyDuplicated(cells_use) > 0L) {
    stop("Duplicated cell barcodes detected in metadata.")
}

if (length(cells_use) != N_EXPECTED_CELLS) {
    stop(
        paste0(
            "Unexpected number of metadata cells: ",
            length(cells_use),
            ". Expected ",
            N_EXPECTED_CELLS,
            "."
        )
    )
}

if (!"type" %in% colnames(meta)) {
    stop("Column 'type' was not found in metadata.")
}

if (anyNA(meta$type)) {
    stop("NA values detected in metadata$type.")
}

cat(
    "Number of benchmark cells:",
    length(cells_use),
    "\n"
)

cat("\nCell-type distribution:\n")

print(
    table(meta$type)
)


############################################################
## 6. Load exact InferC MACS2 peak set
############################################################

section("03. LOAD PEAK SET")

peak_set_original <- readRDS(
    peak_file
)

cat(
    "Peak object class:",
    paste(class(peak_set_original), collapse = ", "),
    "\n"
)

if (!inherits(
    peak_set_original,
    "GRanges"
)) {
    stop("Peak object is not a GRanges object.")
}

if (length(peak_set_original) != N_ORIGINAL_MACS2_PEAKS) {
    stop(
        paste0(
            "Unexpected number of peaks: ",
            length(peak_set_original),
            ". Expected ",
            N_ORIGINAL_MACS2_PEAKS,
            "."
        )
    )
}

cat(
    "Original Number of MACS2 peaks:",
    length(peak_set_original),
    "\n"
)

cat("\nPeak distribution by chromosome:\n")

print(
    sort(
        table(as.character(seqnames(peak_set_original))),
        decreasing = TRUE
    )
)

n_chrM <- sum(
    as.character(seqnames(peak_set_original)) == "chrM"
)

cat("Number of chrM peaks:", n_chrM, "\n")

peak_set <- peak_set_original[
    as.character(seqnames(peak_set_original)) != "chrM"
]

cat(
    "Number of peaks after removing chrM:",
    length(peak_set),
    "\n"
)

if (length(peak_set) != N_EXPECTED_PEAKS) {
    stop(
        paste0(
            "Unexpected number of nuclear peaks after chrM removal: ",
            length(peak_set),
            ". Expected ",
            N_EXPECTED_PEAKS,
            "."
        )
    )
}

if (any(width(peak_set) <= 0L)) {
    stop("Peak set contains zero-width or negative-width intervals.")
}

if (anyDuplicated(
    paste(
        as.character(seqnames(peak_set)),
        start(peak_set),
        end(peak_set),
        sep = ":"
    )
) > 0L) {
    stop("Duplicated nuclear peak coordinates detected.")
}

cat("\nPeak distribution by chromosome after filtering:\n")

print(
    sort(
        table(as.character(seqnames(peak_set))),
        decreasing = TRUE
    )
)


############################################################
## 7. Initialize ArchR
############################################################

section("04. INITIALIZE ArchR")

addArchRGenome(
    "hg19"
)

addArchRThreads(
    threads = THREADS
)

cat(
    "ArchR version:",
    as.character(packageVersion("ArchR")),
    "\n"
)

cat(
    "ArchR threads:",
    getArchRThreads(),
    "\n"
)


############################################################
## 8. Create Arrow file from the same fragments and cells
############################################################

section("05. CREATE ARROW FILE")

old_wd <- getwd()

ArrowFiles <- tryCatch(
    {
        setwd(
            arrow_dir
        )

        createArrowFiles(
            inputFiles = fragment_file,
            sampleNames = "FrontalCortex",
            outputNames = "FrontalCortex",
            validBarcodes = list(
                FrontalCortex = cells_use
            ),
            minTSS = 0,
            minFrags = 0,
            maxFrags = 1e9,
            excludeChr = character(0),
            addTileMat = FALSE,
            addGeneScoreMat = FALSE,
            QCDir = qc_dir,
            force = TRUE,
            threads = THREADS
        )
    },
    finally = {
        setwd(
            old_wd
        )
    }
)

if (!grepl(
    "^/",
    ArrowFiles
)) {
    ArrowFiles <- file.path(
        arrow_dir,
        ArrowFiles
    )
}

ArrowFiles <- normalizePath(
    ArrowFiles,
    mustWork = TRUE
)

cat(
    "Arrow file:\n",
    ArrowFiles,
    "\n"
)


############################################################
## 9. Create ArchRProject
############################################################

section("06. CREATE ArchR PROJECT")

proj <- ArchRProject(
    ArrowFiles = ArrowFiles,
    outputDirectory = project_dir,
    copyArrows = TRUE
)

cat(
    "Cells in ArchRProject:",
    nCells(proj),
    "\n"
)

if (nCells(proj) != N_EXPECTED_CELLS) {
    stop(
        paste0(
            "ArchRProject contains ",
            nCells(proj),
            " cells, but ",
            N_EXPECTED_CELLS,
            " were expected."
        )
    )
}


############################################################
## 10. Confirm exact cell matching
############################################################

section("07. CHECK CELL MATCHING")

archr_cells <- getCellNames(
    proj
)

archr_barcodes <- sub(
    "^[^#]+#",
    "",
    archr_cells
)

cat(
    "ArchR cells:",
    length(archr_cells),
    "\n"
)

cat(
    "Unique ArchR barcodes:",
    length(unique(archr_barcodes)),
    "\n"
)

cat(
    "Matched benchmark barcodes:",
    sum(archr_barcodes %in% cells_use),
    "/",
    length(cells_use),
    "\n"
)

if (!setequal(
    archr_barcodes,
    cells_use
)) {

    missing_cells <- setdiff(
        cells_use,
        archr_barcodes
    )

    extra_cells <- setdiff(
        archr_barcodes,
        cells_use
    )

    cat(
        "\nMissing benchmark cells:",
        length(missing_cells),
        "\n"
    )

    cat(
        "Extra ArchR cells:",
        length(extra_cells),
        "\n"
    )

    stop("ArchR barcodes do not exactly match the benchmark cells.")
}

cat("Barcode match rate: 100%\n")


############################################################
## 11. Add exact 115,415 nuclear InferC MACS2 peaks
############################################################

section("08. ADD EXACT MACS2 PEAK SET")

proj <- addPeakSet(
    ArchRProj = proj,
    peakSet = peak_set,
    force = TRUE
)

archr_peak_set <- getPeakSet(
    proj
)

cat(
    "Peaks in ArchR PeakSet:",
    length(archr_peak_set),
    "\n"
)

if (length(archr_peak_set) != N_EXPECTED_PEAKS) {
    stop(
        paste0(
            "ArchR PeakSet contains ",
            length(archr_peak_set),
            " peaks instead of ",
            N_EXPECTED_PEAKS,
            "."
        )
    )
}

if (!same_peak_coordinates(
    archr_peak_set,
    peak_set
)) {
    check_peak_coordinate_set(
        observed = archr_peak_set,
        expected = peak_set,
        label = "ArchR PeakSet"
    )
} else {
    cat("ArchR PeakSet coordinates and order match the filtered input peak set.\n")
}


############################################################
## 12. Create and extract PeakMatrix
############################################################

section("09. CREATE PEAK MATRIX")

cat("\nPeakMatrix input summary\n")
cat("------------------------\n")
cat("Number of cells:", nCells(proj), "\n")
cat("Number of peaks:", length(getPeakSet(proj)), "\n")
cat("Chromosomes used:\n")

print(
    unique(
        as.character(seqnames(getPeakSet(proj)))
    )
)

proj <- addPeakMatrix(
    ArchRProj = proj,
    force = TRUE
)

peak_mat_se <- getMatrixFromProject(
    ArchRProj = proj,
    useMatrix = "PeakMatrix",
    binarize = FALSE
)

cat(
    "PeakMatrix object class:",
    paste(class(peak_mat_se), collapse = ", "),
    "\n"
)

peak_mat <- assays(peak_mat_se)$PeakMatrix

if (is.null(peak_mat)) {
    assay_names <- names(assays(peak_mat_se))
    if (length(assay_names) != 1L) {
        stop(
            "Could not uniquely identify PeakMatrix assay. Available assays: ",
            paste(assay_names, collapse = ", ")
        )
    }
    peak_mat <- assays(peak_mat_se)[[assay_names[1]]]
}

cat(
    "PeakMatrix dimensions:",
    paste(dim(peak_mat), collapse = " x "),
    "\n"
)

if (nrow(peak_mat) != N_EXPECTED_PEAKS) {
    stop(
        paste0(
            "PeakMatrix contains ",
            nrow(peak_mat),
            " rows instead of ",
            N_EXPECTED_PEAKS,
            "."
        )
    )
}

if (ncol(peak_mat) != N_EXPECTED_CELLS) {
    stop(
        paste0(
            "PeakMatrix contains ",
            ncol(peak_mat),
            " cells instead of ",
            N_EXPECTED_CELLS,
            "."
        )
    )
}

if (!inherits(peak_mat, "sparseMatrix")) {
    cat("Converting PeakMatrix assay to sparse dgCMatrix.\n")
    peak_mat <- as(
        peak_mat,
        "dgCMatrix"
    )
}

if (any(peak_mat@x < 0)) {
    stop("Negative values detected in PeakMatrix.")
}

if (anyNA(peak_mat@x)) {
    stop("NA values detected in PeakMatrix.")
}

cat(
    "Non-zero matrix entries:",
    length(peak_mat@x),
    "\n"
)

cat(
    "Matrix value range:",
    paste(range(peak_mat@x), collapse = " to "),
    "\n"
)


############################################################
## 13. Align output barcodes and peaks to matrix order
############################################################

section("10. ALIGN MATRIX INDICES")

matrix_cells <- colnames(peak_mat)

if (is.null(matrix_cells)) {
    matrix_cells <- colnames(peak_mat_se)
}

if (is.null(matrix_cells)) {
    stop("PeakMatrix does not contain cell column names.")
}

matrix_barcodes <- sub(
    "^[^#]+#",
    "",
    matrix_cells
)

if (!setequal(
    matrix_barcodes,
    cells_use
)) {
    stop("PeakMatrix column barcodes do not match benchmark metadata barcodes.")
}

matrix_peak_set <- rowRanges(
    peak_mat_se
)

if (length(matrix_peak_set) != N_EXPECTED_PEAKS) {
    stop(
        "rowRanges(peak_mat_se) does not contain the expected number of peaks."
    )
}

check_peak_coordinate_set(
    observed = matrix_peak_set,
    expected = archr_peak_set,
    label = "PeakMatrix rowRanges"
)

cat(
    "Output matrix orientation: peaks x cells\n"
)

cat(
    "Enhlink format: cellRanger\n"
)

cat(
    "barcodes.tsv entries:",
    length(matrix_barcodes),
    "\n"
)

cat(
    "peaks.bed entries:",
    length(matrix_peak_set),
    "\n"
)


############################################################
## 14. Write Enhlink-ready files
############################################################

section("11. WRITE ENHLINK INPUT FILES")

writeMM(
    peak_mat,
    file = matrix_file
)

write_lines(
    matrix_barcodes,
    barcode_file
)

write_bed(
    matrix_peak_set,
    peak_bed_file
)

cat(
    "matrix.mtx:",
    matrix_file,
    "\n"
)

cat(
    "barcodes.tsv:",
    barcode_file,
    "\n"
)

cat(
    "peaks.bed:",
    peak_bed_file,
    "\n"
)


############################################################
## 15. Read-back checks
############################################################

section("12. READ-BACK CHECKS")

matrix_readback <- readMM(
    matrix_file
)

barcodes_readback <- readLines(
    barcode_file,
    warn = FALSE
)

peaks_readback <- read.delim(
    peak_bed_file,
    header = FALSE,
    stringsAsFactors = FALSE
)

cat(
    "matrix.mtx dimensions:",
    paste(dim(matrix_readback), collapse = " x "),
    "\n"
)

cat(
    "matrix.mtx non-zero entries:",
    length(matrix_readback@x),
    "\n"
)

cat(
    "barcodes.tsv lines:",
    length(barcodes_readback),
    "\n"
)

cat(
    "peaks.bed rows:",
    nrow(peaks_readback),
    "\n"
)

if (!identical(
    dim(matrix_readback),
    dim(peak_mat)
)) {
    stop("Read-back matrix dimensions do not match the exported PeakMatrix.")
}

if (length(matrix_readback@x) != length(peak_mat@x)) {
    stop("Read-back matrix non-zero count does not match the exported PeakMatrix.")
}

if (!identical(
    barcodes_readback,
    matrix_barcodes
)) {
    stop("Read-back barcodes.tsv does not match matrix column order.")
}

if (nrow(peaks_readback) != N_EXPECTED_PEAKS) {
    stop("Read-back peaks.bed does not contain the expected number of rows.")
}

if (!identical(
    as.character(peaks_readback[[1]]),
    as.character(seqnames(matrix_peak_set))
)) {
    stop("Read-back peaks.bed chromosomes do not match matrix row order.")
}

if (!identical(
    as.integer(peaks_readback[[2]]),
    start(matrix_peak_set) - 1L
)) {
    stop("Read-back peaks.bed starts do not match matrix row order.")
}

if (!identical(
    as.integer(peaks_readback[[3]]),
    end(matrix_peak_set)
)) {
    stop("Read-back peaks.bed ends do not match matrix row order.")
}

cat("Read-back checks passed.\n")


############################################################
## 16. Save summary and session information
############################################################

section("13. SAVE SUMMARY")

capture.output(
    {
        cat("Enhlink peak matrix preparation summary\n")
        cat("=======================================\n\n")

        cat("Genome: hg19\n")
        cat("Enhlink matrix format: cellRanger\n")
        cat("Matrix orientation: peaks x cells\n\n")

        cat("Input fragment file:\n")
        cat(fragment_file, "\n\n")

        cat("Input metadata file:\n")
        cat(meta_file, "\n\n")

        cat("Input peak file:\n")
        cat(peak_file, "\n\n")

        cat("Original MACS2 peaks: ", length(peak_set_original), "\n", sep = "")
        cat("chrM peaks removed: ", n_chrM, "\n", sep = "")
        cat("Nuclear peaks exported: ", length(matrix_peak_set), "\n", sep = "")
        cat("Benchmark barcodes exported: ", length(matrix_barcodes), "\n", sep = "")
        cat("Matrix non-zero entries: ", length(peak_mat@x), "\n", sep = "")
        cat("Matrix value range: ", paste(range(peak_mat@x), collapse = " to "), "\n\n", sep = "")

        cat("Cell-type distribution:\n")
        print(table(meta$type))

        cat("\nOutput files:\n")
        cat("matrix.mtx: ", matrix_file, "\n", sep = "")
        cat("barcodes.tsv: ", barcode_file, "\n", sep = "")
        cat("peaks.bed: ", peak_bed_file, "\n", sep = "")

        cat("\nNot generated in this script:\n")
        cat("promoter / target BED\n")
        cat("Enhlink linkage output\n")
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
## 17. Finished
############################################################

section("05_Enhlink_prepare_peak_matrix.R FINISHED")

cat(
    "\nOutput directory:\n",
    matrix_dir,
    "\n"
)

cat("\nKey files:\n")

cat(
    "1. ",
    matrix_file,
    "\n",
    sep = ""
)

cat(
    "2. ",
    barcode_file,
    "\n",
    sep = ""
)

cat(
    "3. ",
    peak_bed_file,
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
