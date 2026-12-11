############################################################
## 01_ArchR_coaccessibility.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: ArchR co-accessibility
##
## Purpose:
##   1. Use exactly the same 8,006 frontal-cortex cells
##      used in the InferC benchmark.
##   2. Start from the same 115,417 MACS2 peaks and use the
##      115,415 nuclear peaks after removing chrM.
##   3. Run the standard ArchR co-accessibility workflow.
##   4. Harmonize the maximum genomic distance to 500 kb.
##   5. Save the raw ArchR co-accessibility output for
##      subsequent common-pair benchmarking.
##
## Output directory:
## /home/yanzijun/ZF/scr/R1C3_benchmark/ArchR_benchmark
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
})

set.seed(1)


############################################################
## 1. Parameters
############################################################

N_EXPECTED_CELLS <- 8006L
N_ORIGINAL_MACS2_PEAKS <- 115417L
N_EXPECTED_PEAKS <- 115415L

THREADS <- 20L
SEED <- 1L
MAX_DIST <- 500000L
LSI_DEPTH_COR_CUTOFF <- 0.75


############################################################
## 2. Paths
############################################################

## ---------------------------------------------------------
## Benchmark working directory
## ---------------------------------------------------------

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"

out_dir <- file.path(
    work_dir,
    "ArchR_benchmark"
)

dir.create(
    out_dir,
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
## ArchR output directories
## ---------------------------------------------------------

arrow_dir <- file.path(
    out_dir,
    "ArrowFiles"
)

project_dir <- file.path(
    out_dir,
    "ArchRProject"
)

qc_dir <- file.path(
    out_dir,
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


############################################################
## 3. Pre-flight input checks
############################################################

cat("\n")
cat("============================================================\n")
cat("01. INPUT CHECK\n")
cat("============================================================\n")

required_files <- c(
    fragment_file,
    meta_file,
    peak_file
)

names(required_files) <- c(
    "fragment",
    "metadata",
    "peak_set"
)

for (nm in names(required_files)) {

    f <- required_files[[nm]]

    cat(
        sprintf(
            "%-12s : %s\n",
            nm,
            f
        )
    )

    if (!file.exists(f)) {
        stop(
            "Required input file does not exist: ",
            f
        )
    }
}


## Tabix index is useful for ArchR fragment processing.
## Do not stop automatically because ArchR behavior can
## depend on the exact fragment-file format.

tabix_file <- paste0(
    fragment_file,
    ".tbi"
)

cat(
    "Tabix index : ",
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
            "If createArrowFiles() reports a fragment/tabix ",
            "error, index or reformat the fragment file first."
        )
    )
}


############################################################
## 4. Load metadata
############################################################

cat("\n")
cat("============================================================\n")
cat("02. LOAD METADATA\n")
cat("============================================================\n")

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


## ---------------------------------------------------------
## Cell barcodes
## ---------------------------------------------------------

cells_use <- rownames(meta)

if (is.null(cells_use)) {
    stop(
        "Metadata does not contain row names."
    )
}

if (anyDuplicated(cells_use) > 0) {
    stop(
        "Duplicated cell barcodes detected in metadata."
    )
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


## ---------------------------------------------------------
## Cell types
## ---------------------------------------------------------

if (!"type" %in% colnames(meta)) {

    stop(
        "Column 'type' was not found in metadata."
    )
}

if (anyNA(meta$type)) {

    stop(
        "NA values detected in metadata$type."
    )
}

expected_types <- c(
    "Astro",
    "Microglia",
    "Neuron.Ex.Glu",
    "Neuron.In.GABA",
    "ODC",
    "OPC"
)

observed_types <- sort(
    unique(
        as.character(meta$type)
    )
)

if (!setequal(
    observed_types,
    expected_types
)) {

    stop(
        paste0(
            "Unexpected cell-type labels.\n",
            "Observed: ",
            paste(observed_types, collapse = ", ")
        )
    )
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
## 5. Load exact InferC MACS2 peak set
############################################################

cat("\n")
cat("============================================================\n")
cat("03. LOAD PEAK SET\n")
cat("============================================================\n")

peak_set <- readRDS(
    peak_file
)

cat(
    "Peak object class:",
    paste(class(peak_set), collapse = ", "),
    "\n"
)

if (!inherits(
    peak_set,
    "GRanges"
)) {

    stop(
        "Peak object is not a GRanges object."
    )
}


if (length(peak_set) != N_ORIGINAL_MACS2_PEAKS) {

    stop(
        paste0(
            "Unexpected number of peaks: ",
            length(peak_set),
            ". Expected ",
            N_ORIGINAL_MACS2_PEAKS,
            "."
        )
    )
}


## Start from the exact InferC peak universe, then remove chrM
## before adding the peak set to ArchR. chrM is not used for the
## nuclear chromatin interaction benchmark and can fail during
## PeakMatrix generation if mitochondrial fragments are absent.

cat(
    "Original Number of MACS2 peaks:",
    length(peak_set),
    "\n"
)

cat("\nPeak distribution by chromosome:\n")

print(
    sort(
        table(
            as.character(
                seqnames(peak_set)
            )
        ),
        decreasing = TRUE
    )
)


# ------------------------------------------------------------
# Remove mitochondrial peaks
# ------------------------------------------------------------
# chrM is not used for nuclear chromatin co-accessibility /
# 3D chromatin interaction benchmarking, and ArchR may fail
# when generating PeakMatrix if chrM fragments are unavailable.
n_chrM <- sum(as.character(seqnames(peak_set)) == "chrM")

cat("Number of chrM peaks:", n_chrM, "\n")

peak_set <- peak_set[
  as.character(seqnames(peak_set)) != "chrM"
]

cat("Number of peaks after removing chrM:", length(peak_set), "\n")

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

cat("\nPeak distribution by chromosome after filtering:\n")
print(
  sort(
    table(as.character(seqnames(peak_set))),
    decreasing = TRUE
  )
)



############################################################
## 6. Initialize ArchR
############################################################

cat("\n")
cat("============================================================\n")
cat("04. INITIALIZE ArchR\n")
cat("============================================================\n")

addArchRGenome(
    "hg19"
)

addArchRThreads(
    threads = THREADS
)

cat(
    "ArchR version:",
    as.character(
        packageVersion("ArchR")
    ),
    "\n"
)

cat(
    "ArchR threads:",
    getArchRThreads(),
    "\n"
)


############################################################
## 7. Create Arrow file
############################################################

cat("\n")
cat("============================================================\n")
cat("05. CREATE ARROW FILE\n")
cat("============================================================\n")


## Important:
##
## validBarcodes ensures that only the 8,006 benchmark
## cells are imported from the fragment file.
##
## No additional TSS / fragment-count cell filtering is
## applied, because these cells were already selected in
## the original Signac analysis.
##
## maxFrags is increased so that high-depth benchmark
## cells are not removed by ArchR's default upper cutoff.

old_wd <- getwd()

setwd(
    arrow_dir
)

ArrowFiles <- createArrowFiles(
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

    addTileMat = TRUE,

    addGeneScoreMat = FALSE,

    QCDir = qc_dir,

    force = TRUE,

    threads = THREADS
)

ArrowFiles <- normalizePath(
    ArrowFiles,
    mustWork = TRUE
)

setwd(
    old_wd
)


cat(
    "Arrow file:\n",
    ArrowFiles,
    "\n"
)


############################################################
## 8. Create ArchRProject
############################################################

cat("\n")
cat("============================================================\n")
cat("06. CREATE ArchR PROJECT\n")
cat("============================================================\n")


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


############################################################
## 9. Confirm exact cell matching
############################################################

cat("\n")
cat("============================================================\n")
cat("07. CHECK CELL MATCHING\n")
cat("============================================================\n")


archr_cells <- getCellNames(
    proj
)


## ArchR normally generates:
##
## FrontalCortex#BARCODE
##
## Remove only the sample-name prefix.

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


if (
    length(archr_cells) != N_EXPECTED_CELLS
) {

    stop(
        paste0(
            "ArchRProject contains ",
            length(archr_cells),
            " cells, but ",
            N_EXPECTED_CELLS,
            " were expected."
        )
    )
}


if (
    !setequal(
        archr_barcodes,
        cells_use
    )
) {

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

    stop(
        "ArchR barcodes do not exactly match the benchmark cells."
    )
}


cat(
    "Barcode match rate: 100%\n"
)


############################################################
## 10. Add InferC benchmark cell-type metadata
############################################################

cat("\n")
cat("============================================================\n")
cat("08. ADD CELL TYPES\n")
cat("============================================================\n")


idx <- match(
    archr_barcodes,
    cells_use
)


if (anyNA(idx)) {

    stop(
        "Failed to map ArchR barcodes to metadata."
    )
}


proj$InferC_type <- as.character(
    meta$type[idx]
)


cat(
    "ArchR cell-type distribution:\n"
)

print(
    table(
        proj$InferC_type
    )
)


############################################################
## 11. Iterative LSI using ArchR TileMatrix
############################################################

cat("\n")
cat("============================================================\n")
cat("09. RUN ITERATIVE LSI\n")
cat("============================================================\n")


## Keep the standard ArchR workflow.
##
## Only benchmark-specific inputs are harmonized:
##   - same cells
##   - same peaks downstream
##
## The LSI itself remains ArchR-native rather than
## importing the Signac LSI.

proj <- addIterativeLSI(
    ArchRProj = proj,

    useMatrix = "TileMatrix",

    name = "IterativeLSI",

    iterations = 2,

    clusterParams = list(
        resolution = 0.2,
        sampleCells = N_EXPECTED_CELLS,
        maxClusters = 6,
        n.start = 10
    ),

    varFeatures = 25000,

    dimsToUse = 1:30,

    seed = SEED,

    force = TRUE
)


cat(
    "Available reduced dimensions:\n"
)

print(
    names(
        proj@reducedDims
    )
)


if (
    !"IterativeLSI" %in%
    names(proj@reducedDims)
) {

    stop(
        "IterativeLSI was not successfully added."
    )
}


############################################################
## 12. Add 115,415 nuclear InferC MACS2 peaks
############################################################

cat("\n")
cat("============================================================\n")
cat("10. ADD EXACT MACS2 PEAK SET\n")
cat("============================================================\n")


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


if (
    length(archr_peak_set) !=
    N_EXPECTED_PEAKS
) {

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


############################################################
## 13. Add PeakMatrix
############################################################

cat("\n")
cat("============================================================\n")
cat("11. CREATE PEAK MATRIX\n")
cat("============================================================\n")

cat("\n============================================================\n")
cat("PEAK MATRIX INPUT SUMMARY\n")
cat("============================================================\n")
cat("Number of peaks used:", length(getPeakSet(proj)), "\n")
cat("Chromosomes used:\n")
print(unique(as.character(seqnames(getPeakSet(proj)))))

proj <- addPeakMatrix(
    ArchRProj = proj,

    force = TRUE
)


peak_mat <- getMatrixFromProject(
    ArchRProj = proj,

    useMatrix = "PeakMatrix"
)


cat(
    "PeakMatrix dimensions:",
    paste(
        dim(peak_mat),
        collapse = " x "
    ),
    "\n"
)


if (
    nrow(peak_mat) !=
    N_EXPECTED_PEAKS
) {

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


if (
    ncol(peak_mat) !=
    N_EXPECTED_CELLS
) {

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


rm(
    peak_mat
)

gc()


############################################################
## 14. Calculate ArchR co-accessibility
############################################################

cat("\n")
cat("============================================================\n")
cat("12. CALCULATE CO-ACCESSIBILITY\n")
cat("============================================================\n")


## Benchmark-specific changes relative to ArchR defaults:
##
## maxDist = 500000
##     Match the InferC/Cicero candidate-pair window.
##
## LSI_DEPTH_COR_CUTOFF = 0.75
##     Keep ArchR's standard protection against depth-driven
##     dimensions. Do not set this to 0: in addCoAccessibility(),
##     corCutOff controls filtering of reduced dimensions correlated
##     with sequencing depth, not filtering of co-accessibility scores.
##
## getCoAccessibility(corCutOff = 0)
##     Preserve non-negative ArchR co-accessibility correlations
##     when extracting the output for downstream benchmarking.
##
## Other key parameters remain at standard ArchR values.

proj <- addCoAccessibility(
    ArchRProj = proj,

    reducedDims = "IterativeLSI",

    dimsToUse = 1:30,

    corCutOff = LSI_DEPTH_COR_CUTOFF,

    cellsToUse = NULL,

    excludeChr = NULL,

    k = 100,

    knnIteration = 500,

    overlapCutoff = 0.8,

    maxDist = MAX_DIST,

    scaleTo = 10000,

    log2Norm = TRUE,

    seed = SEED,

    threads = THREADS
)


############################################################
## 15. Extract raw ArchR co-accessibility output
############################################################

cat("\n")
cat("============================================================\n")
cat("13. EXTRACT RAW CO-ACCESSIBILITY\n")
cat("============================================================\n")


coacc <- getCoAccessibility(
    ArchRProj = proj,

    corCutOff = 0,

    resolution = 1,

    returnLoops = FALSE
)


cat(
    "Co-accessibility object class:",
    paste(class(coacc), collapse = ", "),
    "\n"
)


cat(
    "Co-accessibility dimensions:",
    paste(dim(coacc), collapse = " x "),
    "\n"
)


cat(
    "\nColumn names:\n"
)

print(
    colnames(coacc)
)


cat(
    "\nFirst rows:\n"
)

print(
    head(coacc)
)


cat(
    "\nObject structure:\n"
)

str(
    coacc
)


############################################################
## 16. Save raw co-accessibility result
############################################################

raw_coacc_file <- file.path(
    out_dir,
    "ArchR_coaccess_raw.rds"
)


saveRDS(
    coacc,
    raw_coacc_file
)


cat(
    "\nRaw co-accessibility saved to:\n",
    raw_coacc_file,
    "\n"
)


############################################################
## 17. Save object structure for inspection
############################################################

structure_file <- file.path(
    out_dir,
    "ArchR_coaccess_structure.txt"
)


capture.output(
    {
        cat(
            "ArchR version:\n"
        )

        print(
            packageVersion("ArchR")
        )


        cat(
            "\nClass:\n"
        )

        print(
            class(coacc)
        )


        cat(
            "\nDimensions:\n"
        )

        print(
            dim(coacc)
        )


        cat(
            "\nColumn names:\n"
        )

        print(
            colnames(coacc)
        )


        cat(
            "\nHead:\n"
        )

        print(
            head(coacc)
        )


        cat(
            "\nStructure:\n"
        )

        str(
            coacc
        )
    },

    file = structure_file
)


############################################################
## 18. Basic numerical sanity checks
############################################################

cat("\n")
cat("============================================================\n")
cat("14. BASIC SANITY CHECK\n")
cat("============================================================\n")


cat(
    "Final number of cells:",
    nCells(proj),
    "\n"
)

cat(
    "Final number of peaks:",
    length(
        getPeakSet(proj)
    ),
    "\n"
)

cat(
    "Raw co-accessibility rows:",
    nrow(coacc),
    "\n"
)


## Do not assume the exact ArchR 1.0.3 score column name.
## Detect only for diagnostic reporting.
##
## The formal standardization is intentionally deferred to
## 02_ArchR_* after inspection of this raw object.

possible_cor_columns <- c(
    "correlation",
    "Correlation",
    "cor"
)

cor_column <- intersect(
    possible_cor_columns,
    colnames(coacc)
)


if (length(cor_column) == 1) {

    cor_values <- coacc[[cor_column]]


    cat(
        "Correlation column:",
        cor_column,
        "\n"
    )

    cat(
        "Correlation range:",
        paste(
            range(
                cor_values,
                na.rm = TRUE
            ),
            collapse = " to "
        ),
        "\n"
    )

    cat(
        "Negative correlations:",
        sum(
            cor_values < 0,
            na.rm = TRUE
        ),
        "\n"
    )

    cat(
        "Zero correlations:",
        sum(
            cor_values == 0,
            na.rm = TRUE
        ),
        "\n"
    )

    cat(
        "Positive correlations:",
        sum(
            cor_values > 0,
            na.rm = TRUE
        ),
        "\n"
    )

    cat(
        "NA correlations:",
        sum(
            is.na(
                cor_values
            )
        ),
        "\n"
    )

} else {

    cat(
        paste0(
            "Correlation column was not uniquely identified. ",
            "This is expected to be resolved after inspection ",
            "of ArchR_coaccess_structure.txt.\n"
        )
    )
}


############################################################
## 19. Save summary
############################################################

summary_file <- file.path(
    out_dir,
    "01_ArchR_coaccessibility_summary.txt"
)


capture.output(
    {
        cat(
            "ArchR co-accessibility benchmark summary\n"
        )

        cat(
            "========================================\n\n"
        )

        cat(
            "ArchR version: ",
            as.character(
                packageVersion("ArchR")
            ),
            "\n",
            sep = ""
        )

        cat(
            "Genome: hg19\n"
        )

        cat(
            "Cells: ",
            nCells(proj),
            "\n",
            sep = ""
        )

        cat(
            "Peaks: ",
            length(
                getPeakSet(proj)
            ),
            "\n",
            sep = ""
        )

        cat(
            "Maximum genomic distance: ",
            MAX_DIST,
            " bp\n",
            sep = ""
        )

        cat(
            "addCoAccessibility depth corCutOff: ",
            LSI_DEPTH_COR_CUTOFF,
            "\n",
            sep = ""
        )

        cat(
            "getCoAccessibility output corCutOff: 0\n"
        )

        cat(
            "Raw returned pairs: ",
            nrow(coacc),
            "\n",
            sep = ""
        )

        cat(
            "\nCell-type distribution:\n"
        )

        print(
            table(
                proj$InferC_type
            )
        )

        cat(
            "\nCo-accessibility columns:\n"
        )

        print(
            colnames(coacc)
        )
    },

    file = summary_file
)


############################################################
## 20. Save ArchRProject
############################################################

cat("\n")
cat("============================================================\n")
cat("15. SAVE ArchR PROJECT\n")
cat("============================================================\n")


proj <- saveArchRProject(
    ArchRProj = proj,

    outputDirectory = project_dir,

    overwrite = TRUE,

    load = TRUE,

    dropCells = FALSE,

    threads = THREADS
)


############################################################
## 21. Session information
############################################################

session_file <- file.path(
    out_dir,
    "01_ArchR_sessionInfo.txt"
)


capture.output(
    sessionInfo(),
    file = session_file
)


############################################################
## 22. Finished
############################################################

cat("\n")
cat("============================================================\n")
cat("01_ArchR_coaccessibility.R FINISHED\n")
cat("============================================================\n")

cat(
    "\nOutput directory:\n",
    out_dir,
    "\n"
)

cat(
    "\nKey files:\n"
)

cat(
    "1. ",
    raw_coacc_file,
    "\n",
    sep = ""
)

cat(
    "2. ",
    structure_file,
    "\n",
    sep = ""
)

cat(
    "3. ",
    summary_file,
    "\n",
    sep = ""
)

cat(
    "4. ",
    session_file,
    "\n",
    sep = ""
)

cat(
    "5. ArchRProject: ",
    project_dir,
    "\n",
    sep = ""
)
