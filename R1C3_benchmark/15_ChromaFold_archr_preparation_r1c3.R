#!/usr/bin/env Rscript
############################################################
## 15_ChromaFold_archr_preparation_r1c3.R
##
## Reviewer 1 - Comment 3 benchmark
## Method: ChromaFold
##
## Purpose:
##   Generate the ArchR barcode and LSI files required by
##   ChromaFold while locking the cell universe to the same
##   8,006 frontal-cortex benchmark cells used by ArchR/Enhlink.
##
## Output format intentionally matches ChromaFold's official
## preprocessing_pipeline/ArchR_preparation.R:
##   archr_filtered_barcode.csv
##   archr_filtered_lsi.csv
############################################################

.libPaths(c(
    Sys.getenv("R1C3_ARCHR_RLIB", unset = "/home/yanzijun/container/Rlibs_ArchR"),
    .libPaths()
))

suppressPackageStartupMessages({
    library(ArchR)
    library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5L) {
    stop(
        "Usage: Rscript 15_ChromaFold_archr_preparation_r1c3.R ",
        "sample_name archr_path fragment_file genome_assembly benchmark_barcodes.tsv"
    )
}

sample_name <- args[[1]]
archr_path <- args[[2]]
input_path <- args[[3]]
genome_assembly <- args[[4]]
barcode_file <- args[[5]]

N_EXPECTED_CELLS <- as.integer(
    Sys.getenv("EXPECTED_CELLS", unset = "8006")
)

THREADS <- as.integer(
    Sys.getenv("ARCHR_THREADS", unset = "8")
)

if (!dir.exists(archr_path)) {
    dir.create(archr_path, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(input_path)) {
    stop("Fragment file does not exist: ", input_path)
}

if (!file.exists(barcode_file)) {
    stop("Benchmark barcode file does not exist: ", barcode_file)
}

benchmark_barcodes <- readLines(barcode_file, warn = FALSE)
benchmark_barcodes <- benchmark_barcodes[nzchar(benchmark_barcodes)]

if (length(benchmark_barcodes) != N_EXPECTED_CELLS) {
    stop(
        "Unexpected number of benchmark barcodes: ",
        length(benchmark_barcodes),
        ". Expected ",
        N_EXPECTED_CELLS,
        "."
    )
}

if (anyDuplicated(benchmark_barcodes) > 0L) {
    stop("Duplicated benchmark barcodes detected.")
}

cat("Sample name:", sample_name, "\n")
cat("ArchR path:", archr_path, "\n")
cat("Fragment file:", input_path, "\n")
cat("Genome assembly:", genome_assembly, "\n")
cat("Benchmark barcodes:", length(benchmark_barcodes), "\n")
cat("ArchR threads:", THREADS, "\n")
cat("R library paths:\n")
print(.libPaths())

setwd(archr_path)

addArchRGenome(genome_assembly)
addArchRThreads(threads = THREADS)

tile_mat_params <- list(tileSize = 500)

arrow_files <- createArrowFiles(
    inputFiles = input_path,
    sampleNames = sample_name,
    outputNames = sample_name,
    TileMatParams = tile_mat_params,
    validBarcodes = setNames(list(benchmark_barcodes), sample_name),
    minTSS = 0,
    minFrags = 0,
    maxFrags = 1e9,
    addTileMat = TRUE,
    addGeneScoreMat = FALSE,
    force = TRUE,
    threads = THREADS
)

cat("Finished creating ArrowFiles\n")
print(arrow_files)

proj <- ArchRProject(
    ArrowFiles = file.path(archr_path, paste0(sample_name, ".arrow")),
    outputDirectory = archr_path,
    copyArrows = FALSE
)

cat("Finished creating ArchR project\n")

project_barcodes <- sub(
    paste0("^", sample_name, "#"),
    "",
    rownames(proj@cellColData)
)

if (length(project_barcodes) != N_EXPECTED_CELLS) {
    stop(
        "ArchRProject contains ",
        length(project_barcodes),
        " cells. Expected ",
        N_EXPECTED_CELLS,
        "."
    )
}

if (!setequal(project_barcodes, benchmark_barcodes)) {
    missing <- setdiff(benchmark_barcodes, project_barcodes)
    extra <- setdiff(project_barcodes, benchmark_barcodes)
    stop(
        "ArchRProject cells do not match benchmark barcodes. Missing: ",
        length(missing),
        "; extra: ",
        length(extra),
        "."
    )
}

proj <- addIterativeLSI(
    ArchRProj = proj,
    useMatrix = "TileMatrix",
    name = "IterativeLSI",
    iterations = 2,
    clusterParams = list(
        resolution = c(0.2),
        sampleCells = 10000,
        n.start = 10
    ),
    varFeatures = 25000,
    dimsToUse = 1:30,
    force = TRUE
)

cat("Finished running LSI\n")

proj <- addClusters(
    input = proj,
    reducedDims = "IterativeLSI",
    method = "Seurat",
    name = "Clusters",
    resolution = 2,
    force = TRUE
)

cat("Finished clustering\n")

final_bc <- rownames(proj@cellColData)
lsi <- getReducedDims(proj)

if (nrow(lsi) != N_EXPECTED_CELLS) {
    stop("LSI row count differs from expected cells: ", nrow(lsi))
}

if (!identical(rownames(lsi), final_bc)) {
    stop("LSI row names do not match ArchR cell barcodes.")
}

write.csv(
    final_bc,
    file = file.path(archr_path, "archr_filtered_barcode.csv")
)

write.csv(
    lsi,
    file = file.path(archr_path, "archr_filtered_lsi.csv")
)

saveArchRProject(
    ArchRProj = proj,
    outputDirectory = archr_path,
    load = FALSE
)

cat("R1C3_CHROMAFOLD_ARCHR_PREPARATION_OK\n")
cat("Output barcode file:", file.path(archr_path, "archr_filtered_barcode.csv"), "\n")
cat("Output LSI file:", file.path(archr_path, "archr_filtered_lsi.csv"), "\n")

