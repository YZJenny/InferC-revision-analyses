# Run with the ArchR image's R, before 06_Enhlink_prepare_target_bed.R.
# Export the original ArchR annotation without loading TxDb/GenomicFeatures.
.libPaths(c("/home/yanzijun/container/Rlibs_ArchR", .libPaths()))
suppressPackageStartupMessages(library(ArchR))

out_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark/annotation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Cannot create annotation directory.")
addArchRGenome("hg19")
tss <- getTSS()
genes <- getGenes()
stopifnot(inherits(tss, "GRanges"), inherits(genes, "GRanges"),
          length(tss) > 0L, length(genes) > 0L)
annotation <- list(genome = "hg19", TSS = tss, genes = genes,
                   ArchR_version = as.character(packageVersion("ArchR")),
                   R_version = R.version.string,
                   session_info = sessionInfo())
path <- file.path(out_dir, "hg19_ArchR_annotation.rds")
tmp <- tempfile("annotation_", tmpdir = out_dir)
saveRDS(annotation, tmp, version = 2)
check <- readRDS(tmp)
stopifnot(identical(check, annotation))
if (!file.rename(tmp, path)) stop("Cannot publish annotation RDS: ", path)
cat("ArchR version:", annotation$ArchR_version, "\n")
cat("TSS records:", length(tss), "\n")
cat("Gene records:", length(genes), "\n")
cat("TSS fields:", paste(colnames(S4Vectors::mcols(tss)), collapse = ", "), "\n")
cat("Gene fields:", paste(colnames(S4Vectors::mcols(genes)), collapse = ", "), "\n")
cat("EXPORT_OK:", path, "\n")

