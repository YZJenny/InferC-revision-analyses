library(Seurat)
library(Signac)

pbmc <- readRDS(
    "/home/database/data/inferX/frontal_cortex/scATAC/scATAC_pbmc.rds"
)

# Confirm final assay dimensions
cat("macs2 assay dimensions:\n")
print(dim(pbmc[["macs2"]]))

# Extract the exact genomic ranges used by the final macs2 assay
final_peaks <- granges(pbmc[["macs2"]])

cat("Number of final peaks:", length(final_peaks), "\n")
print(final_peaks[1:5])

stopifnot(length(final_peaks) == 115417)

saveRDS(
    final_peaks,
    "/home/yanzijun/ZF/scr/R1C3_benchmark/final_macs2_peaks_115417.rds"
)