############################################################
## 05c_R1C6_genome_LLS_extract_all.R
##
## Recover the Fig. 1B ALL-cell LLS from completed genome-build
## benchmark objects without rerunning inferloop.inferLoopSignal().
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) {
        return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
    }
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "04_GENOME_common.R"))
gb_source()

d <- file.path(GB_DIR, "LLS")
summary_path <- file.path(GENOME_OUT_DIR, "R1C6_genome_LLS_common_universe_summary.tsv")
reference_path <- file.path(d, "common_hg19_scHiC_reference.rds")

require_file(summary_path)
require_file(reference_path)
require_file(FRONTAL_FILES$meta)
require_file(FRONTAL_FILES$cellbin)

type_names <- c("Astro", "Microglia", "Neuron.Ex.Glu", "Neuron.In.GABA", "ODC", "OPC")
meta <- read_required_rds(FRONTAL_FILES$meta)
cellbin <- read_required_rds(FRONTAL_FILES$cellbin)
if (!"type" %in% names(meta) || is.null(rownames(meta))) {
    stop("Frontal metadata must contain row names and the consolidated type column")
}
if (is.null(cellbin$clst) || is.null(names(cellbin$clst))) {
    stop("CELLBIN must contain named clst assignments")
}

cell_ids <- names(cellbin$clst)
cell_index <- gb_match(cell_ids, rownames(meta))
types <- as.character(meta$type[cell_index])
tab <- table(types, cellbin$clst[cell_ids])
tag <- rownames(tab)[apply(tab, 2, which.max)]
bin_counts <- table(factor(tag, levels=type_names))
if (any(bin_counts == 0L)) {
    stop("Cannot reconstruct ALL LLS: a Fig. 1B cell type has no assigned bins")
}
bin_weights <- as.numeric(bin_counts) / sum(bin_counts)

seed_benchmark_path <- file.path(d, "hg19_benchmark.rds")
require_file(seed_benchmark_path)
seed_benchmark <- readRDS(seed_benchmark_path)
reference <- seed_benchmark$reference
if (!all(type_names %in% colnames(reference))) {
    stop("Embedded benchmark reference lacks one or more Fig. 1B cell types")
}
reference <- reference[, type_names, drop=FALSE]
reference <- cbind(reference, All=rowSums(reference))
positive <- reference[, "All"] > 0

benchmarks <- list()
all_scores <- list()
all_performance <- numeric()
for (build in c("hg19", "hg38")) {
    benchmark_path <- file.path(d, paste0(build, "_benchmark.rds"))
    require_file(benchmark_path)
    benchmark <- readRDS(benchmark_path)
    if (!all(type_names %in% colnames(benchmark$scores))) {
        stop(build, " benchmark scores lack one or more Fig. 1B cell types")
    }
    if (!identical(rownames(benchmark$scores), rownames(reference))) {
        stop(build, " benchmark and common scHi-C reference rows differ")
    }
    all_score <- drop(as.matrix(benchmark$scores[, type_names, drop=FALSE]) %*% bin_weights)
    benchmark$scores <- cbind(benchmark$scores[, type_names, drop=FALSE], All=all_score)
    benchmark$reference <- reference
    benchmarks[[build]] <- benchmark
    all_scores[[build]] <- all_score
    all_performance[[build]] <- safe_cor(all_score[positive], reference[positive, "All"])
}

stability <- safe_cor(all_scores$hg19[positive], all_scores$hg38[positive])
summary_df <- read.delim(summary_path, check.names=FALSE, stringsAsFactors=FALSE)
summary_df <- summary_df[summary_df$subset != "All", , drop=FALSE]

all_rows <- do.call(rbind, lapply(c("hg19", "hg38"), function(build) {
    template <- summary_df[summary_df$level == build, , drop=FALSE][1L, , drop=FALSE]
    template$subset <- "All"
    template$stability_spearman <- stability
    template$performance_spearman <- all_performance[[build]]
    template$n_cells <- nrow(meta)
    template
}))

summary_df <- rbind(summary_df, all_rows)
subset_order <- c(type_names, "All")
summary_df <- summary_df[order(
    match(summary_df$level, c("hg19", "hg38")),
    match(summary_df$subset, subset_order)
), , drop=FALSE]

for (build in c("hg19", "hg38")) {
    saveRDS(benchmarks[[build]], file.path(d, paste0(build, "_benchmark.rds")))
}
saveRDS(reference, reference_path)
gb_write(summary_df, summary_path)

cat("Added ALL-cell LLS to completed genome-build outputs\n")
cat("Bin weights: ", paste(type_names, bin_counts, sep="=", collapse=", "), "\n", sep="")
cat("ALL stability: ", format(stability, digits=10), "\n", sep="")
cat(
    "ALL performance: hg19=", format(all_performance[["hg19"]], digits=10),
    ", hg38=", format(all_performance[["hg38"]], digits=10), "\n", sep=""
)
