############################################################
## 02_LLS_common.R
##
## Shared setup and helpers for split LLS robustness scripts.
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))
source(file.path(script_dir, "01_R1C6_common_functions.R"))

require_file(INFERC_SOURCE, "InferC source")
source(INFERC_SOURCE)

suppressPackageStartupMessages({
    library(Matrix)
    library(Seurat)
    library(Signac)
})

count_all <- read_required_rds(FRONTAL_FILES$count_all, "COUNT_ALL")
conns_all <- read_required_rds(FRONTAL_FILES$conns_all, "CONNS_ALL")
type_ils <- read_required_rds(FRONTAL_FILES$type_ils, "TYPE_ILS_MAT")
cellbin <- read_required_rds(FRONTAL_FILES$cellbin, "CELLBIN")
meta <- read_required_rds(FRONTAL_FILES$meta, "frontal metadata")
net <- inferloop.splitLoop(rownames(conns_all))

write_lls_summary <- function(summary_df, file_name) {
    out_file <- file.path(LLS_OUT_DIR, file_name)
    write.table(summary_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    message("Wrote: ", out_file)
}

make_type_ils_from_ils <- function(ils_mat, tag) {
    out <- inferc.generate_mean(ils_mat, tag)
    out[, order(colnames(out)), drop = FALSE]
}

get_baseline_summary <- function() {
    baseline <- evaluate_lls_benchmark(
        type_ils,
        conns_all,
        count_all,
        label_cols = list(perturbation = "baseline", level = "original", replicate = 0)
    )
    baseline$summary$stability_vs_original <- NA_real_
    baseline$summary
}

get_default_bin_type_tag <- function() {
    if (is.data.frame(meta)) {
        type_col <- intersect(c("type", "cell.type", "cell_type", "CellType"), colnames(meta))[1]
        type <- as.character(meta[[type_col]])
        names(type) <- rownames(meta)
    } else {
        type <- as.character(meta)
    }
    tab <- table(type, cellbin$clst)
    pmat <- t(t(tab) / colSums(tab))
    rownames(pmat)[apply(-pmat, 2, order)[1, ]]
}

load_frontal_inputs <- function() {
    pbmc <- read_required_rds(FRONTAL_FILES$seurat, "frontal cortex Seurat object")
    mat <- as.matrix(pbmc[["macs2"]]@data)
    vec <- pbmc@reductions$umap@cell.embeddings
    type <- as.character(pbmc$type)
    names(type) <- colnames(pbmc)
    list(mat = mat, vec = vec, type = type)
}

calc_type_ils_from_matrix <- function(mat, vec, type, seed, n_bins = 100L) {
    common_cells <- intersect(colnames(mat), rownames(vec))
    common_cells <- intersect(common_cells, names(type))
    if (length(common_cells) < 100L) {
        stop("Too few cells for LLS perturbation after matching matrix, UMAP, and cell type labels.")
    }
    mat <- mat[, common_cells, drop = FALSE]
    vec <- vec[common_cells, , drop = FALSE]
    type <- type[common_cells]
    cellbin2 <- inferloop.generateBin(mat, vec, n = n_bins, seed = seed)
    ils2 <- inferloop.inferLoopSignal(cellbin2$mat, net, r = 0)
    ils2 <- ils2[, order(as.numeric(colnames(ils2))), drop = FALSE]
    tab <- table(type, cellbin2$clst[names(type)])
    pmat <- t(t(tab) / colSums(tab))
    tag2 <- rownames(pmat)[apply(-pmat, 2, order)[1, ]]
    make_type_ils_from_ils(ils2, tag2)
}

sample_celltype_factor <- function(type, target_type, factor, seed) {
    set.seed(seed)
    target_cells <- names(type)[type == target_type]
    other_cells <- names(type)[type != target_type]
    if (length(target_cells) == 0L || length(other_cells) == 0L) return(names(type))
    if (factor < 1) {
        n_target <- max(1L, floor(length(target_cells) * factor))
        sampled <- c(sample(target_cells, n_target), other_cells)
    } else if (factor > 1) {
        n_other <- max(1L, floor(length(other_cells) / factor))
        sampled <- c(target_cells, sample(other_cells, n_other))
    } else {
        sampled <- c(target_cells, other_cells)
    }
    sort(sampled)
}

