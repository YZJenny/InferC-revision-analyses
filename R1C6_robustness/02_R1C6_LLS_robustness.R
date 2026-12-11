############################################################
## 02_R1C6_LLS_robustness.R
##
## Frontal cortex LLS/scHi-C robustness for Reviewer 1 Comment 6.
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

if (Sys.getenv("R1C6_LOAD_SEURAT", unset = "1") == "1") {
    suppressPackageStartupMessages({
        library(Matrix)
        library(Seurat)
        library(Signac)
    })
}

count_all <- read_required_rds(FRONTAL_FILES$count_all, "COUNT_ALL")
conns_all <- read_required_rds(FRONTAL_FILES$conns_all, "CONNS_ALL")
type_ils <- read_required_rds(FRONTAL_FILES$type_ils, "TYPE_ILS_MAT")
cellbin <- read_required_rds(FRONTAL_FILES$cellbin, "CELLBIN")
meta <- read_required_rds(FRONTAL_FILES$meta, "frontal metadata")

baseline <- evaluate_lls_benchmark(
    type_ils,
    conns_all,
    count_all,
    label_cols = list(perturbation = "baseline", level = "original", replicate = 0)
)
baseline$summary$stability_vs_original <- NA_real_

summaries <- list(baseline$summary)
objects <- list(baseline = baseline)

make_type_ils_from_ils <- function(ils_mat, tag) {
    out <- inferc.generate_mean(ils_mat, tag)
    out[, order(colnames(out)), drop = FALSE]
}

if (!is.null(cellbin$clst)) {
    if (is.data.frame(meta)) {
        type_col <- intersect(c("type", "cell.type", "cell_type", "CellType"), colnames(meta))[1]
        type <- as.character(meta[[type_col]])
        names(type) <- rownames(meta)
    } else {
        type <- as.character(meta)
    }
    tab <- table(type, cellbin$clst)
    pmat <- t(t(tab) / colSums(tab))
    tag <- rownames(pmat)[apply(-pmat, 2, order)[1, ]]
} else {
    tag <- colnames(type_ils)
}

net <- inferloop.splitLoop(rownames(conns_all))

load_frontal_inputs <- function() {
    pbmc <- read_required_rds(FRONTAL_FILES$seurat, "frontal cortex Seurat object")
    mat <- as.matrix(pbmc[["macs2"]]@data)
    vec <- pbmc@reductions$umap@cell.embeddings
    type <- as.character(pbmc$type)
    names(type) <- colnames(pbmc)
    list(mat = mat, vec = vec, type = type)
}

frontal_inputs <- NULL
get_frontal_inputs <- function() {
    if (is.null(frontal_inputs)) {
        frontal_inputs <<- load_frontal_inputs()
    }
    frontal_inputs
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
    type_ils2 <- make_type_ils_from_ils(ils2, tag2)
    type_ils2
}

sample_celltype_factor <- function(type, target_type, factor, seed) {
    set.seed(seed)
    target_cells <- names(type)[type == target_type]
    other_cells <- names(type)[type != target_type]
    if (length(target_cells) == 0L || length(other_cells) == 0L) {
        return(names(type))
    }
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

## Matrix-level dropout sensitivity on precomputed bin-level ILS.
## This is the fast formal screen. Fragment-level depth downsampling is
## handled separately when downsampled matrices are provided.
ils_mat <- read_required_rds(FRONTAL_FILES$ils_mat, "inferloop_ILS_MAT")
for (pair_i in seq_along(BATCH_DROPOUT_PAIRS)) {
    pair <- BATCH_DROPOUT_PAIRS[[pair_i]]
    for (rep_i in seq_len(R1C6_N_REP)) {
        seed <- R1C6_SEED + pair_i * 1000L + rep_i
        perturbed_ils <- dropout_matrix(ils_mat, rate = pair[[2]], seed = seed)
        perturbed_type <- make_type_ils_from_ils(perturbed_ils, tag)
        res <- evaluate_lls_benchmark(
            perturbed_type,
            conns_all,
            count_all,
            label_cols = list(
                perturbation = "batch_dropout",
                level = paste0(pair[[1]], "_vs_", pair[[2]]),
                replicate = rep_i
            )
        )
        res$summary$stability_vs_original <- safe_cor(
            as.numeric(type_ils),
            as.numeric(perturbed_type)
        )
        summaries[[length(summaries) + 1L]] <- res$summary
    }
}

## Cell-type composition perturbation for the LLS benchmark.
## This resamples cells by cell type and recomputes CELLBIN, ILS, and
## TYPE_ILS_MAT from the scATAC matrix.
fi <- get_frontal_inputs()
for (target_type in LLS_COMPOSITION_TARGET_TYPES) {
    for (factor in LLS_COMPOSITION_FACTORS) {
        for (rep_i in seq_len(R1C6_N_REP)) {
            seed <- R1C6_SEED + rep_i + as.integer(factor * 1000)
            sampled_cells <- sample_celltype_factor(fi$type, target_type, factor, seed)
            perturbed_type <- calc_type_ils_from_matrix(
                fi$mat[, sampled_cells, drop = FALSE],
                fi$vec[sampled_cells, , drop = FALSE],
                fi$type[sampled_cells],
                seed = seed
            )
            res <- evaluate_lls_benchmark(
                perturbed_type,
                conns_all,
                count_all,
                label_cols = list(
                    perturbation = "cell_type_composition",
                    level = paste0(target_type, "_", factor, "x"),
                    replicate = rep_i
                )
            )
            res$summary$stability_vs_original <- safe_cor(as.numeric(type_ils), as.numeric(perturbed_type))
            summaries[[length(summaries) + 1L]] <- res$summary
        }
    }
}

## Sequencing-depth robustness. This uses matrix-level count thinning as
## a fixed-peak approximation to fragment-level downsampling.
for (keep_fraction in DEPTH_LEVELS) {
    for (rep_i in seq_len(R1C6_N_REP)) {
        seed <- R1C6_SEED + 20000L + as.integer(keep_fraction * 1000L) + rep_i
        mat2 <- thin_count_matrix(fi$mat, keep_fraction = keep_fraction, seed = seed)
        perturbed_type <- calc_type_ils_from_matrix(mat2, fi$vec, fi$type, seed = seed)
        res <- evaluate_lls_benchmark(
            perturbed_type,
            conns_all,
            count_all,
            label_cols = list(
                perturbation = "sequencing_depth",
                level = keep_fraction,
                replicate = rep_i
            )
        )
        res$summary$stability_vs_original <- safe_cor(as.numeric(type_ils), as.numeric(perturbed_type))
        summaries[[length(summaries) + 1L]] <- res$summary
    }
}

## Peak-number robustness: random missing peaks.
for (keep_fraction in PEAK_RANDOM_KEEP_LEVELS) {
    for (rep_i in seq_len(R1C6_N_REP)) {
        seed <- R1C6_SEED + 30000L + as.integer(keep_fraction * 1000L) + rep_i
        mat2 <- subset_peaks_random(fi$mat, keep_fraction = keep_fraction, seed = seed)
        perturbed_type <- calc_type_ils_from_matrix(mat2, fi$vec, fi$type, seed = seed)
        res <- evaluate_lls_benchmark(
            perturbed_type,
            conns_all,
            count_all,
            label_cols = list(
                perturbation = "peak_random_removal",
                level = keep_fraction,
                replicate = rep_i
            )
        )
        common_pairs <- intersect(rownames(type_ils), rownames(perturbed_type))
        res$summary$stability_vs_original <- safe_cor(
            as.numeric(type_ils[common_pairs, , drop = FALSE]),
            as.numeric(perturbed_type[common_pairs, , drop = FALSE])
        )
        summaries[[length(summaries) + 1L]] <- res$summary
    }
}

## Peak-number robustness: signal-based peak selection.
for (keep_fraction in PEAK_SIGNAL_KEEP_LEVELS) {
    seed <- R1C6_SEED + 40000L + as.integer(keep_fraction * 1000L)
    mat2 <- subset_peaks_signal(fi$mat, keep_fraction = keep_fraction)
    perturbed_type <- calc_type_ils_from_matrix(mat2, fi$vec, fi$type, seed = seed)
    res <- evaluate_lls_benchmark(
        perturbed_type,
        conns_all,
        count_all,
        label_cols = list(
            perturbation = "peak_signal_selection",
            level = keep_fraction,
            replicate = 0
        )
    )
    common_pairs <- intersect(rownames(type_ils), rownames(perturbed_type))
    res$summary$stability_vs_original <- safe_cor(
        as.numeric(type_ils[common_pairs, , drop = FALSE]),
        as.numeric(perturbed_type[common_pairs, , drop = FALSE])
    )
    summaries[[length(summaries) + 1L]] <- res$summary
}

summary_df <- do.call(rbind, summaries)
write.table(
    summary_df,
    file.path(LLS_OUT_DIR, "R1C6_LLS_robustness_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
saveRDS(objects, file.path(LLS_OUT_DIR, "R1C6_LLS_robustness_objects.rds"))

message("Wrote LLS robustness summary: ", file.path(LLS_OUT_DIR, "R1C6_LLS_robustness_summary.tsv"))
