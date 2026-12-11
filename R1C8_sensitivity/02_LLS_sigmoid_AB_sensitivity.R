############################################################
## 02_LLS_sigmoid_AB_sensitivity.R
##
## Reviewer 1 - Comment 8
## Fig. 2B-style LLS benchmark sensitivity for sigmoid A/B.
##
## Purpose:
##   Reproduce the Fig. 2B-style human frontal cortex scHi-C benchmark
##   while varying the sigmoid parameters used to weight InferLoop LLS
##   by InferC GLS:
##     W = 1 / (1 + exp(-(GLS - A) * B))
##
## Original Fig. 2B logic in InferC-main:
##   src/s01_scATAC_scHIC_frontal_cortex/step16_celltypeScore.R
##     COUNT_RPM_S <- FastRowScale(RPM(COUNT[, 1:6]))
##     USED_INDEX <- which(rowSums(COUNT[, 1:6]) > 0)
##     thisstudy_mat <- TYPE_ILS_MAT[USED_INDEX, ] * W
##     COR2 <- cor(thisstudy_mat, COUNT_RPM_S[USED_INDEX, ], method = "spearman")
##     mean(diag(COR2)) # 0.08056688 in the original script
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/sigmoid_AB_sensitivity/LLS
############################################################

suppressPackageStartupMessages({
    ## Base R only; FastRowScale is implemented locally to avoid loading Seurat.
})


############################################################
## 1. Paths and parameters
############################################################

base_out_dir <- Sys.getenv(
    "R1C8_OUT_DIR",
    unset = "/home/yanzijun/ZF/scr/R1C8"
)

out_dir <- Sys.getenv(
    "R1C8_LLS_SIGMOID_OUT_DIR",
    unset = file.path(base_out_dir, "sigmoid_AB_sensitivity", "LLS")
)

frontal_rds_dir <- Sys.getenv(
    "FRONTAL_CORTEX_RDS_DIR",
    unset = "/home/database/data/inferX/frontal_cortex/scATAC/rds"
)

count_file <- Sys.getenv(
    "INFERC_COUNT_FILE",
    unset = file.path(frontal_rds_dir, "COUNT_ALL.rds")
)

candidate_file <- Sys.getenv(
    "INFERC_CANDIDATE_FILE",
    unset = file.path(frontal_rds_dir, "CONNS_ALL.rds")
)

type_ils_file <- Sys.getenv(
    "INFERC_TYPE_ILS_MAT_RDS",
    unset = file.path(frontal_rds_dir, "inferloop_TYPE_ILS_MAT.rds")
)

a_grid <- as.numeric(strsplit(
    Sys.getenv("SIGMOID_A_GRID", unset = "0.3,0.4,0.5,0.6,0.7"),
    "[, ]+"
)[[1]])
a_grid <- a_grid[is.finite(a_grid)]

b_grid <- as.numeric(strsplit(
    Sys.getenv("SIGMOID_B_GRID", unset = "5,10,15,20"),
    "[, ]+"
)[[1]])
b_grid <- b_grid[is.finite(b_grid)]

default_a <- as.numeric(Sys.getenv("SIGMOID_DEFAULT_A", unset = "0.5"))
default_b <- as.numeric(Sys.getenv("SIGMOID_DEFAULT_B", unset = "10"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_tsv <- file.path(out_dir, "02_LLS_sigmoid_AB_sensitivity_summary.tsv")
cor_matrix_rds <- file.path(out_dir, "02_LLS_sigmoid_AB_sensitivity_cor_matrices.rds")
summary_txt <- file.path(out_dir, "02_LLS_sigmoid_AB_sensitivity_summary.txt")


############################################################
## 2. Helper functions
############################################################

log_section <- function(title) {
    cat("\n")
    cat("============================================================\n")
    cat(title, "\n", sep = "")
    cat("============================================================\n")
}

require_file <- function(path, label) {
    if (!file.exists(path)) {
        stop(label, " does not exist: ", path)
    }
}

sigmoid <- function(x, a = 0.5, b = 10) {
    1 / (1 + exp(-(x - a) * b))
}

norm_rpm <- function(x) {
    x <- as.numeric(x)
    x_sum <- sum(x, na.rm = TRUE)
    if (!is.finite(x_sum) || x_sum == 0) return(x)
    x / x_sum * 1000000
}

fast_row_scale <- function(mat, scale_max = 100) {
    mat <- as.matrix(mat)
    storage.mode(mat) <- "numeric"
    row_mean <- rowMeans(mat, na.rm = TRUE)
    row_sd <- apply(mat, 1, stats::sd, na.rm = TRUE)
    row_sd[!is.finite(row_sd) | row_sd == 0] <- NA_real_
    out <- sweep(mat, 1, row_mean, "-")
    out <- sweep(out, 1, row_sd, "/")
    out[!is.finite(out)] <- 0
    out[out > scale_max] <- scale_max
    out[out < -scale_max] <- -scale_max
    out
}

as_numeric_matrix <- function(x, label) {
    if (inherits(x, "Matrix")) {
        x <- as.matrix(x)
    }
    if (is.data.frame(x)) {
        keep <- vapply(x, is.numeric, logical(1))
        if (!any(keep)) stop(label, " has no numeric columns.")
        x <- as.matrix(x[, keep, drop = FALSE])
    }
    if (is.numeric(x) && is.null(dim(x))) {
        x <- matrix(x, ncol = 1L)
    }
    if (!is.matrix(x)) {
        stop(label, " must be a matrix-like object. Class: ", paste(class(x), collapse = ", "))
    }
    storage.mode(x) <- "numeric"
    x
}

standardize_type_ils_colnames <- function(x) {
    original <- colnames(x)
    if (is.null(original)) {
        colnames(x) <- paste0("cell_type_", seq_len(ncol(x)))
        return(x)
    }
    mapped <- original
    mapped[mapped %in% c("Astro", "Astrocyte", "Astrocytes")] <- "AS"
    mapped[mapped %in% c("Microglia")] <- "MG"
    mapped[mapped %in% c(
        "Neuron.Ex", "Neuron.Ex.Glu", "Neuron_Ex", "NeuronEx",
        "Excitatory", "NE"
    )] <- "NE"
    mapped[mapped %in% c(
        "Neuron.In", "Neuron.In.GABA", "Neuron_In", "NeuronIn",
        "Inhibitory", "NI"
    )] <- "NI"
    mapped[mapped %in% c("ODC", "Oligodendrocyte", "Oligodendrocytes")] <- "OD"
    mapped[mapped %in% c("OPC")] <- "OP"
    colnames(x) <- mapped
    x
}

make_summary_rows <- function(cor_mat, a_value, b_value, weight_vec, n_pairs) {
    diag_n <- min(nrow(cor_mat), ncol(cor_mat))
    diag_values <- diag(cor_mat)[seq_len(diag_n)]
    labels <- colnames(cor_mat)[seq_len(diag_n)]
    pred_labels <- rownames(cor_mat)[seq_len(diag_n)]

    rows <- vector("list", diag_n + 1L)
    for (i in seq_len(diag_n)) {
        rows[[i]] <- data.frame(
            sigmoid_A = a_value,
            sigmoid_B = b_value,
            metric = "Fig2B_celltype_spearman",
            label = labels[i],
            predicted_label = pred_labels[i],
            n_pairs = n_pairs,
            value = diag_values[i],
            weight_min = min(weight_vec, na.rm = TRUE),
            weight_median = median(weight_vec, na.rm = TRUE),
            weight_mean = mean(weight_vec, na.rm = TRUE),
            weight_max = max(weight_vec, na.rm = TRUE),
            stringsAsFactors = FALSE
        )
    }

    rows[[diag_n + 1L]] <- data.frame(
        sigmoid_A = a_value,
        sigmoid_B = b_value,
        metric = "Fig2B_mean_spearman",
        label = "mean_cell_types",
        predicted_label = "mean_cell_types",
        n_pairs = n_pairs,
        value = mean(diag_values, na.rm = TRUE),
        weight_min = min(weight_vec, na.rm = TRUE),
        weight_median = median(weight_vec, na.rm = TRUE),
        weight_mean = mean(weight_vec, na.rm = TRUE),
        weight_max = max(weight_vec, na.rm = TRUE),
        stringsAsFactors = FALSE
    )

    do.call(rbind, rows)
}


############################################################
## 3. Load and prepare Fig. 2B benchmark inputs
############################################################

log_section("01. LOAD INPUTS")
require_file(count_file, "COUNT_ALL file")
require_file(candidate_file, "CONNS_ALL file")
require_file(type_ils_file, "inferloop_TYPE_ILS_MAT file")

count_all <- as_numeric_matrix(readRDS(count_file), "COUNT_ALL")
conns_all <- as_numeric_matrix(readRDS(candidate_file), "CONNS_ALL")
type_ils_mat <- as_numeric_matrix(readRDS(type_ils_file), "TYPE_ILS_MAT")
type_ils_mat <- standardize_type_ils_colnames(type_ils_mat)

if (ncol(count_all) < 6L) {
    stop("COUNT_ALL must contain at least six cell-type columns.")
}
count_non_all <- count_all[, seq_len(6L), drop = FALSE]
if (is.null(colnames(count_non_all))) {
    colnames(count_non_all) <- c("AS", "MG", "NE", "NI", "OD", "OP")[seq_len(ncol(count_non_all))]
}

if (nrow(type_ils_mat) != nrow(count_non_all)) {
    stop(
        "TYPE_ILS_MAT rows (", nrow(type_ils_mat),
        ") do not match COUNT_ALL rows (", nrow(count_non_all), ")."
    )
}
if (nrow(conns_all) != nrow(count_non_all)) {
    stop(
        "CONNS_ALL rows (", nrow(conns_all),
        ") do not match COUNT_ALL rows (", nrow(count_non_all), ")."
    )
}
if (ncol(type_ils_mat) < ncol(count_non_all)) {
    stop("TYPE_ILS_MAT must contain at least as many columns as COUNT_ALL cell types.")
}

common_cell_types <- intersect(colnames(count_non_all), colnames(type_ils_mat))
if (length(common_cell_types) >= 2L) {
    count_non_all <- count_non_all[, common_cell_types, drop = FALSE]
    type_ils_mat <- type_ils_mat[, common_cell_types, drop = FALSE]
} else {
    n_used_cols <- min(ncol(count_non_all), ncol(type_ils_mat))
    count_non_all <- count_non_all[, seq_len(n_used_cols), drop = FALSE]
    type_ils_mat <- type_ils_mat[, seq_len(n_used_cols), drop = FALSE]
    colnames(type_ils_mat) <- colnames(count_non_all)
    warning(
        "Could not match TYPE_ILS_MAT and COUNT_ALL column names; ",
        "falling back to column order as in the original Fig. 2B script."
    )
}

expected_fig2b_cell_types <- c("AS", "MG", "NE", "NI", "OD", "OP")
missing_fig2b_cell_types <- setdiff(expected_fig2b_cell_types, colnames(type_ils_mat))
if (length(missing_fig2b_cell_types) > 0L) {
    stop(
        "TYPE_ILS_MAT is missing expected Fig. 2B cell types after name standardization: ",
        paste(missing_fig2b_cell_types, collapse = ", "),
        ". Observed TYPE_ILS_MAT columns: ",
        paste(colnames(type_ils_mat), collapse = ", "),
        "."
    )
}
count_non_all <- count_non_all[, expected_fig2b_cell_types, drop = FALSE]
type_ils_mat <- type_ils_mat[, expected_fig2b_cell_types, drop = FALSE]

count_rpm <- apply(count_non_all, 2, norm_rpm)
count_rpm_s <- fast_row_scale(count_rpm, scale_max = 100)
count_rpm_s[is.na(count_rpm_s)] <- 0
colnames(count_rpm_s) <- colnames(count_non_all)

used_index <- which(rowSums(count_non_all, na.rm = TRUE) > 0)
if (length(used_index) < 3L) {
    stop("Fewer than three COUNT_ALL rows have non-zero cell-type signal.")
}

benchmark_count <- count_rpm_s[used_index, , drop = FALSE]
benchmark_lls <- type_ils_mat[used_index, , drop = FALSE]
gls <- as.numeric(conns_all[used_index, 1])

if (any(!is.finite(gls))) {
    stop("CONNS_ALL first column contains non-finite GLS values after USED_INDEX filtering.")
}

cat("TYPE_ILS_MAT file:", type_ils_file, "\n")
cat("COUNT_ALL file:", count_file, "\n")
cat("CONNS_ALL file:", candidate_file, "\n")
cat("Benchmark pairs with non-zero scHi-C signal:", length(used_index), "\n")
cat("Cell types:", paste(colnames(benchmark_count), collapse = ", "), "\n")


############################################################
## 4. Run A/B sensitivity
############################################################

log_section("02. RUN SIGMOID A/B SENSITIVITY")

grid <- expand.grid(
    sigmoid_A = a_grid,
    sigmoid_B = b_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
)

summary_list <- vector("list", nrow(grid))
cor_store <- vector("list", nrow(grid))
names(cor_store) <- paste0("A", grid$sigmoid_A, "_B", grid$sigmoid_B)

for (i in seq_len(nrow(grid))) {
    a_value <- grid$sigmoid_A[i]
    b_value <- grid$sigmoid_B[i]
    label <- paste0("A", a_value, "_B", b_value)
    cat("Grid:", label, "\n")

    weight <- sigmoid(gls, a = a_value, b = b_value)
    predicted_mat <- benchmark_lls * weight
    cor_mat <- suppressWarnings(cor(
        predicted_mat,
        benchmark_count,
        method = "spearman",
        use = "pairwise.complete.obs"
    ))

    summary_list[[i]] <- make_summary_rows(
        cor_mat = cor_mat,
        a_value = a_value,
        b_value = b_value,
        weight_vec = weight,
        n_pairs = length(used_index)
    )
    cor_store[[i]] <- cor_mat
}

summary_df <- do.call(rbind, summary_list)


############################################################
## 5. Save outputs
############################################################

log_section("03. SAVE OUTPUTS")

write.table(summary_df, summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(cor_store, cor_matrix_rds)

default_rows <- summary_df[
    summary_df$sigmoid_A == default_a &
        summary_df$sigmoid_B == default_b,
    ,
    drop = FALSE
]

sink(summary_txt)
cat("Reviewer 1 Comment 8 - Fig. 2B LLS sigmoid A/B sensitivity\n")
cat("Original reference: InferC-main/src/s01_scATAC_scHIC_frontal_cortex/step16_celltypeScore.R\n")
cat("TYPE_ILS_MAT file: ", type_ils_file, "\n", sep = "")
cat("COUNT_ALL file: ", count_file, "\n", sep = "")
cat("CONNS_ALL file: ", candidate_file, "\n", sep = "")
cat("A grid: ", paste(a_grid, collapse = ", "), "\n", sep = "")
cat("B grid: ", paste(b_grid, collapse = ", "), "\n", sep = "")
cat("Default A/B: ", default_a, " / ", default_b, "\n", sep = "")
cat("Benchmark pairs with non-zero scHi-C signal: ", length(used_index), "\n", sep = "")
cat("Cell types: ", paste(colnames(benchmark_count), collapse = ", "), "\n", sep = "")
cat("Note: Fig. 2B boxplot value 0.081 corresponds to mean(diag(COR2)) = 0.08056688 in the original InferC script.\n")
cat("Note: Fig. 1B/1D/1F GLS metrics are not included here because this script evaluates sigmoid-weighted LLS for Fig. 2B.\n")
if (nrow(default_rows) > 0L) {
    cat("\nDefault A/B rows:\n")
    print(default_rows, row.names = FALSE)
}
cat("\nMetric summary:\n")
print(summary_df, row.names = FALSE)
sink()

message("Finished LLS sigmoid A/B sensitivity.")
message("Summary TSV: ", summary_tsv)
message("Cor matrices RDS: ", cor_matrix_rds)
message("Summary TXT: ", summary_txt)
