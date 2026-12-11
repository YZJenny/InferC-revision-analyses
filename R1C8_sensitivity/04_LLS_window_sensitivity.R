############################################################
## 04_LLS_window_sensitivity.R
##
## Reviewer 1 - Comment 8
## Fig. 2B-style LLS benchmark sensitivity for candidate window.
##
## Purpose:
##   Evaluate whether the human frontal cortex Fig. 2B LLS benchmark
##   is robust to candidate peak-pair windows: 250 kb, 500 kb, 750 kb,
##   and 1 Mb.
##
## Fig. 2B metric:
##   For each window, compute or load window-specific unweighted LLS
##   by cell type, weight it by sigmoid(D), and correlate it with
##   experimental scHi-C contact signal:
##     COR <- cor(TYPE_ILS_MAT[USED_INDEX, ] * W,
##                COUNT_RPM_S[USED_INDEX, ], method = "spearman")
##   The reported LLS metric is diag(COR) for each cell type and
##   mean(diag(COR)) across cell types.
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/window_sensitivity/LLS
############################################################
library(Matrix)
.libPaths(c('/home/toolkit/local/lib64/R/library','/home/yanzijun/miniconda/envs/r4.2/lib/R/library'))
library(cicero)

suppressPackageStartupMessages({
    ## Base R only; InferC source is loaded only when LLS must be computed.
})


############################################################
## 1. Paths and parameters
############################################################

base_out_dir <- Sys.getenv(
    "R1C8_OUT_DIR",
    unset = "/home/yanzijun/ZF/scr/R1C8"
)

r_lib_paths_extra <- strsplit(
    Sys.getenv(
        "R_LIB_PATHS_EXTRA",
        unset = "/home/toolkit/local/lib64/R/library,/home/yanzijun/miniconda/envs/r4.2/lib/R/library"
    ),
    "[,;]"
)[[1]]
r_lib_paths_extra <- r_lib_paths_extra[nzchar(r_lib_paths_extra) & dir.exists(r_lib_paths_extra)]
if (length(r_lib_paths_extra) > 0L) {
    .libPaths(unique(c(r_lib_paths_extra, .libPaths())))
}

out_dir <- Sys.getenv(
    "R1C8_LLS_WINDOW_OUT_DIR",
    unset = file.path(base_out_dir, "window_sensitivity", "LLS")
)

frontal_dir <- Sys.getenv(
    "FRONTAL_CORTEX_DIR",
    unset = "/home/database/data/inferX/frontal_cortex/scATAC"
)

frontal_rds_dir <- Sys.getenv(
    "FRONTAL_CORTEX_RDS_DIR",
    unset = file.path(frontal_dir, "rds")
)

inferc_source <- Sys.getenv(
    "INFERC_SOURCE",
    unset = file.path(frontal_dir, "InferC.R")
)

agg_file <- Sys.getenv(
    "FRONTAL_AGG_RDS",
    unset = file.path(frontal_rds_dir, "s1_agg.rds")
)

cellbin_file <- Sys.getenv(
    "FRONTAL_CELLBIN_RDS",
    unset = file.path(frontal_rds_dir, "inferloop_CELLBIN.rds")
)

meta_file <- Sys.getenv(
    "FRONTAL_META_RDS",
    unset = file.path(frontal_dir, "scATAC_pbmc_meta.rds")
)

candidate_file <- Sys.getenv(
    "INFERC_CANDIDATE_FILE",
    unset = file.path(frontal_rds_dir, "CONNS_ALL.rds")
)

count_file <- Sys.getenv(
    "INFERC_COUNT_FILE",
    unset = file.path(frontal_rds_dir, "COUNT_ALL.rds")
)

default_type_ils_file <- Sys.getenv(
    "INFERC_DEFAULT_TYPE_ILS_RDS",
    unset = file.path(frontal_rds_dir, "inferloop_TYPE_ILS_MAT.rds")
)

conns_dir <- Sys.getenv(
    "WINDOW_CONNS_DIR",
    unset = file.path(out_dir, "window_conns")
)

lls_dir <- Sys.getenv("WINDOW_LLS_DIR", unset = out_dir)
type_ils_dir <- Sys.getenv("WINDOW_TYPE_ILS_DIR", unset = out_dir)

window_grid <- as.integer(strsplit(
    Sys.getenv("WINDOW_GRID", unset = "250000,500000,750000,1000000"),
    "[, ]+"
)[[1]])
window_grid <- window_grid[!is.na(window_grid) & window_grid > 0L]

default_window <- as.integer(Sys.getenv("DEFAULT_WINDOW", unset = "500000"))
default_a <- as.numeric(Sys.getenv("SIGMOID_DEFAULT_A", unset = "0.5"))
default_b <- as.numeric(Sys.getenv("SIGMOID_DEFAULT_B", unset = "10"))
fallback_distance_window <- Sys.getenv("FALLBACK_DISTANCE_WINDOW", unset = "0") == "1"
max_generated_pairs <- as.numeric(Sys.getenv("MAX_GENERATED_WINDOW_PAIRS", unset = "10000000"))
run_cicero_window <- Sys.getenv("RUN_CICERO_WINDOW", unset = "1") == "1"
genome_build <- Sys.getenv("GENOME_BUILD", unset = "hg19")
genome_df_file <- Sys.getenv("GENOME_DF_FILE", unset = "")
genome_df_source <- Sys.getenv("GENOME_DF_SOURCE", unset = "peaks")
cicero_cds_file <- Sys.getenv("CICERO_CDS_FILE", unset = "")
atac_mat_file <- Sys.getenv("ATAC_MAT_FILE", unset = "")
coords_file <- Sys.getenv("CICERO_COORDS_FILE", unset = "")
frontal_seurat_file <- Sys.getenv(
    "FRONTAL_SEURAT_RDS",
    unset = file.path(frontal_dir, "scATAC_pbmc.rds")
)
frontal_atac_assay <- Sys.getenv("FRONTAL_ATAC_ASSAY", unset = "macs2")
frontal_reduction <- Sys.getenv("FRONTAL_REDUCTION", unset = "umap")
sample_cells <- as.integer(Sys.getenv("WINDOW_SAMPLE_CELLS", unset = "5000"))
sample_num <- as.integer(Sys.getenv("CICERO_SAMPLE_NUM", unset = "100"))
k_value <- as.integer(Sys.getenv("CICERO_K", unset = "50"))
seed <- as.integer(Sys.getenv("R1C8_SEED", unset = "123"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(conns_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(lls_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(type_ils_dir, recursive = TRUE, showWarnings = FALSE)

summary_tsv <- file.path(out_dir, "04_LLS_window_sensitivity_summary.tsv")
loop_summary_tsv <- file.path(out_dir, "04_LLS_window_sensitivity_loop_summary.tsv")
cor_matrix_rds <- file.path(out_dir, "04_LLS_window_sensitivity_cor_matrices.rds")
summary_txt <- file.path(out_dir, "04_LLS_window_sensitivity_summary.txt")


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

read_required_rds <- function(path, label) {
    require_file(path, label)
    readRDS(path)
}

require_cicero_for_generation <- function() {
    if (!run_cicero_window) return(invisible(TRUE))
    if (!requireNamespace("cicero", quietly = TRUE)) {
        stop(
            "The R package 'cicero' is required to generate formal window-specific ",
            "frontal cortex Cicero candidate peak-pairs, but it is not installed. ",
            "Provide precomputed frontal cortex conns via WINDOW_CONNS_DIR, or use an ",
            "R environment with cicero. Distance fallback is available only for debugging ",
            "with FALLBACK_DISTANCE_WINDOW=1."
        )
    }
    invisible(TRUE)
}

normalize_to_hyphen <- function(x) {
    gsub("_", "-", as.character(x), fixed = TRUE)
}

canonical_pair <- function(pair_id) {
    pair_id <- as.character(pair_id)
    parts <- strsplit(pair_id, ".And.", fixed = TRUE)
    has_and <- lengths(parts) == 2L
    parts[!has_and] <- strsplit(pair_id[!has_and], "\\|")
    if (!all(lengths(parts) == 2L)) {
        stop("Could not parse pair IDs. Example: ", pair_id[which(lengths(parts) != 2L)[1]])
    }
    left <- normalize_to_hyphen(vapply(parts, `[`, character(1), 1))
    right <- normalize_to_hyphen(vapply(parts, `[`, character(1), 2))
    paste0(pmin(left, right), ".And.", pmax(left, right))
}

add_conns_rownames <- function(conns) {
    conns <- as.data.frame(conns, stringsAsFactors = FALSE)
    rn <- rownames(conns)
    default_rn <- is.null(rn) ||
        any(!nzchar(rn)) ||
        identical(rn, as.character(seq_len(nrow(conns))))

    parse_ok <- FALSE
    if (!default_rn) {
        parse_ok <- tryCatch({
            invisible(canonical_pair(rn))
            TRUE
        }, error = function(e) FALSE)
    }

    if (default_rn || !parse_ok) {
        rownames(conns) <- conns_pair_id(conns)
    }
    conns
}

is_bedpe_conns <- function(conns) {
    conns <- as.data.frame(conns, stringsAsFactors = FALSE)
    if (ncol(conns) < 6L) return(FALSE)
    first_two_are_peaks <- all(grepl(
        "^chr[^:_-]+[:_-][0-9]+[_-][0-9]+$",
        normalize_to_hyphen(c(as.character(conns[[1]][1]), as.character(conns[[2]][1])))
    ))
    if (first_two_are_peaks) return(FALSE)
    starts_ends <- suppressWarnings(as.integer(unlist(conns[, c(2, 3, 5, 6), drop = FALSE])))
    chr_cols <- as.character(c(conns[[1]][1], conns[[4]][1]))
    all(is.finite(starts_ends)) && all(grepl("^chr", chr_cols))
}

conns_pair_id <- function(conns) {
    conns <- as.data.frame(conns, stringsAsFactors = FALSE)
    if (is_bedpe_conns(conns)) {
        peak1 <- paste0(conns[[1]], "-", as.integer(conns[[2]]), "-", as.integer(conns[[3]]))
        peak2 <- paste0(conns[[4]], "-", as.integer(conns[[5]]), "-", as.integer(conns[[6]]))
        return(paste0(peak1, ".And.", peak2))
    }
    if (ncol(conns) < 2L) {
        stop("Conns object has invalid rownames and fewer than two columns.")
    }
    paste0(conns[[1]], ".And.", conns[[2]])
}

pair_ids_to_net <- function(pair_id) {
    pair_id <- canonical_pair(pair_id)
    parts <- strsplit(pair_id, ".And.", fixed = TRUE)
    net <- cbind(
        normalize_to_hyphen(vapply(parts, `[`, character(1), 1)),
        normalize_to_hyphen(vapply(parts, `[`, character(1), 2))
    )
    colnames(net) <- c("Peak1", "Peak2")
    net[!duplicated(paste0(net[, 1], ".And.", net[, 2])), , drop = FALSE]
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
    if (inherits(x, "Matrix")) x <- as.matrix(x)
    if (is.data.frame(x)) {
        keep <- vapply(x, is.numeric, logical(1))
        if (!any(keep)) stop(label, " has no numeric columns.")
        x <- as.matrix(x[, keep, drop = FALSE])
    }
    if (is.numeric(x) && is.null(dim(x))) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x)) {
        stop(label, " must be a matrix-like object. Class: ", paste(class(x), collapse = ", "))
    }
    storage.mode(x) <- "numeric"
    x
}

standardize_celltype <- function(x) {
    y <- as.character(x)
    y[y %in% c("Astro", "Astrocyte", "Astrocytes")] <- "AS"
    y[y %in% c("Microglia", "MG")] <- "MG"
    y[y %in% c("Neuron.Ex", "Neuron.Ex.Glu", "Neuron_Ex", "NeuronEx", "Excitatory", "NE")] <- "NE"
    y[y %in% c("Neuron.In", "Neuron.In.GABA", "Neuron_In", "NeuronIn", "Inhibitory", "NI")] <- "NI"
    y[y %in% c("ODC", "Oligodendrocyte", "Oligodendrocytes", "OD")] <- "OD"
    y[y %in% c("OPC", "OP")] <- "OP"
    y
}

candidate_conns_paths <- function(window) {
    c(
        if (window == default_window) candidate_file else NA_character_,
        file.path(conns_dir, paste0("ciceroFrame_conns_D_window", window, ".rds")),
        file.path(conns_dir, paste0("ciceroFrame_conns_D_", window, ".rds")),
        file.path(conns_dir, paste0("ciceroFrame_conns_D_within", window, ".rds")),
        file.path(frontal_rds_dir, paste0("ciceroFrame_conns_D_window", window, ".rds")),
        file.path(frontal_rds_dir, paste0("ciceroFrame_conns_D_", window, ".rds")),
        file.path(frontal_rds_dir, paste0("ciceroFrame_conns_D_within", window, ".rds")),
        if (window == default_window) file.path(conns_dir, "ciceroFrame_conns_D.rds") else NA_character_,
        if (window == default_window) file.path(frontal_rds_dir, "ciceroFrame_conns_D.rds") else NA_character_
    )
}

candidate_lls_paths <- function(window) {
    c(
        file.path(lls_dir, paste0("infercOut_window", window, ".rds")),
        file.path(lls_dir, paste0("infercOut_", window, ".rds")),
        file.path(lls_dir, paste0("LLS_window", window, ".rds")),
        if (window == default_window) file.path(lls_dir, "infercOut.rds") else NA_character_
    )
}

candidate_type_ils_paths <- function(window) {
    c(
        if (window == default_window) default_type_ils_file else NA_character_,
        file.path(type_ils_dir, paste0("TYPE_ILS_MAT_window", window, ".rds")),
        file.path(type_ils_dir, paste0("inferloop_TYPE_ILS_MAT_window", window, ".rds")),
        file.path(type_ils_dir, paste0("TYPE_ILS_MAT_", window, ".rds"))
    )
}

candidate_cicero_cds_paths <- function(window) {
    if (nzchar(cicero_cds_file)) return(cicero_cds_file)
    c(
        file.path(conns_dir, paste0("ciceroFrame_cicero_cds_window", window, ".rds")),
        file.path(conns_dir, paste0("ciceroFrame_cicero_cds_", window, ".rds")),
        if (window == default_window) file.path(frontal_rds_dir, "ciceroFrame_cicero_cds.rds") else NA_character_
    )
}

cicero_cds_output_path <- function(window) {
    if (nzchar(cicero_cds_file)) return(cicero_cds_file)
    file.path(conns_dir, paste0("ciceroFrame_cicero_cds_window", window, ".rds"))
}

generate_cicero_cds_for_window <- function(window, genome_df) {
    message("Generating frontal cortex Cicero CDS for window ", window, ".")
    require_file(inferc_source, "InferC source")
    source(inferc_source)

    input <- load_frontal_atac_and_coords()
    atac_mat <- input$atac_mat
    coords <- input$coords

    common_cells <- intersect(colnames(atac_mat), rownames(coords))
    if (length(common_cells) < 10L) {
        stop("Too few overlapping cells between frontal ATAC matrix and coordinates.")
    }
    set.seed(seed)
    n_cells <- min(sample_cells, length(common_cells))
    sampled_cells <- sample(common_cells, n_cells)
    indata <- atac_mat[, sampled_cells, drop = FALSE]
    used_coords <- coords[sampled_cells, , drop = FALSE]

    cicero_cds <- tryCatch(
        inferc.ciceroFrame_step01_prepareInput(
            indata = indata,
            used_coords = used_coords,
            genome.df = genome_df,
            k = k_value,
            window = window,
            sample_num = sample_num
        ),
        error = function(e) {
            stop(
                "Failed to prepare frontal cortex Cicero CDS for window ", window,
                ". Check ATAC matrix rownames, coordinate rows, and genome.df. ",
                "Original error: ", conditionMessage(e)
            )
        }
    )
    saveRDS(cicero_cds, cicero_cds_output_path(window))
    cicero_cds
}

run_cicero_step02 <- function(cicero_cds, genome_df, window) {
    require_file(inferc_source, "InferC source")
    source(inferc_source)
    inferc.ciceroFrame_step02_runUsedFuntion(
        cicero_cds = cicero_cds,
        genome.df = genome_df,
        window = window,
        sample_num = sample_num,
        used_function = inferc.rowCalD
    )
}

assert_formal_conns <- function(conns, source, window) {
    if (fallback_distance_window) return(invisible(TRUE))
    score <- extract_d_score(conns)
    if (length(score) > 0L && all(is.finite(score)) && length(unique(score)) == 1L &&
        unique(score) == 1) {
        stop(
            "Conns for window ", window, " from ", source,
            " has a constant score of 1, which looks like a distance-based debug ",
            "fallback rather than Cicero/InferC D scores."
        )
    }
    invisible(TRUE)
}

extract_d_score <- function(conns) {
    conns <- as.data.frame(conns, stringsAsFactors = FALSE)
    if ("D" %in% colnames(conns)) return(as.numeric(conns$D))
    if (is_bedpe_conns(conns)) {
        numeric_after_bedpe <- which(vapply(conns, is.numeric, logical(1)) & seq_along(conns) > 6L)
        if (length(numeric_after_bedpe) > 0L) return(as.numeric(conns[[numeric_after_bedpe[1]]]))
        if (ncol(conns) >= 7L) return(suppressWarnings(as.numeric(conns[[7]])))
        stop("BEDPE-style conns has no score column after the first six coordinate columns.")
    }
    numeric_cols <- which(vapply(conns, is.numeric, logical(1)))
    first_two_are_peaks <- ncol(conns) >= 2L && all(grepl(
        "^chr[^:_-]+[:_-][0-9]+[_-][0-9]+$",
        normalize_to_hyphen(c(as.character(conns[[1]][1]), as.character(conns[[2]][1])))
    ))
    if (first_two_are_peaks && ncol(conns) >= 3L && 3L %in% numeric_cols) {
        return(as.numeric(conns[[3]]))
    }
    if (length(numeric_cols) > 0L) return(as.numeric(conns[[numeric_cols[1]]]))
    stop("Could not identify a numeric D/GLS score column in conns.")
}

parse_peak_coords <- function(x) {
    x <- normalize_to_hyphen(as.character(x))
    m <- regexec("^(chr[^:_-]+)[:_-]([0-9]+)[_-]([0-9]+)$", x)
    z <- regmatches(x, m)
    ok <- lengths(z) == 4L
    if (!all(ok)) {
        stop("Could not parse peak coordinates. Example: ", x[which(!ok)[1]])
    }
    data.frame(
        peak = x,
        chr = vapply(z, `[`, character(1), 2),
        start = as.integer(vapply(z, `[`, character(1), 3)),
        end = as.integer(vapply(z, `[`, character(1), 4)),
        stringsAsFactors = FALSE
    )
}

build_genome_df_from_peak_names <- function(peak_names, pad_bp = 1000000L) {
    peaks <- parse_peak_coords(peak_names)
    genome_df <- aggregate(
        peaks$end,
        by = list(chr = peaks$chr),
        FUN = max,
        na.rm = TRUE
    )
    colnames(genome_df) <- c("chr", "length")
    genome_df$length <- as.integer(genome_df$length + pad_bp)
    chr_num <- suppressWarnings(as.integer(sub("^chr", "", genome_df$chr)))
    genome_df[order(is.na(chr_num), chr_num, genome_df$chr), , drop = FALSE]
}

load_frontal_atac_and_coords <- function() {
    if (nzchar(atac_mat_file) && nzchar(coords_file)) {
        atac_mat <- read_required_rds(atac_mat_file, "ATAC_MAT_FILE")
        coords <- read_required_rds(coords_file, "CICERO_COORDS_FILE")
        return(list(atac_mat = atac_mat, coords = coords, source = "ATAC_MAT_FILE/CICERO_COORDS_FILE"))
    }

    require_file(frontal_seurat_file, "FRONTAL_SEURAT_RDS")
    if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop(
            "Seurat is required to read FRONTAL_SEURAT_RDS when ATAC_MAT_FILE and ",
            "CICERO_COORDS_FILE are not provided. Provide those two RDS files directly ",
            "or run in an R environment with Seurat."
        )
    }
    pbmc <- readRDS(frontal_seurat_file)
    if (!frontal_atac_assay %in% names(pbmc@assays)) {
        stop(
            "Assay ", frontal_atac_assay, " not found in FRONTAL_SEURAT_RDS. ",
            "Available assays: ", paste(names(pbmc@assays), collapse = ", ")
        )
    }
    if (!frontal_reduction %in% names(pbmc@reductions)) {
        stop(
            "Reduction ", frontal_reduction, " not found in FRONTAL_SEURAT_RDS. ",
            "Available reductions: ", paste(names(pbmc@reductions), collapse = ", ")
        )
    }
    atac_mat <- as.matrix(pbmc[[frontal_atac_assay]]@data)
    coords <- pbmc@reductions[[frontal_reduction]]@cell.embeddings
    list(atac_mat = atac_mat, coords = coords, source = frontal_seurat_file)
}

get_peak_names_for_genome_df <- function() {
    candidates <- list()
    if (nzchar(atac_mat_file) && file.exists(atac_mat_file)) {
        candidates$atac_mat <- rownames(readRDS(atac_mat_file))
    }
    if (file.exists(agg_file)) {
        agg_obj <- readRDS(agg_file)
        candidates$agg <- rownames(load_agg_matrix(agg_obj))
    }
    if (length(candidates) == 0L && file.exists(frontal_seurat_file)) {
        fc <- load_frontal_atac_and_coords()
        candidates$seurat_atac <- rownames(fc$atac_mat)
    }

    for (source_name in names(candidates)) {
        peak_names <- candidates[[source_name]]
        if (length(peak_names) == 0L || is.null(peak_names)) next
        ok <- tryCatch({
            invisible(parse_peak_coords(peak_names))
            TRUE
        }, error = function(e) {
            message("Cannot use ", source_name, " peak names for genome.df: ", conditionMessage(e))
            FALSE
        })
        if (ok) {
            message("Using ", source_name, " peak names to build genome.df.")
            return(peak_names)
        }
    }
    stop("Could not find parsable peak names to build genome.df.")
}

get_genome_df <- function() {
    if (nzchar(genome_df_file)) {
        require_file(genome_df_file, "GENOME_DF_FILE")
        if (grepl("\\.rds$", genome_df_file, ignore.case = TRUE)) return(readRDS(genome_df_file))
        return(read.delim(genome_df_file, stringsAsFactors = FALSE, check.names = FALSE))
    }
    if (genome_df_source == "peaks") {
        return(build_genome_df_from_peak_names(get_peak_names_for_genome_df()))
    }
    require_file(inferc_source, "InferC source")
    source(inferc_source)
    if (genome_build == "hg19") return(inferloop.getGenomeDF.hg19())
    if (genome_build == "hg38") return(inferloop.getGenomeDF.hg38())
    stop("Unsupported GENOME_BUILD: ", genome_build, ".")
}

shift_peak_start <- function(x, offset) {
    x <- normalize_to_hyphen(as.character(x))
    m <- regexec("^(chr[^:_-]+)[:_-]([0-9]+)[_-]([0-9]+)$", x)
    z <- regmatches(x, m)
    ok <- lengths(z) == 4L
    out <- x
    if (any(ok)) {
        shifted_start <- as.integer(vapply(z[ok], `[`, character(1), 3)) + offset
        out[ok] <- paste0(
            vapply(z[ok], `[`, character(1), 2),
            "-",
            shifted_start,
            "-",
            vapply(z[ok], `[`, character(1), 4)
        )
    }
    out
}

peak_universe_from_benchmark <- function(candidate) {
    pair_id <- rownames(add_conns_rownames(candidate))
    pair_id <- canonical_pair(pair_id)
    parts <- strsplit(pair_id, ".And.", fixed = TRUE)
    unique(c(
        vapply(parts, `[`, character(1), 1),
        vapply(parts, `[`, character(1), 2)
    ))
}

generate_window_conns <- function(window, candidate) {
    message("Generating distance-based DEBUG candidate pairs for window ", window, ".")
    peaks <- parse_peak_coords(peak_universe_from_benchmark(candidate))
    peaks <- peaks[order(peaks$chr, peaks$start, peaks$end), , drop = FALSE]

    out <- list()
    total_pairs <- 0
    for (chr in unique(peaks$chr)) {
        chr_peaks <- peaks[peaks$chr == chr, , drop = FALSE]
        n <- nrow(chr_peaks)
        if (n < 2L) next
        for (i in seq_len(n - 1L)) {
            j <- i + 1L
            while (j <= n && chr_peaks$start[j] - chr_peaks$start[i] <= window) {
                j <- j + 1L
            }
            last <- j - 1L
            if (last > i) {
                idx <- (i + 1L):last
                total_pairs <- total_pairs + length(idx)
                if (total_pairs > max_generated_pairs) {
                    stop("Generated pair count exceeded MAX_GENERATED_WINDOW_PAIRS=", max_generated_pairs)
                }
                out[[length(out) + 1L]] <- data.frame(
                    peak1 = chr_peaks$peak[i],
                    peak2 = chr_peaks$peak[idx],
                    D = 1,
                    stringsAsFactors = FALSE
                )
            }
        }
    }
    if (length(out) == 0L) stop("No candidate pairs were generated for window ", window, ".")
    conns <- do.call(rbind, out)
    rownames(conns) <- paste0(conns$peak1, ".And.", conns$peak2)
    conns
}

load_agg_object <- function() {
    require_file(agg_file, "Frontal cortex aggregate matrix RDS")
    readRDS(agg_file)
}

load_agg_matrix <- function(agg_obj = NULL) {
    if (is.null(agg_obj)) agg_obj <- load_agg_object()
    if (is.list(agg_obj) && "agg" %in% names(agg_obj)) return(agg_obj$agg)
    as.matrix(agg_obj)
}

subset_agg_by_net_peaks <- function(agg_mat, peak_used) {
    agg_peak_id <- normalize_to_hyphen(rownames(agg_mat))
    peak_used <- normalize_to_hyphen(peak_used)
    policy <- choose_peak_coordinate_policy(peak_used, agg_peak_id)
    best_peak_used <- apply_peak_coordinate_policy(peak_used, policy$name)
    idx <- match(best_peak_used, agg_peak_id)
    idx <- unique(idx[!is.na(idx)])
    if (length(idx) == 0L) {
        stop(
            "No aggregate-matrix rows matched candidate peaks. ",
            "Tried coordinate policies: ",
            paste(names(policy$match_counts), policy$match_counts, sep = "=", collapse = ", "),
            ". Example candidate peaks: ",
            paste(head(peak_used, 5L), collapse = ", "),
            ". Example aggregate peaks: ",
            paste(head(agg_peak_id, 5L), collapse = ", "),
            "."
        )
    }
    message("Using aggregate peak coordinate policy: ", policy$name,
        " (matched ", length(idx), " peaks).")
    mat <- agg_mat[idx, , drop = FALSE]
    rownames(mat) <- agg_peak_id[idx]
    list(mat = mat, policy = policy$name)
}

apply_peak_coordinate_policy <- function(x, policy) {
    if (policy == "original") return(normalize_to_hyphen(x))
    if (policy == "start_plus_1") return(shift_peak_start(x, 1L))
    if (policy == "start_minus_1") return(shift_peak_start(x, -1L))
    stop("Unsupported coordinate policy: ", policy)
}

choose_peak_coordinate_policy <- function(peak_used, agg_peak_id) {
    candidates <- list(
        original = normalize_to_hyphen(peak_used),
        start_plus_1 = shift_peak_start(peak_used, 1L),
        start_minus_1 = shift_peak_start(peak_used, -1L)
    )
    match_counts <- vapply(candidates, function(x) {
        sum(!is.na(match(x, agg_peak_id)))
    }, numeric(1))
    list(
        name = names(which.max(match_counts)),
        match_counts = match_counts
    )
}

load_conns_for_window <- function(window) {
    conns_paths <- candidate_conns_paths(window)
    conns_paths <- conns_paths[!is.na(conns_paths)]
    conns_hits <- conns_paths[file.exists(conns_paths)]
    for (hit in conns_hits) {
        candidate_conns <- readRDS(hit)
        ok <- tryCatch({
            assert_formal_conns(candidate_conns, hit, window)
            conns_with_rownames <- add_conns_rownames(candidate_conns)
            assert_conns_overlap_frontal_peaks(conns_with_rownames, hit, window)
            TRUE
        }, error = function(e) {
            warning("Skipping conns for window ", window, " from ", hit, ": ", conditionMessage(e), call. = FALSE)
            FALSE
        })
        if (ok) {
            return(list(conns = conns_with_rownames, source = hit))
        }
    }

    if (!run_cicero_window && !fallback_distance_window) {
        stop(
            "No formal Cicero/InferC conns RDS found for window ", window,
            ". Provide frontal cortex WINDOW_CONNS_DIR, or set RUN_CICERO_WINDOW=1 ",
            "to generate window-specific conns. Distance fallback is available only ",
            "for debugging with FALLBACK_DISTANCE_WINDOW=1."
        )
    }

    if (!run_cicero_window && fallback_distance_window) {
        require_file(candidate_file, "InferC candidate-pair universe")
        conns <- generate_window_conns(window, readRDS(candidate_file))
        conns_hit <- file.path(conns_dir, paste0("distance_conns_D_window", window, ".rds"))
        saveRDS(conns, conns_hit)
        return(list(conns = add_conns_rownames(conns), source = conns_hit))
    }

    require_cicero_for_generation()
    genome_df <- get_genome_df()
    cds_paths <- candidate_cicero_cds_paths(window)
    cds_paths <- cds_paths[!is.na(cds_paths)]
    cds_hit <- cds_paths[file.exists(cds_paths)][1]

    using_cached_cds <- !is.na(cds_hit)
    if (using_cached_cds) {
        message("Using existing frontal cortex Cicero CDS for window ", window, ": ", cds_hit)
        cicero_cds <- readRDS(cds_hit)
    } else {
        cicero_cds <- generate_cicero_cds_for_window(window, genome_df)
    }

    conns <- tryCatch(
        run_cicero_step02(cicero_cds, genome_df, window),
        error = function(e) {
            if (using_cached_cds) {
                warning(
                    "Cached frontal cortex Cicero CDS failed for window ", window,
                    "; regenerating CDS once. Cached CDS: ", cds_hit,
                    ". Original error: ", conditionMessage(e),
                    call. = FALSE
                )
                fresh_cds <- generate_cicero_cds_for_window(window, genome_df)
                return(run_cicero_step02(fresh_cds, genome_df, window))
            }
            stop(
                "Failed to generate frontal cortex conns for window ", window,
                ". Provide precomputed frontal cortex WINDOW_CONNS_DIR or check Cicero inputs. ",
                "Original error: ", conditionMessage(e)
            )
        }
    )

    if (is.null(conns) || nrow(conns) == 0L) {
        if (!fallback_distance_window) {
            stop(
                "Generated frontal cortex conns for window ", window,
                " has zero rows. Check CICERO coordinates, genome.df, and window-specific CDS."
            )
        }
        require_file(candidate_file, "InferC candidate-pair universe")
        conns <- generate_window_conns(window, readRDS(candidate_file))
        conns_hit <- file.path(conns_dir, paste0("distance_conns_D_window", window, ".rds"))
        saveRDS(conns, conns_hit)
        return(list(conns = add_conns_rownames(conns), source = conns_hit))
    }

    out_file <- file.path(conns_dir, paste0("ciceroFrame_conns_D_window", window, ".rds"))
    saveRDS(conns, out_file)
    conns <- add_conns_rownames(conns)
    assert_conns_overlap_frontal_peaks(conns, out_file, window)
    list(conns = conns, source = out_file)
}

assert_conns_overlap_frontal_peaks <- function(conns, source, window) {
    agg_mat <- load_agg_matrix()
    agg_peak_id <- normalize_to_hyphen(rownames(agg_mat))
    pair_id <- canonical_pair(rownames(conns))
    net <- pair_ids_to_net(pair_id)
    peak_used <- unique(c(net[, 1], net[, 2]))
    policy <- choose_peak_coordinate_policy(peak_used, agg_peak_id)
    if (max(policy$match_counts) == 0L) {
        stop(
            "Conns do not overlap the frontal cortex aggregate peak universe. ",
            "This usually means WINDOW_CONNS_DIR points to conns generated for another dataset ",
            "(for example the humanBrainDev devscore run). Source: ", source,
            ". Tried coordinate policies: ",
            paste(names(policy$match_counts), policy$match_counts, sep = "=", collapse = ", "),
            "."
        )
    }
    invisible(TRUE)
}

load_or_calculate_lls <- function(window, conns) {
    lls_paths <- candidate_lls_paths(window)
    lls_paths <- lls_paths[!is.na(lls_paths)]
    lls_hit <- lls_paths[file.exists(lls_paths)][1]
    if (!is.na(lls_hit)) {
        cat("Using precomputed LLS for window", window, ":", lls_hit, "\n")
        return(list(out = readRDS(lls_hit), source = lls_hit))
    }

    require_file(inferc_source, "InferC source")
    source(inferc_source)

    net <- pair_ids_to_net(rownames(conns))
    agg_obj <- load_agg_object()
    agg_mat <- load_agg_matrix(agg_obj)
    peak_used <- unique(c(net[, 1], net[, 2]))
    matched_agg <- subset_agg_by_net_peaks(agg_mat, peak_used)
    mat <- matched_agg$mat
    if (matched_agg$policy != "original") {
        net[, 1] <- apply_peak_coordinate_policy(net[, 1], matched_agg$policy)
        net[, 2] <- apply_peak_coordinate_policy(net[, 2], matched_agg$policy)
    }
    inferc_out <- inferc.calLoopScore(mat, net)

    out_file <- file.path(lls_dir, paste0("infercOut_window", window, ".rds"))
    saveRDS(inferc_out, out_file)
    list(out = inferc_out, source = out_file)
}

load_meta_type <- function() {
    require_file(meta_file, "frontal cortex metadata RDS")
    meta <- readRDS(meta_file)
    if (is.data.frame(meta)) {
        type_col <- intersect(c("type", "cell.type", "cell_type", "CellType"), colnames(meta))[1]
        if (is.na(type_col)) stop("Could not find a cell-type column in FRONTAL_META_RDS.")
        type <- as.character(meta[[type_col]])
        names(type) <- rownames(meta)
        return(type)
    }
    if (is.atomic(meta) && !is.null(names(meta))) {
        return(as.character(meta))
    }
    stop("Unsupported metadata object for cell-type extraction.")
}

derive_bin_type_tag <- function(n_bins, lls_colnames = NULL) {
    if (n_bins == 6L && !is.null(lls_colnames)) {
        direct <- standardize_celltype(lls_colnames)
        if (all(direct %in% c("AS", "MG", "NE", "NI", "OD", "OP"))) return(direct)
    }

    clst <- NULL
    if (file.exists(cellbin_file)) {
        cellbin <- readRDS(cellbin_file)
        if (is.list(cellbin) && "clst" %in% names(cellbin)) clst <- cellbin$clst
    }
    if (is.null(clst) && file.exists(agg_file)) {
        agg <- readRDS(agg_file)
        if (is.list(agg) && "clst" %in% names(agg)) clst <- agg$clst
    }
    if (is.null(clst)) {
        stop("Could not find bin cluster labels in FRONTAL_CELLBIN_RDS or FRONTAL_AGG_RDS.")
    }

    type <- load_meta_type()
    common_cells <- intersect(names(clst), names(type))
    if (length(common_cells) == 0L) {
        stop("No overlapping cell names between cluster labels and metadata type labels.")
    }
    tab <- table(standardize_celltype(type[common_cells]), clst[common_cells])
    tab <- tab[rownames(tab) %in% c("AS", "MG", "NE", "NI", "OD", "OP"), , drop = FALSE]
    if (nrow(tab) == 0L) stop("No expected frontal cortex cell types found in metadata.")
    tag <- rownames(tab)[apply(tab, 2, which.max)]
    names(tag) <- colnames(tab)

    if (!is.null(lls_colnames)) {
        idx <- match(lls_colnames, names(tag))
        if (sum(!is.na(idx)) >= 2L) return(tag[idx])
    }
    if (length(tag) != n_bins) {
        stop("Derived ", length(tag), " bin labels, but LLS matrix has ", n_bins, " columns.")
    }
    unname(tag)
}

aggregate_lls_to_type <- function(lls_mat, tag, target_cell_types) {
    tag <- standardize_celltype(tag)
    out <- sapply(target_cell_types, function(ct) {
        idx <- which(tag == ct)
        if (length(idx) == 0L) return(rep(NA_real_, nrow(lls_mat)))
        rowMeans(lls_mat[, idx, drop = FALSE], na.rm = TRUE)
    })
    out <- as.matrix(out)
    rownames(out) <- rownames(lls_mat)
    colnames(out) <- target_cell_types
    out
}

load_or_calculate_type_ils <- function(window, inferc_out) {
    type_paths <- candidate_type_ils_paths(window)
    type_paths <- type_paths[!is.na(type_paths)]
    type_hit <- type_paths[file.exists(type_paths)][1]
    if (!is.na(type_hit)) {
        cat("Using precomputed TYPE_ILS_MAT for window", window, ":", type_hit, "\n")
        type_mat <- as_numeric_matrix(readRDS(type_hit), "TYPE_ILS_MAT")
        colnames(type_mat) <- standardize_celltype(colnames(type_mat))
        return(list(type_ils_mat = type_mat, source = type_hit))
    }

    lls_element <- if ("ori.lls" %in% names(inferc_out)) "ori.lls" else if ("lls" %in% names(inferc_out)) "lls" else NA_character_
    if (is.na(lls_element)) stop("InferC LLS output lacks ori.lls/lls matrix.")
    lls_mat <- as_numeric_matrix(inferc_out[[lls_element]], lls_element)
    tag <- derive_bin_type_tag(ncol(lls_mat), colnames(lls_mat))
    type_mat <- aggregate_lls_to_type(lls_mat, tag, c("AS", "MG", "NE", "NI", "OD", "OP"))

    out_file <- file.path(type_ils_dir, paste0("TYPE_ILS_MAT_window", window, ".rds"))
    saveRDS(type_mat, out_file)
    list(type_ils_mat = type_mat, source = out_file)
}

make_summary_rows <- function(window, cor_mat, n_pairs, conns_source, lls_source, type_source) {
    diag_n <- min(nrow(cor_mat), ncol(cor_mat))
    diag_values <- diag(cor_mat)[seq_len(diag_n)]
    labels <- colnames(cor_mat)[seq_len(diag_n)]
    pred_labels <- rownames(cor_mat)[seq_len(diag_n)]

    rows <- vector("list", diag_n + 1L)
    for (i in seq_len(diag_n)) {
        rows[[i]] <- data.frame(
            window_bp = window,
            metric = "Fig2B_celltype_spearman",
            label = labels[i],
            predicted_label = pred_labels[i],
            n_pairs = n_pairs,
            value = diag_values[i],
            conns_source = conns_source,
            lls_source = lls_source,
            type_ils_source = type_source,
            stringsAsFactors = FALSE
        )
    }
    rows[[diag_n + 1L]] <- data.frame(
        window_bp = window,
        metric = "Fig2B_mean_spearman",
        label = "mean_cell_types",
        predicted_label = "mean_cell_types",
        n_pairs = n_pairs,
        value = mean(diag_values, na.rm = TRUE),
        conns_source = conns_source,
        lls_source = lls_source,
        type_ils_source = type_source,
        stringsAsFactors = FALSE
    )
    do.call(rbind, rows)
}


############################################################
## 3. Prepare Fig. 2B benchmark
############################################################

log_section("01. PREPARE FIG. 2B BENCHMARK")

require_file(candidate_file, "InferC candidate-pair universe")
require_file(count_file, "COUNT_ALL file")

candidate <- add_conns_rownames(readRDS(candidate_file))
count_all <- as_numeric_matrix(readRDS(count_file), "COUNT_ALL")
if (ncol(count_all) < 6L) stop("COUNT_ALL must contain at least six cell-type columns.")
count_non_all <- count_all[, seq_len(6L), drop = FALSE]
if (is.null(colnames(count_non_all))) colnames(count_non_all) <- c("AS", "MG", "NE", "NI", "OD", "OP")
colnames(count_non_all) <- standardize_celltype(colnames(count_non_all))

count_rpm_direct <- apply(count_non_all, 2, norm_rpm)
count_rpm_s_direct <- fast_row_scale(count_rpm_direct, scale_max = 100)
count_rpm_s_direct[is.na(count_rpm_s_direct)] <- 0
colnames(count_rpm_s_direct) <- colnames(count_non_all)

benchmark <- data.frame(
    pair_id = canonical_pair(rownames(candidate)),
    count_non_all,
    check.names = FALSE,
    stringsAsFactors = FALSE
)
benchmark <- aggregate(
    . ~ pair_id,
    data = benchmark,
    FUN = function(x) max(as.numeric(x), na.rm = TRUE)
)

count_cols <- setdiff(colnames(benchmark), "pair_id")
count_rpm <- apply(benchmark[, count_cols, drop = FALSE], 2, norm_rpm)
count_rpm_s <- fast_row_scale(count_rpm, scale_max = 100)
count_rpm_s[is.na(count_rpm_s)] <- 0
colnames(count_rpm_s) <- count_cols
rownames(count_rpm_s) <- benchmark$pair_id

cat("Benchmark pairs:", nrow(benchmark), "\n")
cat("Row-aligned Fig. 2B pairs:", nrow(count_non_all), "\n")
cat("Cell types:", paste(count_cols, collapse = ", "), "\n")


############################################################
## 4. Run window sensitivity
############################################################

log_section("02. RUN WINDOW SENSITIVITY")

summary_list <- list()
loop_summary <- list()
cor_store <- list()

for (window in window_grid) {
    cat("Window:", window, "\n")

    conns_result <- load_conns_for_window(window)
    conns <- conns_result$conns
    pair_id <- canonical_pair(rownames(conns))
    d_score <- extract_d_score(conns)
    if (length(d_score) != length(pair_id)) {
        stop("D score length does not match conns rows for window ", window, ".")
    }

    if (window == default_window && file.exists(default_type_ils_file)) {
        lls_result <- list(out = list(), source = "not_used_for_row_aligned_default_Fig2B")
    } else {
        lls_result <- load_or_calculate_lls(window, conns)
    }
    type_result <- load_or_calculate_type_ils(window, lls_result$out)
    type_ils <- type_result$type_ils_mat
    if (is.null(rownames(type_ils))) stop("TYPE_ILS_MAT for window ", window, " must have pair rownames.")

    use_row_aligned_default <- window == default_window &&
        normalizePath(conns_result$source, mustWork = FALSE) == normalizePath(candidate_file, mustWork = FALSE) &&
        nrow(type_ils) == nrow(count_non_all) &&
        length(d_score) >= nrow(count_non_all)

    if (use_row_aligned_default) {
        missing_cols <- setdiff(count_cols, colnames(type_ils))
        if (length(missing_cols) > 0L) {
            stop(
                "Default TYPE_ILS_MAT lacks expected Fig. 2B cell-type columns: ",
                paste(missing_cols, collapse = ", ")
            )
        }
        mapped_type_ils <- type_ils[, count_cols, drop = FALSE]
        mapped_count <- count_rpm_s_direct[, count_cols, drop = FALSE]
        mapped_d <- d_score[seq_len(nrow(count_non_all))]
        used <- rowSums(count_non_all[, count_cols, drop = FALSE], na.rm = TRUE) > 0 & is.finite(mapped_d)
        mapped_pairs <- nrow(mapped_type_ils)
    } else {
        type_pair_id <- canonical_pair(rownames(type_ils))
        keep <- match(type_pair_id, benchmark$pair_id)
        has_count <- !is.na(keep)
        if (!any(has_count)) {
            stop("No TYPE_ILS_MAT rows mapped to COUNT_ALL benchmark pairs for window ", window, ".")
        }

        mapped_type_ils <- type_ils[has_count, count_cols, drop = FALSE]
        mapped_count <- count_rpm_s[benchmark$pair_id[keep[has_count]], count_cols, drop = FALSE]
        mapped_d <- d_score[match(type_pair_id[has_count], pair_id)]
        used <- rowSums(mapped_count, na.rm = TRUE) > 0 & is.finite(mapped_d)
        mapped_pairs <- sum(has_count)
    }
    if (sum(used) < 3L) {
        stop("Fewer than three mapped rows with non-zero scHi-C signal for window ", window, ".")
    }

    weight <- sigmoid(mapped_d[used], a = default_a, b = default_b)
    predicted_mat <- mapped_type_ils[used, , drop = FALSE] * weight
    cor_mat <- suppressWarnings(cor(
        predicted_mat,
        mapped_count[used, , drop = FALSE],
        method = "spearman",
        use = "pairwise.complete.obs"
    ))

    summary_list[[length(summary_list) + 1L]] <- make_summary_rows(
        window = window,
        cor_mat = cor_mat,
        n_pairs = sum(used),
        conns_source = conns_result$source,
        lls_source = lls_result$source,
        type_source = type_result$source
    )
    cor_store[[paste0("window", window)]] <- cor_mat

    loop_summary[[length(loop_summary) + 1L]] <- data.frame(
        window_bp = window,
        conns_source = conns_result$source,
        lls_source = lls_result$source,
        type_ils_source = type_result$source,
        conns_rows = nrow(conns),
        type_ils_rows = nrow(type_ils),
        mapped_pairs = mapped_pairs,
        evaluated_pairs = sum(used),
        stringsAsFactors = FALSE
    )
}

summary_df <- do.call(rbind, summary_list)
loop_df <- do.call(rbind, loop_summary)


############################################################
## 5. Save outputs
############################################################

log_section("03. SAVE OUTPUTS")

write.table(summary_df, summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loop_df, loop_summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(cor_store, cor_matrix_rds)

sink(summary_txt)
cat("Reviewer 1 Comment 8 - Fig. 2B LLS window sensitivity\n")
cat("Candidate file: ", candidate_file, "\n", sep = "")
cat("COUNT_ALL file: ", count_file, "\n", sep = "")
cat("Aggregate matrix file: ", agg_file, "\n", sep = "")
cat("Cell-bin file: ", cellbin_file, "\n", sep = "")
cat("Metadata file: ", meta_file, "\n", sep = "")
cat("Windows tested: ", paste(window_grid, collapse = ", "), "\n", sep = "")
cat("Sigmoid A/B: ", default_a, " / ", default_b, "\n", sep = "")
cat("FALLBACK_DISTANCE_WINDOW: ", fallback_distance_window, "\n", sep = "")
if (fallback_distance_window) {
    cat("WARNING: distance-based fallback is enabled for debugging and should not be used as formal results.\n")
}
cat("Metric: Fig2B_celltype_spearman and Fig2B_mean_spearman from diag(cor(TYPE_ILS_MAT * sigmoid(D), scHi-C signal)).\n")
cat("\nLoop summary:\n")
print(loop_df, row.names = FALSE)
cat("\nMetric summary:\n")
print(summary_df, row.names = FALSE)
sink()

message("Finished Fig. 2B LLS window sensitivity.")
message("Summary TSV: ", summary_tsv)
message("Loop summary TSV: ", loop_summary_tsv)
message("Cor matrices RDS: ", cor_matrix_rds)
message("Summary TXT: ", summary_txt)
