############################################################
## 05_devscore_window_sensitivity.R
##
## Reviewer 1 - Comment 8
## Candidate peak-pair window sensitivity.
##
## Purpose:
##   Evaluate developmental-score stability under alternative
##   CiceroFrame candidate-pair windows: 250 kb, 500 kb, 750 kb,
##   and 1 Mb.
##   The reported spearman_age is -Spearman(score, age), so positive
##   values match the direction used in the manuscript text.
##
## Workflow:
##   1. For each window, read a precomputed conns RDS if available.
##   2. If missing, generate conns with the official InferC
##      CiceroFrame functions unless RUN_CICERO_WINDOW=0 is set.
##   3. Apply the same developmental-score selection and scoring
##      logic as the top-N sensitivity script.
##
## Notes on original InferC implementation:
##   - InferC.R::generate_ciceroFrame_models(..., window = 5e+05)
##   - InferC.R::inferc.ciceroFrame(..., window = 5e+05)
##   - InferC.R::inferc.ciceroFrame_step02_runUsedFuntion(..., window, ...)
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/window_sensitivity
############################################################
library(Matrix)
.libPaths(c('/home/toolkit/local/lib64/R/library','/home/yanzijun/miniconda/envs/r4.2/lib/R/library'))
library(cicero)

suppressPackageStartupMessages({
    library(stringr)
})


############################################################
## 1. Paths and parameters
############################################################

input_dir <- Sys.getenv(
    "R1C8_DEVSCORE_INPUT_DIR",
    unset = "/home/database/data/inferX/humanBrainDev/scMulti"
)

rds_dir <- file.path(input_dir, "rds")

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
    "R1C8_WINDOW_OUT_DIR",
    unset = file.path(base_out_dir, "window_sensitivity")
)

inferc_source <- Sys.getenv(
    "INFERC_SOURCE",
    unset = "/home/database/data/inferX/frontal_cortex/scATAC/InferC.R"
)

window_grid <- as.integer(strsplit(
    Sys.getenv("WINDOW_GRID", unset = "250000,500000,750000,1000000"),
    "[, ]+"
)[[1]])
window_grid <- window_grid[!is.na(window_grid) & window_grid > 0L]

target_unique_loops <- as.integer(Sys.getenv("SELECT_UNIQUE_LOOPS", unset = "100000"))
start_records <- as.integer(Sys.getenv("SELECT_RECORDS", unset = "200000"))
record_step_multiplier <- as.numeric(Sys.getenv("TOP_RECORD_STEP_MULTIPLIER", unset = "1.5"))
run_cicero_window <- Sys.getenv("RUN_CICERO_WINDOW", unset = "1") == "1"
fallback_distance_window <- Sys.getenv("FALLBACK_DISTANCE_WINDOW", unset = "0") == "1"
max_generated_pairs <- as.numeric(Sys.getenv("MAX_GENERATED_WINDOW_PAIRS", unset = "10000000"))

conns_dir <- Sys.getenv(
    "WINDOW_CONNS_DIR",
    unset = file.path(out_dir, "window_conns")
)
genome_build <- Sys.getenv("GENOME_BUILD", unset = "hg38")
genome_df_file <- Sys.getenv("GENOME_DF_FILE", unset = "")
genome_df_source <- Sys.getenv("GENOME_DF_SOURCE", unset = "peaks")

cicero_cds_file <- Sys.getenv(
    "CICERO_CDS_FILE",
    unset = ""
)

atac_mat_file <- Sys.getenv(
    "ATAC_MAT_FILE",
    unset = file.path(rds_dir, "scmul_pbmc_usedType_atacMat.rds")
)

coords_file <- Sys.getenv(
    "CICERO_COORDS_FILE",
    unset = file.path(rds_dir, "scmul_pbmc_usedType_umap.rds")
)

sample_cells <- as.integer(Sys.getenv("WINDOW_SAMPLE_CELLS", unset = "5000"))
sample_num <- as.integer(Sys.getenv("CICERO_SAMPLE_NUM", unset = "100"))
k_value <- as.integer(Sys.getenv("CICERO_K", unset = "50"))
seed <- as.integer(Sys.getenv("R1C8_SEED", unset = "123"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(conns_dir, recursive = TRUE, showWarnings = FALSE)

summary_tsv <- file.path(out_dir, "05_devscore_window_sensitivity_summary.tsv")
loop_summary_tsv <- file.path(out_dir, "05_devscore_window_sensitivity_loop_summary.tsv")
score_rds <- file.path(out_dir, "05_devscore_window_sensitivity_scores.rds")
summary_txt <- file.path(out_dir, "05_devscore_window_sensitivity_summary.txt")


############################################################
## 2. Helpers
############################################################

log_section <- function(title) {
    message("\n############################################################")
    message("## ", title)
    message("############################################################")
}

stop_if_missing <- function(path) {
    if (!file.exists(path)) {
        stop("Required file not found: ", path)
    }
}

require_cicero_for_generation <- function() {
    if (!run_cicero_window) return(invisible(TRUE))
    if (!requireNamespace("cicero", quietly = TRUE)) {
        stop(
            "The R package 'cicero' is required to generate formal window-specific ",
            "Cicero candidate peak-pairs, but it is not installed in the current R ",
            "environment. Formal window sensitivity cannot be computed from scratch ",
            "without this package. Install/load an R environment with cicero, or provide ",
            "precomputed Cicero-style conns via WINDOW_CONNS_DIR. Debug-only distance ",
            "fallback is available with FALLBACK_DISTANCE_WINDOW=1, but should not be ",
            "used as formal results."
        )
    }
    invisible(TRUE)
}

read_required_rds <- function(path) {
    stop_if_missing(path)
    readRDS(path)
}

rank_average <- function(x) {
    rank(x, ties.method = "average", na.last = "keep")
}

rank_top_index <- function(score, n) {
    valid <- which(!is.na(score))
    if (length(valid) < n) {
        stop("Not enough non-missing records to select top ", n, " entries.")
    }
    valid[order(score[valid], decreasing = TRUE)[seq_len(n)]]
}

normalize_to_hyphen <- function(x) {
    stringr::str_replace_all(as.character(x), "_", "-")
}

normalize_to_underscore <- function(x) {
    stringr::str_replace_all(as.character(x), "-", "_")
}

align_phylop <- function(phylop) {
    rownames(phylop) <- phylop[, 1]
    phylop
}

get_peak_rank <- function(phylop) {
    phylop_underscore <- phylop
    rownames(phylop_underscore) <- normalize_to_underscore(phylop[, 1])
    peak_rank <- rank_average(phylop_underscore[, 6])
    names(peak_rank) <- rownames(phylop_underscore)
    peak_rank
}

rank_original_universe <- function(conns, peak_rank) {
    conns[, 1] <- as.character(conns[, 1])
    conns[, 2] <- as.character(conns[, 2])

    r_gls <- rank_average(conns[, 3])
    pair_phylop_rank <- peak_rank[conns[, 1]] + peak_rank[conns[, 2]]
    r_phylop <- rank_average(pair_phylop_rank)
    r_gls + r_phylop
}

select_original_universe <- function(conns, combined_rank, target_unique_loops, start_records) {
    ordered <- order(combined_rank, decreasing = TRUE)
    n_take <- min(length(ordered), max(target_unique_loops, start_records))

    repeat {
        message("  Trying ranked records: ", n_take)
        conns_uniq <- inferloop.getUniqLoop(conns[ordered[seq_len(n_take)], ])
        if (nrow(conns_uniq) >= target_unique_loops || n_take == length(ordered)) {
            break
        }
        n_take <- min(length(ordered), ceiling(n_take * record_step_multiplier))
    }

    if (nrow(conns_uniq) < target_unique_loops) {
        stop("Could not obtain ", target_unique_loops, " unique loops from ranked records.")
    }

    list(
        conns = conns_uniq[seq_len(target_unique_loops), ],
        records_used = n_take,
        unique_loops_before_trim = nrow(conns_uniq)
    )
}

make_net_from_conns <- function(conns_subset) {
    apply(conns_subset[, c(1, 2)], 2, normalize_to_hyphen)
}

calc_lls_for_universe <- function(agg_mat, conns_uniq) {
    net <- make_net_from_conns(conns_uniq)
    peak_used <- unique(c(net[, 1], net[, 2]))
    mat <- agg_mat[rownames(agg_mat) %in% peak_used, ]
    inferc.calLoopScore(mat, net)
}

calc_dev_score <- function(lls, phylop) {
    loop <- inferloop.splitLoop(rownames(lls))
    p1 <- phylop[loop[, 1], 6]
    p2 <- phylop[loop[, 2], 6]
    abs_lls <- abs(lls)

    score <- as.vector(crossprod(abs_lls, p1 * p2)) /
        as.vector(crossprod(abs_lls, abs(p1) + abs(p2)))
    names(score) <- colnames(lls)
    score
}

score_to_cells <- function(cluster_score, clst) {
    cluster_score[as.character(clst)]
}

safe_cor <- function(x, y) {
    ok <- which(is.finite(x) & is.finite(y))
    if (length(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L) {
        return(NA_real_)
    }
    -suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

make_lineages <- function(meta) {
    list(
        All = seq_len(nrow(meta)),
        RG_IPC_Astrocytes = which(meta$celltype %in% c("RG", "IPC", "Astrocytes")),
        RG_IPC_OPC_Oligodendrocytes = which(meta$celltype %in% c(
            "RG", "IPC", "OPC", "Oligodendrocytes"
        )),
        RG_IPC_EN = which(meta$celltype %in% c(
            "RG", "IPC", "EN-fetal-early", "EN-fetal-late", "EN"
        )),
        RG_IPC_IN = which(meta$celltype %in% c(
            "RG", "IPC", "IN-fetal", "IN-CGE", "IN-MGE"
        ))
    )
}

evaluate_score <- function(window, conns_source, unique_loops, cell_score, age, meta) {
    lineages <- make_lineages(meta)
    do.call(rbind, lapply(names(lineages), function(lin) {
        idx <- lineages[[lin]]
        data.frame(
            window_bp = window,
            conns_source = conns_source,
            unique_loops = unique_loops,
            lineage = lin,
            n_cells = length(idx),
            spearman_age = safe_cor(cell_score[idx], age[idx]),
            stringsAsFactors = FALSE
        )
    }))
}

candidate_conns_paths <- function(window) {
    c(
        file.path(conns_dir, paste0("ciceroFrame_conns_D_window", window, ".rds")),
        file.path(conns_dir, paste0("ciceroFrame_conns_D_", window, ".rds")),
        file.path(conns_dir, paste0("ciceroFrame_conns_D_within", window, ".rds")),
        file.path(rds_dir, paste0("ciceroFrame_conns_D_window", window, ".rds")),
        file.path(rds_dir, paste0("ciceroFrame_conns_D_", window, ".rds")),
        file.path(rds_dir, paste0("ciceroFrame_conns_D_within", window, ".rds")),
        if (window == 500000L) file.path(conns_dir, "ciceroFrame_conns_D.rds") else NA_character_,
        if (window == 500000L) file.path(rds_dir, "ciceroFrame_conns_D.rds") else NA_character_
    )
}

candidate_cicero_cds_paths <- function(window) {
    if (nzchar(cicero_cds_file)) {
        return(cicero_cds_file)
    }
    c(
        file.path(conns_dir, paste0("ciceroFrame_cicero_cds_window", window, ".rds")),
        file.path(conns_dir, paste0("ciceroFrame_cicero_cds_", window, ".rds")),
        if (window == 500000L) file.path(rds_dir, "ciceroFrame_cicero_cds.rds") else NA_character_
    )
}

cicero_cds_output_path <- function(window) {
    if (nzchar(cicero_cds_file)) {
        return(cicero_cds_file)
    }
    file.path(conns_dir, paste0("ciceroFrame_cicero_cds_window", window, ".rds"))
}

generate_cicero_cds_for_window <- function(window, genome_df) {
    message("Generating Cicero CDS from ATAC matrix and coordinates for window ", window, ".")
    atac_mat <- read_required_rds(atac_mat_file)
    coords <- read_required_rds(coords_file)
    set.seed(seed)
    n_cells <- min(sample_cells, ncol(atac_mat))
    random_index <- sample(seq_len(ncol(atac_mat)), n_cells)
    indata <- atac_mat[, random_index]
    used_coords <- coords[random_index, ]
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
                "Failed to prepare Cicero CDS for window ", window,
                ". Check ATAC matrix rownames, coordinate rows, and genome.df. ",
                "Original error: ", conditionMessage(e)
            )
        }
    )
    saveRDS(cicero_cds, cicero_cds_output_path(window))
    cicero_cds
}

run_cicero_step02 <- function(cicero_cds, genome_df, window) {
    inferc.ciceroFrame_step02_runUsedFuntion(
        cicero_cds = cicero_cds,
        genome.df = genome_df,
        window = window,
        sample_num = sample_num,
        used_function = inferc.rowCalD
    )
}

parse_peak_coords <- function(x) {
    x <- as.character(x)
    if (length(x) == 0L || all(is.na(x)) || all(!nzchar(x))) {
        stop("No peak names were provided for coordinate parsing.")
    }
    x_hyphen <- normalize_to_hyphen(x)
    m <- regexec("^(chr[^:_-]+)[:_-]([0-9]+)[_-]([0-9]+)$", x_hyphen)
    z <- regmatches(x_hyphen, m)
    ok <- lengths(z) == 4L
    if (!all(ok)) {
        bad <- unique(x[!ok])
        stop(
            "Could not parse peak coordinates from row names. Example bad values: ",
            paste(head(bad, 5L), collapse = ", ")
        )
    }
    data.frame(
        peak = normalize_to_underscore(x_hyphen),
        chr = vapply(z, `[`, character(1), 2),
        start = as.integer(vapply(z, `[`, character(1), 3)),
        end = as.integer(vapply(z, `[`, character(1), 4)),
        stringsAsFactors = FALSE
    )
}

generate_distance_conns <- function(window) {
    message("Generating distance-based DEBUG conns fallback for window ", window, ".")
    peak_names <- NULL
    if (file.exists(atac_mat_file)) {
        peak_names <- rownames(readRDS(atac_mat_file))
    }
    if (is.null(peak_names) || length(peak_names) == 0L) {
        peak_names <- rownames(agg$agg)
    }

    peaks <- parse_peak_coords(peak_names)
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
                n_add <- length(idx)
                total_pairs <- total_pairs + n_add
                if (total_pairs > max_generated_pairs) {
                    stop(
                        "Generated pair count exceeded MAX_GENERATED_WINDOW_PAIRS=",
                        max_generated_pairs,
                        " for window ",
                        window,
                        ". Increase MAX_GENERATED_WINDOW_PAIRS if this is expected."
                    )
                }
                out[[length(out) + 1L]] <- data.frame(
                    peak1 = chr_peaks$peak[i],
                    peak2 = chr_peaks$peak[idx],
                    score = 1,
                    stringsAsFactors = FALSE
                )
            }
        }
    }

    if (length(out) == 0L) {
        stop("No candidate peak-pairs were generated for window ", window, ".")
    }

    conns <- do.call(rbind, out)
    rownames(conns) <- paste0(conns$peak1, ".And.", conns$peak2)
    conns
}

build_genome_df_from_peak_names <- function(peak_names, pad_bp = 1000000L) {
    peaks <- parse_peak_coords(peak_names)
    if (nrow(peaks) == 0L) {
        stop("No parsable peaks were available to build genome.df.")
    }
    genome_df <- aggregate(
        peaks$end,
        by = list(chr = peaks$chr),
        FUN = max,
        na.rm = TRUE
    )
    colnames(genome_df) <- c("chr", "length")
    genome_df$length <- as.integer(genome_df$length + pad_bp)
    genome_df[order(as.integer(sub("^chr", "", genome_df$chr))), , drop = FALSE]
}

get_peak_names_for_genome_df <- function() {
    candidates <- list()

    if (file.exists(atac_mat_file)) {
        atac_mat <- readRDS(atac_mat_file)
        candidates$atac_mat <- rownames(atac_mat)
    }

    candidates$agg <- rownames(agg$agg)
    candidates$phylop <- as.character(phylop[, 1])

    for (source_name in names(candidates)) {
        peak_names <- candidates[[source_name]]
        if (length(peak_names) == 0L || is.null(peak_names)) next
        ok <- tryCatch({
            invisible(parse_peak_coords(peak_names))
            TRUE
        }, error = function(e) {
            message("Cannot use ", source_name, " peak names for genome.df: ",
                conditionMessage(e))
            FALSE
        })
        if (ok) {
            message("Using ", source_name, " peak names to build genome.df.")
            return(peak_names)
        }
    }

    stop("Could not find parsable peak names in ATAC matrix, aggregate matrix, or PhyloP table.")
}

get_genome_df <- function() {
    if (nzchar(genome_df_file)) {
        stop_if_missing(genome_df_file)
        if (grepl("\\.rds$", genome_df_file, ignore.case = TRUE)) {
            return(readRDS(genome_df_file))
        }
        return(read.delim(genome_df_file, stringsAsFactors = FALSE, check.names = FALSE))
    }

    if (genome_df_source == "peaks") {
        return(build_genome_df_from_peak_names(get_peak_names_for_genome_df()))
    }

    if (genome_build == "hg19") {
        return(inferloop.getGenomeDF.hg19())
    }
    if (genome_build == "hg38") {
        return(inferloop.getGenomeDF.hg38())
    }
    stop("Unsupported GENOME_BUILD: ", genome_build, ". Use hg19, hg38, GENOME_DF_SOURCE=peaks, or GENOME_DF_FILE.")
}

read_or_generate_conns <- function(window) {
    paths <- candidate_conns_paths(window)
    paths <- paths[!is.na(paths)]
    hits <- paths[file.exists(paths)]
    for (hit in hits) {
        message("Using precomputed conns for window ", window, ": ", hit)
        conns <- readRDS(hit)
        score <- suppressWarnings(as.numeric(conns[, 3]))
        if (!fallback_distance_window && length(score) > 0L &&
            all(is.finite(score)) && length(unique(score)) == 1L &&
            unique(score) == 1) {
            warning(
                "Skipping conns for window ", window, " from ", hit,
                " has a constant third column of 1, which looks like a distance-based ",
                "debug fallback rather than Cicero D scores. Formal analysis will try ",
                "the next candidate path or regenerate Cicero-style conns.",
                call. = FALSE
            )
            next
        }
        return(list(conns = conns, source = hit))
    }

    if (!run_cicero_window && !fallback_distance_window) {
        stop(
            "No precomputed conns RDS found for window ", window,
            ". Tried: ", paste(paths, collapse = ", "),
            ". Set RUN_CICERO_WINDOW=1 to generate it."
        )
    }

    if (!run_cicero_window && fallback_distance_window) {
        conns <- generate_distance_conns(window)
        out_file <- file.path(conns_dir, paste0("distance_conns_D_window", window, ".rds"))
        saveRDS(conns, out_file)
        return(list(conns = conns, source = out_file))
    }

    require_cicero_for_generation()
    genome_df <- get_genome_df()

    cds_paths <- candidate_cicero_cds_paths(window)
    cds_paths <- cds_paths[!is.na(cds_paths)]
    cds_hit <- cds_paths[file.exists(cds_paths)][1]

    using_cached_cds <- !is.na(cds_hit)
    if (using_cached_cds) {
        message("Using existing Cicero CDS for window ", window, ": ", cds_hit)
        cicero_cds <- readRDS(cds_hit)
    } else {
        cicero_cds <- generate_cicero_cds_for_window(window, genome_df)
    }

    conns <- tryCatch(
        run_cicero_step02(cicero_cds, genome_df, window),
        error = function(e) {
            if (using_cached_cds) {
                warning(
                    "Cached Cicero CDS failed for window ", window,
                    "; regenerating CDS once. Cached CDS: ", cds_hit,
                    ". Original error: ", conditionMessage(e),
                    call. = FALSE
                )
                fresh_cds <- generate_cicero_cds_for_window(window, genome_df)
                return(tryCatch(
                    run_cicero_step02(fresh_cds, genome_df, window),
                    error = function(e2) {
                        if (!fallback_distance_window) {
                            stop(
                                "Failed to generate conns for window ", window,
                                " even after regenerating Cicero CDS. Formal analysis ",
                                "requires window-specific Cicero candidate pairs. ",
                                "Original cached-CDS error: ", conditionMessage(e),
                                ". Fresh-CDS error: ", conditionMessage(e2)
                            )
                        }
                        warning(
                            "Fresh Cicero CDS also failed for window ", window,
                            "; using distance-based DEBUG fallback. Fresh-CDS error: ",
                            conditionMessage(e2),
                            call. = FALSE
                        )
                        NULL
                    }
                ))
            }
            if (!fallback_distance_window) {
                stop(
                    "Failed to generate conns for window ", window,
                    ". This often occurs when a Cicero CDS generated for another window ",
                    "is reused or when no candidate pairs are emitted. ",
                    "Delete the window-specific CDS/conns cache for this window and rerun, ",
                    "or provide precomputed WINDOW_CONNS_DIR. Original error: ",
                    conditionMessage(e)
                )
            }
            warning(
                "Failed to generate conns for window ", window,
                " with Cicero; using distance-based DEBUG fallback. Original error: ",
                conditionMessage(e),
                call. = FALSE
            )
            NULL
        }
    )

    if (is.null(conns) || nrow(conns) == 0L) {
        if (!fallback_distance_window) {
            stop(
                "Generated conns for window ", window,
                " has zero rows. Check CICERO coordinates, genome.df, and window-specific CDS."
            )
        }
        conns <- generate_distance_conns(window)
        out_file <- file.path(conns_dir, paste0("distance_conns_D_window", window, ".rds"))
        saveRDS(conns, out_file)
        return(list(conns = conns, source = out_file))
    }

    out_file <- file.path(conns_dir, paste0("ciceroFrame_conns_D_window", window, ".rds"))
    saveRDS(conns, out_file)
    list(conns = conns, source = out_file)
}


############################################################
## 3. Load data
############################################################

log_section("Load InferC source and input data")
stop_if_missing(inferc_source)
source(inferc_source)

agg <- read_required_rds(file.path(rds_dir, "scmul_pbmc_usedType_atacMat_agg.rds"))
meta <- read_required_rds(file.path(rds_dir, "scmul_pbmc_usedType_meta.rds"))
age <- read_required_rds(file.path(rds_dir, "scmul_pbmc_usedType_age.rds"))

phylop_path <- file.path(
    rds_dir,
    "scmul_pbmc_usedType_atacMat.rds.bedAll.bed.hg38.phyloP100way.txt"
)
stop_if_missing(phylop_path)
phylop <- align_phylop(read.table(phylop_path, sep = "\t"))
peak_rank <- get_peak_rank(phylop)

stopifnot(length(age) == nrow(meta))
stopifnot(length(agg$clst) == nrow(meta))


############################################################
## 4. Run window sensitivity
############################################################

log_section("Run window sensitivity")

summary_list <- list()
loop_summary <- list()
score_store <- list()

for (window in window_grid) {
    message("Window: ", window)

    conns_result <- read_or_generate_conns(window)
    conns <- conns_result$conns
    stopifnot(ncol(conns) >= 3L)

    combined_rank <- rank_original_universe(conns, peak_rank)
    selected <- select_original_universe(
        conns = conns,
        combined_rank = combined_rank,
        target_unique_loops = target_unique_loops,
        start_records = start_records
    )
    conns_uniq <- selected$conns
    inferc_out <- calc_lls_for_universe(agg$agg, conns_uniq)
    cluster_score <- calc_dev_score(inferc_out$lls, phylop)
    cell_score <- score_to_cells(cluster_score, agg$clst)

    summary_list[[length(summary_list) + 1L]] <- evaluate_score(
        window = window,
        conns_source = conns_result$source,
        unique_loops = nrow(conns_uniq),
        cell_score = cell_score,
        age = age,
        meta = meta
    )

    loop_summary[[length(loop_summary) + 1L]] <- data.frame(
        window_bp = window,
        conns_source = conns_result$source,
        raw_conns = nrow(conns),
        target_unique_loops = target_unique_loops,
        ranked_records_used = selected$records_used,
        unique_loops_before_trim = selected$unique_loops_before_trim,
        unique_loops = nrow(conns_uniq),
        lls_rows = nrow(inferc_out$lls),
        lls_cols = ncol(inferc_out$lls),
        stringsAsFactors = FALSE
    )

    score_store[[as.character(window)]] <- list(
        conns = conns_uniq,
        cluster_score = cluster_score,
        gls = inferc_out$gls,
        weight = inferc_out$weight,
        conns_source = conns_result$source
    )
}

summary_df <- do.call(rbind, summary_list)
loop_df <- do.call(rbind, loop_summary)


############################################################
## 5. Save outputs
############################################################

log_section("Save outputs")

write.table(summary_df, summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loop_df, loop_summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(
    list(
        summary = summary_df,
        loop_summary = loop_df,
        scores = score_store,
        parameters = list(
            input_dir = input_dir,
            base_out_dir = base_out_dir,
            out_dir = out_dir,
            inferc_source = inferc_source,
            window_grid = window_grid,
            target_unique_loops = target_unique_loops,
            start_records = start_records,
            record_step_multiplier = record_step_multiplier,
            run_cicero_window = run_cicero_window,
            fallback_distance_window = fallback_distance_window,
            max_generated_pairs = max_generated_pairs,
            conns_dir = conns_dir,
            genome_build = genome_build,
            genome_df_file = genome_df_file,
            genome_df_source = genome_df_source,
            cicero_cds_file = cicero_cds_file,
            sample_cells = sample_cells,
            sample_num = sample_num,
            k_value = k_value,
            seed = seed
        )
    ),
    score_rds
)

sink(summary_txt)
cat("Reviewer 1 Comment 8 - candidate window sensitivity\n")
cat("Input directory:", input_dir, "\n")
cat("InferC source:", inferc_source, "\n")
cat("Original implementation: generate_ciceroFrame_models(..., window = 5e+05) and inferc.ciceroFrame_step02_runUsedFuntion(..., window, ...).\n")
cat("Reported spearman_age: -Spearman(developmental score, age), matching the positive direction in the manuscript.\n")
cat("Windows tested:", paste(window_grid, collapse = ", "), "\n")
cat("Target unique loops:", target_unique_loops, "\n")
cat("RUN_CICERO_WINDOW:", run_cicero_window, "\n\n")
cat("FALLBACK_DISTANCE_WINDOW:", fallback_distance_window, "\n")
cat("MAX_GENERATED_WINDOW_PAIRS:", max_generated_pairs, "\n\n")
if (fallback_distance_window) {
    cat("WARNING: distance-based fallback is enabled for debugging and should not be used as formal Cicero window sensitivity.\n\n")
}
cat("Genome dataframe source:", genome_df_source, "\n")
cat("Genome dataframe is loaded only when RUN_CICERO_WINDOW=1 and a conns RDS is missing.\n")
cat("Loop summary:\n")
print(loop_df, row.names = FALSE)
cat("\nDevelopmental-score -Spearman summary:\n")
print(summary_df, row.names = FALSE)
sink()

message("Finished candidate window sensitivity.")
message("Summary TSV: ", summary_tsv)
message("Loop TSV: ", loop_summary_tsv)
message("Summary TXT: ", summary_txt)
message("RDS: ", score_rds)
