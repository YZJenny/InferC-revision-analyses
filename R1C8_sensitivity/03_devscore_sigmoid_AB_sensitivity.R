############################################################
## 03_devscore_sigmoid_AB_sensitivity.R
##
## Reviewer 1 - Comment 8
## Sigmoid A/B sensitivity for InferC developmental score.
##
## Purpose:
##   Recalculate InferC developmental scores after varying the
##   sigmoid transformation used to weight LLS by GLS:
##     W = 1 / (1 + exp(-(GLS - A) * B))
##   The reported spearman_age is -Spearman(score, age), so positive
##   values match the direction used in the manuscript text.
##
## Notes on original InferC implementation:
##   - InferC.R::inferc.sigmoid(x, a = 0.5, b = 10)
##   - InferC.R::inferc.calLoopScore(mat, net, a = 0.5, b = 10)
##   - GLS and unweighted ori.lls are independent of A/B; only the
##     final weight W and weighted LLS change across the grid.
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/sigmoid_AB_sensitivity
############################################################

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

out_dir <- Sys.getenv(
    "R1C8_SIGMOID_OUT_DIR",
    unset = file.path(base_out_dir, "sigmoid_AB_sensitivity")
)

inferc_source <- Sys.getenv(
    "INFERC_SOURCE",
    unset = "/home/database/data/inferX/frontal_cortex/scATAC/InferC.R"
)

target_unique_loops <- as.integer(Sys.getenv("SELECT_UNIQUE_LOOPS", unset = "100000"))
start_records <- as.integer(Sys.getenv("SELECT_RECORDS", unset = "200000"))
record_step_multiplier <- as.numeric(Sys.getenv("TOP_RECORD_STEP_MULTIPLIER", unset = "1.5"))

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

base_inferc_out <- Sys.getenv("BASE_INFERC_OUT_RDS", unset = "")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_tsv <- file.path(out_dir, "03_devscore_sigmoid_AB_sensitivity_summary.tsv")
loop_summary_tsv <- file.path(out_dir, "03_devscore_sigmoid_AB_sensitivity_loop_summary.tsv")
score_rds <- file.path(out_dir, "03_devscore_sigmoid_AB_sensitivity_scores.rds")
summary_txt <- file.path(out_dir, "03_devscore_sigmoid_AB_sensitivity_summary.txt")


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

calc_base_inferc_out <- function(agg_mat, conns_uniq) {
    net <- make_net_from_conns(conns_uniq)
    peak_used <- unique(c(net[, 1], net[, 2]))
    mat <- agg_mat[rownames(agg_mat) %in% peak_used, ]
    inferc.calLoopScore(mat, net, a = 0.5, b = 10)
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

evaluate_score <- function(a_value, b_value, weight_summary, cell_score, age, meta) {
    lineages <- make_lineages(meta)
    do.call(rbind, lapply(names(lineages), function(lin) {
        idx <- lineages[[lin]]
        data.frame(
            sigmoid_A = a_value,
            sigmoid_B = b_value,
            lineage = lin,
            n_cells = length(idx),
            spearman_age = safe_cor(cell_score[idx], age[idx]),
            weight_min = weight_summary["min"],
            weight_median = weight_summary["median"],
            weight_mean = weight_summary["mean"],
            weight_max = weight_summary["max"],
            stringsAsFactors = FALSE
        )
    }))
}


############################################################
## 3. Load data
############################################################

log_section("Load InferC source and input data")
stop_if_missing(inferc_source)
source(inferc_source)

conns <- read_required_rds(file.path(rds_dir, "ciceroFrame_conns_D.rds"))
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
combined_rank <- rank_original_universe(conns, peak_rank)

stopifnot(ncol(conns) >= 3L)
stopifnot(length(age) == nrow(meta))
stopifnot(length(agg$clst) == nrow(meta))


############################################################
## 4. Select universe and calculate A/B-independent GLS/ori.LLS
############################################################

log_section("Prepare base InferC loop scores")

selected <- select_original_universe(
    conns = conns,
    combined_rank = combined_rank,
    target_unique_loops = target_unique_loops,
    start_records = start_records
)
conns_uniq <- selected$conns

if (nzchar(base_inferc_out) && file.exists(base_inferc_out)) {
    message("Using BASE_INFERC_OUT_RDS: ", base_inferc_out)
    inferc_out <- readRDS(base_inferc_out)
} else {
    inferc_out <- calc_base_inferc_out(agg$agg, conns_uniq)
}

required_names <- c("gls", "ori.lls")
if (!all(required_names %in% names(inferc_out))) {
    stop("Base InferC output must contain: ", paste(required_names, collapse = ", "))
}

loop_summary <- data.frame(
    target_unique_loops = target_unique_loops,
    ranked_records_used = selected$records_used,
    unique_loops_before_trim = selected$unique_loops_before_trim,
    unique_loops = nrow(conns_uniq),
    lls_rows = nrow(inferc_out$ori.lls),
    lls_cols = ncol(inferc_out$ori.lls),
    stringsAsFactors = FALSE
)


############################################################
## 5. Run A/B sensitivity
############################################################

log_section("Run sigmoid A/B grid")

grid <- expand.grid(
    sigmoid_A = a_grid,
    sigmoid_B = b_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
)

summary_list <- list()
score_store <- list()

for (i in seq_len(nrow(grid))) {
    a_value <- grid$sigmoid_A[i]
    b_value <- grid$sigmoid_B[i]
    label <- paste0("A", a_value, "_B", b_value)
    message("Sigmoid grid: ", label)

    weight <- inferc.sigmoid(inferc_out$gls, a = a_value, b = b_value)
    weighted_lls <- inferc_out$ori.lls * weight
    cluster_score <- calc_dev_score(weighted_lls, phylop)
    cell_score <- score_to_cells(cluster_score, agg$clst)
    weight_summary <- c(
        min = min(weight, na.rm = TRUE),
        median = median(weight, na.rm = TRUE),
        mean = mean(weight, na.rm = TRUE),
        max = max(weight, na.rm = TRUE)
    )

    summary_list[[length(summary_list) + 1L]] <- evaluate_score(
        a_value = a_value,
        b_value = b_value,
        weight_summary = weight_summary,
        cell_score = cell_score,
        age = age,
        meta = meta
    )

    score_store[[label]] <- list(
        cluster_score = cluster_score,
        weight_summary = weight_summary
    )
}

summary_df <- do.call(rbind, summary_list)


############################################################
## 6. Save outputs
############################################################

log_section("Save outputs")

write.table(summary_df, summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loop_summary, loop_summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(
    list(
        summary = summary_df,
        loop_summary = loop_summary,
        scores = score_store,
        base_gls = inferc_out$gls,
        parameters = list(
            input_dir = input_dir,
            base_out_dir = base_out_dir,
            out_dir = out_dir,
            inferc_source = inferc_source,
            target_unique_loops = target_unique_loops,
            start_records = start_records,
            record_step_multiplier = record_step_multiplier,
            sigmoid_A_grid = a_grid,
            sigmoid_B_grid = b_grid,
            base_inferc_out = base_inferc_out
        )
    ),
    score_rds
)

sink(summary_txt)
cat("Reviewer 1 Comment 8 - sigmoid A/B sensitivity\n")
cat("Input directory:", input_dir, "\n")
cat("InferC source:", inferc_source, "\n")
cat("Original implementation: inferc.sigmoid(x, a = 0.5, b = 10); inferc.calLoopScore(..., a = 0.5, b = 10).\n")
cat("Reported spearman_age: -Spearman(developmental score, age), matching the positive direction in the manuscript.\n")
cat("Target unique loops:", target_unique_loops, "\n")
cat("Ranked records used:", selected$records_used, "\n")
cat("A grid:", paste(a_grid, collapse = ", "), "\n")
cat("B grid:", paste(b_grid, collapse = ", "), "\n\n")
cat("Loop summary:\n")
print(loop_summary, row.names = FALSE)
cat("\nDevelopmental-score -Spearman summary:\n")
print(summary_df, row.names = FALSE)
sink()

message("Finished sigmoid A/B sensitivity.")
message("Summary TSV: ", summary_tsv)
message("Loop TSV: ", loop_summary_tsv)
message("Summary TXT: ", summary_txt)
message("RDS: ", score_rds)

