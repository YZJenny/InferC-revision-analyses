############################################################
## 01_devscore_topN_sensitivity.R
##
## Reviewer 1 - Comment 8
## Developmental-score top peak-pair sensitivity.
##
## Purpose:
##   Recalculate the InferC developmental score after varying the
##   final number of unique peak-pairs retained after ranked candidate
##   records are collapsed by inferloop.getUniqLoop().
##   The reported spearman_age is -Spearman(score, age), so positive
##   values match the direction used in the manuscript text.
##
## Notes on original InferC implementation:
##   - InferC.R::inferc.calDevScore ranks candidate pairs by
##     rank(GLS) + rank(PhyloP_peak1 + PhyloP_peak2).
##   - It then selects high-ranked records, collapses unordered
##     duplicate loops with inferloop.getUniqLoop(), calculates LLS,
##     and combines abs(LLS) with paired PhyloP values.
##
## Default input:
##   /home/database/data/inferX/humanBrainDev/scMulti
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/topN_sensitivity
##
## Example:
##   Rscript /home/yanzijun/ZF/scr/R1C8/01_devscore_topN_sensitivity.R \
##     > /home/yanzijun/ZF/scr/R1C8/topN_sensitivity/01_devscore_topN_sensitivity.log 2>&1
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
    "R1C8_TOPN_OUT_DIR",
    unset = file.path(base_out_dir, "topN_sensitivity")
)

inferc_source <- Sys.getenv(
    "INFERC_SOURCE",
    unset = "/home/database/data/inferX/frontal_cortex/scATAC/InferC.R"
)

top_unique_loops <- as.integer(strsplit(
    Sys.getenv("TOP_UNIQUE_LOOPS_GRID", unset = "50000,100000,150000,200000"),
    "[, ]+"
)[[1]])
top_unique_loops <- top_unique_loops[!is.na(top_unique_loops) & top_unique_loops > 0L]

record_multiplier <- as.numeric(Sys.getenv("TOP_RECORD_MULTIPLIER", unset = "2"))
record_step_multiplier <- as.numeric(Sys.getenv("TOP_RECORD_STEP_MULTIPLIER", unset = "1.5"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_tsv <- file.path(out_dir, "01_devscore_topN_sensitivity_summary.tsv")
loop_summary_tsv <- file.path(out_dir, "01_devscore_topN_sensitivity_loop_summary.tsv")
score_rds <- file.path(out_dir, "01_devscore_topN_sensitivity_scores.rds")
summary_txt <- file.path(out_dir, "01_devscore_topN_sensitivity_summary.txt")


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

select_original_universe <- function(conns, combined_rank, target_unique_loops) {
    ordered <- order(combined_rank, decreasing = TRUE)
    n_take <- min(length(ordered), max(target_unique_loops, ceiling(target_unique_loops * record_multiplier)))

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

evaluate_score <- function(top_n, records_used, unique_loops, cell_score, age, meta) {
    lineages <- make_lineages(meta)
    do.call(rbind, lapply(names(lineages), function(lin) {
        idx <- lineages[[lin]]
        data.frame(
            top_unique_loops = top_n,
            ranked_records_used = records_used,
            unique_loops = unique_loops,
            lineage = lin,
            n_cells = length(idx),
            spearman_age = safe_cor(cell_score[idx], age[idx]),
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
## 4. Run top-N sensitivity
############################################################

log_section("Run top-N sensitivity")

summary_list <- list()
loop_summary <- list()
score_store <- list()

for (n_unique in top_unique_loops) {
    message("Top unique loops: ", n_unique)

    selected <- select_original_universe(conns, combined_rank, n_unique)
    conns_uniq <- selected$conns
    inferc_out <- calc_lls_for_universe(agg$agg, conns_uniq)
    cluster_score <- calc_dev_score(inferc_out$lls, phylop)
    cell_score <- score_to_cells(cluster_score, agg$clst)

    summary_list[[length(summary_list) + 1L]] <- evaluate_score(
        top_n = n_unique,
        records_used = selected$records_used,
        unique_loops = nrow(conns_uniq),
        cell_score = cell_score,
        age = age,
        meta = meta
    )

    loop_summary[[length(loop_summary) + 1L]] <- data.frame(
        top_unique_loops = n_unique,
        ranked_records_used = selected$records_used,
        unique_loops_before_trim = selected$unique_loops_before_trim,
        unique_loops = nrow(conns_uniq),
        lls_rows = nrow(inferc_out$lls),
        lls_cols = ncol(inferc_out$lls),
        stringsAsFactors = FALSE
    )

    score_store[[as.character(n_unique)]] <- list(
        conns = conns_uniq,
        cluster_score = cluster_score,
        gls = inferc_out$gls,
        weight = inferc_out$weight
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
            top_unique_loops = top_unique_loops,
            record_multiplier = record_multiplier,
            record_step_multiplier = record_step_multiplier
        )
    ),
    score_rds
)

sink(summary_txt)
cat("Reviewer 1 Comment 8 - top peak-pair sensitivity\n")
cat("Input directory:", input_dir, "\n")
cat("InferC source:", inferc_source, "\n")
cat("Selection logic: rank(GLS) + rank(PhyloP_peak1 + PhyloP_peak2), descending; then inferloop.getUniqLoop(); trim to target unique peak-pairs.\n")
cat("Reported spearman_age: -Spearman(developmental score, age), matching the positive direction in the manuscript.\n")
cat("Top unique loops tested:", paste(top_unique_loops, collapse = ", "), "\n\n")
cat("Loop summary:\n")
print(loop_df, row.names = FALSE)
cat("\nDevelopmental-score -Spearman summary:\n")
print(summary_df, row.names = FALSE)
sink()

message("Finished top-N developmental-score sensitivity.")
message("Summary TSV: ", summary_tsv)
message("Loop TSV: ", loop_summary_tsv)
message("Summary TXT: ", summary_txt)
message("RDS: ", score_rds)
