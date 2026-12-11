############################################################
## 01_devscore_ablation.R
##
## Reviewer 1 - Comment 4
## Developmental score ablation and permutation analysis.
##
## Purpose:
##   Test whether the InferC developmental score depends on the
##   coordinated contribution of local loop signal (LLS) and PhyloP
##   conservation, rather than an arbitrary formula or a peak-pair
##   preselection artifact.
##
## Default input:
##   /home/database/data/inferX/humanBrainDev/scMulti
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C4
##
## Example:
##   Rscript /home/yanzijun/ZF/scr/R1C4/01_devscore_ablation.R \
##     > /home/yanzijun/ZF/scr/R1C4/01_devscore_ablation.log 2>&1
##
## Optional:
##   N_PERM=500 Rscript 01_devscore_ablation.R
############################################################

suppressPackageStartupMessages({
    library(stringr)
})


############################################################
## 1. Paths and parameters
############################################################

input_dir <- Sys.getenv(
    "R1C4_INPUT_DIR",
    unset = "/home/database/data/inferX/humanBrainDev/scMulti"
)

rds_dir <- file.path(input_dir, "rds")

out_dir <- Sys.getenv(
    "R1C4_OUT_DIR",
    unset = "/home/yanzijun/ZF/scr/R1C4"
)

inferc_source <- Sys.getenv(
    "INFERC_SOURCE",
    unset = "/home/database/data/inferX/frontal_cortex/scATAC/InferC.R"
)

select_records <- as.integer(Sys.getenv("SELECT_RECORDS", unset = "200000"))
n_perm <- as.integer(Sys.getenv("N_PERM", unset = "100"))
seed <- as.integer(Sys.getenv("R1C4_SEED", unset = "123"))
perm_chunk_size <- as.integer(Sys.getenv("PERM_CHUNK_SIZE", unset = "50"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_tsv <- file.path(out_dir, "01_devscore_ablation_summary.tsv")
permutation_tsv <- file.path(out_dir, "01_devscore_ablation_permutation.tsv")
scores_rds <- file.path(out_dir, "01_devscore_ablation_scores.rds")
loop_summary_tsv <- file.path(out_dir, "01_devscore_ablation_loop_summary.tsv")
boxplot_pdf <- file.path(out_dir, "01_devscore_ablation_boxplot.pdf")
permutation_pdf <- file.path(out_dir, "01_devscore_ablation_permutation.pdf")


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

make_unique_loops <- function(conns_subset) {
    inferloop.getUniqLoop(conns_subset)
}

make_net_from_conns <- function(conns_subset) {
    apply(conns_subset[, c(1, 2)], 2, normalize_to_hyphen)
}

align_phyloP <- function(phylop) {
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

select_original_universe <- function(conns, peak_rank, n_records) {
    message("Selecting original universe: rank(GLS) + rank(PhyloP pair).")
    conns[, 1] <- as.character(conns[, 1])
    conns[, 2] <- as.character(conns[, 2])

    r_gls <- rank_average(conns[, 3])
    pair_phyloP_rank <- peak_rank[conns[, 1]] + peak_rank[conns[, 2]]
    r_phyloP <- rank_average(pair_phyloP_rank)
    rr <- r_gls + r_phyloP

    idx <- rank_top_index(rr, n_records)
    make_unique_loops(conns[idx, ])
}

select_gls_only_universe <- function(conns, target_unique_n, start_records) {
    message("Selecting GLS-only universe with matched unique-loop count.")
    conns[, 1] <- as.character(conns[, 1])
    conns[, 2] <- as.character(conns[, 2])

    ordered <- order(conns[, 3], decreasing = TRUE)
    n_take <- start_records
    conns_uniq <- NULL

    repeat {
        n_take <- min(n_take, length(ordered))
        message("  Trying top GLS records: ", n_take)
        conns_uniq <- make_unique_loops(conns[ordered[seq_len(n_take)], ])
        if (nrow(conns_uniq) >= target_unique_n || n_take == length(ordered)) {
            break
        }
        n_take <- min(length(ordered), ceiling(n_take * 1.5))
    }

    if (nrow(conns_uniq) < target_unique_n) {
        stop("Could not obtain enough unique loops for GLS-only universe.")
    }

    conns_uniq[seq_len(target_unique_n), ]
}

calc_lls_for_universe <- function(agg_mat, conns_uniq) {
    net <- make_net_from_conns(conns_uniq)
    peak_used <- unique(c(net[, 1], net[, 2]))
    mat <- agg_mat[rownames(agg_mat) %in% peak_used, ]
    inferc.calLoopScore(mat, net)
}

calc_scores_from_lls <- function(lls, phylop, method = "full",
                                 shuffle_mode = "none", seed_value = NULL) {
    if (!is.null(seed_value)) {
        set.seed(seed_value)
    }

    loop <- inferloop.splitLoop(rownames(lls))
    p1 <- phylop[loop[, 1], 6]
    p2 <- phylop[loop[, 2], 6]

    if (shuffle_mode == "peak") {
        phylop_shuf <- phylop
        phylop_shuf[, 6] <- sample(phylop_shuf[, 6])
        p1 <- phylop_shuf[loop[, 1], 6]
        p2 <- phylop_shuf[loop[, 2], 6]
    }

    if (shuffle_mode == "anchor_pair") {
        p2 <- sample(p2)
    }

    abs_lls <- abs(lls)

    if (method == "full") {
        numerator_weight <- p1 * p2
        denominator_weight <- abs(p1) + abs(p2)
        score <- as.vector(crossprod(abs_lls, numerator_weight)) /
            as.vector(crossprod(abs_lls, denominator_weight))
        names(score) <- colnames(lls)
    } else if (method == "lls_only") {
        score <- colMeans(abs_lls, na.rm = TRUE)
    } else if (method == "phyloP_pair_only") {
        pair_score <- p1 * p2 / (abs(p1) + abs(p2))
        score <- rep(mean(pair_score, na.rm = TRUE), ncol(lls))
        names(score) <- colnames(lls)
    } else {
        stop("Unknown score method: ", method)
    }

    score
}

prepare_score_context <- function(lls, phylop) {
    loop <- inferloop.splitLoop(rownames(lls))
    idx1 <- match(loop[, 1], rownames(phylop))
    idx2 <- match(loop[, 2], rownames(phylop))

    if (anyNA(idx1) || anyNA(idx2)) {
        stop("Some loop anchors were not found in the PhyloP table.")
    }

    list(
        abs_lls = abs(lls),
        cluster_names = colnames(lls),
        idx1 = idx1,
        idx2 = idx2,
        phylo_values = phylop[, 6],
        base_p1 = phylop[idx1, 6],
        base_p2 = phylop[idx2, 6]
    )
}

score_matrix_from_weights <- function(score_ctx, numerator_weights,
                                      denominator_weights) {
    numerator <- crossprod(score_ctx$abs_lls, numerator_weights)
    denominator <- crossprod(score_ctx$abs_lls, denominator_weights)
    out <- numerator / denominator
    rownames(out) <- score_ctx$cluster_names
    out
}

score_to_cells <- function(cluster_score, clst) {
    cluster_score[as.character(clst)]
}

safe_cor <- function(x, y) {
    ok <- which(is.finite(x) & is.finite(y))
    if (length(ok) < 3 || length(unique(x[ok])) < 2 || length(unique(y[ok])) < 2) {
        return(NA_real_)
    }
    suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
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

evaluate_score <- function(universe, score_name, cell_score, age, meta) {
    lineages <- make_lineages(meta)
    out <- do.call(rbind, lapply(names(lineages), function(lin) {
        idx <- lineages[[lin]]
        data.frame(
            universe = universe,
            score = score_name,
            lineage = lin,
            n_cells = length(idx),
            spearman_age = safe_cor(cell_score[idx], age[idx]),
            stringsAsFactors = FALSE
        )
    }))
    out
}

run_permutation <- function(universe, lls, phylop, agg_clst, age, meta,
                            n_perm, seed, shuffle_mode, chunk_size = 50) {
    out <- vector("list", n_perm)
    score_ctx <- prepare_score_context(lls, phylop)
    perm_ids <- seq_len(n_perm)
    chunks <- split(perm_ids, ceiling(perm_ids / chunk_size))

    out_i <- 1L
    for (chunk in chunks) {
        message(
            "  ", universe, " / ", shuffle_mode, " permutations ",
            min(chunk), "-", max(chunk), " / ", n_perm
        )

        numerator_weights <- matrix(0, nrow = length(score_ctx$idx1), ncol = length(chunk))
        denominator_weights <- matrix(0, nrow = length(score_ctx$idx1), ncol = length(chunk))

        for (j in seq_along(chunk)) {
            i <- chunk[j]
            set.seed(seed + i)

            if (shuffle_mode == "peak") {
                phylo_shuf <- sample(score_ctx$phylo_values)
                p1 <- phylo_shuf[score_ctx$idx1]
                p2 <- phylo_shuf[score_ctx$idx2]
            } else if (shuffle_mode == "anchor_pair") {
                p1 <- score_ctx$base_p1
                p2 <- sample(score_ctx$base_p2)
            } else {
                stop("Unknown shuffle mode: ", shuffle_mode)
            }

            numerator_weights[, j] <- p1 * p2
            denominator_weights[, j] <- abs(p1) + abs(p2)
        }

        score_mat <- score_matrix_from_weights(
            score_ctx,
            numerator_weights,
            denominator_weights
        )

        for (j in seq_along(chunk)) {
            i <- chunk[j]
            score <- score_mat[, j]
            names(score) <- rownames(score_mat)
            cell_score <- score_to_cells(score, agg_clst)
            this_eval <- evaluate_score(
                universe = universe,
                score_name = paste0("Full_", shuffle_mode, "_perm"),
                cell_score = cell_score,
                age = age,
                meta = meta
            )
            this_eval$perm <- i
            out[[out_i]] <- this_eval
            out_i <- out_i + 1L
        }
    }
    do.call(rbind, out)
}

plot_summary <- function(summary_df, output_pdf) {
    pdf(output_pdf, width = 8, height = 5)
    old_par <- par(no.readonly = TRUE)
    on.exit({
        par(old_par)
        dev.off()
    }, add = TRUE)

    plot_df <- subset(summary_df, score %in% c(
        "Full", "LLS_only", "Full_peak_mean", "Full_anchor_pair_mean"
    ))
    plot_df$key <- paste(plot_df$universe, plot_df$score, sep = "\n")
    boxplot(
        spearman_age ~ key,
        data = plot_df,
        las = 2,
        ylab = "Spearman correlation with developmental stage",
        xlab = "",
        col = "grey80",
        border = "grey30"
    )
    abline(h = 0, lty = 2, col = "grey50")
}

plot_permutation <- function(summary_df, perm_df, output_pdf) {
    pdf(output_pdf, width = 8, height = 5)
    old_par <- par(no.readonly = TRUE)
    on.exit({
        par(old_par)
        dev.off()
    }, add = TRUE)

    lin <- "All"
    perm_all <- subset(perm_df, lineage == lin)
    real_all <- subset(summary_df, lineage == lin & score == "Full")

    boxplot(
        spearman_age ~ interaction(universe, score),
        data = perm_all,
        las = 2,
        ylab = "Spearman correlation with developmental stage",
        xlab = "",
        col = "grey85",
        border = "grey30",
        main = "Permutation controls, all cells"
    )
    points(
        x = seq_len(nrow(real_all)),
        y = real_all$spearman_age,
        pch = 16,
        col = "red"
    )
    abline(h = 0, lty = 2, col = "grey50")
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
phylop <- read.table(phylop_path, sep = "\t")
phylop <- align_phyloP(phylop)
peak_rank <- get_peak_rank(phylop)

stopifnot(ncol(conns) >= 3)
stopifnot(length(age) == nrow(meta))
stopifnot(length(agg$clst) == nrow(meta))

message("conns: ", paste(dim(conns), collapse = " x "))
message("AGG$agg: ", paste(dim(agg$agg), collapse = " x "))
message("cells: ", length(agg$clst))
message("PhyloP: ", paste(dim(phylop), collapse = " x "))


############################################################
## 4. Select peak-pair universes
############################################################

log_section("Select universes")

original_conns <- select_original_universe(
    conns = conns,
    peak_rank = peak_rank,
    n_records = select_records
)

target_unique_n <- nrow(original_conns)

gls_only_conns <- select_gls_only_universe(
    conns = conns,
    target_unique_n = target_unique_n,
    start_records = select_records
)

loop_summary <- data.frame(
    universe = c("Original", "GLS_only"),
    unique_loops = c(nrow(original_conns), nrow(gls_only_conns)),
    selection_records = c(select_records, NA_integer_),
    stringsAsFactors = FALSE
)

write.table(loop_summary, loop_summary_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE)


############################################################
## 5. Calculate LLS for each universe
############################################################

log_section("Calculate LLS")

lls_by_universe <- list()

if (file.exists(file.path(rds_dir, "LLS.rds"))) {
    message("Using existing original LLS.rds for Original universe.")
    lls_by_universe$Original <- readRDS(file.path(rds_dir, "LLS.rds"))
} else {
    lls_by_universe$Original <- calc_lls_for_universe(agg$agg, original_conns)$lls
}

lls_by_universe$GLS_only <- calc_lls_for_universe(agg$agg, gls_only_conns)$lls


############################################################
## 6. Ablation scores and correlations
############################################################

log_section("Calculate ablation scores")

score_store <- list()
summary_list <- list()

for (universe in names(lls_by_universe)) {
    lls <- lls_by_universe[[universe]]

    cluster_scores <- list(
        Full = calc_scores_from_lls(lls, phylop, method = "full"),
        LLS_only = calc_scores_from_lls(lls, phylop, method = "lls_only")
    )

    score_store[[universe]] <- list(
        cluster_scores = cluster_scores,
        conns = if (universe == "Original") original_conns else gls_only_conns
    )

    for (score_name in names(cluster_scores)) {
        cell_score <- score_to_cells(cluster_scores[[score_name]], agg$clst)
        summary_list[[length(summary_list) + 1]] <- evaluate_score(
            universe = universe,
            score_name = score_name,
            cell_score = cell_score,
            age = age,
            meta = meta
        )
    }
}

summary_df <- do.call(rbind, summary_list)


############################################################
## 7. Permutation controls
############################################################

log_section("Run permutation controls")

perm_list <- list()
for (universe in names(lls_by_universe)) {
    lls <- lls_by_universe[[universe]]
    perm_list[[length(perm_list) + 1]] <- run_permutation(
        universe = universe,
        lls = lls,
        phylop = phylop,
        agg_clst = agg$clst,
        age = age,
        meta = meta,
        n_perm = n_perm,
        seed = seed,
        shuffle_mode = "peak",
        chunk_size = perm_chunk_size
    )
    perm_list[[length(perm_list) + 1]] <- run_permutation(
        universe = universe,
        lls = lls,
        phylop = phylop,
        agg_clst = agg$clst,
        age = age,
        meta = meta,
        n_perm = n_perm,
        seed = seed + 100000,
        shuffle_mode = "anchor_pair",
        chunk_size = perm_chunk_size
    )
}

perm_df <- do.call(rbind, perm_list)

perm_summary <- aggregate(
    spearman_age ~ universe + score + lineage,
    data = perm_df,
    FUN = function(x) mean(x, na.rm = TRUE)
)
names(perm_summary)[names(perm_summary) == "spearman_age"] <- "spearman_age"

perm_summary$score <- sub("_perm$", "_mean", perm_summary$score)
perm_summary$n_cells <- NA_integer_

summary_df <- rbind(
    summary_df,
    perm_summary[, c("universe", "score", "lineage", "n_cells", "spearman_age")]
)


############################################################
## 8. Empirical P values for Full versus shuffled controls
############################################################

log_section("Calculate empirical P values")

real_full <- subset(summary_df, score == "Full")
empirical_p <- do.call(rbind, lapply(seq_len(nrow(real_full)), function(i) {
    this_real <- real_full[i, ]
    this_perm <- subset(
        perm_df,
        universe == this_real$universe & lineage == this_real$lineage
    )

    do.call(rbind, lapply(unique(this_perm$score), function(shuf_score) {
        x <- this_perm$spearman_age[this_perm$score == shuf_score]
        data.frame(
            universe = this_real$universe,
            lineage = this_real$lineage,
            control = sub("_perm$", "", shuf_score),
            real_spearman_age = this_real$spearman_age,
            perm_mean = mean(x, na.rm = TRUE),
            perm_sd = sd(x, na.rm = TRUE),
            real_performance = -this_real$spearman_age,
            perm_performance_mean = mean(-x, na.rm = TRUE),
            empirical_p_greater = (sum(x >= this_real$spearman_age, na.rm = TRUE) + 1) /
                (sum(!is.na(x)) + 1),
            empirical_p_more_negative = (sum(x <= this_real$spearman_age, na.rm = TRUE) + 1) /
                (sum(!is.na(x)) + 1),
            empirical_p_performance_greater = (sum(-x >= -this_real$spearman_age, na.rm = TRUE) + 1) /
                (sum(!is.na(x)) + 1),
            stringsAsFactors = FALSE
        )
    }))
}))

empirical_p_tsv <- file.path(out_dir, "01_devscore_ablation_empirical_p.tsv")


############################################################
## 9. Save outputs
############################################################

log_section("Save outputs")

write.table(summary_df, summary_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE)
write.table(perm_df, permutation_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE)
write.table(empirical_p, empirical_p_tsv, sep = "\t", quote = FALSE,
            row.names = FALSE)

saveRDS(
    list(
        summary = summary_df,
        permutation = perm_df,
        empirical_p = empirical_p,
        scores = score_store,
        loop_summary = loop_summary,
        parameters = list(
            input_dir = input_dir,
            out_dir = out_dir,
            inferc_source = inferc_source,
            select_records = select_records,
            n_perm = n_perm,
            perm_chunk_size = perm_chunk_size,
            seed = seed
        )
    ),
    scores_rds
)

plot_summary(summary_df, boxplot_pdf)
plot_permutation(summary_df, perm_df, permutation_pdf)

message("Finished R1C4 developmental-score ablation.")
message("Summary: ", summary_tsv)
message("Permutation: ", permutation_tsv)
message("Empirical P values: ", empirical_p_tsv)
message("RDS: ", scores_rds)

