############################################################
## 05_ArchR_Fig1BDF_visualization.R
##
## Reviewer 1 - Comment 3 benchmark
## Add ArchR to the original Fig. 1B/D/F visualization style.
##
## This script intentionally follows the plotting style in:
##   InferC/src/s01_scATAC_scHIC_frontal_cortex/step10_analyzeCount.R
##   InferC/src/s01_scATAC_scHIC_frontal_cortex/step14_analyzeLoopConns.R
##
## Specifically:
##   Fig. 1B style:
##     COR = cor(COUNT, CONNS, method = "spearman")
##     pdf(width = 5, height = 2.5)
##     boxplot(COR, col = c("indianred1", rep("grey60", ...)), boxwex = 0.5)
##
##   Fig. 1D style:
##     pdf(width = 4.5, height = 5)
##     plot(..., ylim = c(0.54, 0.7), xlim = c(1, 10))
##     points(..., type = "b", pch = ...)
##
##   Fig. 1F style:
##     pdf(width = 4.5, height = 5)
##     boxplot(loop, non-loop, loop, non-loop, ...)
##     abline(v = 2.5, 4.5, 6.5, 8.5, lty = 2)
##
## Usage:
##
##   apptainer exec \
##     --bind /home:/home \
##     /home/yanzijun/container/archr.sif \
##     Rscript /home/yanzijun/ZF/scr/R1C3_benchmark/05_ArchR_Fig1BDF_visualization.R \
##     > /home/yanzijun/ZF/scr/R1C3_benchmark/ArchR_benchmark/05_ArchR_Fig1BDF_visualization.log \
##     2>&1
############################################################

suppressPackageStartupMessages({
    ## Base R only. If pROC is installed, it is used to match the
    ## original scripts; otherwise a rank-based AUROC fallback is used.
})


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
archr_dir <- file.path(work_dir, "ArchR_benchmark")

scHIC_dir <- file.path(
    "/home/database/data/inferX/frontal_cortex/scATAC",
    "scHIC"
)

method_rds <- file.path(
    archr_dir,
    "04_fiveMethods_METHOD.rds"
)

count_rds <- file.path(
    archr_dir,
    "04_fiveMethods_COUNT.rds"
)

id_rds <- file.path(
    archr_dir,
    "04_fiveMethods_ID.rds"
)

fithic_file <- file.path(
    scHIC_dir,
    "Merged_loop_within500k_overPeakPair_allinfo.bedpe"
)

out_dir <- file.path(
    archr_dir,
    "Fig1BDF_with_ArchR_originalStyle"
)

dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

fig1b_pdf <- file.path(
    out_dir,
    "Fig1B_originalStyle_with_ArchR.pdf"
)

fig1b_boxplot_pdf <- file.path(
    out_dir,
    "Fig1B_originalStyle_boxplot_with_ArchR.pdf"
)

fig1d_pdf <- file.path(
    out_dir,
    "Fig1D_originalStyle_with_ArchR.pdf"
)

fig1f_pdf <- file.path(
    out_dir,
    "Fig1F_originalStyle_with_ArchR.pdf"
)

summary_file <- file.path(
    out_dir,
    "05_ArchR_Fig1BDF_originalStyle_summary.txt"
)


############################################################
## 2. Helpers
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


clean_name <- function(x) {
    tolower(gsub("[^A-Za-z0-9]+", "", as.character(x)))
}


canonical_method <- function(x) {

    x_chr <- as.character(x)
    x_low <- clean_name(x_chr)

    out <- x_chr
    out[x_low %in% c("d", "inferc", "cosinesimilarity", "cosine", "gls")] <- "InferC"
    out[x_low %in% c("cicero", "ciceroscoaccess", "coaccess")] <- "Cicero"
    out[x_low %in% c("cor", "pearson", "pearsonr")] <- "Pearson"
    out[x_low %in% c("spearman", "spearmanrho")] <- "Spearman"
    out[x_low %in% c("archr", "archrcoaccess", "archrcoaccessscore")] <- "ArchR"

    out
}


select_and_rename_methods <- function(x) {

    x <- as.data.frame(x)
    original_cols <- colnames(x)
    method_names <- canonical_method(original_cols)

    wanted <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR")
    out <- list()

    for (m in wanted) {
        hit <- which(method_names == m)

        if (length(hit) == 0L) {
            stop(
                "Could not find method column for ",
                m,
                ". Available columns: ",
                paste(original_cols, collapse = ", ")
            )
        }

        out[[m]] <- as.numeric(x[[hit[1L]]])
    }

    out <- as.data.frame(out, stringsAsFactors = FALSE)
    colnames(out) <- wanted
    out
}


select_count_all <- function(count) {

    count <- as.data.frame(count)
    cn <- colnames(count)
    cn_clean <- clean_name(cn)

    hit <- which(cn_clean %in% c("all", "combined", "comb"))

    if (length(hit) == 0L) {
        ## The original script used COUNT[, 7] as ALL.
        if (ncol(count) >= 7L) {
            hit <- 7L
        } else {
            hit <- ncol(count)
        }
    }

    as.numeric(count[[hit[1L]]])
}


auc_rank <- function(labels, scores) {

    keep <- !is.na(labels) & !is.na(scores)
    labels <- as.integer(labels[keep])
    scores <- as.numeric(scores[keep])

    n_pos <- as.numeric(sum(labels == 1L))
    n_neg <- as.numeric(sum(labels == 0L))

    if (n_pos == 0 || n_neg == 0) {
        return(NA_real_)
    }

    ranks <- rank(scores, ties.method = "average")

    (sum(ranks[labels == 1L]) - n_pos * (n_pos + 1) / 2) /
        (n_pos * n_neg)
}


calc_auc <- function(labels, scores) {

    if (requireNamespace("pROC", quietly = TRUE)) {
        roc_obj <- pROC::roc(
            response = labels,
            predictor = scores,
            quiet = TRUE,
            direction = "<"
        )
        return(as.numeric(pROC::auc(roc_obj)))
    }

    auc_rank(labels, scores)
}


draw_fig1b_heatmap <- function(cor_mat) {

    if (
        requireNamespace("ComplexHeatmap", quietly = TRUE) &&
        requireNamespace("circlize", quietly = TRUE) &&
        requireNamespace("grid", quietly = TRUE)
    ) {
        col_fun <- circlize::colorRamp2(
            c(0.06, 0.07, 0.08, 0.15),
            c("royalblue3", "skyblue1", "grey95", "indianred1")
        )

        ht <- ComplexHeatmap::Heatmap(
            cor_mat,
            row_title = "",
            name = "v",
            cluster_rows = TRUE,
            cluster_columns = FALSE,
            show_column_dend = TRUE,
            show_row_dend = TRUE,
            show_column_names = TRUE,
            show_row_names = TRUE,
            col = col_fun,
            border = TRUE,
            row_names_side = "right",
            row_names_gp = grid::gpar(fontsize = 10, lineheight = NULL),
            column_names_gp = grid::gpar(fontsize = 10, lineheight = NULL),
            row_names_max_width = ComplexHeatmap::max_text_width(
                rownames(cor_mat),
                gp = grid::gpar(fontsize = 15)
            ),
            column_names_max_height = ComplexHeatmap::max_text_width(
                colnames(cor_mat),
                gp = grid::gpar(fontsize = 15)
            ),
            cell_fun = function(j, i, x, y, width, height, fill) {
                grid::grid.text(
                    sprintf("%.2f", cor_mat[i, j]),
                    x,
                    y,
                    gp = grid::gpar(fontsize = 10)
                )
            }
        )

        print(ht)
        return(invisible(TRUE))
    }

    ## Fallback if ComplexHeatmap is absent from the container.
    op <- par(no.readonly = TRUE)
    on.exit(par(op), add = TRUE)

    par(mar = c(7, 5, 2, 5))

    z <- cor_mat[nrow(cor_mat):1, , drop = FALSE]
    image(
        x = seq_len(ncol(z)),
        y = seq_len(nrow(z)),
        z = t(z),
        col = colorRampPalette(
            c("royalblue3", "skyblue1", "grey95", "indianred1")
        )(100),
        axes = FALSE,
        xlab = "",
        ylab = ""
    )

    axis(
        1,
        at = seq_len(ncol(z)),
        labels = colnames(z),
        las = 2,
        cex.axis = 0.8
    )

    axis(
        4,
        at = seq_len(nrow(z)),
        labels = rownames(z),
        las = 2,
        cex.axis = 0.8
    )

    for (i in seq_len(nrow(z))) {
        for (j in seq_len(ncol(z))) {
            text(
                j,
                i,
                sprintf("%.2f", z[i, j]),
                cex = 0.8
            )
        }
    }

    box()
    invisible(FALSE)
}


parse_peak <- function(x) {

    x <- gsub(":", "-", x, fixed = TRUE)

    z <- regexec(
        "^(chr[^-]+)-([0-9]+)-([0-9]+)$",
        x
    )

    z <- regmatches(x, z)

    ok <- lengths(z) == 4L

    out <- data.frame(
        chr = rep(NA_character_, length(x)),
        start = rep(NA_integer_, length(x)),
        end = rep(NA_integer_, length(x)),
        stringsAsFactors = FALSE
    )

    if (any(ok)) {
        out$chr[ok] <- vapply(z[ok], `[`, character(1), 2)
        out$start[ok] <- as.integer(vapply(z[ok], `[`, character(1), 3))
        out$end[ok] <- as.integer(vapply(z[ok], `[`, character(1), 4))
    }

    out
}


canonical_pair_id <- function(a, b) {

    A <- parse_peak(a)
    B <- parse_peak(b)

    swap <- (
        A$start > B$start |
        (
            A$start == B$start &
            A$end > B$end
        )
    )

    left <- ifelse(swap, b, a)
    right <- ifelse(swap, a, b)

    paste0(left, ".And.", right)
}


pair_from_bedpe <- function(df, start_offset = 0L) {

    peak1 <- paste0(
        df[[1]],
        "-",
        as.integer(df[[2]]) + start_offset,
        "-",
        as.integer(df[[3]])
    )

    peak2 <- paste0(
        df[[4]],
        "-",
        as.integer(df[[5]]) + start_offset,
        "-",
        as.integer(df[[6]])
    )

    canonical_pair_id(peak1, peak2)
}


load_loop_index <- function(fithic_path, candidate_ids) {

    fithic <- read.delim(
        fithic_path,
        header = FALSE,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )

    if (ncol(fithic) < 6L) {
        stop("FitHiC BEDPE file has fewer than 6 columns.")
    }

    ## The original step14 script uses columns 7:12. If present,
    ## try those first; otherwise fall back to canonical BEDPE 1:6.
    loop_ids_7_12 <- character()

    if (ncol(fithic) >= 12L) {
        peak1 <- paste0(
            fithic[[7]],
            "-",
            as.integer(fithic[[8]]),
            "-",
            as.integer(fithic[[9]])
        )

        peak2 <- paste0(
            fithic[[10]],
            "-",
            as.integer(fithic[[11]]),
            "-",
            as.integer(fithic[[12]])
        )

        loop_ids_7_12 <- canonical_pair_id(peak1, peak2)
    }

    loop_ids_1_6_start0 <- pair_from_bedpe(fithic, start_offset = 1L)
    loop_ids_1_6_start1 <- pair_from_bedpe(fithic, start_offset = 0L)

    candidates <- list(
        cols_7_12 = loop_ids_7_12,
        cols_1_6_start0 = loop_ids_1_6_start0,
        cols_1_6_start1 = loop_ids_1_6_start1
    )

    n_match <- vapply(
        candidates,
        function(x) sum(x %in% candidate_ids),
        numeric(1)
    )

    best <- names(which.max(n_match))
    loop_ids <- candidates[[best]]

    list(
        index = which(candidate_ids %in% loop_ids),
        policy = best,
        n_match = as.integer(max(n_match))
    )
}


############################################################
## 3. Load inputs
############################################################

log_section("01. LOAD INPUTS")

require_file(method_rds, "five-method METHOD RDS")
require_file(count_rds, "five-method COUNT RDS")
require_file(id_rds, "five-method ID RDS")
require_file(fithic_file, "FitHiC BEDPE file")

METHOD <- select_and_rename_methods(readRDS(method_rds))
COUNT <- as.data.frame(readRDS(count_rds))
ID <- as.character(readRDS(id_rds))

if (nrow(METHOD) != nrow(COUNT) || nrow(METHOD) != length(ID)) {
    stop(
        "Input dimensions differ: METHOD rows = ",
        nrow(METHOD),
        ", COUNT rows = ",
        nrow(COUNT),
        ", ID length = ",
        length(ID)
    )
}

rownames(METHOD) <- ID
rownames(COUNT) <- ID

cat("METHOD rows:", nrow(METHOD), "\n")
cat("METHOD columns:", paste(colnames(METHOD), collapse = ", "), "\n")
cat("COUNT rows:", nrow(COUNT), "\n")
cat("COUNT columns:", paste(colnames(COUNT), collapse = ", "), "\n")
cat("ID length:", length(ID), "\n")


############################################################
## 4. Fig. 1B original-style heatmap and boxplot
############################################################

log_section("02. DRAW FIG. 1B ORIGINAL-STYLE HEATMAP AND BOXPLOT")

COR <- cor(
    COUNT,
    METHOD,
    method = "spearman",
    use = "pairwise.complete.obs"
)

pdf(
    fig1b_pdf,
    width = 5,
    height = 5,
    useDingbats = FALSE
)

draw_fig1b_heatmap(COR)

dev.off()

pdf(
    fig1b_boxplot_pdf,
    width = 5,
    height = 2.5,
    useDingbats = FALSE
)

boxplot(
    COR,
    col = c("indianred1", rep("grey60", ncol(COR) - 1L)),
    boxwex = 0.5,
    names = colnames(COR)
)

dev.off()

cat("Fig. 1B-style heatmap PDF:", fig1b_pdf, "\n")
cat("Fig. 1B-style boxplot PDF:", fig1b_boxplot_pdf, "\n")


############################################################
## 5. Fig. 1D original-style AUROC curve
############################################################

log_section("03. DRAW FIG. 1D ORIGINAL-STYLE AUROC CURVE")

COUNT_ALL <- select_count_all(COUNT)

AUC <- matrix(
    NA_real_,
    nrow = ncol(METHOD),
    ncol = 10L,
    dimnames = list(colnames(METHOD), as.character(1:10))
)

for (this_cut in 1:10) {

    this_resp <- rep(0L, length(COUNT_ALL))
    this_resp[which(COUNT_ALL >= this_cut)] <- 1L

    for (m in colnames(METHOD)) {
        AUC[m, as.character(this_cut)] <- calc_auc(
            labels = this_resp,
            scores = METHOD[[m]]
        )
    }
}

pdf(
    fig1d_pdf,
    width = 4.5,
    height = 5,
    useDingbats = FALSE
)

SHOW_INDEX <- 1:10
CEX <- 1.5

plot(
    x = SHOW_INDEX,
    y = rep(0, length(SHOW_INDEX)),
    ylim = c(0.54, 0.7),
    col = "white",
    xlim = c(1, 10)
)

points(
    x = SHOW_INDEX,
    AUC["InferC", SHOW_INDEX],
    col = "indianred1",
    type = "b",
    pch = 16,
    cex = CEX
)

points(
    x = SHOW_INDEX,
    AUC["Cicero", SHOW_INDEX],
    col = "black",
    type = "b",
    pch = 17,
    cex = CEX
)

points(
    x = SHOW_INDEX,
    AUC["Pearson", SHOW_INDEX],
    col = "black",
    type = "b",
    pch = 1,
    cex = CEX
)

points(
    x = SHOW_INDEX,
    AUC["Spearman", SHOW_INDEX],
    col = "black",
    type = "b",
    pch = 2,
    cex = CEX
)

points(
    x = SHOW_INDEX,
    AUC["ArchR", SHOW_INDEX],
    col = "purple4",
    type = "b",
    pch = 15,
    cex = CEX
)

legend(
    "bottomright",
    legend = c("InferC", "Cicero", "Pearson", "Spearman", "ArchR"),
    col = c("indianred1", "black", "black", "black", "purple4"),
    pch = c(16, 17, 1, 2, 15),
    lty = 1,
    bty = "n",
    cex = 0.85
)

dev.off()

cat("Fig. 1D-style PDF:", fig1d_pdf, "\n")


############################################################
## 6. Fig. 1F original-style loop/non-loop boxplot
############################################################

log_section("04. DRAW FIG. 1F ORIGINAL-STYLE BOXPLOT")

loop_info <- load_loop_index(
    fithic_path = fithic_file,
    candidate_ids = ID
)

LOOP_INDEX <- loop_info$index
nonLOOP_INDEX <- which(!seq_along(ID) %in% LOOP_INDEX)

if (length(LOOP_INDEX) == 0L) {
    stop("No FitHiC loop IDs matched the five-method candidate universe.")
}

set.seed(123)
nonLOOP_INDEX_RANDOM <- sample(
    nonLOOP_INDEX,
    length(LOOP_INDEX)
)

pdf(
    fig1f_pdf,
    width = 4.5,
    height = 5,
    useDingbats = FALSE
)

boxplot(
    METHOD[LOOP_INDEX, "InferC"],
    METHOD[nonLOOP_INDEX_RANDOM, "InferC"],
    METHOD[LOOP_INDEX, "Cicero"],
    METHOD[nonLOOP_INDEX_RANDOM, "Cicero"],
    METHOD[LOOP_INDEX, "Pearson"],
    METHOD[nonLOOP_INDEX_RANDOM, "Pearson"],
    METHOD[LOOP_INDEX, "Spearman"],
    METHOD[nonLOOP_INDEX_RANDOM, "Spearman"],
    METHOD[LOOP_INDEX, "ArchR"],
    METHOD[nonLOOP_INDEX_RANDOM, "ArchR"],
    col = c(
        "indianred1",
        "indianred1",
        rep("grey60", 6),
        "purple4",
        "purple4"
    ),
    outline = TRUE,
    cex = 0.1,
    pch = "+",
    names = rep("", 10),
    xaxt = "n"
)

abline(v = 2.5, lty = 2)
abline(v = 4.5, lty = 2)
abline(v = 6.5, lty = 2)
abline(v = 8.5, lty = 2)

axis(
    side = 1,
    at = c(1.5, 3.5, 5.5, 7.5, 9.5),
    labels = colnames(METHOD),
    tick = FALSE
)

dev.off()

cat("Fig. 1F-style PDF:", fig1f_pdf, "\n")


############################################################
## 7. Save summary and numerical objects
############################################################

log_section("05. SAVE SUMMARY")

saveRDS(
    COR,
    file.path(out_dir, "Fig1B_COR_with_ArchR.rds")
)

saveRDS(
    AUC,
    file.path(out_dir, "Fig1D_AUC_with_ArchR.rds")
)

capture.output(
    {
        cat("ArchR Fig. 1B/D/F original-style visualization summary\n")
        cat("=====================================================\n\n")

        cat("Input files:\n")
        cat("METHOD RDS: ", method_rds, "\n", sep = "")
        cat("COUNT RDS: ", count_rds, "\n", sep = "")
        cat("ID RDS: ", id_rds, "\n", sep = "")
        cat("FitHiC BEDPE: ", fithic_file, "\n", sep = "")

        cat("\nDimensions:\n")
        cat("METHOD: ", nrow(METHOD), " x ", ncol(METHOD), "\n", sep = "")
        cat("COUNT: ", nrow(COUNT), " x ", ncol(COUNT), "\n", sep = "")
        cat("ID length: ", length(ID), "\n", sep = "")

        cat("\nFig. 1B COR matrix:\n")
        print(COR)

        cat("\nFig. 1D AUC matrix:\n")
        print(AUC)

        cat("\nFitHiC loop matching:\n")
        cat("Policy: ", loop_info$policy, "\n", sep = "")
        cat("Matched loops: ", length(LOOP_INDEX), "\n", sep = "")
        cat("Non-loop sampled: ", length(nonLOOP_INDEX_RANDOM), "\n", sep = "")

        cat("\nLoop vs non-loop t-tests:\n")
        for (m in colnames(METHOD)) {
            tt <- t.test(
                METHOD[LOOP_INDEX, m],
                METHOD[nonLOOP_INDEX_RANDOM, m]
            )
            cat(m, ": p = ", tt$p.value, "\n", sep = "")
        }

        cat("\nOutputs:\n")
        cat("Fig. 1B heatmap PDF: ", fig1b_pdf, "\n", sep = "")
        cat("Fig. 1B boxplot PDF: ", fig1b_boxplot_pdf, "\n", sep = "")
        cat("Fig. 1D PDF: ", fig1d_pdf, "\n", sep = "")
        cat("Fig. 1F PDF: ", fig1f_pdf, "\n", sep = "")
    },
    file = summary_file
)

cat("Summary:", summary_file, "\n")


############################################################
## 8. Finished
############################################################

log_section("05_ArchR_Fig1BDF_visualization.R FINISHED")

