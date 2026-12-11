############################################################
## 13_Enhlink_common_subset_Fig1_style_visualization.R
##
## Reviewer 1 - Comment 3 benchmark
## Add Enhlink to the original Fig. 1B/D/F visualization style.
##
## This script intentionally follows the plotting style in:
##   InferC/src/s01_scATAC_scHIC_frontal_cortex/step10_analyzeCount.R
##   InferC/src/s01_scATAC_scHIC_frontal_cortex/step14_analyzeLoopConns.R
##
## It only visualizes outputs from:
##   12_Enhlink_common_subset_metrics.R
############################################################

suppressPackageStartupMessages({
    ## Base R only. If ComplexHeatmap/circlize/grid are installed,
    ## they are used for the Fig. 1B-style heatmap.
})


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
enhlink_dir <- file.path(work_dir, "Enhlink_benchmark")

benchmark_stamp <- Sys.getenv(
    "ENHLINK_BENCHMARK_STAMP",
    unset = "20260912_132314_226759_v2"
)

metrics_dir <- Sys.getenv(
    "ENHLINK_COMMON_SUBSET_METRICS_OUT_DIR",
    unset = file.path(enhlink_dir, "common_subset_metrics", benchmark_stamp)
)

out_dir <- Sys.getenv(
    "ENHLINK_COMMON_SUBSET_FIG_OUT_DIR",
    unset = file.path(enhlink_dir, "common_subset_Fig1_style", benchmark_stamp)
)

method_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_METHOD.rds")
method_rank_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_METHOD_rank01.rds")
count_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_COUNT.rds")
id_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_ID.rds")
cor_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_COR.rds")
auc_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_AUC.rds")
loop_index_rds <- file.path(metrics_dir, "12_Enhlink_common_subset_LOOP_INDEX.rds")
nonloop_index_random_rds <- file.path(
    metrics_dir,
    "12_Enhlink_common_subset_nonLOOP_INDEX_RANDOM.rds"
)
coverage_tsv <- file.path(metrics_dir, "12_Enhlink_panelA_coverage.tsv")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

coverage_pdf <- file.path(out_dir, "Coverage_promoter_associated_universe.pdf")
fig1b_pdf <- file.path(out_dir, "Fig1B_originalStyle_with_Enhlink_commonSubset.pdf")
fig1b_boxplot_pdf <- file.path(
    out_dir,
    "Fig1B_originalStyle_boxplot_with_Enhlink_commonSubset.pdf"
)
fig1d_pdf <- file.path(out_dir, "Fig1D_originalStyle_with_Enhlink_commonSubset.pdf")
fig1f_pdf <- file.path(out_dir, "Fig1F_originalStyle_with_Enhlink_commonSubset.pdf")
fig1f_rank_pdf <- file.path(
    out_dir,
    "Fig1F_originalStyle_rankNormalized_with_Enhlink_commonSubset.pdf"
)
summary_file <- file.path(
    out_dir,
    "13_Enhlink_Fig1BDF_originalStyle_commonSubset_summary.txt"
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


read_tsv <- function(path) {
    read.delim(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )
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

    axis(1, at = seq_len(ncol(z)), labels = colnames(z),
         las = 2, cex.axis = 0.8)
    axis(4, at = seq_len(nrow(z)), labels = rownames(z),
         las = 2, cex.axis = 0.8)

    for (i in seq_len(nrow(z))) {
        for (j in seq_len(ncol(z))) {
            text(j, i, sprintf("%.2f", z[i, j]), cex = 0.8)
        }
    }

    box()
    invisible(FALSE)
}


draw_coverage <- function(coverage) {
    method_order <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "Enhlink")
    coverage <- coverage[match(method_order, coverage$method), ]
    y <- coverage$coverage_fraction
    names(y) <- coverage$method

    barplot(
        y,
        col = c("indianred1", rep("grey60", 4), "darkgreen"),
        border = NA,
        ylim = c(0, 1),
        ylab = "Fraction of scored pairs",
        las = 1
    )
    box(bty = "l")
}


draw_fig1f_xaxis <- function(method_names) {
    axis(
        side = 1,
        at = seq_len(length(method_names) * 2L),
        labels = rep(c("+", "-"), length(method_names)),
        tick = FALSE
    )

    mtext(
        method_names,
        side = 1,
        at = seq(1.5, by = 2, length.out = length(method_names)),
        line = 2.2
    )
}


############################################################
## 3. Load inputs
############################################################

log_section("01. LOAD INPUTS")

require_file(method_rds, "Enhlink common-subset METHOD RDS")
require_file(method_rank_rds, "Enhlink common-subset rank-normalized METHOD RDS")
require_file(count_rds, "Enhlink common-subset COUNT RDS")
require_file(id_rds, "Enhlink common-subset ID RDS")
require_file(cor_rds, "Enhlink common-subset COR RDS")
require_file(auc_rds, "Enhlink common-subset AUC RDS")
require_file(loop_index_rds, "Enhlink common-subset LOOP_INDEX RDS")
require_file(nonloop_index_random_rds, "Enhlink common-subset nonLOOP_INDEX_RANDOM RDS")
require_file(coverage_tsv, "Enhlink coverage table")

METHOD <- as.data.frame(readRDS(method_rds))
METHOD_RANK01 <- as.data.frame(readRDS(method_rank_rds))
COUNT <- as.data.frame(readRDS(count_rds))
ID <- as.character(readRDS(id_rds))
COR <- readRDS(cor_rds)
AUC <- readRDS(auc_rds)
LOOP_INDEX <- as.integer(readRDS(loop_index_rds))
nonLOOP_INDEX_RANDOM <- as.integer(readRDS(nonloop_index_random_rds))
coverage <- read_tsv(coverage_tsv)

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

if (nrow(METHOD_RANK01) != nrow(METHOD)) {
    stop(
        "Rank-normalized METHOD rows (",
        nrow(METHOD_RANK01),
        ") do not match raw METHOD rows (",
        nrow(METHOD),
        ")."
    )
}

rownames(METHOD) <- ID
rownames(METHOD_RANK01) <- ID
rownames(COUNT) <- ID

cat("METHOD rows:", nrow(METHOD), "\n")
cat("METHOD columns:", paste(colnames(METHOD), collapse = ", "), "\n")
cat("COUNT rows:", nrow(COUNT), "\n")
cat("COUNT columns:", paste(colnames(COUNT), collapse = ", "), "\n")
cat("ID length:", length(ID), "\n")
cat("FitHiC loops:", length(LOOP_INDEX), "\n")
cat("Random non-loops:", length(nonLOOP_INDEX_RANDOM), "\n")


############################################################
## 4. Coverage
############################################################

log_section("02. DRAW COVERAGE PANEL")

pdf(
    coverage_pdf,
    width = 4.5,
    height = 5,
    useDingbats = FALSE
)

draw_coverage(coverage)

dev.off()

cat("Coverage PDF:", coverage_pdf, "\n")


############################################################
## 5. Fig. 1B original-style heatmap and boxplot
############################################################

log_section("03. DRAW FIG. 1B ORIGINAL-STYLE HEATMAP AND BOXPLOT")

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

cor_box_cols <- rep("grey60", ncol(COR))
names(cor_box_cols) <- colnames(COR)
cor_box_cols["InferC"] <- "indianred1"
cor_box_cols["ArchR"] <- "purple4"
cor_box_cols["Enhlink"] <- "darkgreen"

boxplot(
    COR,
    col = cor_box_cols[colnames(COR)],
    boxwex = 0.5,
    names = colnames(COR)
)

dev.off()

cat("Fig. 1B-style heatmap PDF:", fig1b_pdf, "\n")
cat("Fig. 1B-style boxplot PDF:", fig1b_boxplot_pdf, "\n")


############################################################
## 6. Fig. 1D original-style AUROC curve
############################################################

log_section("04. DRAW FIG. 1D ORIGINAL-STYLE AUROC CURVE")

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

points(
    x = SHOW_INDEX,
    AUC["Enhlink", SHOW_INDEX],
    col = "darkgreen",
    type = "b",
    pch = 18,
    cex = CEX
)

legend(
    "bottomright",
    legend = c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "Enhlink"),
    col = c("indianred1", "black", "black", "black", "purple4", "darkgreen"),
    pch = c(16, 17, 1, 2, 15, 18),
    lty = 1,
    bty = "n",
    cex = 0.85
)

dev.off()

cat("Fig. 1D-style PDF:", fig1d_pdf, "\n")


############################################################
## 7. Fig. 1F original-style loop/non-loop boxplot
############################################################

log_section("05. DRAW FIG. 1F ORIGINAL-STYLE BOXPLOT")

if (length(LOOP_INDEX) == 0L) {
    stop("No FitHiC loop IDs matched the Enhlink common subset.")
}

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
    METHOD[LOOP_INDEX, "Enhlink"],
    METHOD[nonLOOP_INDEX_RANDOM, "Enhlink"],
    col = c(
        "indianred1",
        "indianred1",
        rep("grey60", 6),
        "purple4",
        "purple4",
        "darkgreen",
        "darkgreen"
    ),
    outline = TRUE,
    cex = 0.1,
    pch = "+",
    names = rep("", 12),
    xaxt = "n"
)

abline(v = 2.5, lty = 2)
abline(v = 4.5, lty = 2)
abline(v = 6.5, lty = 2)
abline(v = 8.5, lty = 2)
abline(v = 10.5, lty = 2)

draw_fig1f_xaxis(colnames(METHOD))

dev.off()

cat("Fig. 1F-style PDF:", fig1f_pdf, "\n")

pdf(
    fig1f_rank_pdf,
    width = 4.5,
    height = 5,
    useDingbats = FALSE
)

boxplot(
    METHOD_RANK01[LOOP_INDEX, "InferC"],
    METHOD_RANK01[nonLOOP_INDEX_RANDOM, "InferC"],
    METHOD_RANK01[LOOP_INDEX, "Cicero"],
    METHOD_RANK01[nonLOOP_INDEX_RANDOM, "Cicero"],
    METHOD_RANK01[LOOP_INDEX, "Pearson"],
    METHOD_RANK01[nonLOOP_INDEX_RANDOM, "Pearson"],
    METHOD_RANK01[LOOP_INDEX, "Spearman"],
    METHOD_RANK01[nonLOOP_INDEX_RANDOM, "Spearman"],
    METHOD_RANK01[LOOP_INDEX, "ArchR"],
    METHOD_RANK01[nonLOOP_INDEX_RANDOM, "ArchR"],
    METHOD_RANK01[LOOP_INDEX, "Enhlink"],
    METHOD_RANK01[nonLOOP_INDEX_RANDOM, "Enhlink"],
    col = c(
        "indianred1",
        "indianred1",
        rep("grey60", 6),
        "purple4",
        "purple4",
        "darkgreen",
        "darkgreen"
    ),
    outline = TRUE,
    cex = 0.1,
    pch = "+",
    names = rep("", 12),
    xaxt = "n",
    ylab = "Within-method percentile rank"
)

abline(v = 2.5, lty = 2)
abline(v = 4.5, lty = 2)
abline(v = 6.5, lty = 2)
abline(v = 8.5, lty = 2)
abline(v = 10.5, lty = 2)

draw_fig1f_xaxis(colnames(METHOD_RANK01))

dev.off()

cat("Fig. 1F rank-normalized PDF:", fig1f_rank_pdf, "\n")


############################################################
## 8. Save summary
############################################################

log_section("06. SAVE SUMMARY")

capture.output(
    {
        cat("Enhlink Fig. 1B/D/F original-style common-subset visualization summary\n")
        cat("======================================================================\n\n")

        cat("Input files:\n")
        cat("METHOD RDS: ", method_rds, "\n", sep = "")
        cat("METHOD rank01 RDS: ", method_rank_rds, "\n", sep = "")
        cat("COUNT RDS: ", count_rds, "\n", sep = "")
        cat("ID RDS: ", id_rds, "\n", sep = "")
        cat("COR RDS: ", cor_rds, "\n", sep = "")
        cat("AUC RDS: ", auc_rds, "\n", sep = "")

        cat("\nDimensions:\n")
        cat("METHOD: ", nrow(METHOD), " x ", ncol(METHOD), "\n", sep = "")
        cat("COUNT: ", nrow(COUNT), " x ", ncol(COUNT), "\n", sep = "")
        cat("ID length: ", length(ID), "\n", sep = "")

        cat("\nFig. 1B COR matrix:\n")
        print(COR)

        cat("\nFig. 1D AUC matrix:\n")
        print(AUC)

        cat("\nFitHiC loop matching:\n")
        cat("Matched loops: ", length(LOOP_INDEX), "\n", sep = "")
        cat("Non-loop sampled: ", length(nonLOOP_INDEX_RANDOM), "\n", sep = "")

        cat("\nImportant Fig. 1F interpretation note:\n")
        cat(
            "The original-style Fig. 1F panel uses raw method scores. ",
            "In the updated main analysis, the Enhlink column is the pair-level ",
            "maximum signed adj_score from Enhlink_directed_links.tsv, not ",
            "-log10(FDR). Fig. 1F is still a raw-score distribution panel, ",
            "not an AUC panel. Because each method has its own score scale, ",
            "absolute vertical positions should not be interpreted as cross-method ",
            "AUC differences. For scale-free interpretation, ",
            "use the AUROC curve in Fig. 1D, the Spearman matrix in Fig. 1B, ",
            "and the rank-normalized Fig. 1F output.\n",
            sep = ""
        )

        cat("\nLoop vs non-loop t-tests:\n")
        for (m in colnames(METHOD)) {
            tt <- t.test(
                METHOD[LOOP_INDEX, m],
                METHOD[nonLOOP_INDEX_RANDOM, m]
            )
            cat(m, ": p = ", tt$p.value, "\n", sep = "")
        }

        cat("\nOutputs:\n")
        cat("Coverage PDF: ", coverage_pdf, "\n", sep = "")
        cat("Fig. 1B heatmap PDF: ", fig1b_pdf, "\n", sep = "")
        cat("Fig. 1B boxplot PDF: ", fig1b_boxplot_pdf, "\n", sep = "")
        cat("Fig. 1D PDF: ", fig1d_pdf, "\n", sep = "")
        cat("Fig. 1F PDF: ", fig1f_pdf, "\n", sep = "")
        cat("Fig. 1F rank-normalized PDF: ", fig1f_rank_pdf, "\n", sep = "")
    },
    file = summary_file
)

cat("Summary:", summary_file, "\n")


############################################################
## 9. Finished
############################################################

log_section("13_Enhlink_common_subset_Fig1_style_visualization.R FINISHED")

