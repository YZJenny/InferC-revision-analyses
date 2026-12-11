############################################################
## 22_R1C3_common_subset_Fig1_style_with_ChromaFold.R
##
## Reviewer 1 - Comment 3 benchmark
##
## Purpose:
##   Draw Fig. 1-style panels for the original four methods, ArchR,
##   and ChromaFold on the six-method common subset produced by:
##     21_R1C3_common_subset_metrics_with_ChromaFold.R
############################################################

suppressPackageStartupMessages({
    ## Base R only. If ComplexHeatmap/circlize/grid are installed,
    ## they are used for the Fig. 1B-style heatmap.
})

############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"
out_root <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_OUT_ROOT",
    unset = file.path(work_dir, "R1C3_common_subset_with_ChromaFold")
)

metrics_dir <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_METRICS_OUT_DIR",
    unset = file.path(out_root, "metrics")
)

out_dir <- Sys.getenv(
    "R1C3_COMMON_SUBSET_CHROMAFOLD_FIG_OUT_DIR",
    unset = file.path(out_root, "figures")
)

method_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_METHOD.rds")
method_rank_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_METHOD_rank01.rds")
count_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_COUNT.rds")
id_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_ID.rds")
cor_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_COR.rds")
auc_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_AUC.rds")
loop_index_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_LOOP_INDEX.rds")
nonloop_index_random_rds <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_nonLOOP_INDEX_RANDOM.rds")
coverage_tsv <- file.path(metrics_dir, "21_common_subset_with_ChromaFold_coverage.tsv")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

coverage_pdf <- file.path(out_dir, "Coverage_commonSubset_with_ChromaFold.pdf")
fig1b_pdf <- file.path(out_dir, "Fig1B_originalStyle_commonSubset_with_ChromaFold.pdf")
fig1b_boxplot_pdf <- file.path(out_dir, "Fig1B_originalStyle_boxplot_commonSubset_with_ChromaFold.pdf")
fig1d_pdf <- file.path(out_dir, "Fig1D_originalStyle_commonSubset_with_ChromaFold.pdf")
fig1f_pdf <- file.path(out_dir, "Fig1F_originalStyle_commonSubset_with_ChromaFold.pdf")
fig1f_single_axis_pdf <- file.path(out_dir, "Fig1F_originalStyle_singleAxis_commonSubset_with_ChromaFold.pdf")
fig1f_axis_tsv <- file.path(out_dir, "Fig1F_originalStyle_compressedYAxis.tsv")
fig1f_rank_pdf <- file.path(out_dir, "Fig1F_originalStyle_rankNormalized_commonSubset_with_ChromaFold.pdf")
summary_file <- file.path(out_dir, "22_commonSubset_Fig1_style_with_ChromaFold_summary.txt")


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
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE,
               quote = "", comment.char = "")
}

method_order <- c("InferC", "Cicero", "Pearson", "Spearman", "ArchR", "ChromaFold")
method_col <- c(
    InferC = "indianred1",
    Cicero = "grey45",
    Pearson = "grey45",
    Spearman = "grey45",
    ArchR = "purple4",
    ChromaFold = "steelblue4"
)
method_pch <- c(
    InferC = 16,
    Cicero = 17,
    Pearson = 1,
    Spearman = 2,
    ArchR = 15,
    ChromaFold = 18
)

draw_fig1b_heatmap <- function(cor_mat) {
    zlim <- range(cor_mat, na.rm = TRUE)
    mid <- mean(zlim)

    if (
        requireNamespace("ComplexHeatmap", quietly = TRUE) &&
        requireNamespace("circlize", quietly = TRUE) &&
        requireNamespace("grid", quietly = TRUE)
    ) {
        col_fun <- circlize::colorRamp2(
            c(zlim[1], mid, zlim[2]),
            c("royalblue3", "grey95", "indianred1")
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
        col = colorRampPalette(c("royalblue3", "grey95", "indianred1"))(100),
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
    coverage <- coverage[match(method_order, coverage$method), ]
    y <- coverage$coverage_fraction_candidate_universe
    names(y) <- coverage$method
    barplot(
        y,
        col = method_col[names(y)],
        border = NA,
        ylim = c(0, 1),
        ylab = "Fraction of candidate pairs with score",
        las = 1
    )
    abline(h = coverage$common_subset_fraction_candidate_universe[1],
           lty = 2, col = "grey30")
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

facet_ylim <- function(x, lower_q = 0.01, upper_q = 0.99) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) {
        return(c(0, 1))
    }

    lim <- as.numeric(quantile(x, probs = c(lower_q, upper_q),
                               na.rm = TRUE, names = FALSE))
    if (!all(is.finite(lim)) || lim[1L] == lim[2L]) {
        lim <- range(x, na.rm = TRUE)
    }
    if (lim[1L] == lim[2L]) {
        pad <- max(abs(lim[1L]) * 0.05, 1e-6)
        lim <- lim + c(-pad, pad)
    } else {
        pad <- diff(lim) * 0.08
        lim <- lim + c(-pad, pad)
    }
    lim
}

make_compressed_axis <- function(box_args, method_names,
                                 break_start = as.numeric(Sys.getenv("FIG1F_Y_BREAK_START", "2")),
                                 break_end = as.numeric(Sys.getenv("FIG1F_Y_BREAK_END", "6"))) {
    all_y <- unlist(box_args, use.names = FALSE)
    all_y <- all_y[is.finite(all_y)]
    if (length(all_y) == 0L) {
        stop("No finite Fig. 1F scores to plot.")
    }

    raw_min <- min(all_y, na.rm = TRUE)
    raw_max <- max(all_y, na.rm = TRUE)
    if (!is.finite(raw_max) || raw_max <= raw_min) {
        raw_max <- max(all_y, na.rm = TRUE)
    }

    if (!is.finite(break_start) || !is.finite(break_end) || break_end <= break_start) {
        stop("Invalid Fig. 1F y-axis break: start=", break_start, ", end=", break_end)
    }

    lower_max <- break_start
    upper_min <- break_end
    lower_span <- max(lower_max - raw_min, 1e-6)
    gap <- lower_span * 0.08
    display_max <- if (raw_max > upper_min) {
        lower_max + gap + (raw_max - upper_min)
    } else {
        lower_max
    }

    transform_y <- function(y) {
        ifelse(y <= lower_max,
               y,
               ifelse(y < upper_min,
                      NA_real_,
                      lower_max + gap + (y - upper_min)))
    }

    list(
        transform = transform_y,
        raw_min = raw_min,
        lower_max = lower_max,
        upper_min = upper_min,
        raw_max = raw_max,
        gap = gap,
        display_max = display_max
    )
}

draw_fig1f_compressed_axis <- function(box_args, box_cols, method_names) {
    axis_info <- make_compressed_axis(box_args, method_names)
    box_args_transformed <- lapply(box_args, axis_info$transform)

    lower_ticks <- pretty(c(axis_info$raw_min, axis_info$lower_max), n = 4)
    lower_ticks <- lower_ticks[
        lower_ticks >= axis_info$raw_min & lower_ticks <= axis_info$lower_max
    ]
    upper_ticks <- pretty(c(axis_info$upper_min, axis_info$raw_max), n = 3)
    upper_ticks <- upper_ticks[
        upper_ticks >= axis_info$upper_min & upper_ticks <= axis_info$raw_max
    ]
    y_ticks_raw <- unique(c(lower_ticks, upper_ticks))
    y_ticks_display <- axis_info$transform(y_ticks_raw)

    do.call(
        boxplot,
        c(
            box_args_transformed,
            list(
                col = box_cols,
                outline = TRUE,
                cex = 0.1,
                pch = "+",
                names = rep("", length(box_args_transformed)),
                xaxt = "n",
                yaxt = "n",
                ylim = c(axis_info$raw_min, axis_info$display_max),
                ylab = "Raw score"
            )
        )
    )
    axis(2, at = y_ticks_display, labels = format(signif(y_ticks_raw, 3)),
         las = 1)
    box(bty = "l")
    abline(
        h = axis_info$lower_max + axis_info$gap / 2,
        lty = 3,
        col = "grey75"
    )
    mtext(
        sprintf("y-axis break: %.3g-%.3g", axis_info$lower_max, axis_info$upper_min),
        side = 3,
        line = 0.2,
          adj = 0, cex = 0.7, col = "grey35")
    abline(v = seq(2.5, by = 2, length.out = length(method_names) - 1L), lty = 2)
    draw_fig1f_xaxis(method_names)

    data.frame(
        raw_min = axis_info$raw_min,
        y_break_start_raw = axis_info$lower_max,
        y_break_end_raw = axis_info$upper_min,
        upper_segment_max_raw = axis_info$raw_max,
        gap_display_units = axis_info$gap,
        upper_segment_scale = 1,
        raw_values_inside_break_are_hidden = sum(
            unlist(box_args, use.names = FALSE) > axis_info$lower_max &
                unlist(box_args, use.names = FALSE) < axis_info$upper_min,
            na.rm = TRUE
        ),
        stringsAsFactors = FALSE
    )
}

plot_auc_curves <- function(AUC) {
    SHOW_INDEX <- 1:10
    y <- AUC[, as.character(SHOW_INDEX), drop = FALSE]
    yr <- range(y, na.rm = TRUE)
    pad <- max(0.02, diff(yr) * 0.12)
    ylim <- c(max(0, yr[1] - pad), min(1, yr[2] + pad))

    plot(
        x = SHOW_INDEX,
        y = rep(NA_real_, length(SHOW_INDEX)),
        ylim = ylim,
        xlim = c(1, 10),
        xlab = "COUNT_ALL threshold",
        ylab = "AUROC",
        las = 1
    )
    abline(h = 0.5, lty = 3, col = "grey70")

    for (m in method_order) {
        points(
            x = SHOW_INDEX,
            y = AUC[m, as.character(SHOW_INDEX)],
            col = method_col[m],
            type = "b",
            pch = method_pch[m],
            cex = 1.4
        )
    }

    legend(
        "bottomright",
        legend = method_order,
        col = method_col[method_order],
        pch = method_pch[method_order],
        lty = 1,
        bty = "n",
        cex = 0.85
    )
}


############################################################
## 3. Load inputs
############################################################

log_section("01. LOAD INPUTS")

require_file(method_rds, "common-subset METHOD RDS")
require_file(method_rank_rds, "common-subset rank-normalized METHOD RDS")
require_file(count_rds, "common-subset COUNT RDS")
require_file(id_rds, "common-subset ID RDS")
require_file(cor_rds, "common-subset COR RDS")
require_file(auc_rds, "common-subset AUC RDS")
require_file(loop_index_rds, "common-subset LOOP_INDEX RDS")
require_file(nonloop_index_random_rds, "common-subset nonLOOP_INDEX_RANDOM RDS")
require_file(coverage_tsv, "common-subset coverage table")

METHOD <- as.data.frame(readRDS(method_rds))
METHOD_RANK01 <- as.data.frame(readRDS(method_rank_rds))
COUNT <- as.data.frame(readRDS(count_rds))
ID <- as.character(readRDS(id_rds))
COR <- readRDS(cor_rds)
AUC <- readRDS(auc_rds)
LOOP_INDEX <- as.integer(readRDS(loop_index_rds))
nonLOOP_INDEX_RANDOM <- as.integer(readRDS(nonloop_index_random_rds))
coverage <- read_tsv(coverage_tsv)

METHOD <- METHOD[, method_order, drop = FALSE]
METHOD_RANK01 <- METHOD_RANK01[, method_order, drop = FALSE]
COR <- COR[, method_order, drop = FALSE]
AUC <- AUC[method_order, , drop = FALSE]

if (nrow(METHOD) != nrow(COUNT) || nrow(METHOD) != length(ID)) {
    stop("Input dimensions differ.")
}
if (nrow(METHOD_RANK01) != nrow(METHOD)) {
    stop("Rank-normalized METHOD rows do not match raw METHOD rows.")
}

rownames(METHOD) <- ID
rownames(METHOD_RANK01) <- ID
rownames(COUNT) <- ID

cat("METHOD rows:", nrow(METHOD), "\n")
cat("METHOD columns:", paste(colnames(METHOD), collapse = ", "), "\n")
cat("COUNT rows:", nrow(COUNT), "\n")
cat("FitHiC loops:", length(LOOP_INDEX), "\n")
cat("Random non-loops:", length(nonLOOP_INDEX_RANDOM), "\n")


############################################################
## 4. Coverage
############################################################

log_section("02. DRAW COVERAGE PANEL")

pdf(coverage_pdf, width = 4.8, height = 5, useDingbats = FALSE)
draw_coverage(coverage)
dev.off()
cat("Coverage PDF:", coverage_pdf, "\n")


############################################################
## 5. Fig. 1B-style panels
############################################################

log_section("03. DRAW FIG. 1B-STYLE HEATMAP AND BOXPLOT")

pdf(fig1b_pdf, width = 5.4, height = 5, useDingbats = FALSE)
draw_fig1b_heatmap(COR)
dev.off()

pdf(fig1b_boxplot_pdf, width = 5.4, height = 2.6, useDingbats = FALSE)
boxplot(
    COR,
    col = method_col[colnames(COR)],
    boxwex = 0.5,
    names = colnames(COR),
    las = 2,
    ylab = "Spearman correlation"
)
dev.off()

cat("Fig. 1B-style heatmap PDF:", fig1b_pdf, "\n")
cat("Fig. 1B-style boxplot PDF:", fig1b_boxplot_pdf, "\n")


############################################################
## 6. Fig. 1D-style AUROC curve
############################################################

log_section("04. DRAW FIG. 1D-STYLE AUROC CURVE")

pdf(fig1d_pdf, width = 4.8, height = 5, useDingbats = FALSE)
plot_auc_curves(AUC)
dev.off()
cat("Fig. 1D-style PDF:", fig1d_pdf, "\n")


############################################################
## 7. Fig. 1F-style loop/non-loop boxplots
############################################################

log_section("05. DRAW FIG. 1F-STYLE BOXPLOTS")

if (length(LOOP_INDEX) == 0L) {
    stop("No FitHiC loops matched the common subset.")
}

box_args <- list()
box_cols <- character()
for (m in method_order) {
    box_args[[length(box_args) + 1L]] <- METHOD[LOOP_INDEX, m]
    box_args[[length(box_args) + 1L]] <- METHOD[nonLOOP_INDEX_RANDOM, m]
    box_cols <- c(box_cols, method_col[m], method_col[m])
}

pdf(fig1f_single_axis_pdf, width = 5.2, height = 5, useDingbats = FALSE)
do.call(
    boxplot,
    c(
        box_args,
        list(
            col = box_cols,
            outline = TRUE,
            cex = 0.1,
            pch = "+",
            names = rep("", length(box_args)),
            xaxt = "n"
        )
    )
)
abline(v = seq(2.5, by = 2, length.out = length(method_order) - 1L), lty = 2)
draw_fig1f_xaxis(method_order)
dev.off()
cat("Fig. 1F single-axis raw-score PDF:", fig1f_single_axis_pdf, "\n")

pdf(fig1f_pdf, width = 5.2, height = 5, useDingbats = FALSE)
fig1f_axis_info <- draw_fig1f_compressed_axis(
    box_args = box_args,
    box_cols = box_cols,
    method_names = method_order
)
dev.off()
write.table(fig1f_axis_info, fig1f_axis_tsv, sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = TRUE)
cat("Fig. 1F compressed-y raw-score PDF:", fig1f_pdf, "\n")
cat("Fig. 1F compressed-y axis TSV:", fig1f_axis_tsv, "\n")

rank_box_args <- list()
for (m in method_order) {
    rank_box_args[[length(rank_box_args) + 1L]] <- METHOD_RANK01[LOOP_INDEX, m]
    rank_box_args[[length(rank_box_args) + 1L]] <- METHOD_RANK01[nonLOOP_INDEX_RANDOM, m]
}

pdf(fig1f_rank_pdf, width = 5.2, height = 5, useDingbats = FALSE)
do.call(
    boxplot,
    c(
        rank_box_args,
        list(
            col = box_cols,
            outline = TRUE,
            cex = 0.1,
            pch = "+",
            names = rep("", length(rank_box_args)),
            xaxt = "n",
            ylab = "Within-method percentile rank"
        )
    )
)
abline(v = seq(2.5, by = 2, length.out = length(method_order) - 1L), lty = 2)
draw_fig1f_xaxis(method_order)
dev.off()
cat("Fig. 1F rank-normalized PDF:", fig1f_rank_pdf, "\n")


############################################################
## 8. Save summary
############################################################

log_section("06. SAVE SUMMARY")

capture.output(
    {
        cat("R1C3 Fig. 1-style common-subset visualization with ChromaFold\n")
        cat("============================================================\n\n")
        cat("Input metrics directory: ", metrics_dir, "\n", sep = "")
        cat("Output figure directory: ", out_dir, "\n\n", sep = "")
        cat("METHOD: ", nrow(METHOD), " x ", ncol(METHOD), "\n", sep = "")
        cat("COUNT: ", nrow(COUNT), " x ", ncol(COUNT), "\n", sep = "")
        cat("ID length: ", length(ID), "\n", sep = "")
        cat("Matched FitHiC loops: ", length(LOOP_INDEX), "\n", sep = "")
        cat("Sampled non-loops: ", length(nonLOOP_INDEX_RANDOM), "\n\n", sep = "")

        cat("Fig. 1B COR matrix:\n")
        print(COR)
        cat("\nFig. 1D AUC matrix:\n")
        print(AUC)

        cat("\nImportant interpretation note:\n")
        cat(
            "Fig. 1F raw-score distributions should not be compared by ",
            "absolute vertical scale across methods, because each method has ",
            "a different score scale. Use the AUROC curve, Spearman matrix, ",
            "and rank-normalized Fig. 1F panel for scale-free interpretation.\n",
            sep = ""
        )
        cat(
            "The main raw-score Fig. 1F keeps all methods in one panel and ",
            "uses a fixed y-axis break from 2 to 6. Tick labels remain on ",
            "the original raw-score scale, while values inside the break are ",
            "hidden so lower-score method distributions remain visible.\n",
            sep = ""
        )

        cat("\nLoop vs sampled non-loop t-tests:\n")
        for (m in method_order) {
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
        cat("Fig. 1F compressed-y raw-score PDF: ", fig1f_pdf, "\n", sep = "")
        cat("Fig. 1F single-axis raw-score PDF: ", fig1f_single_axis_pdf, "\n", sep = "")
        cat("Fig. 1F compressed-y axis TSV: ", fig1f_axis_tsv, "\n", sep = "")
        cat("Fig. 1F rank-normalized PDF: ", fig1f_rank_pdf, "\n", sep = "")
    },
    file = summary_file
)

cat("Summary:", summary_file, "\n")

log_section("22_R1C3_common_subset_Fig1_style_with_ChromaFold.R FINISHED")
