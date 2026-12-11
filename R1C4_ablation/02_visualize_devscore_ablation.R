############################################################
## 02_visualize_devscore_ablation.R
##
## Reviewer 1 - Comment 4
## Independent visualization for developmental-score ablation.
##
## Purpose:
##   Generate clean panel A/B figures from the existing output of
##   01_devscore_ablation.R. This script only reads the summary table;
##   it does not rerun InferC, LLS, permutation, bootstrap, or P-value
##   calculations.
##
## Input:
##   01_devscore_ablation_summary.tsv
##
## Outputs:
##   02_devscore_ablation_panelAB_4methods.pdf/png
##   02_devscore_ablation_panelAB_no_anchor.pdf/png
##   02_devscore_ablation_plotting_table.tsv
##
## Example:
##   Rscript /home/yanzijun/ZF/scr/R1C4/02_visualize_devscore_ablation.R
############################################################


############################################################
## 1. Paths
############################################################

out_dir <- Sys.getenv(
    "R1C4_OUT_DIR",
    unset = "/home/yanzijun/ZF/scr/R1C4"
)

summary_tsv <- Sys.getenv(
    "R1C4_SUMMARY_TSV",
    unset = file.path(out_dir, "01_devscore_ablation_summary.tsv")
)

panel4_pdf <- file.path(out_dir, "02_devscore_ablation_panelAB_4methods.pdf")
panel4_png <- file.path(out_dir, "02_devscore_ablation_panelAB_4methods.png")
panel3_pdf <- file.path(out_dir, "02_devscore_ablation_panelAB_no_anchor.pdf")
panel3_png <- file.path(out_dir, "02_devscore_ablation_panelAB_no_anchor.png")
plotting_tsv <- file.path(out_dir, "02_devscore_ablation_plotting_table.tsv")


############################################################
## 2. Helpers and labels
############################################################

stop_if_missing <- function(path) {
    if (!file.exists(path)) {
        stop("Required file not found: ", path)
    }
}

read_tsv <- function(path) {
    stop_if_missing(path)
    read.table(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
}

lineage_levels <- c(
    "All",
    "RG_IPC_Astrocytes",
    "RG_IPC_OPC_Oligodendrocytes",
    "RG_IPC_EN",
    "RG_IPC_IN"
)

lineage_labels <- c(
    All = "All\ncells",
    RG_IPC_Astrocytes = "RG-IPC\nAstro",
    RG_IPC_OPC_Oligodendrocytes = "RG-IPC\nOPC/Oligo",
    RG_IPC_EN = "RG-IPC\nEN",
    RG_IPC_IN = "RG-IPC\nIN"
)

method_labels <- c(
    Full = "Full InferC score",
    LLS_only = "LLS only",
    Full_peak_mean = "Peak-level PhyloP shuffle",
    Full_anchor_pair_mean = "Anchor-pair shuffle"
)

method_colors <- c(
    Full = "#D62728",
    LLS_only = "#4D4D4D",
    Full_peak_mean = "#2B6CB0",
    Full_anchor_pair_mean = "#D98C00"
)

method_pch <- c(
    Full = 16,
    LLS_only = 16,
    Full_peak_mean = 17,
    Full_anchor_pair_mean = 15
)

make_offsets <- function(methods) {
    if (length(methods) == 4) {
        out <- c(-0.27, -0.09, 0.09, 0.27)
    } else if (length(methods) == 3) {
        out <- c(-0.20, 0, 0.20)
    } else {
        out <- seq(-0.25, 0.25, length.out = length(methods))
    }
    names(out) <- methods
    out
}


############################################################
## 3. Load and reshape
############################################################

summary_df <- read_tsv(summary_tsv)

all_methods <- c(
    "Full",
    "LLS_only",
    "Full_peak_mean",
    "Full_anchor_pair_mean"
)

plot_df <- subset(
    summary_df,
    score %in% all_methods & lineage %in% lineage_levels
)

plot_df$performance <- -plot_df$spearman_age
plot_df$lineage <- factor(plot_df$lineage, levels = lineage_levels)
plot_df$score <- factor(plot_df$score, levels = all_methods)

write.table(
    plot_df,
    plotting_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


############################################################
## 4. Plotting
############################################################

draw_panel <- function(universe_name, panel_title, methods, show_legend = FALSE) {
    this_df <- subset(plot_df, universe == universe_name & score %in% methods)
    offsets <- make_offsets(methods)

    plot(
        NA,
        xlim = c(0.35, length(lineage_levels) + 0.65),
        ylim = c(-0.30, 1.02),
        xaxt = "n",
        xlab = "",
        ylab = "Developmental-order association (-Spearman rho)",
        main = panel_title,
        bty = "l"
    )

    for (i in seq_along(lineage_levels)) {
        rect(
            xleft = i - 0.46,
            ybottom = -0.30,
            xright = i + 0.46,
            ytop = 1.02,
            col = ifelse(i == 1, "grey94", "white"),
            border = "grey86"
        )
    }

    #abline(h = 0, lty = 2, col = "grey65")

    axis(
        side = 1,
        at = seq_along(lineage_levels),
        labels = lineage_labels[lineage_levels],
        tick = FALSE,
        cex.axis = 0.76,
        line = 0.55
    )

    for (m in methods) {
        method_df <- subset(this_df, score == m)
        method_df <- method_df[match(lineage_levels, as.character(method_df$lineage)), ]

        x <- seq_along(lineage_levels) + offsets[m]
        y <- method_df$performance

        points(
            x,
            y,
            pch = method_pch[m],
            col = method_colors[m],
            bg = method_colors[m],
            cex = ifelse(m == "Full", 1.20, 1.00),
            lwd = 1.2
        )
    }

    if (show_legend) {
        legend(
            "bottomleft",
            legend = method_labels[methods],
            col = method_colors[methods],
            pch = method_pch[methods],
            pt.cex = ifelse(methods == "Full", 1.20, 1.00),
            bty = "n",
            cex = 0.82,
            y.intersp = 1.12
        )
    }
}

plot_panel_ab <- function(file, type = c("pdf", "png"), methods) {
    type <- match.arg(type)
    if (type == "pdf") {
        pdf(file, width = 12.2, height = 5.1)
    } else {
        if (!capabilities("cairo")) {
            warning("Cairo PNG device is unavailable; skipping PNG output: ", file)
            return(invisible(FALSE))
        }
        png(file, width = 3900, height = 1650, res = 300)
        png(file, width = 3900, height = 1650, res = 300, type = "cairo")
    }

    old_par <- par(no.readonly = TRUE)
    on.exit({
        par(old_par)
        dev.off()
    }, add = TRUE)

    par(
        mfrow = c(1, 2),
        mar = c(5.8, 4.8, 3.1, 1.0),
        oma = c(0, 0, 0, 0),
        las = 1,
        xpd = FALSE
    )

    draw_panel("Original", "A  Original universe", methods, show_legend = TRUE)
    draw_panel("GLS_only", "B  GLS-only universe", methods, show_legend = FALSE)
    invisible(TRUE)
}

methods_4 <- c("Full", "LLS_only", "Full_peak_mean", "Full_anchor_pair_mean")
methods_3 <- c("Full", "LLS_only", "Full_peak_mean")

plot_panel_ab(panel4_pdf, "pdf", methods_4)
plot_panel_ab(panel4_png, "png", methods_4)
plot_panel_ab(panel3_pdf, "pdf", methods_3)
plot_panel_ab(panel3_png, "png", methods_3)

message("Four-method panel PDF: ", panel4_pdf)
message("Four-method panel PNG: ", panel4_png)
message("No-anchor panel PDF: ", panel3_pdf)
message("No-anchor panel PNG: ", panel3_png)
message("Plotting table: ", plotting_tsv)
