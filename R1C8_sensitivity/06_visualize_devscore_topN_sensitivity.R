############################################################
## 06_visualize_devscore_topN_sensitivity.R
##
## Reviewer 1 - Comment 8
## Visualization for developmental-score top-N sensitivity.
##
## Purpose:
##   Visualize the output of 01_devscore_topN_sensitivity.R.
##   The plotted spearman_age column is expected to be
##   -Spearman(developmental score, age), matching the positive
##   manuscript direction.
##
## Default input:
##   /home/yanzijun/ZF/scr/R1C8/topN_sensitivity/
##     01_devscore_topN_sensitivity_summary.tsv
##     01_devscore_topN_sensitivity_loop_summary.tsv
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/topN_sensitivity/visualization
############################################################

suppressPackageStartupMessages({
    library(ggplot2)
})


############################################################
## 1. Paths and parameters
############################################################

base_out_dir <- Sys.getenv(
    "R1C8_OUT_DIR",
    unset = "/home/yanzijun/ZF/scr/R1C8"
)

analysis_dir <- Sys.getenv(
    "R1C8_TOPN_OUT_DIR",
    unset = file.path(base_out_dir, "topN_sensitivity")
)

summary_tsv <- Sys.getenv(
    "TOPN_SUMMARY_TSV",
    unset = file.path(analysis_dir, "01_devscore_topN_sensitivity_summary.tsv")
)

loop_summary_tsv <- Sys.getenv(
    "TOPN_LOOP_SUMMARY_TSV",
    unset = file.path(analysis_dir, "01_devscore_topN_sensitivity_loop_summary.tsv")
)

out_dir <- Sys.getenv(
    "R1C8_TOPN_VIS_OUT_DIR",
    unset = file.path(analysis_dir, "visualization")
)

default_top_n <- as.integer(Sys.getenv("TOPN_DEFAULT_UNIQUE_LOOPS", unset = "100000"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

plotting_tsv <- file.path(out_dir, "06_topN_sensitivity_plotting_table.tsv")
line_pdf <- file.path(out_dir, "06_topN_sensitivity_lineplot.pdf")
line_png <- file.path(out_dir, "06_topN_sensitivity_lineplot.png")
delta_pdf <- file.path(out_dir, "06_topN_sensitivity_delta_from_100k.pdf")
delta_png <- file.path(out_dir, "06_topN_sensitivity_delta_from_100k.png")
boxplot_pdf <- file.path(out_dir, "06_topN_sensitivity_lineage_boxplot.pdf")
boxplot_png <- file.path(out_dir, "06_topN_sensitivity_lineage_boxplot.png")
loop_pdf <- file.path(out_dir, "06_topN_sensitivity_loop_selection_diagnostic.pdf")
loop_png <- file.path(out_dir, "06_topN_sensitivity_loop_selection_diagnostic.png")
summary_txt <- file.path(out_dir, "06_visualize_devscore_topN_sensitivity_summary.txt")


############################################################
## 2. Helpers
############################################################

stop_if_missing <- function(path) {
    if (!file.exists(path)) {
        stop("Required file not found: ", path)
    }
}

save_plot <- function(plot, pdf_file, png_file, width, height) {
    ggsave(pdf_file, plot, width = width, height = height, units = "in")
    ggsave(png_file, plot, width = width, height = height, units = "in", dpi = 300)
}

lineage_labels <- c(
    All = "All cells",
    RG_IPC_Astrocytes = "RG/IPC/Astrocytes",
    RG_IPC_OPC_Oligodendrocytes = "RG/IPC/OPC/Oligodendrocytes",
    RG_IPC_EN = "RG/IPC/EN",
    RG_IPC_IN = "RG/IPC/IN"
)

lineage_order <- names(lineage_labels)

lineage_palette <- c(
    "All cells" = "#222222",
    "RG/IPC/Astrocytes" = "#4E79A7",
    "RG/IPC/OPC/Oligodendrocytes" = "#59A14F",
    "RG/IPC/EN" = "#E15759",
    "RG/IPC/IN" = "#B07AA1"
)

theme_r1c8 <- theme_bw(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey95", color = "grey65"),
        strip.text = element_text(color = "grey20", face = "plain", size = 14),
        axis.title = element_text(color = "grey20", face = "plain", size = 14),
        axis.text = element_text(color = "grey20", face = "plain", size = 13),
        legend.title = element_text(color = "grey20", face = "plain", size = 13),
        legend.text = element_text(color = "grey20", face = "plain", size = 12)
    )


############################################################
## 3. Load and validate data
############################################################

stop_if_missing(summary_tsv)
stop_if_missing(loop_summary_tsv)

df <- read.delim(summary_tsv, stringsAsFactors = FALSE, check.names = FALSE)
loop_df <- read.delim(loop_summary_tsv, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c(
    "top_unique_loops",
    "ranked_records_used",
    "unique_loops",
    "lineage",
    "n_cells",
    "spearman_age"
)

missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0L) {
    stop("Summary table is missing columns: ", paste(missing_cols, collapse = ", "))
}

required_loop_cols <- c(
    "top_unique_loops",
    "ranked_records_used",
    "unique_loops_before_trim",
    "unique_loops",
    "lls_rows",
    "lls_cols"
)

missing_loop_cols <- setdiff(required_loop_cols, colnames(loop_df))
if (length(missing_loop_cols) > 0L) {
    stop("Loop summary table is missing columns: ", paste(missing_loop_cols, collapse = ", "))
}

df$top_unique_loops <- as.integer(df$top_unique_loops)
df$ranked_records_used <- as.integer(df$ranked_records_used)
df$unique_loops <- as.integer(df$unique_loops)
df$n_cells <- as.integer(df$n_cells)
df$spearman_age <- as.numeric(df$spearman_age)

loop_df$top_unique_loops <- as.integer(loop_df$top_unique_loops)
loop_df$ranked_records_used <- as.integer(loop_df$ranked_records_used)
loop_df$unique_loops_before_trim <- as.integer(loop_df$unique_loops_before_trim)
loop_df$unique_loops <- as.integer(loop_df$unique_loops)
loop_df$lls_rows <- as.integer(loop_df$lls_rows)
loop_df$lls_cols <- as.integer(loop_df$lls_cols)

if (anyNA(df$top_unique_loops) || anyNA(df$spearman_age)) {
    stop("NA values detected in top_unique_loops or spearman_age.")
}

df$lineage <- factor(df$lineage, levels = lineage_order)
if (anyNA(df$lineage)) {
    stop("Unexpected lineage values detected.")
}

df$lineage_label <- lineage_labels[as.character(df$lineage)]
df$lineage_label <- factor(df$lineage_label, levels = lineage_labels)

default_rows <- df[df$top_unique_loops == default_top_n, ]
if (nrow(default_rows) != length(unique(df$lineage))) {
    stop("Default top-N rows were not found for top_unique_loops=", default_top_n, ".")
}

default_by_lineage <- default_rows[, c("lineage", "spearman_age")]
colnames(default_by_lineage)[2] <- "default_spearman_age"

df <- merge(df, default_by_lineage, by = "lineage", all.x = TRUE, sort = FALSE)
df$delta_from_default <- df$spearman_age - df$default_spearman_age
df$abs_delta_from_default <- abs(df$delta_from_default)
df$top_unique_loops_k <- df$top_unique_loops / 1000

loop_df$top_unique_loops_k <- loop_df$top_unique_loops / 1000
loop_long <- rbind(
    data.frame(
        top_unique_loops_k = loop_df$top_unique_loops_k,
        top_unique_loops = loop_df$top_unique_loops,
        metric = "Ranked records used",
        value = loop_df$ranked_records_used,
        stringsAsFactors = FALSE
    ),
    data.frame(
        top_unique_loops_k = loop_df$top_unique_loops_k,
        top_unique_loops = loop_df$top_unique_loops,
        metric = "Unique loops before trim",
        value = loop_df$unique_loops_before_trim,
        stringsAsFactors = FALSE
    ),
    data.frame(
        top_unique_loops_k = loop_df$top_unique_loops_k,
        top_unique_loops = loop_df$top_unique_loops,
        metric = "Final unique loops",
        value = loop_df$unique_loops,
        stringsAsFactors = FALSE
    )
)

write.table(df, plotting_tsv, sep = "\t", quote = FALSE, row.names = FALSE)


############################################################
## 4. Visualize developmental-score sensitivity
############################################################

line_plot <- ggplot(
    df,
    aes(
        x = top_unique_loops_k,
        y = spearman_age,
        color = lineage_label,
        group = lineage_label
    )
) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    geom_vline(xintercept = default_top_n / 1000, linetype = 2, color = "grey45") +
    scale_x_continuous(breaks = sort(unique(df$top_unique_loops_k))) +
    scale_color_manual(values = lineage_palette, name = "Lineage") +
    labs(
        x = "Top unique peak-pairs (x1000)",
        y = "Developmental correlation score (-Spearman)",
        color = "Lineage"
    ) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_r1c8 +
    theme(legend.position = "bottom")

save_plot(line_plot, line_pdf, line_png, width = 7, height = 5)

delta_plot <- ggplot(
    df,
    aes(
        x = top_unique_loops_k,
        y = delta_from_default,
        color = lineage_label,
        group = lineage_label
    )
) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey45") +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    scale_x_continuous(breaks = sort(unique(df$top_unique_loops_k))) +
    scale_color_manual(values = lineage_palette, name = "Lineage") +
    labs(
        x = "Top unique peak-pairs (x1000)",
        y = paste0("Delta from ", default_top_n / 1000, "k setting"),
        color = "Lineage"
    ) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_r1c8 +
    theme(legend.position = "bottom")

save_plot(delta_plot, delta_pdf, delta_png, width = 7, height = 5)

box_plot <- ggplot(
    df,
    aes(x = factor(top_unique_loops_k), y = spearman_age)
) +
    geom_boxplot(width = 0.55, fill = "grey85", color = "grey30", outlier.shape = NA) +
    geom_point(
        aes(color = lineage_label),
        position = position_jitter(width = 0.08, height = 0),
        size = 2.4
    ) +
    scale_color_manual(values = lineage_palette, name = "Lineage") +
    labs(
        x = "Top unique peak-pairs (x1000)",
        y = "Developmental correlation score (-Spearman)",
        color = "Lineage"
    ) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_r1c8 +
    theme(legend.position = "bottom")

save_plot(box_plot, boxplot_pdf, boxplot_png, width = 7, height = 5)

loop_plot <- ggplot(
    loop_long,
    aes(
        x = top_unique_loops_k,
        y = value / 1000,
        color = metric,
        group = metric
    )
) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    scale_x_continuous(breaks = sort(unique(loop_long$top_unique_loops_k))) +
    labs(
        x = "Target top unique peak-pairs (x1000)",
        y = "Peak-pair records (x1000)",
        color = ""
    ) +
    theme_r1c8 +
    theme(legend.position = "bottom")

save_plot(loop_plot, loop_pdf, loop_png, width = 6.5, height = 4.5)


############################################################
## 5. Summary
############################################################

sink(summary_txt)
cat("Reviewer 1 Comment 8 - top-N developmental-score sensitivity visualization\n")
cat("Input summary TSV: ", summary_tsv, "\n", sep = "")
cat("Input loop summary TSV: ", loop_summary_tsv, "\n", sep = "")
cat("Default top-N: ", default_top_n, "\n", sep = "")
cat("Plotted score: -Spearman(developmental score, age), matching the positive manuscript direction.\n\n")

cat("Top-N values:\n")
print(sort(unique(df$top_unique_loops)))

cat("\nLineage-wise score range:\n")
print(aggregate(
    spearman_age ~ lineage_label,
    data = df,
    FUN = function(x) paste0(sprintf("%.4f", min(x)), " - ", sprintf("%.4f", max(x)))
))

cat("\nMaximum absolute delta from default by lineage:\n")
print(aggregate(abs_delta_from_default ~ lineage_label, data = df, FUN = max))

cat("\nOutput files:\n")
cat("Plotting TSV: ", plotting_tsv, "\n", sep = "")
cat("Line plot PDF: ", line_pdf, "\n", sep = "")
cat("Delta plot PDF: ", delta_pdf, "\n", sep = "")
cat("Boxplot PDF: ", boxplot_pdf, "\n", sep = "")
cat("Loop diagnostic PDF: ", loop_pdf, "\n", sep = "")
sink()

message("Finished top-N sensitivity visualization.")
message("Output directory: ", out_dir)
message("Summary TXT: ", summary_txt)

