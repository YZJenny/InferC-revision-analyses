############################################################
## 08_visualize_window_sensitivity.R
##
## Reviewer 1 - Comment 8
## Visualization for window sensitivity.
##
## Inputs:
##   window_sensitivity/LLS/04_LLS_window_sensitivity_summary.tsv
##   window_sensitivity/05_devscore_window_sensitivity_summary.tsv
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/window_sensitivity/visualization
############################################################

suppressPackageStartupMessages({
    library(ggplot2)
})

base_out_dir <- Sys.getenv("R1C8_OUT_DIR", unset = "/home/yanzijun/ZF/scr/R1C8")
analysis_dir <- Sys.getenv(
    "R1C8_WINDOW_OUT_DIR",
    unset = file.path(base_out_dir, "window_sensitivity")
)
lls_dir <- Sys.getenv(
    "R1C8_LLS_WINDOW_OUT_DIR",
    unset = file.path(analysis_dir, "LLS")
)
out_dir <- Sys.getenv(
    "R1C8_WINDOW_VIS_OUT_DIR",
    unset = file.path(analysis_dir, "visualization")
)

lls_summary_tsv <- file.path(lls_dir, "04_LLS_window_sensitivity_summary.tsv")
devscore_summary_tsv <- file.path(analysis_dir, "05_devscore_window_sensitivity_summary.tsv")
summary_txt <- file.path(out_dir, "08_visualize_window_sensitivity_summary.txt")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stop_if_missing <- function(path) {
    if (!file.exists(path)) stop("Required file not found: ", path)
}

metric_df <- function(x, metric_name) {
    x[x$metric == metric_name, , drop = FALSE]
}

save_plot <- function(plot, filename, width = 6.5, height = 4.8) {
    ggsave(file.path(out_dir, filename), plot, width = width, height = height,
           units = "in", useDingbats = FALSE)
    ggsave(sub("\\.pdf$", ".png", file.path(out_dir, filename)), plot,
           width = width, height = height, units = "in", dpi = 300)
}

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

lineage_labels <- c(
    All = "All cells",
    RG_IPC_Astrocytes = "RG/IPC/Astrocytes",
    RG_IPC_OPC_Oligodendrocytes = "RG/IPC/OPC/Oligodendrocytes",
    RG_IPC_EN = "RG/IPC/EN",
    RG_IPC_IN = "RG/IPC/IN"
)

lineage_palette <- c(
    "All cells" = "#222222",
    "RG/IPC/Astrocytes" = "#4E79A7",
    "RG/IPC/OPC/Oligodendrocytes" = "#59A14F",
    "RG/IPC/EN" = "#E15759",
    "RG/IPC/IN" = "#B07AA1"
)

cell_type_palette <- c(
    AS = "#4E79A7",
    MG = "#F28E2B",
    NE = "#E15759",
    NI = "#B07AA1",
    OD = "#59A14F",
    OP = "#76B7B2",
    Mean = "#222222"
)

stop_if_missing(lls_summary_tsv)
stop_if_missing(devscore_summary_tsv)

lls <- read.delim(lls_summary_tsv, stringsAsFactors = FALSE, check.names = FALSE)
lls$window_kb <- as.numeric(lls$window_bp) / 1000
lls$value <- as.numeric(lls$value)
plot_windows_kb <- c(250, 500, 750, 1000)
window_label_levels <- c("250", "500", "750", "1 Mb")
lls <- lls[lls$window_kb %in% plot_windows_kb, , drop = FALSE]
lls$window_label <- factor(
    ifelse(lls$window_kb == 1000, "1 Mb", as.character(lls$window_kb)),
    levels = window_label_levels
)

fig2b_cell <- metric_df(lls, "Fig2B_celltype_spearman")
fig2b_mean <- metric_df(lls, "Fig2B_mean_spearman")
fig2b_mean$label <- "Mean"
fig2b_line_df <- rbind(fig2b_cell, fig2b_mean)
fig2b_line_df$label <- factor(
    fig2b_line_df$label,
    levels = c(sort(unique(fig2b_cell$label)), "Mean")
)
fig2b_colors <- cell_type_palette[levels(fig2b_line_df$label)]
if (anyNA(fig2b_colors)) {
    fallback_colors <- c(
        "#4E79A7", "#F28E2B", "#E15759", "#76B7B2",
        "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7"
    )
    fig2b_colors[is.na(fig2b_colors)] <- fallback_colors[seq_len(sum(is.na(fig2b_colors)))]
}

p_fig2b_line <- ggplot(
    fig2b_line_df,
    aes(x = window_label, y = value, color = label, group = label)
) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    scale_color_manual(values = fig2b_colors, name = "Cell type", drop = FALSE) +
    labs(
        x = "Candidate window",
        y = "Spearman correlation with experimental scHi-C signal"
    ) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_r1c8 +
    theme(legend.position = "bottom")
save_plot(p_fig2b_line, "08_LLS_window_Fig2B_celltype_mean_spearman_line.pdf", width = 7.2, height = 5.2)

p_fig2b_mean <- ggplot(fig2b_mean, aes(x = window_label, y = value)) +
    geom_col(width = 0.55, fill = "#B2182B", alpha = 0.88) +
    geom_point(size = 2.4, color = "#222222") +
    geom_text(aes(label = sprintf("%.3f", value)), vjust = -0.55, size = 4.2) +
    labs(x = "Candidate window", y = "Mean Spearman correlation") +
    theme_r1c8
save_plot(p_fig2b_mean, "08_LLS_window_Fig2B_mean_spearman_bar.pdf", width = 5.6, height = 4.8)

dev <- read.delim(devscore_summary_tsv, stringsAsFactors = FALSE, check.names = FALSE)
dev$window_kb <- as.numeric(dev$window_bp) / 1000
dev$spearman_age <- as.numeric(dev$spearman_age)
dev <- dev[dev$window_kb %in% plot_windows_kb, , drop = FALSE]
dev$window_label <- factor(
    ifelse(dev$window_kb == 1000, "1 Mb", as.character(dev$window_kb)),
    levels = window_label_levels
)
dev$lineage_label <- lineage_labels[dev$lineage]
dev$lineage_label <- factor(dev$lineage_label, levels = lineage_labels)

p_dev <- ggplot(dev, aes(x = window_label, y = spearman_age, color = lineage_label,
                         group = lineage_label)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    scale_color_manual(values = lineage_palette, name = "Lineage") +
    labs(x = "Candidate window",
         y = "Developmental correlation score (-Spearman)") +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_r1c8 +
    theme(legend.position = "bottom")
save_plot(p_dev, "08_devscore_window_sensitivity_lineplot.pdf", width = 7, height = 5)

sink(summary_txt)
cat("Reviewer 1 Comment 8 - window sensitivity visualization\n")
cat("LLS summary TSV: ", lls_summary_tsv, "\n", sep = "")
cat("Devscore summary TSV: ", devscore_summary_tsv, "\n", sep = "")
cat("Output directory: ", out_dir, "\n\n", sep = "")
cat("Displayed windows: ", paste(window_label_levels, collapse = ", "), "\n", sep = "")
cat("Generated PDFs:\n")
print(list.files(out_dir, pattern = "^08_.*\\.pdf$", full.names = TRUE))
sink()

message("Finished window sensitivity visualization.")
message("Output directory: ", out_dir)
