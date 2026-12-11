############################################################
## 07_visualize_sigmoid_AB_sensitivity.R
##
## Reviewer 1 - Comment 8
## Visualization for sigmoid A/B sensitivity.
##
## Purpose:
##   Visualize the outputs of:
##     02_LLS_sigmoid_AB_sensitivity.R
##     03_devscore_sigmoid_AB_sensitivity.R
##   This script does not rerun InferC; it only reads the summary
##   tables and creates publication-ready diagnostic panels.
##   The plotted spearman_age column is expected to be
##   -Spearman(score, age), matching the positive manuscript direction.
##
## Default input:
##   /home/yanzijun/ZF/scr/R1C8/sigmoid_AB_sensitivity/
##     03_devscore_sigmoid_AB_sensitivity_summary.tsv
##
## Default output:
##   /home/yanzijun/ZF/scr/R1C8/sigmoid_AB_sensitivity/visualization
##
## Example:
##   Rscript /home/yanzijun/ZF/scr/R1C8/07_visualize_sigmoid_AB_sensitivity.R \
##     > /home/yanzijun/ZF/scr/R1C8/sigmoid_AB_sensitivity/visualization/07_visualize_sigmoid_AB_sensitivity.log 2>&1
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
    "R1C8_SIGMOID_OUT_DIR",
    unset = file.path(base_out_dir, "sigmoid_AB_sensitivity")
)

summary_tsv <- Sys.getenv(
    "SIGMOID_SUMMARY_TSV",
    unset = file.path(analysis_dir, "03_devscore_sigmoid_AB_sensitivity_summary.tsv")
)

input_summary_txt <- Sys.getenv(
    "SIGMOID_SUMMARY_TXT",
    unset = file.path(analysis_dir, "03_devscore_sigmoid_AB_sensitivity_summary.txt")
)

lls_summary_tsv <- Sys.getenv(
    "LLS_SIGMOID_SUMMARY_TSV",
    unset = file.path(
        analysis_dir,
        "LLS",
        "02_LLS_sigmoid_AB_sensitivity_summary.tsv"
    )
)

out_dir <- Sys.getenv(
    "R1C8_SIGMOID_VIS_OUT_DIR",
    unset = file.path(analysis_dir, "visualization")
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

plotting_tsv <- file.path(out_dir, "07_sigmoid_AB_sensitivity_plotting_table.tsv")
heatmap_pdf <- file.path(out_dir, "07_sigmoid_AB_sensitivity_heatmap.pdf")
heatmap_png <- file.path(out_dir, "07_sigmoid_AB_sensitivity_heatmap.png")
delta_pdf <- file.path(out_dir, "07_sigmoid_AB_sensitivity_delta_from_default.pdf")
delta_png <- file.path(out_dir, "07_sigmoid_AB_sensitivity_delta_from_default.png")
line_pdf <- file.path(out_dir, "07_sigmoid_AB_sensitivity_lineplot.pdf")
line_png <- file.path(out_dir, "07_sigmoid_AB_sensitivity_lineplot.png")
lls_fig2b_line_pdf <- file.path(out_dir, "07_LLS_sigmoid_Fig2B_celltype_mean_spearman_line.pdf")
lls_fig2b_line_png <- file.path(out_dir, "07_LLS_sigmoid_Fig2B_celltype_mean_spearman_line.png")
lls_fig2b_heatmap_pdf <- file.path(out_dir, "07_LLS_sigmoid_Fig2B_mean_spearman_heatmap.pdf")
lls_fig2b_heatmap_png <- file.path(out_dir, "07_LLS_sigmoid_Fig2B_mean_spearman_heatmap.png")
summary_txt <- file.path(out_dir, "07_visualize_sigmoid_AB_sensitivity_summary.txt")

default_a <- as.numeric(Sys.getenv("SIGMOID_DEFAULT_A", unset = "0.5"))
default_b <- as.numeric(Sys.getenv("SIGMOID_DEFAULT_B", unset = "10"))


############################################################
## 2. Helpers
############################################################

stop_if_missing <- function(path) {
    if (!file.exists(path)) {
        stop("Required file not found: ", path)
    }
}

read_summary_from_txt <- function(path) {
    stop_if_missing(path)
    lines <- readLines(path, warn = FALSE)

    main_header <- grep(
        "^\\s*sigmoid_A\\s+sigmoid_B\\s+lineage\\s+n_cells\\s+spearman_age\\s*$",
        lines
    )
    weight_header <- grep(
        "^\\s*weight_min\\s+weight_median\\s+weight_mean\\s+weight_max\\s*$",
        lines
    )

    if (length(main_header) != 1L || length(weight_header) != 1L) {
        stop("Could not locate the summary table headers in: ", path)
    }

    main_lines <- lines[(main_header + 1L):(weight_header - 1L)]
    main_lines <- main_lines[nzchar(trimws(main_lines))]

    weight_lines <- lines[(weight_header + 1L):length(lines)]
    weight_lines <- weight_lines[
        grepl(
            "^\\s*[-+0-9.eE]+\\s+[-+0-9.eE]+\\s+[-+0-9.eE]+\\s+[-+0-9.eE]+\\s*$",
            weight_lines
        )
    ]

    main_df <- read.table(
        text = paste(main_lines, collapse = "\n"),
        header = FALSE,
        stringsAsFactors = FALSE,
        col.names = c("sigmoid_A", "sigmoid_B", "lineage", "n_cells", "spearman_age")
    )

    weight_df <- read.table(
        text = paste(weight_lines, collapse = "\n"),
        header = FALSE,
        stringsAsFactors = FALSE,
        col.names = c("weight_min", "weight_median", "weight_mean", "weight_max")
    )

    if (nrow(main_df) != nrow(weight_df)) {
        stop(
            "Parsed main table rows (", nrow(main_df),
            ") do not match parsed weight rows (", nrow(weight_df), ")."
        )
    }

    cbind(main_df, weight_df)
}

read_sigmoid_summary <- function(tsv_path, txt_path) {
    if (file.exists(tsv_path)) {
        return(read.delim(tsv_path, stringsAsFactors = FALSE, check.names = FALSE))
    }
    message("Summary TSV not found; parsing summary TXT instead: ", txt_path)
    read_summary_from_txt(txt_path)
}

metric_df <- function(x, metric_name) {
    x[x$metric == metric_name, , drop = FALSE]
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

cell_type_colors <- c(
    AS = "#4E79A7",
    MG = "#F28E2B",
    NE = "#E15759",
    NI = "#B07AA1",
    OD = "#59A14F",
    OP = "#76B7B2",
    Mean = "#222222"
)


############################################################
## 3. Load and validate data
############################################################

df <- read_sigmoid_summary(summary_tsv, input_summary_txt)

required_cols <- c(
    "sigmoid_A",
    "sigmoid_B",
    "lineage",
    "n_cells",
    "spearman_age",
    "weight_min",
    "weight_median",
    "weight_mean",
    "weight_max"
)

missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0L) {
    stop("Summary table is missing columns: ", paste(missing_cols, collapse = ", "))
}

df$sigmoid_A <- as.numeric(df$sigmoid_A)
df$sigmoid_B <- as.numeric(df$sigmoid_B)
df$spearman_age <- as.numeric(df$spearman_age)

if (anyNA(df$sigmoid_A) || anyNA(df$sigmoid_B) || anyNA(df$spearman_age)) {
    stop("NA values detected in sigmoid_A, sigmoid_B, or spearman_age.")
}

expected_rows <- length(unique(df$sigmoid_A)) *
    length(unique(df$sigmoid_B)) *
    length(unique(df$lineage))

if (nrow(df) != expected_rows) {
    stop(
        "Unexpected grid size. Observed rows: ", nrow(df),
        "; expected rows from unique A/B/lineage combinations: ", expected_rows
    )
}

dup <- duplicated(df[, c("sigmoid_A", "sigmoid_B", "lineage")])
if (any(dup)) {
    stop("Duplicated A/B/lineage rows detected.")
}

df$lineage <- factor(df$lineage, levels = lineage_order)
if (anyNA(df$lineage)) {
    stop("Unexpected lineage values detected.")
}
df$lineage_label <- lineage_labels[as.character(df$lineage)]
df$lineage_label <- factor(df$lineage_label, levels = lineage_labels)

df$sigmoid_A_factor <- factor(df$sigmoid_A, levels = sort(unique(df$sigmoid_A)))
df$sigmoid_B_factor <- factor(df$sigmoid_B, levels = sort(unique(df$sigmoid_B)))

default_row <- df[
    df$sigmoid_A == default_a &
        df$sigmoid_B == default_b,
]

if (nrow(default_row) != length(unique(df$lineage))) {
    stop(
        "Default A/B rows were not found for A=",
        default_a,
        ", B=",
        default_b,
        "."
    )
}

default_by_lineage <- default_row[, c("lineage", "spearman_age")]
colnames(default_by_lineage)[2] <- "default_spearman_age"
df <- merge(df, default_by_lineage, by = "lineage", all.x = TRUE, sort = FALSE)
df$delta_from_default <- df$spearman_age - df$default_spearman_age
df$abs_delta_from_default <- abs(df$delta_from_default)

write.table(df, plotting_tsv, sep = "\t", quote = FALSE, row.names = FALSE)


############################################################
## 4. Visualize
############################################################

base_theme <- theme_bw(base_size = 13) +
    theme(
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey95", color = "grey65"),
        strip.text = element_text(color = "grey20", face = "plain", size = 13),
        axis.title = element_text(color = "grey20", face = "plain", size = 13),
        axis.text = element_text(color = "grey20", face = "plain", size = 12),
        legend.title = element_text(color = "grey20", face = "plain", size = 12),
        legend.text = element_text(color = "grey20", face = "plain", size = 11)
    )

heatmap_plot <- ggplot(
    df,
    aes(x = sigmoid_A_factor, y = sigmoid_B_factor, fill = spearman_age)
) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.3f", spearman_age)), size = 3.4, fontface = "plain") +
    facet_wrap(~ lineage_label, ncol = 3) +
    scale_fill_gradient(
        low = "#FEE5D9",
        high = "#A50F15",
        name = "-Spearman"
    ) +
    labs(x = "Sigmoid midpoint A", y = "Sigmoid steepness B") +
    base_theme +
    theme(
        panel.border = element_rect(color = "grey65", fill = NA),
        axis.text.x = element_text(angle = 0, hjust = 0.5)
    )

delta_limit <- max(abs(df$delta_from_default), na.rm = TRUE)

delta_plot <- ggplot(
    df,
    aes(x = sigmoid_A_factor, y = sigmoid_B_factor, fill = delta_from_default)
) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%+.3f", delta_from_default)), size = 3.4, fontface = "plain") +
    facet_wrap(~ lineage_label, ncol = 3) +
    scale_fill_gradient(
        low = "#FEE5D9",
        high = "#A50F15",
        limits = c(-delta_limit, delta_limit),
        name = "Delta"
    ) +
    labs(x = "Sigmoid midpoint A", y = "Sigmoid steepness B") +
    base_theme +
    theme(panel.border = element_rect(color = "grey65", fill = NA))

line_plot <- ggplot(
    df,
    aes(x = sigmoid_A, y = spearman_age, color = lineage_label, group = lineage_label)
) +
    geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed", color = "grey55") +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.8) +
    facet_wrap(~ sigmoid_B_factor, ncol = 2, labeller = label_both) +
    scale_color_manual(
        values = c(
            "All cells" = "#222222",
            "RG/IPC/Astrocytes" = "#4E79A7",
            "RG/IPC/OPC/Oligodendrocytes" = "#59A14F",
            "RG/IPC/EN" = "#E15759",
            "RG/IPC/IN" = "#B07AA1"
        ),
        name = "Lineage"
    ) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = "Sigmoid midpoint A", y = "Developmental correlation score (-Spearman)") +
    base_theme +
    theme(
        legend.position = "bottom",
        legend.box = "vertical"
    )

save_plot(heatmap_plot, heatmap_pdf, heatmap_png, width = 9, height = 6)
save_plot(delta_plot, delta_pdf, delta_png, width = 9, height = 6)
save_plot(line_plot, line_pdf, line_png, width = 8, height = 6.6)

if (file.exists(lls_summary_tsv)) {
    lls_df <- read.delim(lls_summary_tsv, stringsAsFactors = FALSE, check.names = FALSE)
    lls_df$sigmoid_A <- as.numeric(lls_df$sigmoid_A)
    lls_df$sigmoid_B <- as.numeric(lls_df$sigmoid_B)
    lls_df$value <- as.numeric(lls_df$value)

    lls_cell <- metric_df(lls_df, "Fig2B_celltype_spearman")
    lls_mean <- metric_df(lls_df, "Fig2B_mean_spearman")
    lls_mean$label <- "Mean"
    lls_line_df <- rbind(lls_cell, lls_mean)
    lls_line_df$label <- factor(
        lls_line_df$label,
        levels = c(sort(unique(lls_cell$label)), "Mean")
    )
    lls_line_df$sigmoid_B_factor <- factor(
        lls_line_df$sigmoid_B,
        levels = sort(unique(lls_line_df$sigmoid_B))
    )
    lls_colors <- cell_type_colors[levels(lls_line_df$label)]
    if (anyNA(lls_colors)) {
        fallback_colors <- c(
            "#4E79A7", "#F28E2B", "#E15759", "#76B7B2",
            "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7"
        )
        lls_colors[is.na(lls_colors)] <- fallback_colors[
            seq_len(sum(is.na(lls_colors)))
        ]
    }

    lls_fig2b_line <- ggplot(
        lls_line_df,
        aes(x = sigmoid_A, y = value, color = label, group = label)
    ) +
        geom_line(linewidth = 0.8) +
        geom_point(size = 2.2) +
        facet_wrap(~ sigmoid_B_factor, ncol = 2, labeller = label_both) +
        scale_color_manual(
            values = lls_colors,
            drop = FALSE
        ) +
        guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
        labs(
            x = "Sigmoid midpoint A",
            y = "Spearman correlation with experimental scHi-C signal",
            color = "Cell type"
        ) +
        base_theme +
        theme(
            legend.position = "bottom",
            legend.box = "vertical"
        )

    lls_fig2b_heatmap <- ggplot(
        lls_mean,
        aes(x = factor(sigmoid_A), y = factor(sigmoid_B), fill = value)
    ) +
        geom_tile(color = "white", linewidth = 0.4) +
        geom_text(aes(label = sprintf("%.3f", value)), size = 3.4, fontface = "plain") +
        scale_fill_gradient(
            low = "#FEE5D9",
            high = "#A50F15",
            name = "Mean Spearman"
        ) +
        labs(x = "Sigmoid midpoint A", y = "Sigmoid steepness B") +
        base_theme +
        theme(panel.border = element_rect(color = "grey65", fill = NA))

    save_plot(lls_fig2b_line, lls_fig2b_line_pdf, lls_fig2b_line_png, width = 8.5, height = 6.8)
    save_plot(lls_fig2b_heatmap, lls_fig2b_heatmap_pdf, lls_fig2b_heatmap_png, width = 6.2, height = 4.8)
} else {
    warning("LLS sigmoid summary not found; skipping LLS visualization: ", lls_summary_tsv)
}


############################################################
## 5. Save text summary
############################################################

range_summary <- aggregate(
    spearman_age ~ lineage_label,
    data = df,
    FUN = function(x) {
        paste0(
            sprintf("%.3f", min(x, na.rm = TRUE)),
            " to ",
            sprintf("%.3f", max(x, na.rm = TRUE))
        )
    }
)

max_delta_summary <- aggregate(
    abs_delta_from_default ~ lineage_label,
    data = df,
    FUN = function(x) max(x, na.rm = TRUE)
)

sink(summary_txt)
cat("Reviewer 1 Comment 8 - sigmoid A/B sensitivity visualization\n")
cat("Input summary TSV:", summary_tsv, "\n")
cat("Input summary TXT:", input_summary_txt, "\n")
cat("Input LLS summary TSV:", lls_summary_tsv, "\n")
cat("Output directory:", out_dir, "\n")
cat("Default comparison: A=", default_a, ", B=", default_b, "\n", sep = "")
cat("Plotted score: -Spearman(developmental score, age), matching the positive manuscript direction.\n")
cat("Rows:", nrow(df), "\n")
cat("A grid:", paste(sort(unique(df$sigmoid_A)), collapse = ", "), "\n")
cat("B grid:", paste(sort(unique(df$sigmoid_B)), collapse = ", "), "\n\n")
cat("-Spearman range by lineage:\n")
print(range_summary, row.names = FALSE)
cat("\nMaximum absolute delta from default by lineage:\n")
print(max_delta_summary, row.names = FALSE)
cat("\nGenerated files:\n")
cat("- ", plotting_tsv, "\n", sep = "")
cat("- ", heatmap_pdf, "\n", sep = "")
cat("- ", heatmap_png, "\n", sep = "")
cat("- ", delta_pdf, "\n", sep = "")
cat("- ", delta_png, "\n", sep = "")
cat("- ", line_pdf, "\n", sep = "")
cat("- ", line_png, "\n", sep = "")
if (file.exists(lls_summary_tsv)) {
    cat("- ", lls_fig2b_line_pdf, "\n", sep = "")
    cat("- ", lls_fig2b_heatmap_pdf, "\n", sep = "")
}
sink()

message("Finished sigmoid A/B visualization.")
message("Plotting table: ", plotting_tsv)
message("Heatmap: ", heatmap_pdf)
message("Delta heatmap: ", delta_pdf)
message("Line plot: ", line_pdf)
message("Summary: ", summary_txt)
