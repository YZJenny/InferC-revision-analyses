############################################################
## 06_R1C6_summarize_visualize.R
##
## Summarize and visualize the four main R1C6 perturbations.
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))

suppressPackageStartupMessages({
    library(ggplot2)
})

read_tsv <- function(path) {
    if (!file.exists(path)) stop("Missing required input: ", path)
    read.table(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
               check.names = FALSE, quote = "", comment.char = "")
}

mean_na <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    mean(x, na.rm = TRUE)
}

q_na <- function(x, probability) {
    if (all(is.na(x))) return(NA_real_)
    unname(quantile(x, probability, na.rm = TRUE, names = FALSE))
}

lls_path <- file.path(LLS_OUT_DIR, "R1C6_LLS_robustness_summary.tsv")
dev_candidates <- c(
    file.path(DEV_OUT_DIR, "R1C6_DEV_robustness_summary.tsv"),
    file.path(DEV_OUT_DIR, "R1C6_devscore_robustness_summary.standard_long.tsv")
)
dev_path <- dev_candidates[file.exists(dev_candidates)][1]
if (is.na(dev_path)) stop("Missing merged developmental robustness summary")

lls <- read_tsv(lls_path)
dev <- read_tsv(dev_path)

lls_keep <- c("batch_dropout", "cell_type_composition", "sequencing_depth",
              "peak_random_removal", "peak_signal_selection")
dev_keep <- c("batch_dropout", "developmental_state_composition", "sequencing_depth",
              "peak_random_removal", "peak_signal_selection")

lls_base <- lls[lls$perturbation == "baseline", , drop = FALSE]
dev_base <- dev[dev$perturbation == "baseline" & dev$subset == "All", , drop = FALSE]
lls_base_performance <- mean_na(lls_base$spearman_scHiC)
dev_base_performance <- mean_na(dev_base$performance_spearman)

aggregate_metric <- function(data, value, output_name) {
    out <- aggregate(
        data[[value]],
        data[c("perturbation", "level", "replicate")],
        mean_na
    )
    names(out)[4] <- output_name
    out
}

lls_main <- lls[lls$perturbation %in% lls_keep, , drop = FALSE]
lls_rep <- merge(
    aggregate_metric(lls_main, "stability_vs_original", "stability"),
    aggregate_metric(lls_main, "spearman_scHiC", "performance"),
    by = c("perturbation", "level", "replicate"),
    all = TRUE,
    sort = FALSE
)
lls_rep$analysis <- "LLS"

dev_main <- dev[dev$perturbation %in% dev_keep & dev$subset == "All", , drop = FALSE]
dev_rep <- data.frame(
    perturbation = dev_main$perturbation,
    level = dev_main$level,
    replicate = dev_main$replicate,
    stability = dev_main$stability_spearman,
    performance = dev_main$performance_spearman,
    analysis = "DevScore",
    stringsAsFactors = FALSE
)

write.table(lls_rep, file.path(SUMMARY_OUT_DIR, "R1C6_LLS_robustness_per_replicate.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dev_rep, file.path(SUMMARY_OUT_DIR, "R1C6_DEV_robustness_All_per_replicate.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dev, file.path(SUMMARY_OUT_DIR, "R1C6_DEV_robustness_all_lineages.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

perturbation_label <- function(x) {
    labels <- c(
        batch_dropout = "Batch simulation",
        cell_type_composition = "Cell-type composition",
        developmental_state_composition = "Cell-type composition",
        sequencing_depth = "Sequencing depth",
        peak_random_removal = "Peak number",
        peak_signal_selection = "Peak number"
    )
    unname(labels[x])
}

decorate_levels <- function(data, analysis) {
    data$perturbation_label <- perturbation_label(data$perturbation)
    data$series <- "Overall"
    data$level_display <- data$level

    batch_labels <- c(
        "0_vs_0.2" = "0 vs 20%", "0_vs_0.4" = "0 vs 40%",
        "0_vs_0.6" = "0 vs 60%", "0.2_vs_0.4" = "20 vs 40%",
        "0.2_vs_0.6" = "20 vs 60%", "0_vs_0.8" = "0 vs 80%"
    )
    idx <- data$perturbation == "batch_dropout"
    data$level_display[idx] <- unname(batch_labels[data$level[idx]])

    idx <- data$perturbation == "sequencing_depth"
    data$level_display[idx] <- paste0(round(as.numeric(data$level[idx]) * 100), "%")
    idx <- data$perturbation %in% c("peak_random_removal", "peak_signal_selection")
    data$level_display[idx] <- paste0(round(as.numeric(data$level[idx]) * 100), "%")
    data$series[data$perturbation == "peak_random_removal"] <- "Random selection"
    data$series[data$perturbation == "peak_signal_selection"] <- "Signal-based selection"

    if (analysis == "LLS") {
        idx <- data$perturbation == "cell_type_composition"
        data$series[idx] <- sub("_[^_]+$", "", data$level[idx])
        data$level_display[idx] <- sub("^.*_", "", data$level[idx])
    } else {
        composition_labels <- c(
            progenitor_rich_90_10 = "90:10", immature_75_25 = "75:25",
            balanced_50_50 = "50:50", mature_75_25 = "25:75",
            mature_rich_10_90 = "10:90"
        )
        idx <- data$perturbation == "developmental_state_composition"
        data$level_display[idx] <- unname(composition_labels[data$level[idx]])
    }

    x_order <- c(
        unname(batch_labels),
        "0.25x", "0.5x", "1x", "2x", "4x",
        "90:10", "75:25", "50:50", "25:75", "10:90",
        "100%", "90%", "80%", "70%", "60%", "50%", "40%", "20%"
    )
    data$level_display <- factor(data$level_display, levels = unique(x_order))
    data$perturbation_label <- factor(
        data$perturbation_label,
        levels = c("Batch simulation", "Cell-type composition", "Sequencing depth", "Peak number")
    )
    data
}

to_long <- function(data, analysis, baseline_performance) {
    data <- decorate_levels(data, analysis)
    stability <- data
    stability$metric <- "Stability Spearman"
    stability$value <- stability$stability
    stability$baseline_reference <- 1
    performance <- data
    performance$metric <- "Performance Spearman"
    performance$value <- performance$performance
    performance$baseline_reference <- baseline_performance
    out <- rbind(stability, performance)
    out$metric <- factor(out$metric, levels = c("Stability Spearman", "Performance Spearman"))
    out
}

lls_long <- to_long(lls_rep, "LLS", lls_base_performance)
dev_long <- to_long(dev_rep, "DevScore", dev_base_performance)

select_plot_levels <- function(data) {
    batch_levels <- c("0_vs_0.2", "0_vs_0.4", "0_vs_0.6", "0_vs_0.8")
    peak_levels <- c("1", "0.8", "0.6", "0.4", "0.2")
    keep <- data$perturbation != "batch_dropout" | data$level %in% batch_levels
    is_peak <- data$perturbation %in% c("peak_random_removal", "peak_signal_selection")
    keep <- keep & (!is_peak | data$level %in% peak_levels)
    keep <- keep & data$perturbation != "peak_signal_selection"
    droplevels(data[keep, , drop = FALSE])
}

lls_plot_data <- select_plot_levels(lls_long)
dev_plot_data <- select_plot_levels(dev_long)

summarize_levels <- function(data) {
    groups <- split(data, interaction(data$analysis, data$perturbation, data$level,
                                      data$series, data$metric, drop = TRUE))
    out <- lapply(groups, function(d) {
        data.frame(
            analysis = d$analysis[1],
            perturbation = d$perturbation[1],
            perturbation_label = as.character(d$perturbation_label[1]),
            level = d$level[1],
            level_display = as.character(d$level_display[1]),
            series = d$series[1],
            metric = as.character(d$metric[1]),
            n_replicates = sum(!is.na(d$value)),
            mean = mean_na(d$value),
            sd = if (sum(!is.na(d$value)) > 1L) sd(d$value, na.rm = TRUE) else NA_real_,
            median = if (all(is.na(d$value))) NA_real_ else median(d$value, na.rm = TRUE),
            q05 = q_na(d$value, 0.05),
            q95 = q_na(d$value, 0.95),
            baseline_reference = d$baseline_reference[1],
            delta_from_baseline = mean_na(d$value) - d$baseline_reference[1],
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, out)
}

level_summary <- rbind(summarize_levels(lls_long), summarize_levels(dev_long))
row.names(level_summary) <- NULL
write.table(level_summary, file.path(SUMMARY_OUT_DIR, "R1C6_technical_robustness_level_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

make_overview <- function(summary_data) {
    groups <- split(summary_data, interaction(summary_data$analysis,
                                               summary_data$perturbation,
                                               summary_data$metric, drop = TRUE))
    out <- lapply(groups, function(d) {
        worst <- d[which.min(d$mean), , drop = FALSE]
        best <- d[which.max(d$mean), , drop = FALSE]
        data.frame(
            analysis = d$analysis[1],
            perturbation = d$perturbation[1],
            metric = d$metric[1],
            baseline_reference = d$baseline_reference[1],
            minimum_mean = worst$mean[1],
            worst_level = worst$level[1],
            worst_series = worst$series[1],
            maximum_mean = best$mean[1],
            best_level = best$level[1],
            best_series = best$series[1],
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, out)
}

overview <- make_overview(level_summary)
row.names(overview) <- NULL
write.table(overview, file.path(SUMMARY_OUT_DIR, "R1C6_technical_robustness_overview.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

figure_dir <- file.path(SUMMARY_OUT_DIR, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

plot_robustness <- function(data, title, composition_axis_title) {
    baseline <- unique(data[c("perturbation_label", "metric", "baseline_reference")])
    ggplot(data, aes(x = level_display, y = value, color = series)) +
        geom_hline(data = baseline, aes(yintercept = baseline_reference),
                   linetype = 2, linewidth = 0.45, color = "grey42") +
        geom_boxplot(aes(group = interaction(series, level_display)), width = 0.58,
                     outlier.shape = NA, linewidth = 0.4, alpha = 0.12,
                     position = position_dodge(width = 0.66)) +
        geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.66),
                   size = 0.8, alpha = 0.38) +
        stat_summary(aes(group = interaction(series, level_display)), fun = mean,
                     geom = "point", shape = 18, size = 2.5,
                     position = position_dodge(width = 0.66)) +
        facet_grid(metric ~ perturbation_label, scales = "free", space = "free_x") +
        scale_color_manual(values = c(Overall = "#1B6CA8", OPC = "#2A9D8F",
                                      Neuron.Ex = "#D1495B", Astro = "#7A5195",
                                      `Random selection` = "#1B6CA8",
                                      `Signal-based selection` = "#E07A28"),
                           drop = FALSE) +
        labs(title = title, x = NULL, y = NULL, color = NULL,
             caption = composition_axis_title) +
        theme_bw(base_size = 10) +
        theme(
            plot.title = element_text(face = "bold", size = 13, hjust = 0),
            plot.caption = element_text(size = 8, color = "grey35", hjust = 0),
            strip.background = element_rect(fill = "#ECEFF1", color = "grey70"),
            strip.text = element_text(face = "bold", size = 9),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            panel.grid.minor = element_blank(),
            panel.grid.major.x = element_blank(),
            legend.position = if (any(data$series != "Overall")) "top" else "none",
            legend.justification = "left",
            plot.margin = margin(8, 10, 8, 8)
        )
}

lls_plot <- plot_robustness(
    lls_plot_data,
    "LLS robustness under technical perturbations",
    "Dashed lines show the unperturbed baseline. Composition x-axis: retained-cell multiplier."
)
dev_plot <- plot_robustness(
    dev_plot_data,
    "Developmental score robustness under technical perturbations",
    "All-cell subset. Dashed lines show the unperturbed baseline. Composition x-axis: immature:mature ratio."
)

ggsave(file.path(figure_dir, "R1C6_LLS_technical_robustness.png"), lls_plot,
       width = 14, height = 7.4, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "R1C6_LLS_technical_robustness.pdf"), lls_plot,
       width = 14, height = 7.4, device = "pdf")
ggsave(file.path(figure_dir, "R1C6_DEV_technical_robustness.png"), dev_plot,
       width = 14, height = 7.4, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "R1C6_DEV_technical_robustness.pdf"), dev_plot,
       width = 14, height = 7.4, device = "pdf")

pdf(file.path(figure_dir, "R1C6_technical_robustness_combined.pdf"),
    width = 14, height = 7.4, onefile = TRUE)
print(lls_plot)
print(dev_plot)
dev.off()

message("Wrote robustness summaries to: ", SUMMARY_OUT_DIR)
message("Wrote robustness figures to: ", figure_dir)
