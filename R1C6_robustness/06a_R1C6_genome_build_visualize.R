############################################################
## 06a_R1C6_genome_build_visualize.R
##
## Reviewer 1 Comment 6: genome-build robustness figures.
##
## This script reads the completed common-universe summaries. It does
## not recalculate counts, LLS, developmental scores, or PhyloP values.
############################################################

get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) {
        return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
    }
    getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))

figure_dir <- file.path(GENOME_OUT_DIR, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

lls_file <- file.path(GENOME_OUT_DIR, "R1C6_genome_LLS_common_universe_summary.tsv")
dev_file <- file.path(GENOME_OUT_DIR, "R1C6_genome_devscore_common_universe_summary.tsv")
status_file <- file.path(GENOME_OUT_DIR, "R1C6_genome_build_analysis_status.tsv")

combined_pdf <- file.path(figure_dir, "R1C6_genome_build_robustness.pdf")
combined_png <- file.path(figure_dir, "R1C6_genome_build_robustness.png")
plot_table_file <- file.path(figure_dir, "R1C6_genome_build_plotting_table.tsv")
comparison_file <- file.path(figure_dir, "R1C6_genome_build_comparison_summary.tsv")

read_required_tsv <- function(path) {
    if (!file.exists(path) || file.info(path)$size == 0L) {
        stop("Required non-empty file not found: ", path)
    }
    read.table(
        path,
        sep = "\t",
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )
}

require_columns <- function(x, columns, label) {
    missing <- setdiff(columns, names(x))
    if (length(missing) > 0L) {
        stop(label, " is missing columns: ", paste(missing, collapse = ", "))
    }
}

validate_summary <- function(x, analysis_name) {
    require_columns(
        x,
        c(
            "analysis", "perturbation", "level", "replicate", "subset",
            "stability_spearman", "performance_spearman", "n_cells",
            "n_peaks", "total_counts", "n_pairs", "scope"
        ),
        analysis_name
    )
    x <- x[x$analysis == analysis_name & x$perturbation == "genome_build", , drop = FALSE]
    if (!setequal(unique(x$level), c("hg19", "hg38"))) {
        stop(analysis_name, " must contain both hg19 and hg38 rows")
    }
    if (anyDuplicated(x[, c("level", "subset")])) {
        stop(analysis_name, " contains duplicate level/subset rows")
    }
    subsets <- split(x$subset, x$level)
    if (!setequal(subsets$hg19, subsets$hg38)) {
        stop(analysis_name, " hg19 and hg38 subsets do not match")
    }
    numeric_columns <- c(
        "stability_spearman", "performance_spearman", "n_cells",
        "n_peaks", "total_counts", "n_pairs"
    )
    if (any(!is.finite(as.matrix(x[, numeric_columns])))) {
        stop(analysis_name, " contains non-finite plotting values")
    }
    x
}

make_comparison <- function(x) {
    subsets <- unique(x$subset[x$level == "hg19"])
    rows <- lapply(subsets, function(subset_name) {
        z <- x[x$subset == subset_name, , drop = FALSE]
        z <- z[match(c("hg19", "hg38"), z$level), , drop = FALSE]
        if (abs(diff(z$stability_spearman)) > 1e-12) {
            stop("Cross-build stability differs between duplicated build rows for ", subset_name)
        }
        data.frame(
            analysis = z$analysis[1L],
            subset = subset_name,
            hg19_performance_spearman = z$performance_spearman[1L],
            hg38_performance_spearman = z$performance_spearman[2L],
            delta_hg38_minus_hg19 = z$performance_spearman[2L] - z$performance_spearman[1L],
            abs_performance_delta = abs(z$performance_spearman[2L] - z$performance_spearman[1L]),
            cross_build_stability_spearman = z$stability_spearman[1L],
            n_cells = z$n_cells[1L],
            n_peaks_hg19 = z$n_peaks[1L],
            n_peaks_hg38 = z$n_peaks[2L],
            total_counts_hg19 = z$total_counts[1L],
            total_counts_hg38 = z$total_counts[2L],
            n_pairs = z$n_pairs[1L],
            scope = z$scope[1L],
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

lls_display <- data.frame(
    subset = c(
        "All", "Neuron.In.GABA", "ODC", "Neuron.Ex.Glu",
        "Astro", "OPC", "Microglia"
    ),
    label = c(
        "Combined", "Neuron ( In )", "Oligodendro.", "Neuron ( Ex )",
        "Astrocyte", "OPC", "Microglia"
    ),
    stringsAsFactors = FALSE
)

pretty_subset <- function(x, analysis_name) {
    if (analysis_name == "LLS") {
        index <- match(x, lls_display$subset)
        if (anyNA(index)) stop("Unmapped LLS subset: ", paste(x[is.na(index)], collapse=", "))
        return(lls_display$label[index])
    } else {
        labels <- c(
            All = "All cells",
            RG_IPC_Astrocytes = "RG/IPC/Astrocytes",
            RG_IPC_OPC_Oligodendrocytes = "RG/IPC/OPC/Oligo",
            RG_IPC_EN = "RG/IPC/EN",
            RG_IPC_IN = "RG/IPC/IN"
        )
    }
    out <- unname(labels[x])
    out[is.na(out)] <- x[is.na(out)]
    out
}

padded_range <- function(x, fraction = 0.12, minimum_span = 0.01) {
    r <- range(x, finite = TRUE)
    span <- max(diff(r), minimum_span)
    c(r[1L] - fraction * span, r[2L] + fraction * span)
}

build_colors <- c(hg19 = "#3569A8", hg38 = "#C44E52")

draw_category_axis <- function(x, labels, analysis_name, cex) {
    axis(1, at=x, labels=FALSE, tick=FALSE)
    usr <- par("usr")
    angle <- if (analysis_name == "LLS") 30 else 25
    text(
        x=x + 0.08,
        y=usr[3L] - 0.055 * diff(usr[3:4]),
        labels=labels,
        srt=angle,
        adj=c(1, 1),
        xpd=NA,
        cex=cex
    )
}

draw_performance_panel <- function(comparison, analysis_name, panel_label, ylab) {
    labels <- pretty_subset(comparison$subset, analysis_name)
    y_values <- c(
        comparison$hg19_performance_spearman,
        comparison$hg38_performance_spearman
    )
    ylim <- padded_range(y_values, fraction = 0.16)
    x <- seq_len(nrow(comparison))

    plot(
        NA,
        xlim = c(0.55, nrow(comparison) + 0.45),
        ylim = ylim,
        xaxt = "n",
        xlab = "",
        ylab = ylab,
        bty = "l",
        las = 1
    )
    draw_category_axis(x, labels, analysis_name, cex=1.25)
    abline(h = pretty(ylim), col = "grey91", lwd = 0.8)
    segments(
        x - 0.09,
        comparison$hg19_performance_spearman,
        x + 0.09,
        comparison$hg38_performance_spearman,
        col = "grey65",
        lwd = 1.2
    )
    points(
        x - 0.09,
        comparison$hg19_performance_spearman,
        pch = 16,
        col = build_colors["hg19"],
        cex = 1.50
    )
    points(
        x + 0.09,
        comparison$hg38_performance_spearman,
        pch = 17,
        col = build_colors["hg38"],
        cex = 1.50
    )
    legend(
        "topleft",
        legend = c("hg19", "hg38"),
        col = build_colors,
        pch = c(16, 17),
        bty = "n",
        horiz = TRUE,
        cex = 1.25,
        pt.cex = 1.38
    )
    mtext(panel_label, side = 3, adj = 0, line = 0.35, font = 1, cex = 1.52)
}

draw_stability_panel <- function(comparison, analysis_name, panel_label) {
    labels <- pretty_subset(comparison$subset, analysis_name)
    rho <- comparison$cross_build_stability_spearman
    ylim <- padded_range(rho, fraction = 0.20, minimum_span = 0.0005)
    ylim[2L] <- min(1, ylim[2L])
    if (ylim[1L] >= ylim[2L]) ylim[1L] <- ylim[2L] - 0.001
    x <- seq_len(nrow(comparison))

    plot(
        NA,
        xlim = c(0.55, nrow(comparison) + 0.45),
        ylim = ylim,
        xaxt = "n",
        xlab = "",
        ylab = "Cross-build Spearman rho",
        bty = "l",
        las = 1
    )
    draw_category_axis(x, labels, analysis_name, cex=1.20)
    abline(h = pretty(ylim), col = "grey91", lwd = 0.8)
    segments(x, ylim[1L], x, rho, col = "grey72", lwd = 2)
    points(x, rho, pch = 18, col = "#2F7D63", cex = 1.70)
    text(
        x,
        rho,
        labels = formatC(rho, format = "f", digits = 5),
        pos = 3,
        offset = 0.42,
        cex = 1.07,
        col = "#245E4B",
        xpd = NA
    )
    mtext(panel_label, side = 3, adj = 0, line = 0.35, font = 1, cex = 1.52)
}

draw_figure <- function(path, device = c("pdf", "png")) {
    device <- match.arg(device)
    if (device == "pdf") {
        pdf(path, width = 16.0, height = 10.2, useDingbats = FALSE)
    } else {
        if (!requireNamespace("ragg", quietly = TRUE)) {
            stop("The ragg package is required for headless PNG output")
        }
        ragg::agg_png(path, width = 16.0, height = 10.2, units = "in", res = 300)
    }

    old_par <- par(no.readonly = TRUE)
    on.exit({
        par(old_par)
        dev.off()
    }, add = TRUE)
    par(
        mfrow = c(2, 2),
        mar = c(8.0, 7.6, 2.8, 1.1),
        oma = c(0.2, 0.2, 1.2, 0.2),
        mgp = c(5.0, 0.9, 0),
        tcl = -0.25,
        cex.axis = 1.28,
        cex.lab = 1.38,
        family = "sans"
    )

    draw_performance_panel(
        lls_comparison,
        "LLS",
        "A  LLS benchmark performance",
        "Spearman rho with scHi-C"
    )
    draw_performance_panel(
        dev_comparison,
        "DEV",
        "B  Developmental-score performance",
        "Developmental-order association (-rho)"
    )
    draw_stability_panel(lls_comparison, "LLS", "C  LLS cross-build stability")
    draw_stability_panel(dev_comparison, "DEV", "D  Developmental-score cross-build stability")
    mtext("Genome-build robustness on reciprocal common universes", outer = TRUE, font = 1, cex = 1.66)
}

lls <- validate_summary(read_required_tsv(lls_file), "LLS")
dev <- validate_summary(read_required_tsv(dev_file), "DEV")
status <- read_required_tsv(status_file)
require_columns(status, c("analysis", "status", "scope"), "analysis status")
if (!all(c("LLS", "DEV") %in% status$analysis[status$status == "complete"])) {
    stop("LLS and DEV genome-build analyses must both be complete before plotting")
}

lls_comparison <- make_comparison(lls)
dev_comparison <- make_comparison(dev)
if (!setequal(lls_comparison$subset, lls_display$subset)) {
    stop("LLS subsets do not match the original Fig. 1B display set")
}
lls_comparison <- lls_comparison[
    match(lls_display$subset, lls_comparison$subset),
    ,
    drop=FALSE
]
if (!identical(lls_comparison$subset, lls_display$subset)) {
    stop("LLS data rows failed the original Fig. 1B display-order check")
}
comparison <- rbind(lls_comparison, dev_comparison)

plotting_columns <- union(names(lls), names(dev))
for (column in setdiff(plotting_columns, names(lls))) lls[[column]] <- NA
for (column in setdiff(plotting_columns, names(dev))) dev[[column]] <- NA
plotting_table <- rbind(lls[, plotting_columns], dev[, plotting_columns])
write.table(plotting_table, plot_table_file, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(comparison, comparison_file, sep = "\t", quote = FALSE, row.names = FALSE)

draw_figure(combined_pdf, "pdf")
draw_figure(combined_png, "png")

cat("Genome-build visualization complete\n")
cat("PDF: ", combined_pdf, "\n", sep = "")
cat("PNG: ", combined_png, "\n", sep = "")
cat("Comparison table: ", comparison_file, "\n", sep = "")
cat(
    "Maximum absolute performance delta: LLS=",
    format(max(lls_comparison$abs_performance_delta), digits = 5),
    ", DEV=",
    format(max(dev_comparison$abs_performance_delta), digits = 5),
    "\n",
    sep = ""
)
