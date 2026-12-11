############################################################
## 02_ArchR_extract_all_coaccessibility.R
##
## Purpose:
##   Extract ALL ArchR co-accessibility correlations,
##   including both positive and negative correlations,
##   from the already-computed ArchRProject.
##
## IMPORTANT:
##   No ArchR co-accessibility recomputation is performed.
##   This script only changes the extraction cutoff from
##   corCutOff = 0 to corCutOff = -1.
############################################################

suppressPackageStartupMessages({
    library(ArchR)
    library(S4Vectors)
    library(GenomicRanges)
})

options(stringsAsFactors = FALSE)


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"

out_dir <- file.path(
    work_dir,
    "ArchR_benchmark"
)

project_dir <- file.path(
    out_dir,
    "ArchRProject"
)

output_rds <- file.path(
    out_dir,
    "ArchR_coaccess_all_raw.rds"
)

structure_file <- file.path(
    out_dir,
    "02_ArchR_all_coaccess_structure.txt"
)

summary_file <- file.path(
    out_dir,
    "02_ArchR_extract_all_coaccessibility_summary.txt"
)


############################################################
## 2. Check project
############################################################

cat("\n")
cat("============================================================\n")
cat("01. LOAD ArchR PROJECT\n")
cat("============================================================\n")

if (!dir.exists(project_dir)) {
    stop(
        "ArchRProject directory does not exist: ",
        project_dir
    )
}

addArchRGenome("hg19")
addArchRThreads(threads = 20)

proj <- loadArchRProject(
    path = project_dir
)

cat(
    "Cells in project:",
    nCells(proj),
    "\n"
)


############################################################
## 3. Extract ALL co-accessibility correlations
############################################################

cat("\n")
cat("============================================================\n")
cat("02. EXTRACT ALL CO-ACCESSIBILITY\n")
cat("============================================================\n")

coacc_all <- getCoAccessibility(
    ArchRProj = proj,
    corCutOff = -1,
    resolution = 1,
    returnLoops = FALSE
)


cat(
    "Class:",
    paste(
        class(coacc_all),
        collapse = ", "
    ),
    "\n"
)

cat(
    "Dimensions:",
    paste(
        dim(coacc_all),
        collapse = " x "
    ),
    "\n"
)

cat(
    "Columns:\n"
)

print(
    colnames(coacc_all)
)


############################################################
## 4. Sanity checks
############################################################

required_cols <- c(
    "queryHits",
    "subjectHits",
    "correlation"
)

if (!all(
    required_cols %in%
    colnames(coacc_all)
)) {
    stop(
        "Required columns are missing."
    )
}


cor_values <- as.numeric(
    coacc_all$correlation
)


n_negative <- sum(
    cor_values < 0,
    na.rm = TRUE
)

n_zero <- sum(
    cor_values == 0,
    na.rm = TRUE
)

n_positive <- sum(
    cor_values > 0,
    na.rm = TRUE
)

n_na <- sum(
    is.na(cor_values)
)


cat("\n")
cat("Correlation range:\n")

print(
    range(
        cor_values,
        na.rm = TRUE
    )
)

cat(
    "Negative:",
    n_negative,
    "\n"
)

cat(
    "Zero:",
    n_zero,
    "\n"
)

cat(
    "Positive:",
    n_positive,
    "\n"
)

cat(
    "NA:",
    n_na,
    "\n"
)


if (n_negative == 0) {
    warning(
        "No negative correlations were extracted."
    )
}


############################################################
## 5. Check PeakSet metadata
############################################################

peak_set <- metadata(
    coacc_all
)$peakSet

if (is.null(peak_set)) {
    stop(
        "metadata(coacc_all)$peakSet is missing."
    )
}

cat(
    "Peaks in metadata PeakSet:",
    length(peak_set),
    "\n"
)


############################################################
## 6. Save
############################################################

saveRDS(
    coacc_all,
    output_rds
)


capture.output(
    str(
        coacc_all,
        max.level = 3
    ),
    file = structure_file
)


capture.output(
    {
        cat(
            "ArchR all-correlation extraction summary\n"
        )

        cat(
            "======================================\n\n"
        )

        cat(
            "Rows:",
            nrow(coacc_all),
            "\n"
        )

        cat(
            "Peaks:",
            length(peak_set),
            "\n"
        )

        cat(
            "Correlation range:",
            paste(
                range(
                    cor_values,
                    na.rm = TRUE
                ),
                collapse = " to "
            ),
            "\n"
        )

        cat(
            "Negative:",
            n_negative,
            "\n"
        )

        cat(
            "Zero:",
            n_zero,
            "\n"
        )

        cat(
            "Positive:",
            n_positive,
            "\n"
        )

        cat(
            "NA:",
            n_na,
            "\n"
        )
    },
    file = summary_file
)


cat("\n")
cat("============================================================\n")
cat("02_ArchR_extract_all_coaccessibility.R FINISHED\n")
cat("============================================================\n")

cat(
    "Raw RDS:",
    output_rds,
    "\n"
)

cat(
    "Summary:",
    summary_file,
    "\n"
)