############################################################
## 03_ArchR_standardize_all_pairs.R
##
## Purpose:
##   Convert all ArchR positive + negative co-accessibility
##   records into unique canonical peak-pair IDs compatible
##   with InferC.
##
## Expected:
##   ~5.60M directional records
##   ~2.80M unique undirected pairs
############################################################

suppressPackageStartupMessages({
    library(S4Vectors)
    library(GenomicRanges)
    library(data.table)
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

input_file <- file.path(
    out_dir,
    "ArchR_coaccess_all_raw.rds"
)

output_rds <- file.path(
    out_dir,
    "ArchR_coaccess_all_InferC_ID.rds"
)

output_tsv <- file.path(
    out_dir,
    "ArchR_coaccess_all_InferC_ID.tsv.gz"
)

summary_file <- file.path(
    out_dir,
    "03_ArchR_standardize_all_pairs_summary.txt"
)


############################################################
## 2. Load
############################################################

cat("\n")
cat("============================================================\n")
cat("01. LOAD ALL ArchR CORRELATIONS\n")
cat("============================================================\n")

coacc <- readRDS(
    input_file
)

cat(
    "Raw rows:",
    nrow(coacc),
    "\n"
)


required_cols <- c(
    "queryHits",
    "subjectHits",
    "correlation"
)

if (!all(
    required_cols %in%
    colnames(coacc)
)) {
    stop(
        "Required ArchR columns are missing."
    )
}


############################################################
## 3. Recover exact PeakSet
############################################################

peak_set <- metadata(
    coacc
)$peakSet

if (is.null(peak_set)) {
    stop(
        "PeakSet metadata is missing."
    )
}

if (!inherits(
    peak_set,
    "GRanges"
)) {
    stop(
        "PeakSet is not a GRanges object."
    )
}


cat(
    "PeakSet size:",
    length(peak_set),
    "\n"
)


############################################################
## 4. Convert indices to genomic peaks
############################################################

q <- as.integer(
    coacc$queryHits
)

s <- as.integer(
    coacc$subjectHits
)


if (
    any(q < 1L) ||
    any(q > length(peak_set)) ||
    any(s < 1L) ||
    any(s > length(peak_set))
) {
    stop(
        "queryHits/subjectHits outside PeakSet range."
    )
}


peak_chr <- as.character(
    seqnames(peak_set)
)

peak_start <- start(
    peak_set
)

peak_end <- end(
    peak_set
)


peak_id <- paste0(
    peak_chr,
    "-",
    peak_start,
    "-",
    peak_end
)


if (anyDuplicated(peak_id) > 0) {
    stop(
        "Duplicated PeakSet genomic IDs."
    )
}


############################################################
## 5. Build directional table
############################################################

dt <- data.table(
    query_index = q,
    subject_index = s,

    chr1 = peak_chr[q],
    start1 = peak_start[q],
    end1 = peak_end[q],

    chr2 = peak_chr[s],
    start2 = peak_start[s],
    end2 = peak_end[s],

    peak1 = peak_id[q],
    peak2 = peak_id[s],

    ArchR = as.numeric(
        coacc$correlation
    )
)


if ("Pval" %in% colnames(coacc)) {

    dt[
        ,
        ArchR_Pval :=
            as.numeric(
                coacc$Pval
            )
    ]

} else {

    dt[
        ,
        ArchR_Pval :=
            NA_real_
    ]
}


if ("FDR" %in% colnames(coacc)) {

    dt[
        ,
        ArchR_FDR :=
            as.numeric(
                coacc$FDR
            )
    ]

} else {

    dt[
        ,
        ArchR_FDR :=
            NA_real_
    ]
}


############################################################
## 6. Canonicalize orientation
############################################################

cat("\n")
cat("============================================================\n")
cat("02. CANONICALIZE DIRECTION\n")
cat("============================================================\n")


## ArchR co-accessibility is cis.
## Order anchors by start, then end.

swap <- (
    dt$start1 > dt$start2 |
    (
        dt$start1 == dt$start2 &
        dt$end1 > dt$end2
    )
)


dt[
    ,
    left_peak := ifelse(
        swap,
        peak2,
        peak1
    )
]

dt[
    ,
    right_peak := ifelse(
        swap,
        peak1,
        peak2
    )
]


dt[
    ,
    pair_id := paste0(
        left_peak,
        ".And.",
        right_peak
    )
]


############################################################
## 7. Directional duplication diagnostics
############################################################

pair_stats <- dt[
    ,
    .(
        N = .N,

        min_cor = min(
            ArchR,
            na.rm = TRUE
        ),

        max_cor = max(
            ArchR,
            na.rm = TRUE
        )
    ),
    by = pair_id
]


pair_stats[
    ,
    cor_difference :=
        max_cor -
        min_cor
]


cat(
    "Unique canonical pairs:",
    nrow(pair_stats),
    "\n"
)

cat(
    "Pairs represented by >1 directional record:",
    sum(
        pair_stats$N > 1
    ),
    "\n"
)

cat(
    "Maximum records per pair:",
    max(
        pair_stats$N
    ),
    "\n"
)

cat(
    "Maximum directional correlation difference:",
    max(
        pair_stats$cor_difference,
        na.rm = TRUE
    ),
    "\n"
)


############################################################
## 8. Collapse A->B / B->A
############################################################

archr_unique <- dt[
    ,
    .(
        chr = first(chr1),

        peak1 = first(left_peak),
        peak2 = first(right_peak),

        ArchR = mean(
            ArchR,
            na.rm = TRUE
        ),

        ArchR_Pval = min(
            ArchR_Pval,
            na.rm = TRUE
        ),

        ArchR_FDR = min(
            ArchR_FDR,
            na.rm = TRUE
        ),

        n_directional_records = .N
    ),
    by = pair_id
]


## Avoid Inf if P-value columns were entirely NA.

archr_unique[
    !is.finite(ArchR_Pval),
    ArchR_Pval := NA_real_
]

archr_unique[
    !is.finite(ArchR_FDR),
    ArchR_FDR := NA_real_
]


############################################################
## 9. Recover coordinates from canonical IDs
############################################################

parse_peak <- function(x) {

    z <- regexec(
        "^(chr[^-]+)-([0-9]+)-([0-9]+)$",
        x
    )

    z <- regmatches(
        x,
        z
    )

    data.table(
        chr = vapply(
            z,
            `[`,
            "",
            2
        ),

        start = as.numeric(
            vapply(
                z,
                `[`,
                "",
                3
            )
        ),

        end = as.numeric(
            vapply(
                z,
                `[`,
                "",
                4
            )
        )
    )
}


P1 <- parse_peak(
    archr_unique$peak1
)

P2 <- parse_peak(
    archr_unique$peak2
)


archr_unique[
    ,
    `:=`(
        chr = P1$chr,

        start1 = P1$start,
        end1 = P1$end,

        start2 = P2$start,
        end2 = P2$end
    )
]


archr_unique[
    ,
    midpoint1 :=
        (
            start1 +
            end1
        ) / 2
]

archr_unique[
    ,
    midpoint2 :=
        (
            start2 +
            end2
        ) / 2
]

archr_unique[
    ,
    distance :=
        abs(
            midpoint2 -
            midpoint1
        )
]


############################################################
## 10. Sanity checks
############################################################

cat("\n")
cat("============================================================\n")
cat("03. SANITY CHECKS\n")
cat("============================================================\n")


cat(
    "Final unique pairs:",
    nrow(archr_unique),
    "\n"
)

cat(
    "Duplicated pair IDs:",
    anyDuplicated(
        archr_unique$pair_id
    ),
    "\n"
)

cat(
    "ArchR score range:",
    paste(
        range(
            archr_unique$ArchR,
            na.rm = TRUE
        ),
        collapse = " to "
    ),
    "\n"
)

cat(
    "Negative unique pairs:",
    sum(
        archr_unique$ArchR < 0,
        na.rm = TRUE
    ),
    "\n"
)

cat(
    "Positive unique pairs:",
    sum(
        archr_unique$ArchR > 0,
        na.rm = TRUE
    ),
    "\n"
)

cat(
    "Pairs <=500 kb:",
    sum(
        archr_unique$distance <= 500000
    ),
    "\n"
)


############################################################
## 11. Save
############################################################

setcolorder(
    archr_unique,
    c(
        "pair_id",
        "chr",
        "peak1",
        "peak2",
        "start1",
        "end1",
        "start2",
        "end2",
        "distance",
        "ArchR",
        "ArchR_Pval",
        "ArchR_FDR",
        "n_directional_records",
        "midpoint1",
        "midpoint2"
    )
)


saveRDS(
    as.data.frame(
        archr_unique
    ),
    output_rds
)


fwrite(
    archr_unique,
    output_tsv,
    sep = "\t"
)


############################################################
## 12. Summary
############################################################

capture.output(
    {
        cat(
            "ArchR all-pair standardization summary\n"
        )

        cat(
            "=====================================\n\n"
        )

        cat(
            "Raw directional rows:",
            nrow(dt),
            "\n"
        )

        cat(
            "Unique canonical pairs:",
            nrow(archr_unique),
            "\n"
        )

        cat(
            "Score range:",
            paste(
                range(
                    archr_unique$ArchR,
                    na.rm = TRUE
                ),
                collapse = " to "
            ),
            "\n"
        )

        cat(
            "Negative pairs:",
            sum(
                archr_unique$ArchR < 0
            ),
            "\n"
        )

        cat(
            "Positive pairs:",
            sum(
                archr_unique$ArchR > 0
            ),
            "\n"
        )

        cat(
            "Duplicated pair IDs:",
            anyDuplicated(
                archr_unique$pair_id
            ),
            "\n"
        )
    },
    file = summary_file
)


cat("\n")
cat("============================================================\n")
cat("03_ArchR_standardize_all_pairs.R FINISHED\n")
cat("============================================================\n")

cat(
    "RDS:",
    output_rds,
    "\n"
)

cat(
    "Summary:",
    summary_file,
    "\n"
)