############################################################
## 04_ArchR_benchmark_fullUniverse.R
##
## Purpose:
##   Add ArchR to the original InferC GLS benchmark.
##
## Strategy:
##
##   1. Reproduce original four-method results on the full
##      2,142,863 candidate-pair universe.
##
##   2. Determine how many of those pairs have an ArchR
##      correlation after extracting both positive and
##      negative ArchR correlations.
##
##   3. If ArchR coverage is 100%, benchmark all five methods
##      on exactly the original full universe.
##
##   4. If coverage is <100%, retain the original full-universe
##      benchmark and perform the five-method comparison on
##      the common evaluable universe.
##
##   Missing ArchR scores are NEVER replaced with zero.
############################################################

suppressPackageStartupMessages({
    library(data.table)
})

options(stringsAsFactors = FALSE)


############################################################
## 1. Paths
############################################################

work_dir <- "/home/yanzijun/ZF/scr/R1C3_benchmark"

archr_dir <- file.path(
    work_dir,
    "ArchR_benchmark"
)

input_dir <- "/home/database/data/inferX/frontal_cortex/scATAC"

rds_dir <- file.path(
    input_dir,
    "rds"
)

scHIC_dir <- file.path(
    input_dir,
    "scHIC"
)


archr_file <- file.path(
    archr_dir,
    "ArchR_coaccess_all_InferC_ID.rds"
)

conns_file <- file.path(
    rds_dir,
    "CONNS_ALL.rds"
)

count_file <- file.path(
    rds_dir,
    "COUNT_ALL.rds"
)

fithic_file <- file.path(
    scHIC_dir,
    "Merged_loop_within500k_overPeakPair_allinfo.bedpe"
)


############################################################
## 2. Helper: canonicalize InferC-style pair IDs
############################################################

canonicalize_pair_id <- function(ids) {

    x <- strsplit(
        ids,
        ".And.",
        fixed = TRUE
    )

    if (!all(
        lengths(x) == 2L
    )) {
        stop(
            "Invalid pair ID format."
        )
    }


    p1 <- vapply(
        x,
        `[`,
        "",
        1
    )

    p2 <- vapply(
        x,
        `[`,
        "",
        2
    )


    parse_peak <- function(p) {

        z <- regexec(
            "^(chr[^-]+)-([0-9]+)-([0-9]+)$",
            p
        )

        z <- regmatches(
            p,
            z
        )

        if (!all(
            lengths(z) == 4L
        )) {
            stop(
                "Peak parsing failed."
            )
        }

        data.frame(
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


    A <- parse_peak(
        p1
    )

    B <- parse_peak(
        p2
    )


    swap <- (
        A$start > B$start |
        (
            A$start == B$start &
            A$end > B$end
        )
    )


    left <- ifelse(
        swap,
        p2,
        p1
    )

    right <- ifelse(
        swap,
        p1,
        p2
    )


    paste0(
        left,
        ".And.",
        right
    )
}


############################################################
## 3. AUROC
##
## Explicit double precision avoids integer overflow.
############################################################

calc_auroc <- function(
    y,
    score
) {

    keep <- (
        !is.na(y) &
        !is.na(score)
    )


    y <- as.integer(
        y[keep]
    )

    score <- as.numeric(
        score[keep]
    )


    n_pos <- as.numeric(
        sum(
            y == 1
        )
    )

    n_neg <- as.numeric(
        sum(
            y == 0
        )
    )


    if (
        n_pos == 0 ||
        n_neg == 0
    ) {
        return(
            NA_real_
        )
    }


    r <- rank(
        score,
        ties.method = "average"
    )


    rank_sum_pos <- sum(
        r[
            y == 1
        ]
    )


    auc <- (
        rank_sum_pos -
        n_pos *
        (
            n_pos + 1
        ) / 2
    ) /
    (
        n_pos *
        n_neg
    )


    as.numeric(
        auc
    )
}


############################################################
## 4. Average Precision
############################################################

calc_ap <- function(
    y,
    score
) {

    keep <- (
        !is.na(y) &
        !is.na(score)
    )


    y <- as.integer(
        y[keep]
    )

    score <- as.numeric(
        score[keep]
    )


    total_pos <- sum(
        y == 1
    )


    if (
        total_pos == 0
    ) {
        return(
            NA_real_
        )
    }


    ord <- order(
        score,
        decreasing = TRUE
    )


    y <- y[
        ord
    ]

    score <- score[
        ord
    ]


    rr <- rle(
        score
    )

    threshold_end <- cumsum(
        rr$lengths
    )


    cumulative_tp <- cumsum(
        y
    )


    tp <- cumulative_tp[
        threshold_end
    ]


    precision <- tp /
        threshold_end

    recall <- tp /
        total_pos


    delta_recall <- c(
        recall[1],
        diff(recall)
    )


    sum(
        precision *
        delta_recall
    )
}


############################################################
## 5. Load original benchmark
############################################################

cat("\n")
cat("============================================================\n")
cat("01. LOAD ORIGINAL BENCHMARK\n")
cat("============================================================\n")


CONNS <- readRDS(
    conns_file
)

COUNT <- readRDS(
    count_file
)


cat(
    "CONNS:",
    paste(
        dim(CONNS),
        collapse = " x "
    ),
    "\n"
)

cat(
    "COUNT:",
    paste(
        dim(COUNT),
        collapse = " x "
    ),
    "\n"
)


if (!identical(
    rownames(CONNS),
    rownames(COUNT)
)) {
    stop(
        "CONNS and COUNT row names differ."
    )
}


candidate_id <- canonicalize_pair_id(
    rownames(CONNS)
)


if (
    anyDuplicated(
        candidate_id
    ) > 0
) {
    stop(
        "Duplicated candidate pair IDs."
    )
}


cat(
    "Original candidate pairs:",
    length(candidate_id),
    "\n"
)


############################################################
## 6. Reproduce original manuscript correlations
############################################################

cat("\n")
cat("============================================================\n")
cat("02. ORIGINAL FOUR-METHOD FULL-UNIVERSE CORRELATIONS\n")
cat("============================================================\n")


original_cor <- matrix(
    NA_real_,
    nrow = ncol(CONNS),
    ncol = ncol(COUNT),

    dimnames = list(
        colnames(CONNS),
        colnames(COUNT)
    )
)


for (
    i in seq_len(
        ncol(CONNS)
    )
) {

    for (
        j in seq_len(
            ncol(COUNT)
        )
    ) {

        original_cor[
            i,
            j
        ] <- suppressWarnings(
            cor(
                CONNS[
                    ,
                    i
                ],

                COUNT[
                    ,
                    j
                ],

                method =
                    "spearman",

                use =
                    "complete.obs"
            )
        )
    }
}


print(
    round(
        original_cor,
        4
    )
)


fwrite(
    as.data.table(
        as.table(
            original_cor
        )
    ),

    file.path(
        archr_dir,
        "04_originalFour_fullUniverse_Spearman.tsv"
    ),

    sep = "\t"
)


############################################################
## 7. Load ALL ArchR pairs
############################################################

cat("\n")
cat("============================================================\n")
cat("03. LOAD ALL ArchR PAIRS\n")
cat("============================================================\n")


archr <- as.data.table(
    readRDS(
        archr_file
    )
)


cat(
    "ArchR unique pairs:",
    nrow(archr),
    "\n"
)


if (
    anyDuplicated(
        archr$pair_id
    ) > 0
) {
    stop(
        "Duplicated ArchR pair IDs."
    )
}


############################################################
## 8. Match ArchR onto original candidate universe
############################################################

archr_idx <- match(
    candidate_id,
    archr$pair_id
)


has_archr <- !is.na(
    archr_idx
)


n_match <- sum(
    has_archr
)


coverage <- mean(
    has_archr
)


cat(
    "ArchR matched:",
    n_match,
    "/",
    length(candidate_id),
    "\n"
)


cat(
    "ArchR coverage:",
    round(
        100 *
        coverage,
        4
    ),
    "%\n"
)


missing_id <- candidate_id[
    !has_archr
]


writeLines(
    missing_id,

    con = file.path(
        archr_dir,
        "04_InferC_pairs_missing_in_ArchR.txt"
    )
)


############################################################
## 9. Build common five-method benchmark
############################################################

COMMON_ID <- candidate_id[
    has_archr
]


COMMON_CONNS <- CONNS[
    has_archr,
    ,
    drop = FALSE
]


COMMON_COUNT <- COUNT[
    has_archr,
    ,
    drop = FALSE
]


COMMON_ARCHR <- archr$ArchR[
    archr_idx[
        has_archr
    ]
]


METHOD <- cbind(
    InferC =
        COMMON_CONNS[
            ,
            "D"
        ],

    Cicero =
        COMMON_CONNS[
            ,
            "cicero"
        ],

    Pearson =
        COMMON_CONNS[
            ,
            "cor"
        ],

    Spearman =
        COMMON_CONNS[
            ,
            "spearman"
        ],

    ArchR =
        COMMON_ARCHR
)


rownames(
    METHOD
) <- COMMON_ID


rownames(
    COMMON_COUNT
) <- COMMON_ID


cat(
    "Five-method common universe:",
    nrow(METHOD),
    "\n"
)


cat(
    "Missing scores:\n"
)

print(
    colSums(
        is.na(METHOD)
    )
)


############################################################
## 10. Five-method Spearman correlations
############################################################

cat("\n")
cat("============================================================\n")
cat("04. FIVE-METHOD SPEARMAN CORRELATIONS\n")
cat("============================================================\n")


five_cor <- matrix(
    NA_real_,
    nrow = ncol(METHOD),
    ncol = ncol(COMMON_COUNT),

    dimnames = list(
        colnames(METHOD),
        colnames(COMMON_COUNT)
    )
)


for (
    i in seq_len(
        ncol(METHOD)
    )
) {

    for (
        j in seq_len(
            ncol(COMMON_COUNT)
        )
    ) {

        five_cor[
            i,
            j
        ] <- suppressWarnings(
            cor(
                METHOD[
                    ,
                    i
                ],

                COMMON_COUNT[
                    ,
                    j
                ],

                method =
                    "spearman",

                use =
                    "complete.obs"
            )
        )
    }
}


print(
    round(
        five_cor,
        4
    )
)


fwrite(
    as.data.table(
        as.table(
            five_cor
        )
    ),

    file.path(
        archr_dir,
        "04_fiveMethods_commonUniverse_Spearman.tsv"
    ),

    sep = "\t"
)


############################################################
## 11. FitHiC significant loops
############################################################

cat("\n")
cat("============================================================\n")
cat("05. FitHiC BENCHMARK\n")
cat("============================================================\n")


FIT <- fread(
    fithic_file,
    header = FALSE
)


fit_id_raw <- paste0(
    FIT[[7]], "-",
    FIT[[8]], "-",
    FIT[[9]],
    ".And.",
    FIT[[10]], "-",
    FIT[[11]], "-",
    FIT[[12]]
)


fit_id <- unique(
    canonicalize_pair_id(
        fit_id_raw
    )
)


is_loop <- as.integer(
    COMMON_ID %in%
    fit_id
)


cat(
    "FitHiC positives:",
    sum(
        is_loop == 1
    ),
    "\n"
)

cat(
    "FitHiC negatives:",
    sum(
        is_loop == 0
    ),
    "\n"
)


############################################################
## 12. FitHiC AUROC + AP
############################################################

fithic_result <- data.table()


for (
    method_name in
    colnames(METHOD)
) {

    score <- METHOD[
        ,
        method_name
    ]


    fithic_result <- rbind(
        fithic_result,

        data.table(
            Method =
                method_name,

            AUROC =
                calc_auroc(
                    is_loop,
                    score
                ),

            AveragePrecision =
                calc_ap(
                    is_loop,
                    score
                )
        )
    )
}


print(
    fithic_result
)


fwrite(
    fithic_result,

    file.path(
        archr_dir,
        "04_fiveMethods_FitHiC_AUROC_AP.tsv"
    ),

    sep = "\t"
)


############################################################
## 13. Count-threshold AUROC
############################################################

cat("\n")
cat("============================================================\n")
cat("06. COUNT-THRESHOLD AUROC\n")
cat("============================================================\n")


count_all <- COMMON_COUNT[
    ,
    "ALL"
]


threshold_result <- data.table()


for (
    cutoff in 1:10
) {

    y <- as.integer(
        count_all >= cutoff
    )


    for (
        method_name in
        colnames(METHOD)
    ) {

        threshold_result <- rbind(
            threshold_result,

            data.table(
                Threshold =
                    cutoff,

                Method =
                    method_name,

                AUROC =
                    calc_auroc(
                        y,

                        METHOD[
                            ,
                            method_name
                        ]
                    ),

                N_positive =
                    sum(
                        y == 1
                    ),

                N_negative =
                    sum(
                        y == 0
                    )
            )
        )
    }
}


print(
    threshold_result
)


fwrite(
    threshold_result,

    file.path(
        archr_dir,
        "04_fiveMethods_countThreshold_AUROC.tsv"
    ),

    sep = "\t"
)


############################################################
## 14. Distance-stratified benchmark
############################################################

cat("\n")
cat("============================================================\n")
cat("07. DISTANCE-STRATIFIED BENCHMARK\n")
cat("============================================================\n")


archr_common <- archr[
    archr_idx[
        has_archr
    ]
]


distance <- archr_common$distance


distance_bin <- cut(
    distance,

    breaks = c(
        -Inf,
        100000,
        250000,
        500000,
        Inf
    ),

    labels = c(
        "0-100kb",
        "100-250kb",
        "250-500kb",
        ">500kb"
    ),

    right = TRUE
)


print(
    table(
        distance_bin
    )
)


distance_result <- data.table()


for (
    bin in levels(
        distance_bin
    )
) {

    idx <- which(
        distance_bin == bin
    )


    if (
        length(idx) == 0
    ) {
        next
    }


    y_bin <- is_loop[
        idx
    ]


    for (
        method_name in
        colnames(METHOD)
    ) {

        score_bin <- METHOD[
            idx,
            method_name
        ]


        distance_result <- rbind(
            distance_result,

            data.table(
                DistanceBin =
                    bin,

                Method =
                    method_name,

                N =
                    length(idx),

                N_FitHiC_positive =
                    sum(
                        y_bin == 1
                    ),

                Spearman_ALL =
                    suppressWarnings(
                        cor(
                            score_bin,

                            COMMON_COUNT[
                                idx,
                                "ALL"
                            ],

                            method =
                                "spearman",

                            use =
                                "complete.obs"
                        )
                    ),

                FitHiC_AUROC =
                    calc_auroc(
                        y_bin,
                        score_bin
                    ),

                FitHiC_AP =
                    calc_ap(
                        y_bin,
                        score_bin
                    )
            )
        )
    }
}


print(
    distance_result
)


fwrite(
    distance_result,

    file.path(
        archr_dir,
        "04_fiveMethods_distanceStratified.tsv"
    ),

    sep = "\t"
)


############################################################
## 15. Save objects
############################################################

saveRDS(
    METHOD,

    file.path(
        archr_dir,
        "04_fiveMethods_METHOD.rds"
    )
)


saveRDS(
    COMMON_COUNT,

    file.path(
        archr_dir,
        "04_fiveMethods_COUNT.rds"
    )
)


saveRDS(
    COMMON_ID,

    file.path(
        archr_dir,
        "04_fiveMethods_ID.rds"
    )
)


############################################################
## 16. Summary
############################################################

summary_file <- file.path(
    archr_dir,
    "04_ArchR_benchmark_fullUniverse_summary.txt"
)


capture.output(
    {
        cat(
            "ArchR full-universe benchmark summary\n"
        )

        cat(
            "====================================\n\n"
        )

        cat(
            "Original candidate pairs:",
            length(candidate_id),
            "\n"
        )

        cat(
            "ArchR matched pairs:",
            n_match,
            "\n"
        )

        cat(
            "ArchR coverage:",
            round(
                100 *
                coverage,
                4
            ),
            "%\n"
        )

        cat(
            "Missing ArchR pairs:",
            length(
                missing_id
            ),
            "\n"
        )

        cat(
            "Five-method common universe:",
            nrow(METHOD),
            "\n\n"
        )


        cat(
            "Original four-method full-universe correlations:\n"
        )

        print(
            round(
                original_cor,
                4
            )
        )


        cat(
            "\nFive-method correlations:\n"
        )

        print(
            round(
                five_cor,
                4
            )
        )


        cat(
            "\nFitHiC AUROC / AP:\n"
        )

        print(
            fithic_result
        )


        cat(
            "\nCount-threshold AUROC:\n"
        )

        print(
            threshold_result
        )


        cat(
            "\nDistance-stratified benchmark:\n"
        )

        print(
            distance_result
        )
    },

    file = summary_file
)


cat("\n")
cat("============================================================\n")
cat("04_ArchR_benchmark_fullUniverse.R FINISHED\n")
cat("============================================================\n")

cat(
    "Summary:",
    summary_file,
    "\n"
)