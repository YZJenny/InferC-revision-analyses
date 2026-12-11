############################################################
## 00_R1C6_config.R
##
## Reviewer 1 Comment 6 robustness analysis configuration.
##
## This file intentionally keeps all paths and perturbation
## parameters in one place. Source it from the other R1C6 scripts.
############################################################

R1C6_R_LIB_PATHS <- c(
    "/home/toolkit/local/lib64/R/library",
    "/home/yanzijun/miniconda/envs/r4.2/lib/R/library"
)
R1C6_R_LIB_PATHS <- R1C6_R_LIB_PATHS[dir.exists(R1C6_R_LIB_PATHS)]
if (length(R1C6_R_LIB_PATHS) > 0L) {
    .libPaths(unique(c(R1C6_R_LIB_PATHS, .libPaths())))
}

suppressPackageStartupMessages({
    library(stringr)
})

R1C6_LOAD_CICERO <- Sys.getenv("R1C6_LOAD_CICERO", unset = "0") == "1"
if (R1C6_LOAD_CICERO) {
    suppressPackageStartupMessages({
        library(Matrix)
        library(cicero)
    })
}

R1C6_ROOT <- Sys.getenv("R1C6_ROOT", unset = "/home/yanzijun/ZF/scr/R1C6_robustness")
dir.create(R1C6_ROOT, recursive = TRUE, showWarnings = FALSE)

INFERC_BASE <- Sys.getenv("INFERC_BASE", unset = "/home/database/data/inferX")

FRONTAL_DIR <- Sys.getenv(
    "FRONTAL_DIR",
    unset = file.path(INFERC_BASE, "frontal_cortex", "scATAC")
)
FRONTAL_RDS_DIR <- Sys.getenv("FRONTAL_RDS_DIR", unset = file.path(FRONTAL_DIR, "rds"))

DEV_DIR <- Sys.getenv(
    "DEV_DIR",
    unset = file.path(INFERC_BASE, "humanBrainDev", "scMulti")
)
DEV_RDS_DIR <- Sys.getenv("DEV_RDS_DIR", unset = file.path(DEV_DIR, "rds"))

INFERC_SOURCE <- Sys.getenv("INFERC_SOURCE", unset = "/home/yanzijun/ZF/InferC.R")

R1C6_SEED <- as.integer(Sys.getenv("R1C6_SEED", unset = "123"))
R1C6_N_REP <- as.integer(Sys.getenv("R1C6_N_REP", unset = "20"))

BATCH_DROPOUT_PAIRS <- list(
    c(0.00, 0.20),
    c(0.00, 0.40),
    c(0.00, 0.60),
    c(0.20, 0.40),
    c(0.20, 0.60),
    c(0.00, 0.80)
)

DEPTH_LEVELS <- as.numeric(strsplit(
    Sys.getenv("R1C6_DEPTH_LEVELS", unset = "1.0,0.8,0.6,0.4,0.2"),
    "[, ]+"
)[[1]])

PEAK_RANDOM_KEEP_LEVELS <- as.numeric(strsplit(
    Sys.getenv("R1C6_PEAK_RANDOM_KEEP_LEVELS", unset = "1.0,0.9,0.8,0.7,0.6,0.5,0.4,0.2"),
    "[, ]+"
)[[1]])

PEAK_SIGNAL_KEEP_LEVELS <- as.numeric(strsplit(
    Sys.getenv("R1C6_PEAK_SIGNAL_KEEP_LEVELS", unset = "1.0,0.9,0.8,0.7,0.6,0.5,0.4,0.2"),
    "[, ]+"
)[[1]])

LLS_COMPOSITION_TARGET_TYPES <- strsplit(
    Sys.getenv("R1C6_LLS_COMPOSITION_TARGET_TYPES", unset = "OPC,Neuron.Ex,Astro"),
    "[, ]+"
)[[1]]
LLS_COMPOSITION_TARGET_TYPES <- LLS_COMPOSITION_TARGET_TYPES[nzchar(LLS_COMPOSITION_TARGET_TYPES)]

LLS_COMPOSITION_FACTORS <- as.numeric(strsplit(
    Sys.getenv("R1C6_LLS_COMPOSITION_FACTORS", unset = "0.25,0.5,1,2,4"),
    "[, ]+"
)[[1]])

DEV_STATE_RATIOS <- list(
    progenitor_rich_90_10 = c(immature = 0.90, mature = 0.10),
    immature_75_25 = c(immature = 0.75, mature = 0.25),
    balanced_50_50 = c(immature = 0.50, mature = 0.50),
    mature_75_25 = c(immature = 0.25, mature = 0.75),
    mature_rich_10_90 = c(immature = 0.10, mature = 0.90)
)

DEV_IMMATURE_TYPES <- strsplit(
    Sys.getenv(
        "R1C6_DEV_IMMATURE_TYPES",
        unset = "RG,IPC,EN-fetal-early,EN-fetal-late,IN-fetal,OPC"
    ),
    "[,]+"
)[[1]]
DEV_IMMATURE_TYPES <- trimws(DEV_IMMATURE_TYPES)

DEV_MATURE_TYPES <- strsplit(
    Sys.getenv(
        "R1C6_DEV_MATURE_TYPES",
        unset = "EN,IN-CGE,IN-MGE,Oligodendrocytes,Astrocytes"
    ),
    "[,]+"
)[[1]]
DEV_MATURE_TYPES <- trimws(DEV_MATURE_TYPES)

LLS_OUT_DIR <- file.path(R1C6_ROOT, "LLS")
DEV_OUT_DIR <- file.path(R1C6_ROOT, "devscore")
GENOME_OUT_DIR <- file.path(R1C6_ROOT, "genome_build")
SUMMARY_OUT_DIR <- file.path(R1C6_ROOT, "summary")

dir.create(LLS_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DEV_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(GENOME_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SUMMARY_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FRONTAL_FILES <- list(
    seurat = file.path(FRONTAL_DIR, "scATAC_pbmc.rds"),
    meta = file.path(FRONTAL_DIR, "scATAC_pbmc_meta.rds"),
    agg = file.path(FRONTAL_RDS_DIR, "s1_agg.rds"),
    cellbin = file.path(FRONTAL_RDS_DIR, "inferloop_CELLBIN.rds"),
    ils_mat = file.path(FRONTAL_RDS_DIR, "inferloop_ILS_MAT.rds"),
    type_ils = file.path(FRONTAL_RDS_DIR, "inferloop_TYPE_ILS_MAT.rds"),
    count_all = file.path(FRONTAL_RDS_DIR, "COUNT_ALL.rds"),
    conns_all = file.path(FRONTAL_RDS_DIR, "CONNS_ALL.rds"),
    conns_d = file.path(FRONTAL_RDS_DIR, "ciceroFrame_conns_D.rds"),
    conns_d_uniq = file.path(FRONTAL_RDS_DIR, "ciceroFrame_conns_D_uniq.rds"),
    conns_bedpe = file.path(FRONTAL_RDS_DIR, "ciceroFrame_conns_uniq.bedpe"),
    fragments_hg38 = file.path(FRONTAL_DIR, "GSM5589415_UMB4540_snATAC_frontal_cortex_rep2_fragments.bed.gz"),
    fragments_hg19 = file.path(FRONTAL_DIR, "GSM5589415_UMB4540_snATAC_frontal_cortex_rep2_fragments.hg19.bed.gz")
)

DEV_FILES <- list(
    seurat = file.path(DEV_RDS_DIR, "scmul_pbmc.rds"),
    meta = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_meta.rds"),
    umap = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_umap.rds"),
    pca = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_pca.rds"),
    lsi = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_lsi.rds"),
    age = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_age.rds"),
    atac = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_atacMat.rds"),
    agg = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_atacMat_agg.rds"),
    cicero_cds = file.path(DEV_RDS_DIR, "ciceroFrame_cicero_cds.rds"),
    conns_d = file.path(DEV_RDS_DIR, "ciceroFrame_conns_D.rds"),
    conns_d_uniq = file.path(DEV_RDS_DIR, "ciceroFrame_conns_D_uniq.rds"),
    inferc_out = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_atacMat_infercOut.rds"),
    peaks_bed = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_atacMat.rds.bedAll.bed"),
    phylop = file.path(DEV_RDS_DIR, "scmul_pbmc_usedType_atacMat.rds.bedAll.bed.hg38.phyloP100way.txt"),
    lls = file.path(DEV_RDS_DIR, "LLS.rds"),
    ss1 = file.path(DEV_RDS_DIR, "SS1.rds"),
    ss2 = file.path(DEV_RDS_DIR, "SS2.rds")
)

CHAIN_FILES <- list(
    hg38_to_hg19 = Sys.getenv(
        "HG38_TO_HG19_CHAIN",
        unset = "/home/database/reference/hg38/hg38ToHg19.over.chain"
    ),
    hg19_to_hg38 = Sys.getenv(
        "HG19_TO_HG38_CHAIN",
        unset = "/home/database/reference/hg19/hg19ToHg38.over.chain"
    )
)
