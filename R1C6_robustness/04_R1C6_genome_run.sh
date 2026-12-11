#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export R1C6_ROOT="${R1C6_ROOT:-/home/yanzijun/ZF/scr/R1C6_robustness}"
export INFERC_SOURCE="${INFERC_SOURCE:-/home/database/data/inferX/frontal_cortex/scATAC/InferC.R}"
export BIGWIG_AVERAGE_OVER_BED="${BIGWIG_AVERAGE_OVER_BED:-${SCRIPT_DIR}/tools/bigWigAverageOverBed}"
export LIFTOVER="${LIFTOVER:-/home/yanzijun/miniconda/bin/liftOver}"
R_BIN="${R_BIN:-/home/yanzijun/miniconda/envs/r4.2/bin/Rscript}"
BGZIP="${BGZIP:-/home/toolkit/local/bin/bgzip}"
TABIX="${TABIX:-/home/toolkit/local/bin/tabix}"
OUT="${R1C6_ROOT}/genome_build"
for exe in "$R_BIN" "$LIFTOVER" "$BIGWIG_AVERAGE_OVER_BED" "$BGZIP" "$TABIX"; do
    [[ -x "$exe" ]] || { echo "Missing executable: $exe" >&2; exit 1; }
done
"$R_BIN" -e 'loadNamespace("XML",lib.loc=Sys.getenv("GENOME_XML_LIBRARY","/home/yanzijun/miniconda/envs/r4.2/lib/R/library")); .libPaths(unique(c("/home/toolkit/local/lib64/R/library","/home/yanzijun/miniconda/envs/r4.2/lib/R/library",.libPaths()))); for(p in c("Seurat","Signac","Matrix","GenomicRanges","cicero","hash","stringr")) {if(!requireNamespace(p,quietly=TRUE)) stop("Missing package: ",p)}; source(Sys.getenv("INFERC_SOURCE")); for(f in c("inferc.calLoopScore","inferc.generate_mean","inferc.rowCalD","inferc.ciceroFrame_step01_prepareInput","inferc.ciceroFrame_step02_runUsedFuntion")) stopifnot(is.function(get(f))); cat("Preflight passed\n")'
MODE="${1:-run}"
[[ "$MODE" == "preflight" ]] && exit 0
[[ "$MODE" == "run" || "$MODE" == "resume" ]] || { echo 'Usage: bash 04_R1C6_genome_run.sh [preflight|run|resume]' >&2; exit 1; }
mkdir -p "$OUT"
# Acquire the lock before checking contents to prevent simultaneous starts.
LOCK="$OUT/.genome_build_running"
mkdir "$LOCK" 2>/dev/null || { echo "Run lock exists: $LOCK. Check the active process before removing a stale lock." >&2; exit 1; }
trap 'rmdir "$LOCK"' EXIT
# Ignore unrelated files already present in genome_build. Only this workflow's
# output directories and final tables indicate an earlier partial/completed run.
if [[ "$MODE" == "run" ]]; then
    if [[ -e "$OUT/LLS" || -e "$OUT/DEV" || \
          -e "$OUT/R1C6_genome_LLS_common_universe_summary.tsv" || \
          -e "$OUT/R1C6_genome_devscore_common_universe_summary.tsv" || \
          -e "$OUT/R1C6_genome_build_standard_long.tsv" || \
          -e "$OUT/R1C6_genome_build_analysis_status.tsv" ]]; then
        echo "Genome-build analysis output exists in: $OUT. Inspect/remove the previous run before restarting." >&2
        exit 1
    fi
else
    for required in \
        "$OUT/LLS/peak_map.tsv" "$OUT/DEV/peak_map.tsv" \
        "$OUT/DEV/hg19_phylop.tsv" "$OUT/DEV/hg38_phylop.tsv" \
        "$OUT/LLS/hg19_fragments.sorted.tsv.gz" "$OUT/LLS/hg19_fragments.sorted.tsv.gz.tbi" \
        "$OUT/LLS/hg38_fragments.sorted.tsv.gz" "$OUT/LLS/hg38_fragments.sorted.tsv.gz.tbi"; do
        [[ -s "$required" ]] || { echo "Cannot resume; missing: $required" >&2; exit 1; }
    done
    [[ ! -e "$OUT/R1C6_genome_build_analysis_status.tsv" ]] || { echo "Analysis is already complete." >&2; exit 1; }
fi
sha256sum "$SCRIPT_DIR"/04_GENOME_common.R "$SCRIPT_DIR"/04a_R1C6_genome_prepare.R "$SCRIPT_DIR"/05[abz]_R1C6_genome_*.R "$INFERC_SOURCE" > "$OUT/source_sha256.tsv"
if [[ "$MODE" == "run" ]]; then
    "$R_BIN" "$SCRIPT_DIR/04a_R1C6_genome_prepare.R"
    FRONTAL="${FRONTAL_DIR:-${INFERC_BASE:-/home/database/data/inferX}/frontal_cortex/scATAC}"
    for build in hg19 hg38; do
        if [[ "$build" == hg19 ]]; then
            input="${LLS_HG19_FRAGMENTS:-$FRONTAL/GSM5589415_UMB4540_snATAC_frontal_cortex_rep2_fragments.hg19.bed.gz}"
        else
            input="${LLS_HG38_FRAGMENTS:-$FRONTAL/GSM5589415_UMB4540_snATAC_frontal_cortex_rep2_fragments.bed.gz}"
        fi
        [[ -s "$input" ]] || { echo "Missing fragments: $input" >&2; exit 1; }
        target="$OUT/LLS/${build}_fragments.sorted.tsv.gz"
        gzip -dc "$input" | sort -T "$OUT/LLS" -k1,1 -k2,2n -k3,3n | "$BGZIP" -c > "$target.tmp"
        mv "$target.tmp" "$target"
        "$TABIX" -p bed "$target"
    done
fi
"$R_BIN" "$SCRIPT_DIR/05a_R1C6_genome_LLS.R"
if [[ -s "$OUT/R1C6_genome_devscore_common_universe_summary.tsv" && \
      -s "$OUT/DEV/hg19_devscore.rds" && -s "$OUT/DEV/hg38_devscore.rds" ]]; then
    echo "Reusing completed developmental-score outputs."
else
    "$R_BIN" "$SCRIPT_DIR/05b_R1C6_genome_DEV.R"
fi
"$R_BIN" "$SCRIPT_DIR/05z_R1C6_genome_merge.R"
