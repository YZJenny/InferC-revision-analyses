#!/usr/bin/env bash
#
# ChromaFold_run_full_benchmark.sh
#
# Reviewer 1 - Comment 3 benchmark
# Method: ChromaFold
#
# Purpose:
#   Run the full ChromaFold benchmark after chr19 pilot validation.
#   The chromosome set is discovered from the existing InferC candidate
#   universe and used directly, without restricting it to autosomes.
#
# Outputs use the short benchmark stamp:
#   all_benchmark_chromosomes

set -u
set -o pipefail


############################################################
## 1. Parameters and paths
############################################################

WORK_DIR="${WORK_DIR:-/home/yanzijun/ZF/scr/R1C3_benchmark}"
BENCHMARK_DIR="${BENCHMARK_DIR:-${WORK_DIR}/ChromaFold_benchmark}"
CHROMAFOLD_DIR="${CHROMAFOLD_DIR:-/home/yanzijun/software/ChromaFold}"
CONDA_EXE="${CONDA_EXE:-/home/yanzijun/miniconda/bin/conda}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-chromafold}"

STAMP="${CHROMAFOLD_FULL_STAMP:-all_benchmark_chromosomes}"
CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX:-frontal_cortex_hg19_8006}"
MAX_DISTANCE="${MAX_DISTANCE:-500000}"

INFERC_CANDIDATE_FILE="${INFERC_CANDIDATE_FILE:-/home/database/data/inferX/frontal_cortex/scATAC/rds/CONNS_ALL.rds}"
PROCESSED_INPUT_DIR="${PROCESSED_INPUT_DIR:-${BENCHMARK_DIR}/processed_input}"

INFERENCE_ROOT="${BENCHMARK_DIR}/inference/${STAMP}"
PAIR_DIR="${BENCHMARK_DIR}/prediction_pairs/${STAMP}"
MAP_DIR="${BENCHMARK_DIR}/benchmark_universe/${STAMP}"
METRICS_DIR="${BENCHMARK_DIR}/benchmark_metrics/${STAMP}"
LOG_DIR="${BENCHMARK_DIR}/logs/${STAMP}"
CHROM_AVAILABILITY_TSV="${LOG_DIR}/ChromaFold_input_chromosome_availability.tsv"

mkdir -p "${INFERENCE_ROOT}" "${PAIR_DIR}" "${MAP_DIR}" "${METRICS_DIR}" "${LOG_DIR}"


############################################################
## 2. Helpers
############################################################

log() {
  printf '%s\n' "$*"
}

require_file() {
  local label="$1"
  local path="$2"
  if [ ! -e "${path}" ]; then
    log "[ERROR] Missing ${label}: ${path}"
    exit 1
  fi
}


############################################################
## 3. Discover benchmark chromosome set
############################################################

require_file "InferC candidate universe" "${INFERC_CANDIDATE_FILE}"
require_file "16_ChromaFold_run_pilot.sh" "${WORK_DIR}/16_ChromaFold_run_pilot.sh"
require_file "17_ChromaFold_prediction_to_pairs.sh" "${WORK_DIR}/17_ChromaFold_prediction_to_pairs.sh"
require_file "18_ChromaFold_map_to_benchmark_universe.R" "${WORK_DIR}/18_ChromaFold_map_to_benchmark_universe.R"
require_file "19_ChromaFold_benchmark_metrics.R" "${WORK_DIR}/19_ChromaFold_benchmark_metrics.R"
require_file "ChromaFold pbulk ATAC dict" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_pbulk_50bp_dict.p"
require_file "ChromaFold 500bp ATAC dict" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_500bp_dict.p"
require_file "ChromaFold CTCF motif dict" "${PROCESSED_INPUT_DIR}/dna/hg19_ctcf_motif_score.p"

CHROMS="$(
  INFERC_CANDIDATE_FILE="${INFERC_CANDIDATE_FILE}" \
  Rscript -e '
candidate_file <- Sys.getenv("INFERC_CANDIDATE_FILE")

chr_rank <- function(x) {
    y <- sub("^chr", "", x, ignore.case = TRUE)
    out <- suppressWarnings(as.integer(y))
    out[is.na(out) & toupper(y) == "X"] <- 23L
    out[is.na(out) & toupper(y) == "Y"] <- 24L
    out[is.na(out)] <- 1000L
    out
}

parse_anchor_chr <- function(x) {
    m <- regexec("^(chr[^:-]+)[:-][0-9]+-[0-9]+$", x)
    z <- regmatches(x, m)
    ok <- lengths(z) == 2L
    out <- rep(NA_character_, length(x))
    out[ok] <- vapply(z[ok], `[`, character(1), 2)
    out
}

obj <- readRDS(candidate_file)
pair_id <- rownames(obj)
if (is.null(pair_id)) {
    stop("CONNS_ALL.rds has no rownames; cannot discover benchmark chromosomes.")
}

has_pipe <- grepl("\\|", pair_id)
has_and <- grepl(".And.", pair_id, fixed = TRUE)
parts <- vector("list", length(pair_id))
parts[has_pipe] <- strsplit(pair_id[has_pipe], "\\|")
parts[has_and] <- strsplit(pair_id[has_and], ".And.", fixed = TRUE)
ok <- lengths(parts) == 2L
if (!any(ok)) {
    stop("Could not parse chromosome set from CONNS_ALL.rds rownames.")
}

left <- vapply(parts[ok], `[`, character(1), 1)
right <- vapply(parts[ok], `[`, character(1), 2)
chroms <- unique(c(parse_anchor_chr(left), parse_anchor_chr(right)))
chroms <- chroms[!is.na(chroms)]
chroms <- sub("^chr", "", chroms, ignore.case = TRUE)
chroms <- unique(chroms[order(chr_rank(chroms))])
if (length(chroms) == 0L) {
    stop("No benchmark chromosomes could be parsed from CONNS_ALL.rds.")
}
cat(paste(chroms, collapse = " "))
'
)"

if [ -z "${CHROMS}" ]; then
  log "[ERROR] Empty chromosome set."
  exit 1
fi

BENCHMARK_CHROMS="${CHROMS}"
log "Benchmark chromosome set: ${BENCHMARK_CHROMS}"

if [ -n "${CHROMAFOLD_RUN_CHROMS:-}" ]; then
  CHROMS="${CHROMAFOLD_RUN_CHROMS}"
  log "[INFO] Using manual CHROMAFOLD_RUN_CHROMS override: ${CHROMS}"
  {
    printf 'chrom\tin_benchmark_candidate_universe\thas_pbulk_50bp\thas_tile_500bp\thas_ctcf_motif\tused_for_chromafold\tmissing_chromafold_inputs\n'
    for chrom in ${BENCHMARK_CHROMS}; do
      used="FALSE"
      for run_chrom in ${CHROMS}; do
        if [ "${chrom}" = "${run_chrom}" ]; then
          used="TRUE"
        fi
      done
      if [ "${used}" = "TRUE" ]; then
        printf 'chr%s\tTRUE\tNA\tNA\tNA\tTRUE\tmanual_override\n' "${chrom}"
      else
        printf 'chr%s\tTRUE\tNA\tNA\tNA\tFALSE\texcluded_by_manual_override\n' "${chrom}"
      fi
    done
  } > "${CHROM_AVAILABILITY_TSV}"
else
  CHROMS="$(
    BENCHMARK_CHROMS="${BENCHMARK_CHROMS}" \
    PROCESSED_INPUT_DIR="${PROCESSED_INPUT_DIR}" \
    CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX}" \
    CHROM_AVAILABILITY_TSV="${CHROM_AVAILABILITY_TSV}" \
    "${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python - <<'PY'
from __future__ import annotations

import os
import pickle
import sys
import types


def install_sparse_pickle_compat() -> None:
    try:
        import scipy.sparse as sparse
    except Exception:
        return
    for module_name, class_name in [
        ("scipy.sparse._csr", "csr_matrix"),
        ("scipy.sparse._csc", "csc_matrix"),
        ("scipy.sparse._coo", "coo_matrix"),
        ("scipy.sparse._bsr", "bsr_matrix"),
        ("scipy.sparse._dia", "dia_matrix"),
        ("scipy.sparse._dok", "dok_matrix"),
        ("scipy.sparse._lil", "lil_matrix"),
    ]:
        if module_name in sys.modules or not hasattr(sparse, class_name):
            continue
        module = types.ModuleType(module_name)
        setattr(module, class_name, getattr(sparse, class_name))
        sys.modules[module_name] = module


def chrom_label(chrom: str) -> str:
    chrom = str(chrom)
    return chrom if chrom.startswith("chr") else "chr" + chrom


def chrom_token(chrom: object) -> str:
    text = str(chrom).strip()
    if text.startswith("b'") and text.endswith("'"):
        text = text[2:-1]
    if text.startswith('b"') and text.endswith('"'):
        text = text[2:-1]
    if text.lower().startswith("chr"):
        text = text[3:]
    return text


def looks_like_chrom_key(value: object) -> bool:
    token = chrom_token(value)
    return token.isdigit() or token.upper() in {"X", "Y", "M", "MT"}


def load_keys(path: str) -> set[str]:
    with open(path, "rb") as fh:
        obj = pickle.load(fh)
    if not hasattr(obj, "keys"):
        raise TypeError(f"{path} is not a dictionary-like object: {type(obj)!r}")
    keys = set()
    for key, value in obj.items():
        if looks_like_chrom_key(key):
            keys.add(chrom_token(key))
        if hasattr(value, "keys"):
            keys.update(chrom_token(nested_key) for nested_key in value.keys() if looks_like_chrom_key(nested_key))
    return keys


install_sparse_pickle_compat()

benchmark_chroms = os.environ["BENCHMARK_CHROMS"].split()
processed_input = os.environ["PROCESSED_INPUT_DIR"]
prefix = os.environ["CELL_TYPE_PREFIX"]
availability_tsv = os.environ["CHROM_AVAILABILITY_TSV"]

paths = {
    "pbulk_50bp": f"{processed_input}/atac/{prefix}_tile_pbulk_50bp_dict.p",
    "tile_500bp": f"{processed_input}/atac/{prefix}_tile_500bp_dict.p",
    "ctcf_motif": f"{processed_input}/dna/hg19_ctcf_motif_score.p",
}

key_sets = {name: load_keys(path) for name, path in paths.items()}

rows = []
usable = []
for chrom in benchmark_chroms:
    token = chrom_token(chrom)
    present = {name: token in keys for name, keys in key_sets.items()}
    use = all(present.values())
    if use:
        usable.append(token)
    missing = ",".join(name for name, ok in present.items() if not ok)
    rows.append(
        [
            chrom_label(token),
            "TRUE",
            str(present["pbulk_50bp"]).upper(),
            str(present["tile_500bp"]).upper(),
            str(present["ctcf_motif"]).upper(),
            str(use).upper(),
            missing,
        ]
    )

with open(availability_tsv, "w") as out:
    out.write(
        "\t".join(
            [
                "chrom",
                "in_benchmark_candidate_universe",
                "has_pbulk_50bp",
                "has_tile_500bp",
                "has_ctcf_motif",
                "used_for_chromafold",
                "missing_chromafold_inputs",
            ]
        )
        + "\n"
    )
    for row in rows:
        out.write("\t".join(row) + "\n")
    out.write("\n# detected_chromosome_keys\n")
    for name in sorted(key_sets):
        out.write("# " + name + "\t" + " ".join(sorted(key_sets[name])) + "\n")

if not usable:
    raise SystemExit("No benchmark chromosomes have complete ChromaFold processed inputs.")

print(" ".join(usable))
PY
  )"
fi

if [ -z "${CHROMS}" ]; then
  log "[ERROR] Empty ChromaFold-runnable chromosome set after input availability check."
  exit 1
fi

log "ChromaFold-runnable chromosome set: ${CHROMS}"
log "Chromosome input availability table: ${CHROM_AVAILABILITY_TSV}"
if grep -q $'\tFALSE\t' "${CHROM_AVAILABILITY_TSV}" 2>/dev/null; then
  log "[INFO] Some benchmark chromosomes are excluded because ChromaFold processed inputs are incomplete:"
  awk -F'\t' 'NR > 1 && $6 != "TRUE" {print "  " $1 " missing: " $7}' "${CHROM_AVAILABILITY_TSV}"
fi
log "Benchmark stamp: ${STAMP}"

if [ "${CHROMAFOLD_PREFLIGHT_ONLY:-0}" = "1" ]; then
  log "[PREFLIGHT] CHROMAFOLD_PREFLIGHT_ONLY=1; stopping before inference."
  exit 0
fi


############################################################
## 4. Full inference
############################################################

if [ -n "${CHROMAFOLD_PREDICTION_DIR:-}" ]; then
  PREDICTION_DIR="${CHROMAFOLD_PREDICTION_DIR}"
  log "[INFO] Using existing CHROMAFOLD_PREDICTION_DIR: ${PREDICTION_DIR}"
else
  log "[RUN] ChromaFold full inference"
  RUN_PILOT=1 \
  PILOT_DIR="${INFERENCE_ROOT}" \
  TEST_CHROMS="${CHROMS}" \
  CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX}" \
  DISABLE_CUDA="${DISABLE_CUDA:-auto}" \
  WORKERS="${WORKERS:-80}" \
  BATCH_SIZE="${BATCH_SIZE:-16}" \
  WORK_DIR="${WORK_DIR}" \
  BENCHMARK_DIR="${BENCHMARK_DIR}" \
  CHROMAFOLD_DIR="${CHROMAFOLD_DIR}" \
  CONDA_EXE="${CONDA_EXE}" \
  bash "${WORK_DIR}/16_ChromaFold_run_pilot.sh" \
    > "${LOG_DIR}/16_ChromaFold_run_full_inference.log" 2>&1

  status="$?"
  if [ "${status}" -ne 0 ]; then
    log "[ERROR] Full inference failed. See ${LOG_DIR}/16_ChromaFold_run_full_inference.log"
    exit "${status}"
  fi

  PREDICTION_DIR="$(
    find "${INFERENCE_ROOT}" -mindepth 2 -maxdepth 2 -type f -name "prediction_${CELL_TYPE_PREFIX}_chr*.npz" -print |
      sed 's#/[^/]*$##' |
      sort -u |
      tail -n 1
  )"
fi

if [ -z "${PREDICTION_DIR}" ] || [ ! -d "${PREDICTION_DIR}" ]; then
  log "[ERROR] Could not identify full inference prediction directory under ${INFERENCE_ROOT}"
  exit 1
fi

prediction_count="$(
  find "${PREDICTION_DIR}" -maxdepth 1 -type f -name "prediction_${CELL_TYPE_PREFIX}_chr*.npz" |
    wc -l |
    tr -d ' '
)"
if [ "${prediction_count}" = "0" ]; then
  log "[ERROR] Prediction directory contains no ChromaFold npz files: ${PREDICTION_DIR}"
  exit 1
fi

log "Prediction directory: ${PREDICTION_DIR}"
log "Prediction npz count in selected directory: ${prediction_count}"


############################################################
## 5. Convert predictions to bin pairs
############################################################

log "[RUN] Convert ChromaFold predictions to bin-pair tables"
PREDICTION_DIR="${PREDICTION_DIR}" \
OUT_DIR="${PAIR_DIR}" \
CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX}" \
CHROMS="${CHROMS}" \
MAX_DISTANCE="${MAX_DISTANCE}" \
WORK_DIR="${WORK_DIR}" \
BENCHMARK_DIR="${BENCHMARK_DIR}" \
CONDA_EXE="${CONDA_EXE}" \
bash "${WORK_DIR}/17_ChromaFold_prediction_to_pairs.sh" \
  > "${LOG_DIR}/17_ChromaFold_prediction_to_pairs.${STAMP}.log" 2>&1

status="$?"
if [ "${status}" -ne 0 ]; then
  log "[ERROR] Prediction-to-pairs conversion failed. See ${LOG_DIR}/17_ChromaFold_prediction_to_pairs.${STAMP}.log"
  exit "${status}"
fi


############################################################
## 6. Map to benchmark universe
############################################################

log "[RUN] Map ChromaFold scores to benchmark universe"
CHROMAFOLD_PAIR_DIR="${PAIR_DIR}" \
CHROMAFOLD_CHROMS="${CHROMS}" \
CHROMAFOLD_CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX}" \
CHROMAFOLD_MAX_DISTANCE="${MAX_DISTANCE}" \
CHROMAFOLD_MAP_STAMP="${STAMP}" \
CHROMAFOLD_BENCHMARK_OUT_DIR="${MAP_DIR}" \
INFERC_CANDIDATE_FILE="${INFERC_CANDIDATE_FILE}" \
Rscript "${WORK_DIR}/18_ChromaFold_map_to_benchmark_universe.R" \
  > "${LOG_DIR}/18_ChromaFold_map_to_benchmark_universe.${STAMP}.log" 2>&1

status="$?"
if [ "${status}" -ne 0 ]; then
  log "[ERROR] Benchmark-universe mapping failed. See ${LOG_DIR}/18_ChromaFold_map_to_benchmark_universe.${STAMP}.log"
  exit "${status}"
fi


############################################################
## 7. Calculate final raw-score metrics
############################################################

log "[RUN] Calculate ChromaFold benchmark metrics"
CHROMAFOLD_BENCHMARK_STAMP="${STAMP}" \
CHROMAFOLD_MAPPED_DIR="${MAP_DIR}" \
CHROMAFOLD_METRICS_OUT_DIR="${METRICS_DIR}" \
Rscript "${WORK_DIR}/19_ChromaFold_benchmark_metrics.R" \
  > "${LOG_DIR}/19_ChromaFold_benchmark_metrics.${STAMP}.log" 2>&1

status="$?"
if [ "${status}" -ne 0 ]; then
  log "[ERROR] Benchmark metrics failed. See ${LOG_DIR}/19_ChromaFold_benchmark_metrics.${STAMP}.log"
  exit "${status}"
fi

log "[OK] Full ChromaFold benchmark finished."
log "Prediction dir: ${PREDICTION_DIR}"
log "Pair dir: ${PAIR_DIR}"
log "Mapped universe dir: ${MAP_DIR}"
log "Metrics dir: ${METRICS_DIR}"
log "Logs: ${LOG_DIR}"
