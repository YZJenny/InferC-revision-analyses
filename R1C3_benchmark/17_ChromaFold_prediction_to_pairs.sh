#!/usr/bin/env bash
#
# 17_ChromaFold_prediction_to_pairs.sh
#
# Reviewer 1 - Comment 3 benchmark
# Method: ChromaFold
#
# Purpose:
#   Convert ChromaFold prediction npz output into hg19 10-kb bin-pair
#   score tables for downstream benchmark mapping.

set -u
set -o pipefail

WORK_DIR="${WORK_DIR:-/home/yanzijun/ZF/scr/R1C3_benchmark}"
BENCHMARK_DIR="${BENCHMARK_DIR:-${WORK_DIR}/ChromaFold_benchmark}"
CONDA_EXE="${CONDA_EXE:-/home/yanzijun/miniconda/bin/conda}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-chromafold}"

PREDICTION_DIR="${PREDICTION_DIR:-${BENCHMARK_DIR}/pilot/20260916_105714}"
OUT_DIR="${OUT_DIR:-${BENCHMARK_DIR}/prediction_pairs}"
CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX:-frontal_cortex_hg19_8006}"
CHROMS="${CHROMS:-19}"
MAX_DISTANCE="${MAX_DISTANCE:-500000}"

mkdir -p "${OUT_DIR}"

"${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python \
  "${WORK_DIR}/17_ChromaFold_prediction_to_pairs.py" \
  --prediction-dir "${PREDICTION_DIR}" \
  --cell-type-prefix "${CELL_TYPE_PREFIX}" \
  --chroms ${CHROMS} \
  --max-distance "${MAX_DISTANCE}" \
  --out-dir "${OUT_DIR}"

