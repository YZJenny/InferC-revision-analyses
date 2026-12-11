#!/usr/bin/env bash
#
# 16_ChromaFold_run_pilot.sh
#
# Reviewer 1 - Comment 3 benchmark
# Method: ChromaFold
#
# Purpose:
#   Run a ChromaFold pilot inference after 15_ChromaFold_prepare_input.sh
#   has generated the hg19 frontal cortex processed input.
#
# Default behavior is preflight-only. Set RUN_PILOT=1 to start inference.
#
# Example preflight:
#   bash /home/yanzijun/ZF/scr/R1C3_benchmark/16_ChromaFold_run_pilot.sh \
#     > /home/yanzijun/ZF/scr/R1C3_benchmark/ChromaFold_benchmark/pilot/16_ChromaFold_run_pilot.preflight.log 2>&1
#
# Example chr19 pilot:
#   RUN_PILOT=1 TEST_CHROMS="19" \
#   bash /home/yanzijun/ZF/scr/R1C3_benchmark/16_ChromaFold_run_pilot.sh \
#     > /home/yanzijun/ZF/scr/R1C3_benchmark/ChromaFold_benchmark/pilot/16_ChromaFold_run_pilot.chr19.log 2>&1

set -u
set -o pipefail


############################################################
## 1. Parameters and paths
############################################################

WORK_DIR="${WORK_DIR:-/home/yanzijun/ZF/scr/R1C3_benchmark}"
BENCHMARK_DIR="${BENCHMARK_DIR:-${WORK_DIR}/ChromaFold_benchmark}"
CHROMAFOLD_DIR="${CHROMAFOLD_DIR:-/home/yanzijun/software/ChromaFold}"
PROCESSED_INPUT_DIR="${PROCESSED_INPUT_DIR:-${BENCHMARK_DIR}/processed_input}"
PILOT_DIR="${PILOT_DIR:-${BENCHMARK_DIR}/pilot}"
SCRIPT_SNAPSHOT_DIR="${SCRIPT_SNAPSHOT_DIR:-${BENCHMARK_DIR}/scripts}"

CONDA_EXE="${CONDA_EXE:-/home/yanzijun/miniconda/bin/conda}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-chromafold}"

CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX:-frontal_cortex_hg19_8006}"
GENOME_ASSEMBLY="${GENOME_ASSEMBLY:-hg19}"
MODEL_PATH="${MODEL_PATH:-${CHROMAFOLD_DIR}/checkpoints/chromafold_CTCFmotif.pth.tar}"

TEST_CHROMS="${TEST_CHROMS:-19}"
OFFSET="${OFFSET:-0}"
WORKERS="${WORKERS:-80}"
BATCH_SIZE="${BATCH_SIZE:-16}"
RUN_PILOT="${RUN_PILOT:-0}"
DISABLE_CUDA="${DISABLE_CUDA:-auto}"

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${WORKERS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${WORKERS}}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-${WORKERS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${WORKERS}}"
export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-${WORKERS}}"


############################################################
## 2. Helpers
############################################################

mkdir -p "${PILOT_DIR}"
mkdir -p "${SCRIPT_SNAPSHOT_DIR}"
STAMP="$(date +%Y%m%d_%H%M%S)"
RUN_DIR="${PILOT_DIR}/${STAMP}"
SUMMARY_FILE="${PILOT_DIR}/16_ChromaFold_run_pilot_summary_${STAMP}.txt"
: > "${SUMMARY_FILE}"

log() {
    printf '%s\n' "$*"
}

record() {
    printf '%s\n' "$*" >> "${SUMMARY_FILE}"
}

section() {
    log ""
    log "============================================================"
    log "$1"
    log "============================================================"
}

require_file() {
    label="$1"
    path="$2"
    if [ ! -e "${path}" ]; then
        log "[ERROR] Missing ${label}: ${path}"
        record "ERROR	${label}	missing:${path}"
        exit 1
    fi
    log "[OK] ${label}: ${path}"
    record "OK	${label}	${path}"
}

check_file() {
    label="$1"
    path="$2"
    if [ -e "${path}" ]; then
        log "[OK] ${label}: ${path}"
        record "OK	${label}	${path}"
    else
        log "[WARN] Missing ${label}: ${path}"
        record "WARN	${label}	missing:${path}"
    fi
}


############################################################
## 3. Configuration
############################################################

section "CONFIGURATION"
log "WORK_DIR: ${WORK_DIR}"
log "BENCHMARK_DIR: ${BENCHMARK_DIR}"
log "CHROMAFOLD_DIR: ${CHROMAFOLD_DIR}"
log "PROCESSED_INPUT_DIR: ${PROCESSED_INPUT_DIR}"
log "CELL_TYPE_PREFIX: ${CELL_TYPE_PREFIX}"
log "GENOME_ASSEMBLY: ${GENOME_ASSEMBLY}"
log "MODEL_PATH: ${MODEL_PATH}"
log "TEST_CHROMS: ${TEST_CHROMS}"
log "OFFSET: ${OFFSET}"
log "WORKERS: ${WORKERS}"
log "BATCH_SIZE: ${BATCH_SIZE}"
log "RUN_PILOT: ${RUN_PILOT}"
log "DISABLE_CUDA: ${DISABLE_CUDA}"
log "OMP_NUM_THREADS: ${OMP_NUM_THREADS}"
log "MKL_NUM_THREADS: ${MKL_NUM_THREADS}"
log "OPENBLAS_NUM_THREADS: ${OPENBLAS_NUM_THREADS}"
log "NUMEXPR_MAX_THREADS: ${NUMEXPR_MAX_THREADS}"
log "NUMEXPR_NUM_THREADS: ${NUMEXPR_NUM_THREADS}"

record "CONFIG	WORK_DIR	${WORK_DIR}"
record "CONFIG	BENCHMARK_DIR	${BENCHMARK_DIR}"
record "CONFIG	CHROMAFOLD_DIR	${CHROMAFOLD_DIR}"
record "CONFIG	PROCESSED_INPUT_DIR	${PROCESSED_INPUT_DIR}"
record "CONFIG	CELL_TYPE_PREFIX	${CELL_TYPE_PREFIX}"
record "CONFIG	GENOME_ASSEMBLY	${GENOME_ASSEMBLY}"
record "CONFIG	TEST_CHROMS	${TEST_CHROMS}"
record "CONFIG	OFFSET	${OFFSET}"


############################################################
## 4. Input checks
############################################################

section "INPUT CHECKS"
require_file "ChromaFold directory" "${CHROMAFOLD_DIR}"
require_file "ChromaFold inference.py" "${CHROMAFOLD_DIR}/chromafold/inference.py"
require_file "ChromaFold model checkpoint" "${MODEL_PATH}"
require_file "processed input directory" "${PROCESSED_INPUT_DIR}"
require_file "tile pbulk 50bp dict" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_pbulk_50bp_dict.p"
require_file "tile 500bp dict" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_500bp_dict.p"
require_file "metacell mask" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_metacell_mask.csv"
require_file "CTCF motif" "${PROCESSED_INPUT_DIR}/dna/${GENOME_ASSEMBLY}_ctcf_motif_score.p"

if [ -x "${CONDA_EXE}" ]; then
    log "[OK] conda executable: ${CONDA_EXE}"
    record "OK	conda	${CONDA_EXE}"
else
    log "[ERROR] conda executable missing: ${CONDA_EXE}"
    record "ERROR	conda	missing:${CONDA_EXE}"
    exit 1
fi

if "${CONDA_EXE}" env list | awk '{print $1}' | grep -x "${CONDA_ENV_NAME}" >/dev/null 2>&1; then
    log "[OK] conda environment: ${CONDA_ENV_NAME}"
    record "OK	conda_env	${CONDA_ENV_NAME}"
else
    log "[ERROR] conda environment missing: ${CONDA_ENV_NAME}"
    record "ERROR	conda_env	missing:${CONDA_ENV_NAME}"
    exit 1
fi

section "PATCH INFERENCE FOR CPU CHECKPOINT LOADING"
INFERENCE_SCRIPT="${SCRIPT_SNAPSHOT_DIR}/16_ChromaFold_inference_cpu_safe.py"
cp "${CHROMAFOLD_DIR}/chromafold/inference.py" "${INFERENCE_SCRIPT}"
python3 - "${INFERENCE_SCRIPT}" <<'PY'
import pathlib
import sys

path = pathlib.Path(sys.argv[1])
text = path.read_text()
compat_block = '''\
# Compatibility shim for scipy sparse pickles written by newer scipy.
# Older ChromaFold environments may not expose scipy.sparse._csr/_csc/_coo,
# while pickle files can still reference those private module paths.
import sys as _r1c3_sys
import types as _r1c3_types
try:
    import scipy.sparse as _r1c3_sparse
    for _r1c3_mod_name, _r1c3_class_name in [
        ("scipy.sparse._csr", "csr_matrix"),
        ("scipy.sparse._csc", "csc_matrix"),
        ("scipy.sparse._coo", "coo_matrix"),
    ]:
        if _r1c3_mod_name not in _r1c3_sys.modules and hasattr(_r1c3_sparse, _r1c3_class_name):
            _r1c3_mod = _r1c3_types.ModuleType(_r1c3_mod_name)
            setattr(_r1c3_mod, _r1c3_class_name, getattr(_r1c3_sparse, _r1c3_class_name))
            _r1c3_sys.modules[_r1c3_mod_name] = _r1c3_mod
except Exception:
    pass

'''
if "Compatibility shim for scipy sparse pickles" not in text:
    text = compat_block + text
chrom_start_patch = '''\
# Runtime hg19 chrY start/end patch for ChromaFold's chromosome table.
# This modifies only the generated inference snapshot, not ChromaFold source.
try:
    import util_chrom_start as _r1c3_chrom_start
    _r1c3_orig_get_chrom_starts = _r1c3_chrom_start.get_chrom_starts

    def _r1c3_get_chrom_starts_with_hg19_chrY(genome):
        _r1c3_start_dict, _r1c3_end_dict = _r1c3_orig_get_chrom_starts(genome)
        if str(genome).lower() == "hg19" and "chrY" not in _r1c3_start_dict:
            _r1c3_order = [
                "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7",
                "chr8", "chr9", "chr10", "chr11", "chr12", "chr13",
                "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
                "chr20", "chr21", "chr22", "chrX", "chrY",
            ]
            _r1c3_sizes = {
                "chr1": 249250000, "chr2": 243190000, "chr3": 198020000,
                "chr4": 191150000, "chr5": 180910000, "chr6": 171110000,
                "chr7": 159130000, "chr8": 146360000, "chr9": 141210000,
                "chr10": 135530000, "chr11": 135000000, "chr12": 133850000,
                "chr13": 115160000, "chr14": 107340000, "chr15": 102530000,
                "chr16": 90350000, "chr17": 81190000, "chr18": 78070000,
                "chr19": 59120000, "chr20": 63020000, "chr21": 48120000,
                "chr22": 51300000, "chrX": 155270000, "chrY": 59380000,
            }
            if all(chrom in _r1c3_start_dict for chrom in _r1c3_order[:-1]):
                _r1c3_start_dict["chrY"] = _r1c3_start_dict["chrX"] + _r1c3_sizes["chrX"]
                _r1c3_end_dict["chrY"] = _r1c3_start_dict["chrY"] + _r1c3_sizes["chrY"]
        return _r1c3_start_dict, _r1c3_end_dict

    _r1c3_chrom_start.get_chrom_starts = _r1c3_get_chrom_starts_with_hg19_chrY
except Exception:
    pass

'''
if "Runtime hg19 chrY start/end patch" not in text:
    text = chrom_start_patch + text
if "map_location=args.device" not in text:
    replacements = {
        "torch.load(model_path)": "torch.load(model_path, map_location=args.device)",
        "torch.load(args.model_path)": "torch.load(args.model_path, map_location=args.device)",
    }
    n = 0
    for old, new in replacements.items():
        count = text.count(old)
        if count:
            text = text.replace(old, new)
            n += count
    if n == 0:
        raise SystemExit("Could not find a torch.load(model_path) checkpoint line to patch")
if "map_location=args.device" not in text:
    raise SystemExit("CPU-safe checkpoint patch did not take effect")
path.write_text(text)
PY
status="$?"
if [ "${status}" -ne 0 ]; then
    log "[ERROR] Failed to patch inference.py copy for CPU-safe checkpoint loading."
    record "ERROR	inference_patch	failed:${status}"
    exit "${status}"
fi
log "[OK] CPU-safe inference script: ${INFERENCE_SCRIPT}"
grep -n "torch.load" "${INFERENCE_SCRIPT}" || true
record "OK	inference_script	${INFERENCE_SCRIPT}"

section "PYTHON IMPORT CHECK"
"${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python - <<'PY'
import importlib
for name in ["torch", "numpy", "pandas", "scipy", "h5py"]:
    mod = importlib.import_module(name)
    print("{}\t{}".format(name, getattr(mod, "__version__", "NA")))
import torch
print("torch_cuda_available\t{}".format(torch.cuda.is_available()))
PY
status="$?"
if [ "${status}" -ne 0 ]; then
    log "[ERROR] Python import check failed with status ${status}"
    record "ERROR	python_import	failed:${status}"
    exit "${status}"
fi


############################################################
## 5. CUDA mode
############################################################

section "CUDA MODE"
cuda_arg=()
if [ "${DISABLE_CUDA}" = "1" ]; then
    cuda_arg=(--disable-cuda)
    log "[INFO] CUDA disabled by DISABLE_CUDA=1"
elif [ "${DISABLE_CUDA}" = "0" ]; then
    log "[INFO] CUDA allowed by DISABLE_CUDA=0"
else
    if command -v nvidia-smi >/dev/null 2>&1; then
        log "[INFO] nvidia-smi found; CUDA allowed."
    else
        cuda_arg=(--disable-cuda)
        log "[INFO] nvidia-smi not found; using --disable-cuda for pilot."
    fi
fi
record "INFO	cuda_arg	${cuda_arg[*]:-cuda_allowed}"


############################################################
## 6. Run pilot
############################################################

section "PILOT INFERENCE"

if [ "${RUN_PILOT}" != "1" ]; then
    log "[PENDING] Set RUN_PILOT=1 to run ChromaFold pilot inference."
    record "PENDING	pilot	set_RUN_PILOT_1"
else
    mkdir -p "${RUN_DIR}"
    log "[RUN] ChromaFold pilot output directory: ${RUN_DIR}"
    (
        cd "${CHROMAFOLD_DIR}" &&
        PYTHONPATH="${CHROMAFOLD_DIR}/chromafold:${PYTHONPATH:-}" \
        "${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python "${INFERENCE_SCRIPT}" \
            --data-path "${PROCESSED_INPUT_DIR}" \
            --model-path "${MODEL_PATH}" \
            --save-path "${RUN_DIR}" \
            -ct "${CELL_TYPE_PREFIX}" \
            -chrom ${TEST_CHROMS} \
            -offset "${OFFSET}" \
            --genome "${GENOME_ASSEMBLY}" \
            -j "${WORKERS}" \
            -b "${BATCH_SIZE}" \
            "${cuda_arg[@]}"
    )
    status="$?"
    if [ "${status}" -ne 0 ]; then
        log "[ERROR] ChromaFold pilot failed with status ${status}"
        record "ERROR	pilot	failed:${status}"
        exit "${status}"
    fi

    log "[OK] ChromaFold pilot finished."
    record "OK	pilot	run_dir:${RUN_DIR}"
fi


############################################################
## 7. Output checks
############################################################

section "OUTPUT CHECKS"
if [ -d "${RUN_DIR}" ]; then
    find "${RUN_DIR}" -maxdepth 1 -type f -name 'prediction_*.npz' -print | sort
    prediction_count="$(find "${RUN_DIR}" -maxdepth 1 -type f -name 'prediction_*.npz' | wc -l | tr -d ' ')"
    log "[INFO] prediction npz count: ${prediction_count}"
    record "INFO	prediction_npz_count	${prediction_count}"
else
    log "[INFO] Run directory not created in preflight mode: ${RUN_DIR}"
fi

section "DONE"
log "Summary file:"
log "${SUMMARY_FILE}"
log ""
log "Next after pilot output exists:"
log "  17_ChromaFold_prediction_to_pairs.py"

record "DONE	summary_file	${SUMMARY_FILE}"
