#!/usr/bin/env bash
#
# 14_ChromaFold_install_from_zip.sh
#
# Reviewer 1 - Comment 3 benchmark
# Method: ChromaFold
#
# Purpose:
#   Install/check ChromaFold from a zip archive already uploaded to the
#   Linux server, avoiding GitHub clone failures.
#
# Default input:
#   /home/yanzijun/software/ChromaFold-main.zip
#
# Default install directory:
#   /home/yanzijun/software/ChromaFold
#
# Example:
#   RUN_ENV_CREATE=1 RUN_SMOKE_TEST=1 \
#   bash /home/yanzijun/ZF/scr/R1C3_benchmark/14_ChromaFold_install_from_zip.sh \
#     > /home/yanzijun/ZF/scr/R1C3_benchmark/ChromaFold_benchmark/install/14_ChromaFold_install_from_zip.log 2>&1

set -u
set -o pipefail


############################################################
## 1. Parameters and paths
############################################################

WORK_DIR="${WORK_DIR:-/home/yanzijun/ZF/scr/R1C3_benchmark}"
BENCHMARK_DIR="${BENCHMARK_DIR:-${WORK_DIR}/ChromaFold_benchmark}"
INSTALL_LOG_DIR="${INSTALL_LOG_DIR:-${BENCHMARK_DIR}/install}"

SOFTWARE_DIR="${SOFTWARE_DIR:-/home/yanzijun/software}"
ZIP_FILE="${ZIP_FILE:-${SOFTWARE_DIR}/ChromaFold-main.zip}"
CHROMAFOLD_DIR="${CHROMAFOLD_DIR:-${SOFTWARE_DIR}/ChromaFold}"

CONDA_EXE="${CONDA_EXE:-/home/yanzijun/miniconda/bin/conda}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-chromafold}"

RUN_ENV_CREATE="${RUN_ENV_CREATE:-0}"
RUN_SMOKE_TEST="${RUN_SMOKE_TEST:-0}"
RUN_STRICT_SMOKE="${RUN_STRICT_SMOKE:-0}"
FORCE_REINSTALL="${FORCE_REINSTALL:-0}"


############################################################
## 2. Helpers
############################################################

mkdir -p "${INSTALL_LOG_DIR}"
STAMP="$(date +%Y%m%d_%H%M%S)"
SUMMARY_FILE="${INSTALL_LOG_DIR}/14_ChromaFold_install_from_zip_summary_${STAMP}.txt"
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

check_command() {
    label="$1"
    cmd="$2"
    if command -v "${cmd}" >/dev/null 2>&1; then
        log "[OK] ${label}: $(command -v "${cmd}")"
        record "OK	${label}	$(command -v "${cmd}")"
    else
        log "[WARN] ${label} not found: ${cmd}"
        record "WARN	${label}	not_found:${cmd}"
    fi
}


############################################################
## 3. Configuration
############################################################

section "CONFIGURATION"
log "WORK_DIR: ${WORK_DIR}"
log "BENCHMARK_DIR: ${BENCHMARK_DIR}"
log "ZIP_FILE: ${ZIP_FILE}"
log "CHROMAFOLD_DIR: ${CHROMAFOLD_DIR}"
log "CONDA_EXE: ${CONDA_EXE}"
log "CONDA_ENV_NAME: ${CONDA_ENV_NAME}"
log "RUN_ENV_CREATE: ${RUN_ENV_CREATE}"
log "RUN_SMOKE_TEST: ${RUN_SMOKE_TEST}"
log "RUN_STRICT_SMOKE: ${RUN_STRICT_SMOKE}"
log "FORCE_REINSTALL: ${FORCE_REINSTALL}"

record "CONFIG	WORK_DIR	${WORK_DIR}"
record "CONFIG	BENCHMARK_DIR	${BENCHMARK_DIR}"
record "CONFIG	ZIP_FILE	${ZIP_FILE}"
record "CONFIG	CHROMAFOLD_DIR	${CHROMAFOLD_DIR}"
record "CONFIG	CONDA_ENV_NAME	${CONDA_ENV_NAME}"


############################################################
## 4. Basic checks
############################################################

section "SERVER TOOLS"
check_command "unzip" "unzip"
check_command "python3" "python3"
check_command "Rscript" "Rscript"
check_command "samtools" "samtools"
check_command "bgzip" "bgzip"
check_command "tabix" "tabix"
check_command "bedtools" "bedtools"

if [ -x "${CONDA_EXE}" ]; then
    log "[OK] conda executable: ${CONDA_EXE}"
    record "OK	conda	${CONDA_EXE}"
else
    log "[ERROR] conda executable not found or not executable: ${CONDA_EXE}"
    record "ERROR	conda	not_executable:${CONDA_EXE}"
    exit 1
fi

require_file "ChromaFold zip archive" "${ZIP_FILE}"


############################################################
## 5. Unpack ChromaFold
############################################################

section "UNPACK CHROMAFOLD"

if [ -d "${CHROMAFOLD_DIR}" ] && [ "${FORCE_REINSTALL}" != "1" ]; then
    log "[OK] ChromaFold directory already exists: ${CHROMAFOLD_DIR}"
    log "Set FORCE_REINSTALL=1 to replace it from the zip archive."
    record "OK	ChromaFold_dir	exists:${CHROMAFOLD_DIR}"
else
    if [ -e "${CHROMAFOLD_DIR}" ]; then
        backup="${CHROMAFOLD_DIR}.backup_${STAMP}"
        log "[RUN] moving existing ChromaFold directory to ${backup}"
        mv "${CHROMAFOLD_DIR}" "${backup}"
        record "OK	ChromaFold_dir_backup	${backup}"
    fi

    tmp_dir="${SOFTWARE_DIR}/ChromaFold_unzip_${STAMP}"
    mkdir -p "${tmp_dir}"
    log "[RUN] unzip archive into ${tmp_dir}"
    unzip -q "${ZIP_FILE}" -d "${tmp_dir}"

    unpacked_dir="$(find "${tmp_dir}" -mindepth 1 -maxdepth 1 -type d | head -n 1)"
    if [ -z "${unpacked_dir}" ]; then
        log "[ERROR] Could not find unpacked ChromaFold directory under ${tmp_dir}"
        record "ERROR	unpack	no_directory"
        exit 1
    fi

    mv "${unpacked_dir}" "${CHROMAFOLD_DIR}"
    rmdir "${tmp_dir}" 2>/dev/null || true
    record "OK	ChromaFold_unpacked	${CHROMAFOLD_DIR}"
fi

require_file "ChromaFold repository directory" "${CHROMAFOLD_DIR}"
require_file "chromafold.yml" "${CHROMAFOLD_DIR}/chromafold.yml"
require_file "inference.py" "${CHROMAFOLD_DIR}/chromafold/inference.py"
require_file "preprocessing pipeline" "${CHROMAFOLD_DIR}/preprocessing_pipeline"

if [ -f "${CHROMAFOLD_DIR}/checkpoints/chromafold_CTCFmotif.pth.tar" ]; then
    log "[OK] ChromaFold checkpoint found"
    record "OK	checkpoint	chromafold_CTCFmotif.pth.tar"
else
    log "[WARN] ChromaFold checkpoint not found in ${CHROMAFOLD_DIR}/checkpoints"
    log "Full inference will need chromafold_CTCFmotif.pth.tar."
    record "WARN	checkpoint	missing"
fi


############################################################
## 6. Optional conda environment creation
############################################################

section "CONDA ENVIRONMENT"

if "${CONDA_EXE}" env list | awk '{print $1}' | grep -x "${CONDA_ENV_NAME}" >/dev/null 2>&1; then
    log "[OK] conda environment exists: ${CONDA_ENV_NAME}"
    record "OK	conda_env	exists:${CONDA_ENV_NAME}"
elif [ "${RUN_ENV_CREATE}" = "1" ]; then
    log "[RUN] creating conda environment: ${CONDA_ENV_NAME}"
    "${CONDA_EXE}" env create -n "${CONDA_ENV_NAME}" -f "${CHROMAFOLD_DIR}/chromafold.yml"
    status="$?"
    if [ "${status}" -ne 0 ]; then
        log "[ERROR] conda env creation failed with status ${status}"
        record "ERROR	conda_env	create_failed:${status}"
        exit "${status}"
    fi
    record "OK	conda_env	created:${CONDA_ENV_NAME}"
else
    log "[PENDING] conda environment not found. Set RUN_ENV_CREATE=1 to create it."
    record "PENDING	conda_env	set_RUN_ENV_CREATE_1"
fi


############################################################
## 7. Optional smoke test
############################################################

section "SMOKE TEST"

if [ "${RUN_SMOKE_TEST}" != "1" ]; then
    log "[SKIP] Set RUN_SMOKE_TEST=1 after environment creation."
    record "SKIP	smoke_test	set_RUN_SMOKE_TEST_1"
else
    log "[RUN] Python import check"
    "${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python - <<'PY'
import importlib
for name in ["torch", "numpy", "pandas", "scipy", "h5py", "sklearn", "pysam"]:
    mod = importlib.import_module(name)
    print("{}\t{}".format(name, getattr(mod, "__version__", "NA")))
import torch
print("torch_cuda_available\t{}".format(torch.cuda.is_available()))
PY

    if [ -f "${CHROMAFOLD_DIR}/checkpoints/chromafold_CTCFmotif.pth.tar" ] && [ -d "${CHROMAFOLD_DIR}/data_subset" ]; then
        smoke_dir="${BENCHMARK_DIR}/predictions_smoke"
        mkdir -p "${smoke_dir}"
        toy_prefix="$(
            find "${CHROMAFOLD_DIR}/data_subset/atac" -maxdepth 1 -type f \
                -name '*_tile_pbulk_50bp_dict.p' 2>/dev/null |
                sed 's#.*/##; s#_tile_pbulk_50bp_dict[.]p$##' |
                head -n 1
        )"
        if [ -z "${toy_prefix}" ]; then
            log "[WARN] No *_tile_pbulk_50bp_dict.p file found under data_subset/atac; toy inference skipped."
            record "WARN	smoke_test	toy_prefix_not_found"
        else
            log "[RUN] ChromaFold toy chr19 inference using bundled data_subset"
            log "[INFO] toy cell type prefix: ${toy_prefix}"
            (
                cd "${CHROMAFOLD_DIR}" &&
                "${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python ./chromafold/inference.py \
                    --data-path ./data_subset \
                    --model-path ./checkpoints/chromafold_CTCFmotif.pth.tar \
                    --save-path "${smoke_dir}" \
                    -ct "${toy_prefix}" \
                    -chrom 19 \
                    -offset 0 \
                    --genome hg38 \
                    --disable-cuda \
                    -j 2 \
                    -b 8
            )
            status="$?"
            if [ "${status}" -ne 0 ]; then
                log "[WARN] toy inference failed with status ${status}."
                log "Installation can still be used if the import check above passed; continue with 15 preflight."
                record "WARN	smoke_test	toy_failed:${status}"
                if [ "${RUN_STRICT_SMOKE}" = "1" ]; then
                    exit "${status}"
                fi
            else
                record "OK	smoke_test	toy_chr19"
            fi
        fi
    else
        log "[WARN] checkpoint or data_subset missing; import check completed, toy inference skipped."
        record "WARN	smoke_test	missing_checkpoint_or_data_subset"
    fi
fi


############################################################
## 8. Final note
############################################################

section "DONE"
log "Summary file:"
log "${SUMMARY_FILE}"
log ""
log "Next script:"
log "  15_ChromaFold_prepare_input.sh"

record "DONE	summary_file	${SUMMARY_FILE}"

