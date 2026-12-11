#!/usr/bin/env bash
#
# 15_ChromaFold_prepare_input.sh
#
# Reviewer 1 - Comment 3 benchmark
# Method: ChromaFold
#
# Purpose:
#   Prepare ChromaFold input for the same human frontal cortex benchmark
#   framework used for ArchR and Enhlink.
#
# This script preserves the existing R1C3 conventions:
#   - 8,006 benchmark scATAC cells
#   - hg19 frontal cortex fragment file
#   - /home/yanzijun/ZF/scr/R1C3_benchmark as the work directory
#   - ChromaFold output under ChromaFold_benchmark
#
# Default behavior is preflight-only. Set RUN_ARCHR=1 and RUN_PREPROCESS=1
# after preflight checks pass.
#
# Example preflight:
#   bash /home/yanzijun/ZF/scr/R1C3_benchmark/15_ChromaFold_prepare_input.sh \
#     > /home/yanzijun/ZF/scr/R1C3_benchmark/ChromaFold_benchmark/input_preparation/15_ChromaFold_prepare_input.preflight.log 2>&1
#
# Example full preparation:
#   RUN_ARCHR=1 RUN_PREPROCESS=1 \
#   bash /home/yanzijun/ZF/scr/R1C3_benchmark/15_ChromaFold_prepare_input.sh \
#     > /home/yanzijun/ZF/scr/R1C3_benchmark/ChromaFold_benchmark/input_preparation/15_ChromaFold_prepare_input.run.log 2>&1

set -u
set -o pipefail


############################################################
## 1. Parameters and paths
############################################################

WORK_DIR="${WORK_DIR:-/home/yanzijun/ZF/scr/R1C3_benchmark}"
INPUT_DIR="${INPUT_DIR:-/home/database/data/inferX/frontal_cortex/scATAC}"

CHROMAFOLD_DIR="${CHROMAFOLD_DIR:-/home/yanzijun/software/ChromaFold}"
CONDA_EXE="${CONDA_EXE:-/home/yanzijun/miniconda/bin/conda}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-chromafold}"

BENCHMARK_DIR="${BENCHMARK_DIR:-${WORK_DIR}/ChromaFold_benchmark}"
PREP_DIR="${PREP_DIR:-${BENCHMARK_DIR}/input_preparation}"
PROCESSED_INPUT_DIR="${PROCESSED_INPUT_DIR:-${BENCHMARK_DIR}/processed_input}"
ARCHR_DIR="${ARCHR_DIR:-${BENCHMARK_DIR}/archr_data/frontal_cortex_hg19_8006}"
FRAGMENT_DIR="${FRAGMENT_DIR:-${BENCHMARK_DIR}/fragments}"
SCRIPT_SNAPSHOT_DIR="${SCRIPT_SNAPSHOT_DIR:-${BENCHMARK_DIR}/scripts}"
SCRIPT_SOURCE_DIR="$(cd "$(dirname "$0")" && pwd)"

CELL_TYPE_PREFIX="${CELL_TYPE_PREFIX:-frontal_cortex_hg19_8006}"
GENOME_ASSEMBLY="${GENOME_ASSEMBLY:-hg19}"
EXPECTED_CELLS="${EXPECTED_CELLS:-8006}"
EXPECTED_NUCLEAR_PEAKS="${EXPECTED_NUCLEAR_PEAKS:-115415}"

FRAGMENT_FILE="${FRAGMENT_FILE:-${INPUT_DIR}/GSM5589415_UMB4540_snATAC_frontal_cortex_rep2_fragments.hg19.bed.gz.format/sorted.bed.gz}"
META_FILE="${META_FILE:-${INPUT_DIR}/scATAC_pbmc_meta.rds}"
PEAK_FILE="${PEAK_FILE:-${WORK_DIR}/final_macs2_peaks_115417.rds}"

ENHLINK_MATRIX_DIR="${ENHLINK_MATRIX_DIR:-${WORK_DIR}/Enhlink_benchmark/filtered_peak_bc_matrix}"
ENHLINK_BARCODES_FILE="${ENHLINK_BARCODES_FILE:-${ENHLINK_MATRIX_DIR}/barcodes.tsv}"
ENHLINK_PEAKS_BED_FILE="${ENHLINK_PEAKS_BED_FILE:-${ENHLINK_MATRIX_DIR}/peaks.bed}"

SOURCE_CTCF_MOTIF="${SOURCE_CTCF_MOTIF:-}"
CTCF_MOTIF_BASENAME="${GENOME_ASSEMBLY}_ctcf_motif_score.p"

RUN_ARCHR="${RUN_ARCHR:-0}"
RUN_PREPROCESS="${RUN_PREPROCESS:-0}"
FORCE="${FORCE:-0}"


############################################################
## 2. Helpers
############################################################

mkdir -p "${PREP_DIR}" "${PROCESSED_INPUT_DIR}/atac" "${PROCESSED_INPUT_DIR}/dna" \
    "${PROCESSED_INPUT_DIR}/predictions" "${PROCESSED_INPUT_DIR}/assembly" \
    "${ARCHR_DIR}" "${FRAGMENT_DIR}" "${SCRIPT_SNAPSHOT_DIR}"

STAMP="$(date +%Y%m%d_%H%M%S)"
SUMMARY_FILE="${PREP_DIR}/15_ChromaFold_prepare_input_summary_${STAMP}.txt"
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

require_count() {
    label="$1"
    expected="$2"
    path="$3"
    require_file "${label}" "${path}"
    observed="$(wc -l < "${path}" | tr -d ' ')"
    if [ "${observed}" != "${expected}" ]; then
        log "[ERROR] ${label}: observed ${observed}, expected ${expected}"
        record "ERROR	${label}	observed:${observed};expected:${expected}"
        exit 1
    fi
    log "[OK] ${label}: ${observed}"
    record "OK	${label}	${observed}"
}

find_ctcf_motif() {
    if [ -n "${SOURCE_CTCF_MOTIF}" ]; then
        printf '%s\n' "${SOURCE_CTCF_MOTIF}"
        return
    fi
    for path in \
        "${PROCESSED_INPUT_DIR}/dna/${CTCF_MOTIF_BASENAME}" \
        "${BENCHMARK_DIR}/dna/${CTCF_MOTIF_BASENAME}" \
        "${CHROMAFOLD_DIR}/data/processed_input/dna/${CTCF_MOTIF_BASENAME}" \
        "${CHROMAFOLD_DIR}/data_subset/dna/${CTCF_MOTIF_BASENAME}" \
        "/home/yanzijun/software/${CTCF_MOTIF_BASENAME}" \
        "/home/yanzijun/software/ChromaFold_data/dna/${CTCF_MOTIF_BASENAME}"; do
        if [ -f "${path}" ]; then
            printf '%s\n' "${path}"
            return
        fi
    done
    found="$(
        find /home/yanzijun/software "${BENCHMARK_DIR}" -type f \
            -name "${CTCF_MOTIF_BASENAME}" 2>/dev/null | head -n 1
    )"
    if [ -n "${found}" ]; then
        printf '%s\n' "${found}"
        return
    fi
    printf '\n'
}


############################################################
## 3. Configuration
############################################################

section "CONFIGURATION"
log "WORK_DIR: ${WORK_DIR}"
log "INPUT_DIR: ${INPUT_DIR}"
log "CHROMAFOLD_DIR: ${CHROMAFOLD_DIR}"
log "BENCHMARK_DIR: ${BENCHMARK_DIR}"
log "PROCESSED_INPUT_DIR: ${PROCESSED_INPUT_DIR}"
log "ARCHR_DIR: ${ARCHR_DIR}"
log "CELL_TYPE_PREFIX: ${CELL_TYPE_PREFIX}"
log "GENOME_ASSEMBLY: ${GENOME_ASSEMBLY}"
log "RUN_ARCHR: ${RUN_ARCHR}"
log "RUN_PREPROCESS: ${RUN_PREPROCESS}"

record "CONFIG	WORK_DIR	${WORK_DIR}"
record "CONFIG	INPUT_DIR	${INPUT_DIR}"
record "CONFIG	CHROMAFOLD_DIR	${CHROMAFOLD_DIR}"
record "CONFIG	PROCESSED_INPUT_DIR	${PROCESSED_INPUT_DIR}"
record "CONFIG	CELL_TYPE_PREFIX	${CELL_TYPE_PREFIX}"
record "CONFIG	GENOME_ASSEMBLY	${GENOME_ASSEMBLY}"


############################################################
## 4. Input checks
############################################################

section "BENCHMARK INPUT CHECKS"
require_file "ChromaFold directory" "${CHROMAFOLD_DIR}"
require_file "R1C3 ChromaFold ArchR preparation script" "${SCRIPT_SOURCE_DIR}/15_ChromaFold_archr_preparation_r1c3.R"
require_file "ChromaFold scATAC_preparation.py" "${CHROMAFOLD_DIR}/preprocessing_pipeline/scATAC_preparation.py"
require_file "fragment file" "${FRAGMENT_FILE}"
require_file "metadata RDS" "${META_FILE}"
require_file "MACS2 peak RDS" "${PEAK_FILE}"
require_count "Enhlink benchmark barcodes" "${EXPECTED_CELLS}" "${ENHLINK_BARCODES_FILE}"
require_count "Enhlink nuclear peaks" "${EXPECTED_NUCLEAR_PEAKS}" "${ENHLINK_PEAKS_BED_FILE}"

if [ -x "${CONDA_EXE}" ]; then
    log "[OK] conda executable: ${CONDA_EXE}"
    record "OK	conda	${CONDA_EXE}"
else
    log "[ERROR] conda executable not found: ${CONDA_EXE}"
    record "ERROR	conda	missing:${CONDA_EXE}"
    exit 1
fi

if "${CONDA_EXE}" env list | awk '{print $1}' | grep -x "${CONDA_ENV_NAME}" >/dev/null 2>&1; then
    log "[OK] conda environment: ${CONDA_ENV_NAME}"
    record "OK	conda_env	${CONDA_ENV_NAME}"
else
    log "[ERROR] conda environment missing: ${CONDA_ENV_NAME}. Run 14 first."
    record "ERROR	conda_env	missing:${CONDA_ENV_NAME}"
    exit 1
fi


############################################################
## 5. CTCF motif and assembly checks
############################################################

section "DNA AND ASSEMBLY INPUTS"

ctcf_target="${PROCESSED_INPUT_DIR}/dna/${CTCF_MOTIF_BASENAME}"
ctcf_source="$(find_ctcf_motif | head -n 1)"
if [ -f "${ctcf_target}" ]; then
    log "[OK] CTCF motif already present in processed input dna folder: ${ctcf_target}"
    record "OK	ctcf_motif	target_exists:${ctcf_target}"
elif [ -z "${ctcf_source}" ] || [ ! -f "${ctcf_source}" ]; then
    log "[ERROR] Could not find ${CTCF_MOTIF_BASENAME}."
    log "Place the official ChromaFold hg19 CTCF motif file at one of:"
    log "  ${ctcf_target}"
    log "  ${BENCHMARK_DIR}/dna/${CTCF_MOTIF_BASENAME}"
    log "  /home/yanzijun/software/${CTCF_MOTIF_BASENAME}"
    log "or rerun with SOURCE_CTCF_MOTIF=/absolute/path/${CTCF_MOTIF_BASENAME}"
    record "ERROR	ctcf_motif	missing"
    exit 1
else
    log "[RUN] copying CTCF motif into processed input dna folder"
    cp "${ctcf_source}" "${ctcf_target}"
fi
require_file "CTCF motif score" "${ctcf_target}"

chrom_sizes="${PROCESSED_INPUT_DIR}/assembly/${GENOME_ASSEMBLY}.chrom.sizes"
if [ ! -f "${chrom_sizes}" ]; then
    if [ -f "/assembly/${GENOME_ASSEMBLY}.chrom.sizes" ]; then
        cp "/assembly/${GENOME_ASSEMBLY}.chrom.sizes" "${chrom_sizes}"
    elif [ -f "/home/database/genome/${GENOME_ASSEMBLY}.chrom.sizes" ]; then
        cp "/home/database/genome/${GENOME_ASSEMBLY}.chrom.sizes" "${chrom_sizes}"
    elif [ -f "/home/database/data/inferX/frontal_cortex/${GENOME_ASSEMBLY}.chrom.sizes" ]; then
        cp "/home/database/data/inferX/frontal_cortex/${GENOME_ASSEMBLY}.chrom.sizes" "${chrom_sizes}"
    else
        log "[WARN] ${GENOME_ASSEMBLY}.chrom.sizes not found locally."
        log "Place it at ${chrom_sizes} before RUN_PREPROCESS=1."
        record "WARN	chrom_sizes	missing"
    fi
fi
check_file "chrom sizes in processed input" "${chrom_sizes}"


############################################################
## 6. Prepare script snapshots and fragment link
############################################################

section "PREPARE R1C3 INPUT SCAFFOLD"

archr_script="${SCRIPT_SNAPSHOT_DIR}/15_ChromaFold_archr_preparation_r1c3.R"
scatac_script="${SCRIPT_SNAPSHOT_DIR}/scATAC_preparation.py"

cp "${SCRIPT_SOURCE_DIR}/15_ChromaFold_archr_preparation_r1c3.R" "${archr_script}"
cp "${CHROMAFOLD_DIR}/preprocessing_pipeline/scATAC_preparation.py" "${scatac_script}"

python3 - "${scatac_script}" "${PROCESSED_INPUT_DIR}/assembly" <<'PY'
import pathlib
import sys

script = pathlib.Path(sys.argv[1])
assembly_dir = pathlib.Path(sys.argv[2])
text = script.read_text()
text = text.replace("f'/assembly/{GENOME_ASSEMBLY}.chrom.sizes'",
                    "f'" + str(assembly_dir) + "/{GENOME_ASSEMBLY}.chrom.sizes'")
script.write_text(text)
PY
patch_status="$?"
if [ "${patch_status}" -ne 0 ]; then
    log "[ERROR] Failed to patch scATAC_preparation.py assembly path."
    record "ERROR	scATAC_preparation_patch	failed:${patch_status}"
    exit "${patch_status}"
fi

fragment_for_chromafold="${FRAGMENT_DIR}/${CELL_TYPE_PREFIX}.tsv.gz"
if [ ! -e "${fragment_for_chromafold}" ]; then
    ln -s "${FRAGMENT_FILE}" "${fragment_for_chromafold}"
fi
require_file "ChromaFold fragment link" "${fragment_for_chromafold}"

record "OK	script_snapshot_archr	${archr_script}"
record "OK	script_snapshot_scatac	${scatac_script}"
record "OK	fragment_for_chromafold	${fragment_for_chromafold}"


############################################################
## 7. Run ArchR barcode/LSI preparation
############################################################

section "ARCHR BARCODE AND LSI PREPARATION"

archr_barcode="${ARCHR_DIR}/archr_filtered_barcode.csv"
archr_lsi="${ARCHR_DIR}/archr_filtered_lsi.csv"

if [ -f "${archr_barcode}" ] && [ -f "${archr_lsi}" ] && [ "${FORCE}" != "1" ]; then
    log "[OK] Existing ArchR barcode/LSI outputs found."
    record "OK	archr_outputs	exist"
elif [ "${RUN_ARCHR}" = "1" ]; then
    log "[RUN] Running ChromaFold ArchR_preparation.R"
    Rscript "${archr_script}" \
        "${CELL_TYPE_PREFIX}" \
        "${ARCHR_DIR}" \
        "${fragment_for_chromafold}" \
        "${GENOME_ASSEMBLY}" \
        "${ENHLINK_BARCODES_FILE}"
    status="$?"
    if [ "${status}" -ne 0 ]; then
        log "[ERROR] ArchR preparation failed with status ${status}"
        record "ERROR	archr_preparation	failed:${status}"
        exit "${status}"
    fi
    record "OK	archr_preparation	completed"
else
    log "[PENDING] Set RUN_ARCHR=1 to generate archr_filtered_barcode.csv and archr_filtered_lsi.csv."
    record "PENDING	archr_preparation	set_RUN_ARCHR_1"
fi

if [ -f "${archr_barcode}" ]; then
    barcode_rows="$(tail -n +2 "${archr_barcode}" | wc -l | tr -d ' ')"
    log "[INFO] ArchR barcode rows: ${barcode_rows}"
    record "INFO	archr_barcode_rows	${barcode_rows}"
    if [ "${barcode_rows}" != "${EXPECTED_CELLS}" ]; then
        log "[ERROR] ArchR barcode rows are ${barcode_rows}, expected ${EXPECTED_CELLS}."
        log "Remove or move ${ARCHR_DIR}, then rerun RUN_ARCHR=1 with the updated R1C3 script."
        record "ERROR	archr_barcode_rows	observed:${barcode_rows};expected:${EXPECTED_CELLS}"
        exit 1
    fi
fi
check_file "ArchR barcode CSV" "${archr_barcode}"
check_file "ArchR LSI CSV" "${archr_lsi}"


############################################################
## 8. Run ChromaFold scATAC preprocessing
############################################################

section "CHROMAFOLD SCATAC PREPROCESSING"

if [ "${RUN_PREPROCESS}" != "1" ]; then
    log "[PENDING] Set RUN_PREPROCESS=1 after ArchR outputs exist."
    record "PENDING	scATAC_preprocessing	set_RUN_PREPROCESS_1"
else
    require_file "ArchR barcode CSV" "${archr_barcode}"
    require_file "ArchR LSI CSV" "${archr_lsi}"
    require_file "chrom sizes in processed input" "${chrom_sizes}"

    log "[RUN] Running ChromaFold scATAC_preparation.py"
    (
        cd "${CHROMAFOLD_DIR}" &&
        "${CONDA_EXE}" run -n "${CONDA_ENV_NAME}" python "${scatac_script}" \
            --cell_type_prefix "${CELL_TYPE_PREFIX}" \
            --fragment_file "${fragment_for_chromafold}" \
            --barcode_file "${archr_barcode}" \
            --lsi_file "${archr_lsi}" \
            --genome_assembly "${GENOME_ASSEMBLY}" \
            --save_path "${PROCESSED_INPUT_DIR}"
    )
    status="$?"
    if [ "${status}" -ne 0 ]; then
        log "[ERROR] ChromaFold scATAC preprocessing failed with status ${status}"
        record "ERROR	scATAC_preprocessing	failed:${status}"
        exit "${status}"
    fi
    record "OK	scATAC_preprocessing	completed"
fi


############################################################
## 9. Final output checks
############################################################

section "FINAL CHROMAFOLD INPUT CHECKS"

check_file "tile pbulk 50bp dict" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_pbulk_50bp_dict.p"
check_file "tile 500bp dict" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_500bp_dict.p"
check_file "tile 500bp barcode" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_tile_500bp_barcode.npy"
check_file "metacell mask" "${PROCESSED_INPUT_DIR}/atac/${CELL_TYPE_PREFIX}_metacell_mask.csv"
check_file "CTCF motif" "${PROCESSED_INPUT_DIR}/dna/${CTCF_MOTIF_BASENAME}"

section "DONE"
log "Summary file:"
log "${SUMMARY_FILE}"
log ""
log "Next script after successful input preparation:"
log "  16_ChromaFold_run_pilot.sh"

record "DONE	summary_file	${SUMMARY_FILE}"

