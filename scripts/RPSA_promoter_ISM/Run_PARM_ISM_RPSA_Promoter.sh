#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

INPUT="${REPO_ROOT}/data/PARM_Model_Inputs/RPSA_chr3_39406635_39406725.fasta"
MODELS_DIR="${REPO_ROOT}/data/PARM_Model_Inputs/pre_trained_models"
RESULTS_DIR="${REPO_ROOT}/results/PARM_ISM_Output"

mkdir -p "${RESULTS_DIR}"

# Cell lines to run — each must have a matching subdirectory in MODELS_DIR
CELL_LINES=(K562 AGS HAP1 HCT116 HEK293 HepG2 LNCaP MCF7 U2OS)

#replace 'conda run -n parm_env' with name of conda environment containing parm
for CELL_LINE in "${CELL_LINES[@]}"; do
    echo "Running PARM ISM for ${CELL_LINE}..."
    conda run -n parm_env parm mutagenesis \
        --input  "${INPUT}" \
        --output "${RESULTS_DIR}/RPSA_promoter_ISM_${CELL_LINE}" \
        --model  "${MODELS_DIR}/${CELL_LINE}/"
done

echo "Done."
