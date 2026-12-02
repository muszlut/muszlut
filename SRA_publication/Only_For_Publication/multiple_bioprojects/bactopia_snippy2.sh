#!/bin/bash
#SBATCH --job-name=Mtb_snippy
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=7-00:00:00
#SBATCH --output=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/snippy.%j.out
#SBATCH --error=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/snippy.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

set -euo pipefail

# ============================================================
# 1. Activate Bactopia environment (same as the main run)
# ============================================================
module load Mamba/23.11.0-0
source activate bactopia4
export PYTHONNOUSERSITE=1

module load Apptainer 2>/dev/null || module load Singularity 2>/dev/null || true
export NXF_SINGULARITY_CACHEDIR=/scratch/ma95362/singularity_cache
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

# ============================================================
# 2. Directories and inputs
#    INCLUDE = QC-passing samples (recommended list, 1,801 samples).
#              For the strict list use include_strict.txt (1,767).
# ============================================================
BASE_DIR="/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects"
RESULT_DIR="${BASE_DIR}/results_singularity"
WORK_DIR="${BASE_DIR}/work_snippy"
TOOLS_CONFIG="${BASE_DIR}/mtb_tools.config"
INCLUDE="${BASE_DIR}/QC/include_snippy.txt"     # 1,760 = include_pangenome.txt without H37Rv
REF_GBK="/scratch/ma95362/gbk/ncbi_dataset/data/GCF_000195955.2/genomic.gbk"   # H37Rv (GCF_000195955.2)
MASK_BED="/scratch/ma95362/Eth_dataset_763/ref/h37rv_mask.bed"   # set to "" to skip masking

# Where Nextflow is launched from, and which earlier run to resume.
# The first Snippy run was launched from BASE_DIR, so its cache lives in
# BASE_DIR/.nextflow. Launching from there and resuming THAT session by its
# ID reuses all finished per-sample Snippy jobs; only snippy-core,
# SNP distances and the tree are redone for the new sample list.
# Giving the session ID explicitly avoids picking up another tool's run.
LAUNCH_DIR="${BASE_DIR}"
RESUME_SESSION="ef93b53c-4bd2-488d-b49d-c54e9e9fd090"   # first Snippy run (include_strict.txt)
mkdir -p "$WORK_DIR" "${BASE_DIR}/logs"
cd "$LAUNCH_DIR"
RESUME_OPT=(-resume)
[[ -n "$RESUME_SESSION" ]] && RESUME_OPT=(-resume "$RESUME_SESSION")

# Nextflow config for the Bactopia tools. Unlike mtb_custom.config (12 h
# per step), the whole-dataset steps here (core alignment, Panaroo,
# IQ-TREE on ~1,800 genomes) can need several days.
# Per-sample steps: retry once, then skip that sample.
cat > "$TOOLS_CONFIG" <<'CONF'
process {
    withName: '.*' {
        time          = '120.h'
        errorStrategy = { task.attempt <= 1 ? 'retry' : 'ignore' }
        maxRetries    = 1
    }
}
CONF
[[ -s "$INCLUDE" ]]       || { echo "ERROR: $INCLUDE not found"; exit 1; }

[[ -s "$REF_GBK" ]] || { echo "ERROR: reference $REF_GBK not found"; exit 1; }
grep -q "^LOCUS" "$REF_GBK" || { echo "ERROR: $REF_GBK is not a GenBank file"; exit 1; }

# The mask BED must use the same chromosome name as the reference,
# otherwise nothing gets masked.
if [[ -n "$MASK_BED" ]]; then
    [[ -s "$MASK_BED" ]] || { echo "ERROR: mask $MASK_BED not found"; exit 1; }
    REF_IDS=$(awk '/^LOCUS/{print $2} /^VERSION/{print $2}' "$REF_GBK" | sort -u | tr '\n' ' ')
    BED_IDS=$(grep -v -E '^(#|track|browser)' "$MASK_BED" | cut -f1 | sort -u | tr '\n' ' ')
    echo "Reference IDs : $REF_IDS"
    echo "Mask BED IDs  : $BED_IDS  ($(grep -vc -E '^(#|track|browser)' "$MASK_BED") regions)"
    for id in $BED_IDS; do
        grep -qw -- "$id" <<<"$REF_IDS" || echo "WARNING: BED chromosome '$id' not in reference ($REF_IDS) - masking may not apply"
    done
fi

# ============================================================
# 3. Optional settings, added only if this Bactopia version has them
#    - skip_recombination: Gubbins is not needed for clonal M. tuberculosis
#      and is very slow on ~1,800 genomes
#    - MASK_BED (set above): regions masked in the core alignment
# ============================================================

HELP=$(bactopia --wf snippy --help_all 2>&1 || true)
has_opt() { grep -qE -- "--$1([^A-Za-z_]|$)" <<<"$HELP"; }

EXTRA=()
has_opt skip_recombination && EXTRA+=(--skip_recombination)
# Bactopia 4.1 names the mask option --snippy_core_mask (applied in
# snippy-core). Mask character N (default X is not a standard DNA code
# and some tree programs reject it).
if [[ -n "$MASK_BED" ]]; then
    if has_opt snippy_core_mask; then
        EXTRA+=(--snippy_core_mask "$MASK_BED" --snippy_core_mask_char N)
    else
        echo "ERROR: --snippy_core_mask not available; refusing to build an unmasked alignment"; exit 1
    fi
fi

echo "=========================================="
echo "Bactopia version : $(bactopia --version)"
echo "Samples included : $(wc -l < "$INCLUDE")"
echo "Reference        : $REF_GBK"
echo "Extra options    : ${EXTRA[*]:-none}"
echo "Resume           : ${RESUME_OPT[*]}"
echo "=========================================="

# ============================================================
# 4. Run the Bactopia Snippy tool
#    Per-sample results: <sample>/tools/snippy/
#    Core alignment, SNP distances, tree:
#                        bactopia-runs/snippy-<date>/
# ============================================================
if bactopia \
    --wf snippy \
    --bactopia "$RESULT_DIR" \
    --outdir "$RESULT_DIR" \
    --include "$INCLUDE" \
    --reference "$REF_GBK" \
    "${EXTRA[@]}" \
    --max_cpus 8 \
    --max_memory 100.GB \
    --max_time 144.h \
    -w "$WORK_DIR" \
    -c "$TOOLS_CONFIG" \
    -profile singularity \
    "${RESUME_OPT[@]}"
then
    RUN=$(ls -td "${RESULT_DIR}"/bactopia-runs/snippy-* 2>/dev/null | head -n 1 || true)
    echo "=========================================="
    echo "Snippy completed!"
    echo "Run folder : ${RUN:-not found}"
    echo "=========================================="
else
    echo "=========================================="
    echo "Snippy failed! Resubmit this script to resume."
    echo "=========================================="
    exit 1
fi