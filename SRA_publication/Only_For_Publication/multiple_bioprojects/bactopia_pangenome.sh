#!/bin/bash
#SBATCH --job-name=Mtb_pangenome
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=7-00:00:00
#SBATCH --output=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/pangenome.%j.out
#SBATCH --error=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/pangenome.%j.err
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
WORK_DIR="${BASE_DIR}/work_pangenome"
TOOLS_CONFIG="${BASE_DIR}/mtb_tools.config"
INCLUDE="${BASE_DIR}/QC/include_strict_withH37Rv.txt"   # 1,768 samples (strict QC + H37Rv)
TRAITS=""       # optional: trait table (CSV) for Scoary GWAS; leave empty for now

# Each tool is launched from its OWN folder, so it gets its own .nextflow
# history/lock. Two tools launched from the same folder with -resume try to
# reopen the same session and fail with "Unable to acquire lock".
LAUNCH_DIR="${BASE_DIR}/launch_pangenome"
mkdir -p "$WORK_DIR" "$LAUNCH_DIR" "${BASE_DIR}/logs"
cd "$LAUNCH_DIR"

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

# ============================================================
# 3. Check every included sample has an annotation (GFF), because the
#    pangenome is built from Bactopia's annotations.
# ============================================================
MISSING="${BASE_DIR}/QC/pangenome_missing_annotation.txt"
: > "$MISSING"
while read -r S; do
    ls "${RESULT_DIR}/${S}"/main/annotator/*/${S}.gff* >/dev/null 2>&1 \
      || ls "${RESULT_DIR}/${S}"/main/annotator/${S}.gff* >/dev/null 2>&1 \
      || echo "$S" >> "$MISSING"
done < "$INCLUDE"
if [[ -s "$MISSING" ]]; then
    echo "WARNING: $(wc -l < "$MISSING") included samples have no annotation"
    echo "         (listed in $MISSING); Bactopia will skip them."
fi

# ============================================================
# 4. Pangenome tool: Panaroo (Bactopia 4.1 default), strict mode
# ============================================================
HELP=$(bactopia --wf pangenome --help_all 2>&1 || true)
has_opt() { grep -qE -- "--$1([^A-Za-z_]|$)" <<<"$HELP"; }

# Bactopia 4.1 uses Panaroo by default (PIRATE/Roary only with
# --use_pirate / --use_roary). Strict mode is the default; it is set
# explicitly here so it is recorded in the run parameters.
EXTRA=(--panaroo_mode strict)
has_opt skip_recombination && EXTRA+=(--skip_recombination)
if [[ -n "$TRAITS" ]]; then
    if has_opt scoary_traits; then EXTRA+=(--scoary_traits "$TRAITS")
    else echo "WARNING: --scoary_traits not available; Scoary will not run"; fi
fi

echo "=========================================="
echo "Bactopia version : $(bactopia --version)"
echo "Samples included : $(wc -l < "$INCLUDE")"
echo "Extra options    : ${EXTRA[*]:-none}"
echo "=========================================="

# ============================================================
# 5. Run the Bactopia pangenome tool
#    Results: bactopia-runs/pangenome-<date>/
#    (gene presence/absence, core-genome alignment, tree)
# ============================================================
if bactopia \
    --wf pangenome \
    --bactopia "$RESULT_DIR" \
    --outdir "$RESULT_DIR" \
    --include "$INCLUDE" \
    "${EXTRA[@]}" \
    --max_cpus 32 \
    --max_memory 110.GB \
    --max_time 144.h \
    -w "$WORK_DIR" \
    -c "$TOOLS_CONFIG" \
    -profile singularity \
    -resume
then
    RUN=$(ls -td "${RESULT_DIR}"/bactopia-runs/pangenome-* 2>/dev/null | head -n 1 || true)
    echo "=========================================="
    echo "Pangenome completed!"
    echo "Run folder : ${RUN:-not found}"
    echo "=========================================="
else
    echo "=========================================="
    echo "Pangenome failed! Resubmit this script to resume."
    echo "=========================================="
    exit 1
fi