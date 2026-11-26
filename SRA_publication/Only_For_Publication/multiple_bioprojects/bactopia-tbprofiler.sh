#!/bin/bash
#SBATCH --job-name=Mtb_tbprofiler
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/tbprofiler.%j.out
#SBATCH --error=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/tbprofiler.%j.err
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
# 2. Directories
#    RESULT_DIR = the existing Bactopia output (samples + GCA_* assemblies)
#    WORK_DIR   = separate Nextflow work dir for this tool, so -resume
#                 only concerns TB-Profiler tasks
# ============================================================
BASE_DIR="/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects"
RESULT_DIR="${BASE_DIR}/results_singularity"
WORK_DIR="${BASE_DIR}/work_tbprofiler"
CUSTOM_CONFIG="${BASE_DIR}/mtb_custom.config"   # written by the main Bactopia script

mkdir -p "$WORK_DIR" "${BASE_DIR}/logs"
cd "$BASE_DIR"

[[ -s "$CUSTOM_CONFIG" ]] || { echo "ERROR: $CUSTOM_CONFIG not found"; exit 1; }

N_SAMPLES=$(find "$RESULT_DIR" -mindepth 1 -maxdepth 1 -type d \
            ! -name bactopia-runs ! -name work | wc -l)

echo "=========================================="
echo "Bactopia version : $(bactopia --version)"
echo "Bactopia samples : $N_SAMPLES"
echo "=========================================="

# ============================================================
# 3. Run the Bactopia TB-Profiler tool
#    Per-sample results: <sample>/tools/tbprofiler/
#    Merged table      : bactopia-runs/tbprofiler-<date>/merged-results/tbprofiler.tsv
# ============================================================
if bactopia \
    --wf tbprofiler \
    --bactopia "$RESULT_DIR" \
    --outdir "$RESULT_DIR" \
    --max_cpus 8 \
    --max_memory 100.GB \
    --max_time 12.h \
    -w "$WORK_DIR" \
    -c "$CUSTOM_CONFIG" \
    -profile singularity \
    -resume
then
    MERGED=$(ls -td "${RESULT_DIR}"/bactopia-runs/tbprofiler-*/merged-results/tbprofiler.tsv 2>/dev/null | head -n 1 || true)
    echo "=========================================="
    echo "TB-Profiler completed!"
    if [[ -n "$MERGED" ]]; then
        echo "Merged table : $MERGED"
        echo "Rows (samples): $(( $(wc -l < "$MERGED") - 1 )) of $N_SAMPLES"
    fi
    echo "=========================================="
else
    echo "=========================================="
    echo "TB-Profiler failed! Resubmit this script to resume."
    echo "=========================================="
    exit 1
fi