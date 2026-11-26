#!/bin/bash
#SBATCH --job-name=Eth763_snippy
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=7-00:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/snippy_run/logs/log.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/snippy_run/logs/log.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# Create the log dir BEFORE submitting or Slurm cannot write the logs:
#   mkdir -p /scratch/ma95362/Eth_dataset_763/snippy_run/logs
#
# Runs the Bactopia snippy workflow over the existing Bactopia results, then
# snippy-core with a UNIFORM repetitive-region mask. The mask is the point: it is
# applied identically to every isolate, unlike Gubbins, which removes different
# sites on different branches and so compresses pairwise distances unevenly.

set -euo pipefail

# ============================================================
# 1. Environment
# ============================================================
module load Mamba/23.11.0-0
source activate bactopia4
export PYTHONNOUSERSITE=1

module load Apptainer 2>/dev/null || module load Singularity 2>/dev/null || true
export NXF_SINGULARITY_CACHEDIR=/scratch/ma95362/singularity_cache
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

# ============================================================
# 2. Paths
# ============================================================
BASE="/scratch/ma95362/Eth_dataset_763"
BACTOPIA_RESULTS="${BASE}/bactopia_run/results"     # existing Bactopia output
RUN_DIR="${BASE}/snippy_run"
OUT_DIR="${RUN_DIR}/results"
WORK_DIR="${RUN_DIR}/work"
REF="/scratch/ma95362/gbk/ncbi_dataset/data/GCF_000195955.2/genomic.gbk"                      # H37Rv GenBank (NCBI datasets)
MASK_BED="${BASE}/ref/h37rv_mask.bed"                        # from 02_build_mask.py

mkdir -p "$OUT_DIR" "$WORK_DIR" "${RUN_DIR}/logs"
cd "$RUN_DIR"

echo "=========================================="
echo "bactopia : $(bactopia --version 2>&1 | head -1)"
echo "snippy   : $(snippy --version 2>&1 | head -1 || echo 'not on PATH (container only)')"
echo "date     : $(date -Is)"
echo "=========================================="

# ============================================================
# 3. Preflight — fail early and loudly, not 6 hours in
# ============================================================
for f in "$REF" "$MASK_BED"; do
    [[ -s "$f" ]] || { echo "ERROR: missing or empty: $f"; exit 1; }
done
[[ -d "$BACTOPIA_RESULTS" ]] || { echo "ERROR: no Bactopia results at $BACTOPIA_RESULTS"; exit 1; }

NSAMP=$(find "$BACTOPIA_RESULTS" -maxdepth 1 -mindepth 1 -type d \
          ! -name 'bactopia-runs' ! -name 'merged-results' | wc -l)
echo "Bactopia sample directories found: $NSAMP   (expected 763)"
[[ "$NSAMP" -ge 1 ]] || { echo "ERROR: no sample directories"; exit 1; }

# Confirm this Bactopia build exposes the snippy workflow and the flags used below.
if ! bactopia --wf snippy --help >/tmp/snippy_help.$$ 2>&1; then
    echo "ERROR: 'bactopia --wf snippy' not available in this environment."
    echo "       Use 02b_run_snippy_direct.sh instead (plain snippy, no wrapper)."
    sed -n '1,25p' /tmp/snippy_help.$$
    exit 1
fi
for flag in --bactopia --reference; do
    grep -q -- "$flag" /tmp/snippy_help.$$ || {
        echo "WARNING: '$flag' not listed in this build's snippy help."
        echo "         Check the resolved command below before trusting the run."
    }
done
rm -f /tmp/snippy_help.$$

# ============================================================
# 4. Run
# ============================================================
echo "Starting Bactopia snippy workflow ..."
set -x
bactopia \
    --wf snippy \
    --bactopia "$BACTOPIA_RESULTS" \
    --reference "$REF" \
    --outdir "$OUT_DIR" \
    -w "$WORK_DIR" \
    --max_cpus 8 \
    --max_memory 100.GB \
    --max_time 12.h \
    -profile singularity \
    -resume
set +x

echo "=========================================="
echo "snippy workflow finished"
echo "Results: $OUT_DIR"
echo "NEXT: run 03_mask_and_dist.sh to build the masked core alignment and"
echo "      the masked / unmasked SNP distance matrices."
echo "=========================================="