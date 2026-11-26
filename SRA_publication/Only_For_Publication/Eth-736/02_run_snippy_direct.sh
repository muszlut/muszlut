#!/bin/bash
#SBATCH --job-name=Eth763_snippy_arr
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-763%40
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/snippy_run/logs/arr.%A_%a.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/snippy_run/logs/arr.%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# Fallback / faster path: plain snippy as a Slurm array, one isolate per task.
# Use this instead of 01_run_snippy.sh if the Bactopia snippy workflow is unavailable in
# this build, or simply because 763 independent snippy runs parallelise better as an array
# than through Nextflow. Output layout is identical, so 03_mask_and_dist.sh consumes either.
#
# Build the sample sheet FIRST (login node, one line per isolate: name <tab> R1 <tab> R2):
#   cd /scratch/ma95362/Eth_dataset_763
#   mkdir -p snippy_run/logs
#   for r1 in *_R1.fastq.gz; do
#       s="${r1%_R1.fastq.gz}"
#       printf '%s\t%s/%s\t%s/%s\n' "$s" "$PWD" "$r1" "$PWD" "${s}_R2.fastq.gz"
#   done > snippy_run/samples.tab
#   wc -l snippy_run/samples.tab      # expect 763
#
# Then: sbatch 02b_run_snippy_direct.sh
# Re-running is safe: completed isolates are skipped.

set -euo pipefail

module load Mamba/23.11.0-0
source activate bactopia4
export PYTHONNOUSERSITE=1

BASE="/scratch/ma95362/Eth_dataset_763"
RUN_DIR="${BASE}/snippy_run"
SHEET="${RUN_DIR}/samples.tab"
OUT_DIR="${RUN_DIR}/results"
REF="/scratch/ma95362/gbk/ncbi_dataset/data/GCF_000195955.2/genomic.gbk"                      # H37Rv GenBank (NCBI datasets)

command -v snippy >/dev/null || { echo "ERROR: snippy not on PATH"; exit 1; }
[[ -s "$SHEET" ]] || { echo "ERROR: no sample sheet at $SHEET (see header)"; exit 1; }
[[ -s "$REF"   ]] || { echo "ERROR: no reference at $REF"; exit 1; }
mkdir -p "$OUT_DIR"

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SHEET")
[[ -n "$LINE" ]] || { echo "no line ${SLURM_ARRAY_TASK_ID} in $SHEET -- array larger than sheet"; exit 0; }
SAMPLE=$(cut -f1 <<<"$LINE")
R1=$(cut -f2 <<<"$LINE")
R2=$(cut -f3 <<<"$LINE")

# snippy refuses to overwrite a populated outdir; treat a finished run as done.
if [[ -s "${OUT_DIR}/${SAMPLE}/snps.aligned.fa" ]]; then
    echo "[skip] ${SAMPLE} already complete"
    exit 0
fi
for f in "$R1" "$R2"; do
    [[ -s "$f" ]] || { echo "ERROR: missing read file for ${SAMPLE}: $f"; exit 1; }
done

echo "[task ${SLURM_ARRAY_TASK_ID}] ${SAMPLE}"
echo "  snippy: $(snippy --version 2>&1 | head -1)"
rm -rf "${OUT_DIR}/${SAMPLE}.partial"

snippy \
    --outdir "${OUT_DIR}/${SAMPLE}.partial" \
    --ref "$REF" \
    --R1 "$R1" \
    --R2 "$R2" \
    --cpus "${SLURM_CPUS_PER_TASK:-8}" \
    --force

mv "${OUT_DIR}/${SAMPLE}.partial" "${OUT_DIR}/${SAMPLE}"
echo "[done] ${SAMPLE}"

# After the whole array finishes, check the count before moving on:
#   find results -maxdepth 1 -type d -exec test -e '{}/snps.aligned.fa' \; -print | wc -l
# then run 03_mask_and_dist.sh