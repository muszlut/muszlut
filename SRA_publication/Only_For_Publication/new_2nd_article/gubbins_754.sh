#!/bin/bash
#SBATCH --job-name=gubbins754
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/ma95362/new_eth763/gubbins/logs/gubbins754.%j.out
#SBATCH --error=/scratch/ma95362/new_eth763/gubbins/logs/gubbins754.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

set -euo pipefail

WORK=/scratch/ma95362/new_eth763/gubbins
ALN_GZ=$(find /scratch/ma95362/new_eth763/snippy754 -name 'core-snp.full.aln.gz' | head -1)
THREADS=${SLURM_CPUS_PER_TASK:-16}

mkdir -p "$WORK/logs"
cd "$WORK"

# ---- preflight ---------------------------------------------------------
if [[ -z "${ALN_GZ:-}" ]]; then
  echo "ERROR: core-snp.full.aln.gz not found under snippy754" >&2
  exit 1
fi
echo "alignment : $ALN_GZ"

if ! command -v run_gubbins.py >/dev/null 2>&1; then
  echo "ERROR: run_gubbins.py not on PATH. Activate the env that has Gubbins" >&2
  echo "       (try: mamba env list; conda activate bactopia4)" >&2
  exit 1
fi
run_gubbins.py --version || true

if [[ ! -s core.full.aln ]]; then
  echo "decompressing..."
  gunzip -c "$ALN_GZ" > core.full.aln
fi
NTAX=$(grep -c '^>' core.full.aln)
LEN=$(awk 'NR==2{print length($0)}' core.full.aln)
echo "taxa: $NTAX   alignment length: $LEN"
# the primary analysis ran on 754 isolates plus the snippy Reference
if [[ "$NTAX" -ne 755 ]]; then
  echo "ERROR: expected 755 sequences (754 isolates + Reference), got $NTAX" >&2
  exit 1
fi

# ---- Gubbins -----------------------------------------------------------
# --threads: shared-memory only, so it must not exceed cpus-per-task.
# Masked sites are N and are treated as missing data, exactly as in the
# primary analysis.
echo "starting Gubbins at $(date)"
run_gubbins.py \
  --prefix gubbins754 \
  --threads "$THREADS" \
  --tree-builder raxml \
  --filter-percentage 25 \
  core.full.aln

echo "Gubbins finished at $(date)"
ls -la gubbins754*