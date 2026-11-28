#!/bin/bash
#SBATCH --job-name=iqtree_clean
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/tree/logs/tree.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/tree/logs/tree.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

set -euo pipefail
cd /scratch/ma95362/Eth_dataset_763/analysis
IMG=/scratch/ma95362/singularity_cache/depot.galaxyproject.org-singularity-iqtree-3.1.3--h8471819_0.img
FC=$(cat core_clean.aln.fconst)
BIN=$(singularity exec -B /scratch "$IMG" bash -lc 'command -v iqtree3 || command -v iqtree')
echo "iqtree binary: $BIN"
echo "fconst: $FC"
singularity exec -B /scratch "$IMG" "$BIN" \
    -s core_clean.aln \
    -m MFP \
    -fconst "$FC" \
    -B 1000 --alrt 1000 \
    -T "${SLURM_CPUS_PER_TASK}" \
    --prefix tree_clean \
    --seqtype DNA \
    -redo