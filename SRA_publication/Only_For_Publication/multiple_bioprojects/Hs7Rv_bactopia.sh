#!/bin/bash
#SBATCH --job-name=H37Rv_bactopia
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/h37rv.%j.out
#SBATCH --error=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/h37rv.%j.err

set -euo pipefail

module load Mamba/23.11.0-0
source activate bactopia4
export PYTHONNOUSERSITE=1
# Singularity is installed on compute nodes (no module needed); stop if it's missing
command -v singularity >/dev/null || command -v apptainer >/dev/null \
  || { echo "ERROR: singularity/apptainer not found on $(hostname)"; exit 1; }
echo "Container runtime: $(command -v singularity || command -v apptainer)"
export NXF_SINGULARITY_CACHEDIR=/scratch/ma95362/singularity_cache

BASE=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects
cd $BASE/launch_h37rv

bactopia \
    --assembly $BASE/launch_h37rv/H37Rv.fna.gz \
    --sample H37Rv \
    --coverage 100 \
    --max_cpus 8 \
    --max_memory 30.GB \
    --max_time 4.h \
    --outdir $BASE/results_singularity \
    -w $BASE/work_h37rv \
    -c $BASE/mtb_custom.config \
    -profile singularity

ls $BASE/results_singularity/H37Rv/main/annotator/