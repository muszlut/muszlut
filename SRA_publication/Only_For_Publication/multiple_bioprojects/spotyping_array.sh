#!/bin/bash
#SBATCH --job-name=spotyping
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/spotyping/spot_%A_%a.out
#SBATCH --error=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/spotyping/spot_%A_%a.err
#SBATCH --array=1-1804%100
# ^ upper bound = number of lines in keep.txt (wc -l < keep.txt)

# ---------------------------------------------------------------------------
# In-silico spoligotyping with SpoTyping (spotyping3 v3.0, Python 3 port of
# SpoTyping v2.1; Xia et al. 2016, Genome Med 8:19). One array task per sample.
#   reads : results_singularity/<sample>/main/qc/<sample>_R1/_R2.fastq.gz (or SE)
#   GCA_* : results_singularity/<sample>/main/assembler/<sample>.fna.gz  (--seq)
#   out   : spotyping/per_sample/<sample>.spoligo.txt
# ---------------------------------------------------------------------------
set -euo pipefail

BASE_DIR=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects
BACTOPIA=${BASE_DIR}/results_singularity
OUTDIR=${BASE_DIR}/spotyping
PER=${OUTDIR}/per_sample
SAMPLES=${OUTDIR}/keep.txt

module load Mamba/23.11.0-0
source activate spotyping
export PYTHONNOUSERSITE=1

SPOT=$(command -v SpoTyping.py || command -v SpoTyping || command -v spotyping || true)
[[ -n "$SPOT" ]] || { echo "ERROR: SpoTyping executable not found in env"; exit 1; }

SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES")
[[ -n "$SAMPLE" ]] || { echo "No sample for task ${SLURM_ARRAY_TASK_ID}"; exit 0; }

mkdir -p "$PER"
OUTNAME=${SAMPLE}.spoligo.txt

# skip finished samples, so a resubmission only reruns failures
if [[ -s "${PER}/${OUTNAME}" ]]; then
    echo "${SAMPLE}: already done"; exit 0
fi

QC=${BACTOPIA}/${SAMPLE}/main/qc
ASM=${BACTOPIA}/${SAMPLE}/main/assembler/${SAMPLE}.fna.gz

# private scratch folder per task (SpoTyping writes temporary BLAST files)
WORK=${TMPDIR:-/tmp}/spot_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

# Inputs are decompressed first, so it does not matter whether this
# SpoTyping build reads .gz directly.
if [[ -s "${QC}/${SAMPLE}_R1.fastq.gz" && -s "${QC}/${SAMPLE}_R2.fastq.gz" ]]; then
    zcat "${QC}/${SAMPLE}_R1.fastq.gz" > R1.fastq
    zcat "${QC}/${SAMPLE}_R2.fastq.gz" > R2.fastq
    "$SPOT" R1.fastq R2.fastq --noQuery -O "$PER" -o "$OUTNAME"
elif [[ -s "${QC}/${SAMPLE}.fastq.gz" ]]; then
    zcat "${QC}/${SAMPLE}.fastq.gz" > R1.fastq
    "$SPOT" R1.fastq --noQuery -O "$PER" -o "$OUTNAME"
elif [[ -s "$ASM" ]]; then
    zcat "$ASM" > assembly.fasta
    "$SPOT" --seq assembly.fasta --noQuery -O "$PER" -o "$OUTNAME"
else
    echo "ERROR: no reads or assembly for $SAMPLE"; exit 1
fi

echo "${SAMPLE}: done"
cat "${PER}/${OUTNAME}"