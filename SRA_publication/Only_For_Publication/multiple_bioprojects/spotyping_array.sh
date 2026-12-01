#!/bin/bash
#SBATCH --job-name=spotyping
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/spotyping.%j.out
#SBATCH --error=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects/logs/spotyping.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# ============================================================
# In-silico spoligotyping of ALL Bactopia samples with SpoTyping
# (spotyping3 v3.0; Xia et al. 2016, Genome Med 8:19)
#
#   reads : results_singularity/<sample>/main/qc/<sample>_R1/_R2.fastq.gz
#           or <sample>.fastq.gz (single-end)
#   GCA_* : results_singularity/<sample>/main/assembler/<sample>.fna.gz (--seq)
#           (their main/qc reads are simulated by Bactopia, so not used)
#
# Output:
#   spotyping/per_sample/<sample>.spoligo.txt   one result per sample
#   spotyping/spotyping_all.tsv                 merged: sample, binary, octal
#   spotyping/failed_samples.txt                samples with no result
#
# Safe to resubmit: finished samples are skipped.
# ============================================================
set -uo pipefail

# ---------- 1. Environment ----------
module load Mamba/23.11.0-0
source activate spotyping
export PYTHONNOUSERSITE=1
export PYTHONWARNINGS="ignore::SyntaxWarning"

# ---------- 2. Paths ----------
BASE_DIR=/scratch/ma95362/Bio_project_publication/Mtb_Multiple_BioProjects
export BACTOPIA=${BASE_DIR}/results_singularity
export OUTDIR=${BASE_DIR}/spotyping
export PER=${OUTDIR}/per_sample
export TMPROOT=${OUTDIR}/tmp
export LOGDIR=${OUTDIR}/sample_logs
mkdir -p "$PER" "$TMPROOT" "$LOGDIR"

PARALLEL=16      # samples run at the same time (2 CPUs each on 32 cores)

# ---------- 3. Sample list (every sample folder) ----------
SAMPLES=${OUTDIR}/all_samples.txt
find "$BACTOPIA" -mindepth 1 -maxdepth 1 -type d \
     ! -name bactopia-runs ! -name work ! -name '.*' \
     -printf '%f\n' | sort > "$SAMPLES"

echo "=========================================="
echo "SpoTyping : $(command -v SpoTyping.py)"
echo "Samples   : $(wc -l < "$SAMPLES")"
echo "Started   : $(date)"
echo "=========================================="

# ---------- 4. One sample ----------
spot_one() {
    local S=$1
    local OUT=${S}.spoligo.txt
    [[ -s "${PER}/${OUT}" ]] && return 0          # already done

    local QC=${BACTOPIA}/${S}/main/qc
    local ASM=${BACTOPIA}/${S}/main/assembler/${S}.fna.gz
    local W=${TMPROOT}/${S}
    local LOG=${LOGDIR}/${S}.log
    rm -rf "$W"; mkdir -p "$W"; cd "$W" || return 1

    # inputs are decompressed first so .gz support does not matter.
    # GCA_* samples: Bactopia only has SIMULATED reads for these, so the
    # original assembly is typed directly with --seq instead.
    if [[ "$S" == GCA_* ]]; then
        if [[ -s "$ASM" ]]; then
            zcat "$ASM" > assembly.fasta
            SpoTyping.py --seq assembly.fasta --noQuery -O "$PER" -o "$OUT" > "$LOG" 2>&1
        else
            echo "no assembly found at $ASM" > "$LOG"
        fi
    elif [[ -s "${QC}/${S}_R1.fastq.gz" && -s "${QC}/${S}_R2.fastq.gz" ]]; then
        zcat "${QC}/${S}_R1.fastq.gz" > R1.fastq
        zcat "${QC}/${S}_R2.fastq.gz" > R2.fastq
        SpoTyping.py R1.fastq R2.fastq --noQuery -O "$PER" -o "$OUT" > "$LOG" 2>&1
    elif [[ -s "${QC}/${S}.fastq.gz" ]]; then
        zcat "${QC}/${S}.fastq.gz" > R1.fastq
        SpoTyping.py R1.fastq --noQuery -O "$PER" -o "$OUT" > "$LOG" 2>&1
    else
        echo "no reads found in $QC" > "$LOG"
    fi

    cd "$TMPROOT"; rm -rf "$W"
    if [[ -s "${PER}/${OUT}" ]]; then echo "OK    $S"; else echo "FAIL  $S"; fi
}
export -f spot_one

# ---------- 5. Run all samples in parallel ----------
xargs -a "$SAMPLES" -P "$PARALLEL" -I{} bash -c 'spot_one "$@"' _ {}

# ---------- 6. Merge results ----------
MERGED=${OUTDIR}/spotyping_all.tsv
FAILED=${OUTDIR}/failed_samples.txt
printf "sample\tbinary\toctal\n" > "$MERGED"
: > "$FAILED"
while read -r S; do
    F=${PER}/${S}.spoligo.txt
    if [[ -s "$F" ]]; then
        tail -n 1 "$F" | awk -v s="$S" -F'\t' '{print s"\t"$2"\t"$3}' >> "$MERGED"
    else
        echo "$S" >> "$FAILED"
    fi
done < "$SAMPLES"

echo "=========================================="
echo "Finished  : $(date)"
echo "Typed     : $(( $(wc -l < "$MERGED") - 1 )) of $(wc -l < "$SAMPLES")"
echo "Failed    : $(wc -l < "$FAILED")  (see $FAILED and $LOGDIR)"
echo "Table     : $MERGED"
echo "=========================================="