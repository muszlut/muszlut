#!/bin/bash
#SBATCH --job-name=Eth763_tbp
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --array=1-763%40
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs/log.%A_%a.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs/log.%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# Create the log dir BEFORE submitting or Slurm cannot write the logs:
#   mkdir -p /scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs
#
# Re-runs TBProfiler over the whole dataset with ONE recorded version of the
# tool and ONE recorded edition of the WHO mutation catalogue, so that every
# resistance number in the manuscript can be attributed to a single reference.
# The original run's catalogue edition was never written down; a reviewer will
# ask, and "whatever was current" is not an answer.
#
# What this produces that the old collate table does not:
#   eth763.variants.txt  - one row per isolate x variant, WITH the catalogue
#                          confidence grade and the "other" (non-DR) variants.
#                          The old table carried only the per-drug summary
#                          strings, so uncertain-significance calls could not
#                          be separated from Assoc-w-R calls.
#
# Two modes:
#   sbatch 16_tbprofiler_all.sh              full re-profile, then collate
#   COLLATE_ONLY=1 bash 16_tbprofiler_all.sh collate existing JSONs only
#                                            (minutes, no array, no re-run)

set -euo pipefail

# ============================================================
# 1. Environment
# ============================================================
module load Mamba/23.11.0-0
source activate tbprofiler 2>/dev/null || source activate bactopia4
export PYTHONNOUSERSITE=1

# ============================================================
# 2. Paths
# ============================================================
BASE="/scratch/ma95362/Eth_dataset_763"
RUN_DIR="${BASE}/tbprofiler_run"
OUT_DIR="${RUN_DIR}/results"          # tb-profiler writes results/ + vcf/ + bam/
MANIFEST="${RUN_DIR}/samples.fofn"    # sample<TAB>r1<TAB>r2   (built in step 4)
FOFN_SRC="${BASE}/bactopia_run/samples.fofn"   # the FOFN bactopia prepare made
KEEP_LIST="${BASE}/analysis/keep_756.txt"      # optional; collate is subset after

mkdir -p "$OUT_DIR" "${RUN_DIR}/logs"
cd "$RUN_DIR"

# ============================================================
# 3. Version provenance -- this is half the point of the re-run
# ============================================================
{
  echo "=========================================="
  echo "date          : $(date -Is)"
  echo "host          : $(hostname)"
  echo "tb-profiler   : $(tb-profiler version 2>&1 | head -2 | tr '\n' ' ')"
  echo "--- databases available ---"
  tb-profiler list_db 2>&1 || true
  echo "--- tool versions ---"
  for t in trimmomatic bwa minimap2 samtools bcftools freebayes delly; do
      printf '%-14s: %s\n' "$t" "$($t --version 2>&1 | head -1 || echo absent)"
  done
  echo "=========================================="
} | tee "${RUN_DIR}/VERSIONS.txt"

# ============================================================
# 4. Build the manifest once (array task 1 or collate-only run)
# ============================================================
if [[ ! -s "$MANIFEST" ]]; then
    if [[ -s "$FOFN_SRC" ]]; then
        # bactopia FOFN: sample runtype r1 r2 ... -> keep sample, r1, r2
        awk -F'\t' 'NR>1 && $3!="" {print $1"\t"$3"\t"$4}' "$FOFN_SRC" > "$MANIFEST"
    else
        echo "ERROR: no manifest and no bactopia FOFN at $FOFN_SRC" >&2
        echo "       build it as: sample<TAB>read1<TAB>read2" >&2
        exit 1
    fi
fi
N=$(wc -l < "$MANIFEST")
echo "manifest: $MANIFEST  ($N samples)"

# ============================================================
# 5. Per-sample profiling (array)
# ============================================================
if [[ "${COLLATE_ONLY:-0}" != "1" ]]; then
    [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || {
        echo "ERROR: submit with sbatch (needs the array), or set COLLATE_ONLY=1" >&2
        exit 1
    }
    (( SLURM_ARRAY_TASK_ID <= N )) || { echo "task beyond manifest; nothing to do"; exit 0; }

    IFS=$'\t' read -r S R1 R2 < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST")
    echo "[$(date -Is)] sample=$S"
    echo "  r1=$R1"
    echo "  r2=$R2"

    for f in "$R1" "$R2"; do
        [[ -s "$f" ]] || { echo "ERROR: missing or empty read file: $f" >&2; exit 1; }
    done

    # Idempotent: skip a sample already finished, so a re-submit after a
    # partial array failure costs nothing.
    if [[ -s "${OUT_DIR}/results/${S}.results.json" ]]; then
        echo "  already done, skipping"
        exit 0
    fi

    tb-profiler profile \
        --read1 "$R1" \
        --read2 "$R2" \
        --prefix "$S" \
        --dir "$OUT_DIR" \
        --threads "${SLURM_CPUS_PER_TASK:-8}" \
        --csv --txt \
        --calling_params "--min-BQ 20" \
        --no_trim

    echo "[$(date -Is)] done $S"
    exit 0
fi

# ============================================================
# 6. Collate (COLLATE_ONLY=1)
# ============================================================
echo "[$(date -Is)] collating ${OUT_DIR}/results"
n_json=$(find "${OUT_DIR}/results" -name '*.results.json' | wc -l)
echo "  per-sample JSONs found: $n_json"
(( n_json > 0 )) || { echo "ERROR: nothing to collate" >&2; exit 1; }

cd "$RUN_DIR"
tb-profiler collate --dir "${OUT_DIR}/results" --prefix eth763

echo "--- outputs ---"
ls -lh eth763* 2>/dev/null
echo
echo "The file to hand to the resistance recalculation is:"
echo "  ${RUN_DIR}/eth763.variants.txt"
echo
if [[ -s "$KEEP_LIST" ]]; then
    echo "Subsetting to the $(wc -l < "$KEEP_LIST") analysis isolates:"
    head -1 eth763.variants.txt > eth763.variants.756.txt
    awk -F'\t' 'NR==FNR{k[$1];next} FNR>1 && ($1 in k)' \
        "$KEEP_LIST" eth763.variants.txt >> eth763.variants.756.txt
    echo "  -> eth763.variants.756.txt ($(($(wc -l < eth763.variants.756.txt)-1)) rows)"
    head -1 eth763.txt > eth763.756.txt
    awk -F'\t' 'NR==FNR{k[$1];next} FNR>1 && ($1 in k)' \
        "$KEEP_LIST" eth763.txt >> eth763.756.txt
    echo "  -> eth763.756.txt ($(($(wc -l < eth763.756.txt)-1)) isolates)"
else
    echo "NOTE: no keep list at $KEEP_LIST -- collate covers all profiled samples."
    echo "      Build it first:  cat analysis/excluded_mixed.txt analysis/excluded_duplicates.txt"
fi
echo "[$(date -Is)] collate complete"