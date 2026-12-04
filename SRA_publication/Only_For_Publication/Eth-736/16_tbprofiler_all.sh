#!/bin/bash
#SBATCH --job-name=Eth756_tbp
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --array=1-756%40
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs/log.%A_%a.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs/log.%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# Create the log dir BEFORE submitting or Slurm cannot write the logs:
#   mkdir -p /scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs
#
# Re-runs TBProfiler over the 756 ANALYSIS isolates -- substitutions and
# exclusions applied -- with ONE recorded version of the
# tool and ONE recorded edition of the WHO mutation catalogue, so that every
# resistance number in the manuscript can be attributed to a single reference.
# The original run's catalogue edition was never written down; a reviewer will
# ask, and "whatever was current" is not an answer.
#
# What this produces that the old collate table does not:
#   eth756.variants.txt  - one row per isolate x variant, WITH the catalogue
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
# 4. Build the manifest -- WITH the substitutions and exclusions
# ============================================================
# This is the step that matters. The original Bactopia FOFN points at the
# July-2025 redo reads for P35R, P51R and P171R. Those are the contaminated
# read sets. The genomic analysis replaced them with the earlier clean rounds
# and renamed the isolates P35, P51, P171; the TBProfiler table never was
# replaced, so every resistance call for those three still comes from a mixed
# specimen. Profiling from the raw FOFN would reproduce that error.
#
# Substituted (clean earlier round, staged in Eth_repeat_check):
#     P35R   -> P35_first    renamed P35
#     P51R   -> P51_second   renamed P51
#     P171R  -> P171_first   renamed P171
# Excluded (no earlier round exists; redo-only, or public single deposit):
#     P56R P67R P86R E12R  ERR7737851 ERR7737906 ERR7737694

REPEAT_DIR="/scratch/ma95362/Eth_repeat_check"
EXCLUDE_RE='^(P56R|P67R|P86R|E12R|ERR7737851|ERR7737906|ERR7737694)\t'

if [[ ! -s "$MANIFEST" ]]; then
    [[ -s "$FOFN_SRC" ]] || {
        echo "ERROR: no manifest and no bactopia FOFN at $FOFN_SRC" >&2
        echo "       build it as: sample<TAB>read1<TAB>read2" >&2
        exit 1
    }
    # bactopia FOFN: sample runtype r1 r2 ... -> keep sample, r1, r2
    awk -F'\t' 'NR>1 && $3!="" {print $1"\t"$3"\t"$4}' "$FOFN_SRC" \
        > "${MANIFEST}.raw"

    # drop the seven exclusions, and the three redo read sets being replaced
    grep -Ev "$EXCLUDE_RE" "${MANIFEST}.raw" \
        | grep -Ev '^(P35R|P51R|P171R)\t' > "$MANIFEST"

    # add the substitutes under their analysis names
    for pair in "P35:P35_first" "P51:P51_second" "P171:P171_first"; do
        NEW="${pair%%:*}"; STAGED="${pair##*:}"
        R1=$(ls "${REPEAT_DIR}"/*"${STAGED}"*_1.f*q.gz 2>/dev/null | head -1)
        R2=$(ls "${REPEAT_DIR}"/*"${STAGED}"*_2.f*q.gz 2>/dev/null | head -1)
        if [[ -s "${R1:-}" && -s "${R2:-}" ]]; then
            printf '%s\t%s\t%s\n' "$NEW" "$R1" "$R2" >> "$MANIFEST"
            echo "  substituted $NEW <- $STAGED"
        else
            echo "ERROR: staged reads for $STAGED not found under $REPEAT_DIR" >&2
            echo "       check staged_manifest.tsv for the real file names" >&2
            exit 1
        fi
    done

    echo "manifest built: $(wc -l < "${MANIFEST}.raw") -> $(wc -l < "$MANIFEST")"
fi
N=$(wc -l < "$MANIFEST")
echo "manifest: $MANIFEST  ($N samples)"
if (( N != 756 )); then
    echo "WARNING: expected 756 samples, got $N. Check the FOFN and the"
    echo "         exclusion list before trusting any downstream percentage."
fi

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
tb-profiler collate --dir "${OUT_DIR}/results" --prefix eth756

echo "--- outputs ---"
ls -lh eth756* 2>/dev/null
echo
echo "The file to hand to the resistance recalculation is:"
echo "  ${RUN_DIR}/eth756.variants.txt"
echo
n_coll=$(($(wc -l < eth756.txt) - 1))
echo "isolates collated: $n_coll"
if (( n_coll != 756 )); then
    echo "WARNING: $n_coll isolates collated, not 756. If this run reused an"
    echo "         existing results/ directory it may still hold the excluded"
    echo "         and contaminated samples. Check for these before using any"
    echo "         denominator:"
    for s in P35R P51R P171R P56R P67R P86R E12R \
             ERR7737851 ERR7737906 ERR7737694; do
        [[ -e "${OUT_DIR}/results/${s}.results.json" ]] && echo "    STALE: $s"
    done
fi
echo "[$(date -Is)] collate complete"