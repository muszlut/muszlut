#!/bin/bash
#SBATCH --job-name=Eth756_tbpcollate
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs/collate.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs/collate.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# Create the log dir BEFORE submitting:
#   mkdir -p /scratch/ma95362/Eth_dataset_763/tbprofiler_run/logs
#
# NO RE-PROFILING. Every TBProfiler result this analysis needs already exists:
#
#   * the original 763-isolate run profiled all of them
#   * 14_tbprofiler_repeat.sh profiled the 20 repeat read sets, which includes
#     P35_first, P51_second and P171_first -- the three clean rounds the
#     genomic analysis substituted in
#
# So the job is to assemble the correct 756 JSONs and collate them: drop the
# seven excluded, drop the three contaminated redo runs, add the three clean
# rounds under their analysis names. Minutes, not a 756-task array.
#
# Both source runs went through Bactopia's QC'd reads with the same TBProfiler
# version, so the 753 and the 3 are directly comparable. Re-profiling the three
# from raw reads instead would have broken that.
#
# Run interactively if you prefer -- it is small:
#   bash 17_tbprofiler_collate756.sh

set -euo pipefail

# ============================================================
# 1. Environment -- the path-based env Bactopia manages
# ============================================================
TBP_ENV="${TBP_ENV:-/home/ma95362/.bactopia/conda/bioconda--tb-profiler-6.7.0}"

module load Mamba/23.11.0-0 2>/dev/null || true
export PYTHONNOUSERSITE=1
# path-based env: activate by path, not by name
source activate "$TBP_ENV" 2>/dev/null || conda activate "$TBP_ENV" 2>/dev/null || {
    echo "ERROR: cannot activate $TBP_ENV" >&2; exit 1; }

command -v tb-profiler >/dev/null || {
    echo "ERROR: tb-profiler still not on PATH after activating $TBP_ENV" >&2
    exit 1; }

# ============================================================
# 2. Paths
# ============================================================
BASE="/scratch/ma95362/Eth_dataset_763"
RUN_DIR="${BASE}/tbprofiler_run"
STAGE="${RUN_DIR}/collate756"          # symlink farm, built fresh each run
mkdir -p "$STAGE" "${RUN_DIR}/logs"

# Where to look for per-sample JSONs. Add paths here if the search misses.
SEARCH_ROOTS=(
    "${BASE}/tbprofiler"                    # 18_tbprofiler_all.sh output
    "${BASE}"                               # anything from the original run
    "/scratch/ma95362/Eth_repeat_check"     # the three clean substitutes
)

EXCLUDE=(P56R P67R P86R E12R ERR7737851 ERR7737906 ERR7737694)
# analysis name  <-  staged name from the repeat run
declare -A SUBST=( [P35]=P35_first [P51]=P51_second [P171]=P171_first )
DROP_REDO=(P35R P51R P171R)

# ============================================================
# 3. Version provenance -- the Methods answer
# ============================================================
{
  echo "=========================================="
  echo "date        : $(date -Is)"
  echo "env         : $TBP_ENV"
  echo "tb-profiler : $(tb-profiler version 2>&1 | head -3 | tr '\n' ' ')"
  echo "--- mutation catalogue / database ---"
  tb-profiler list_db 2>&1 || true
  echo "=========================================="
} | tee "${RUN_DIR}/VERSIONS.txt"

# ============================================================
# 4. Find every per-sample JSON
# ============================================================
INDEX="${RUN_DIR}/json_index.tsv"
: > "$INDEX"
for root in "${SEARCH_ROOTS[@]}"; do
    [[ -d "$root" ]] || continue
    find "$root" -name '*.results.json' -type f 2>/dev/null \
      | while read -r f; do
            b=$(basename "$f"); printf '%s\t%s\n' "${b%.results.json}" "$f"
        done >> "$INDEX"
done
echo "JSONs discovered: $(wc -l < "$INDEX")"
echo "distinct samples: $(cut -f1 "$INDEX" | sort -u | wc -l)"
echo "--- per source directory ---"
cut -f2 "$INDEX" | sed 's|/[^/]*$||' | sort | uniq -c | sort -rn | head

(( $(wc -l < "$INDEX") > 0 )) || {
    echo "ERROR: no *.results.json found under:" >&2
    printf '         %s\n' "${SEARCH_ROOTS[@]}" >&2
    echo "       TBProfiler output may be named differently in this Bactopia" >&2
    echo "       version. Try: find $BASE -iname '*tbprofiler*' -type d" >&2
    exit 1
}

pick() {   # first path for a sample name, preferring a non-work/ location
    awk -F'\t' -v s="$1" '$1==s {print $2}' "$INDEX" \
      | grep -v '/work/' | head -1
    }
pick_any() { awk -F'\t' -v s="$1" '$1==s {print $2}' "$INDEX" | head -1; }

# ============================================================
# 5. Stage the 756
# ============================================================
rm -f "$STAGE"/*.results.json
skip_re=$(IFS='|'; echo "${EXCLUDE[*]}|${DROP_REDO[*]}")

n=0; dropped=0
while IFS=$'\t' read -r s _; do
    [[ "$s" =~ ^(${skip_re})$ ]] && { dropped=$((dropped+1)); continue; }
    # repeat-run read sets other than the three substitutes must not enter
    [[ "$s" =~ _(first|second|redo)$ ]] && continue
    p=$(pick "$s"); [[ -n "$p" ]] || p=$(pick_any "$s")
    [[ -n "$p" ]] || continue
    [[ -e "${STAGE}/${s}.results.json" ]] && continue
    ln -sf "$p" "${STAGE}/${s}.results.json"; n=$((n+1))
done < <(cut -f1 "$INDEX" | sort -u | sed 's/$/\t/')

echo "staged from the main run : $n  (skipped $dropped excluded/redo)"

for new in "${!SUBST[@]}"; do
    old="${SUBST[$new]}"
    p=$(pick "$old"); [[ -n "$p" ]] || p=$(pick_any "$old")
    [[ -n "$p" ]] || {
        echo "ERROR: no TBProfiler result for $old (needed as $new)." >&2
        echo "       14_tbprofiler_repeat.sh should have produced it." >&2
        echo "       grep '$old' $INDEX" >&2
        exit 1; }
    ln -sf "$p" "${STAGE}/${new}.results.json"
    echo "  substituted $new <- $old  ($p)"
done

N=$(ls -1 "$STAGE"/*.results.json 2>/dev/null | wc -l)
echo "staged total: $N"
if (( N != 756 )); then
    echo "WARNING: $N staged, expected 756. Check for these before trusting"
    echo "         any denominator:"
    for s in "${EXCLUDE[@]}" "${DROP_REDO[@]}"; do
        [[ -e "${STAGE}/${s}.results.json" ]] && echo "    PRESENT, should not be: $s"
    done
    echo "  (a shortfall usually means some samples' JSONs were never found;"
    echo "   compare: cut -f1 $INDEX | sort -u | wc -l)"
fi

# ============================================================
# 6. Collate
# ============================================================
cd "$RUN_DIR"
tb-profiler collate --dir "$STAGE" --prefix eth756

echo "--- outputs ---"
ls -lh eth756* 2>/dev/null

if [[ -s eth756.txt ]]; then
    echo "isolates in eth756.txt : $(($(wc -l < eth756.txt) - 1))"
fi
if [[ -s eth756.variants.txt ]]; then
    echo "variant rows           : $(($(wc -l < eth756.variants.txt) - 1))"
    echo
    echo "This is the file the resistance recalculation needs:"
    echo "  ${RUN_DIR}/eth756.variants.txt"
    echo "--- header ---"
    head -1 eth756.variants.txt
    echo "--- confidence grades present ---"
    awk -F'\t' 'NR>1{print $NF}' eth756.variants.txt | sort | uniq -c | sort -rn | head
else
    echo "NOTE: no eth756.variants.txt -- tb-profiler 6.x may name it"
    echo "      differently. Check the listing above for a variants file."
fi
echo "[$(date -Is)] done"