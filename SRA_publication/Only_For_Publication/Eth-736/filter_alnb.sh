#!/bin/bash
#SBATCH --job-name=eth751-filter-aln
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/rebuild_751.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/rebuild_751.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# ETH-751 rebuild, second attempt.
#
# Changes from rebuild_751.sh:
#   * MIN_FRAC defaults to 1.0, so every retained site is called in every
#     isolate and the distance matrix is a true metric. At 0.99 the audit
#     reported comparable sites per pair varying 3,449,764 - 3,624,381,
#     which is pairwise deletion and is what generates triangle violations.
#   * step 1 is skipped when the filtered alignment already exists (it is
#     the slowest step and nothing about it changed).
#   * the iqtree binary is resolved inside the phylo env instead of using
#     the absolute path recorded in tree_756.log.
#   * aborts before iqtree if the stricter core collapses, so a bad
#     alignment cannot burn an hour of wall time.
#
#   sbatch rebuild_751b.sh                 # min-frac 1.0
#   MIN_FRAC=0.995 sbatch rebuild_751b.sh  # fall back if 1.0 is too costly
#   FORCE=1 sbatch rebuild_751b.sh         # run even if the core looks small

set -euo pipefail

ANALYSIS=/scratch/ma95362/Eth_dataset_763/analysis
REF_MASK=../ref/h37rv_mask.bed
SRC_ALN=core-snp.full.final.aln.gz
FILT_ALN=core-snp.full.751.aln.gz
PHYLO_ENV=phylo
MIN_FRAC=${MIN_FRAC:-1.0}
MAX_MISSING=${MAX_MISSING:-0.99}
MIN_SITES=${MIN_SITES:-15000}        # variable sites below which we abort
MIN_CORE=${MIN_CORE:-2500000}        # callable bp below which we abort
FORCE=${FORCE:-0}
TAG=751

cd "$ANALYSIS"
echo "=== ETH-$TAG rebuild (min-frac $MIN_FRAC) :: $(date) :: $(hostname) ==="

cat > exclude_751.txt <<'LIST'
SRR26800470
P97.
SRR27332342
SRR29318487
P46
LIST

# ------------------------------------------------- 1. filter the alignment
if [ -s "$FILT_ALN" ]; then
    echo; echo "[1] $FILT_ALN already present, skipping the filter"
else
    echo; echo "[1] filtering the alignment  :: $(date +%H:%M:%S)"
    python3 filter_aln.py --aln "$SRC_ALN" --drop exclude_751.txt --out "$FILT_ALN"
fi

# --------------------------------------------------- 2. distance matrix
echo; echo "[2] strict_core_dist (min-frac $MIN_FRAC) :: $(date +%H:%M:%S)"
python3 strict_core_dist.py --aln "$FILT_ALN" --mask "$REF_MASK" \
        --max-missing "$MAX_MISSING" --min-frac "$MIN_FRAC" \
        --out dist_${TAG}.tsv --report report_${TAG}.txt

if grep -q 'not a metric' report_${TAG}.txt 2>/dev/null; then
    echo "    WARNING: the matrix is still not a metric at min-frac $MIN_FRAC" >&2
fi

# --------------------------------------------------- 3. core SNP alignment
echo; echo "[3] core_aln_from_callable   :: $(date +%H:%M:%S)"
python3 core_aln_from_callable.py --aln "$FILT_ALN" --mask "$REF_MASK" \
        --min-frac "$MIN_FRAC" --max-missing "$MAX_MISSING" \
        --out core_${TAG}.aln

NSITE=$(wc -l < core_${TAG}.aln.positions.txt)
FCONST=$(cat core_${TAG}.aln.fconst)
NCORE=$(python3 -c "print($NSITE + sum(int(x) for x in '$FCONST'.split(',')))")
echo "    variable sites : $NSITE"
echo "    callable bp    : $NCORE"
echo "    fconst         : $FCONST"

if [ "$FORCE" != "1" ] && { [ "$NSITE" -lt "$MIN_SITES" ] || [ "$NCORE" -lt "$MIN_CORE" ]; }; then
    cat >&2 <<MSG

ABORTING before iqtree: the core collapsed at min-frac $MIN_FRAC.
  variable sites $NSITE  (floor $MIN_SITES)
  callable bp    $NCORE  (floor $MIN_CORE)
Compare against min-frac 0.99, which gave 27,492 variable sites and
3,624,392 callable bp. Either retry with MIN_FRAC=0.995, or set FORCE=1
if this core is acceptable. dist_${TAG}.tsv and core_${TAG}.aln are written
and can be inspected.
MSG
    exit 2
fi

# --------------------------------------------------------------- 4. iqtree
echo; echo "[4] iqtree                   :: $(date +%H:%M:%S)"
IQ_ARGS=$(grep -m1 '^Command:' tree_756.log | sed 's/^Command: *//' || true)
if [ -z "$IQ_ARGS" ]; then
    IQ_ARGS="x -s core_756.aln -m GTR+F+I+G4 -fconst $(cat core_756.aln.fconst) -B 1000 --alrt 1000 -T 16 --prefix tree_756 --seqtype DNA -redo"
fi
IQ_ARGS=${IQ_ARGS#* }                                   # drop the recorded path
IQ_ARGS=${IQ_ARGS//core_756.aln/core_${TAG}.aln}
IQ_ARGS=${IQ_ARGS//tree_756/tree_${TAG}}
IQ_ARGS=$(echo "$IQ_ARGS" | sed "s/-fconst [0-9,]*/-fconst ${FCONST}/")
IQ_ARGS=$(echo "$IQ_ARGS" | sed "s/-T [0-9A-Za-z]*/-T ${SLURM_CPUS_PER_TASK:-16}/")

set +u; source activate "$PHYLO_ENV"; set -u
IQ_BIN=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || true)
[ -n "$IQ_BIN" ] || { echo "no iqtree in env '$PHYLO_ENV'" >&2; exit 1; }
echo "    binary : $IQ_BIN"
echo "    command: $IQ_BIN $IQ_ARGS"
"$IQ_BIN" $IQ_ARGS
set +u; conda deactivate; set -u
[ -s tree_${TAG}.treefile ] || { echo "iqtree produced no treefile" >&2; exit 1; }

# ------------------------------------------------------- 5. cluster audit
echo; echo "[5] snp_cluster_audit        :: $(date +%H:%M:%S)"
grep -vFf exclude_751.txt provenance_756.csv > provenance_${TAG}.csv || true
echo "    provenance rows: $(( $(wc -l < provenance_${TAG}.csv) - 1 ))"
python3 snp_cluster_audit.py --dist dist_${TAG}.tsv --tree tree_${TAG}.treefile \
        --metadata provenance_${TAG}.csv --id-col sample --group-col bioproject \
        --thresholds 2 5 10 12 --op le \
        --outdir cluster_audit_${TAG}_tree --label c${TAG}_tree

echo; echo "=== done :: $(date) ==="
python3 - <<'PY'
import csv, glob
f = sorted(glob.glob('cluster_audit_751_tree/*_clusters.csv'))
if not f:
    print('  no cluster table written'); raise SystemExit
rows = [r for r in csv.DictReader(open(f[0]))
        if str(r.get('threshold')) == '10' and r.get('linkage') == 'complete']
if not rows:
    print('  no 10 SNP complete-linkage rows'); raise SystemExit
exact = sum(1 for r in rows
            if str(r.get('is_clade', '')).lower() in ('true', '1', 'yes'))
print(f'  10 SNP complete linkage: {len(rows)} clusters, '
      f'{exact} exact clades ({100*exact/len(rows):.1f}%), '
      f'{len(rows)-exact} not exact')
PY