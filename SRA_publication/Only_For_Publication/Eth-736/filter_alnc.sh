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
# ETH-751, final rebuild: a primary arm and a metric sensitivity arm.
#
#   PRIMARY     min-frac 0.99  3,624,392 bp (82.2% of the genome), 27,492 SNPs
#               Comparable sites vary 3,449,764-3,624,381 per pair, so not a
#               strict metric; the audit bounds the violation at 2 SNP.
#               Thresholds keep their conventional meaning at this core size.
#
#   SENSITIVITY min-frac 1.00  1,605,383 bp (36.4%), 11,496 SNPs
#               Identical sites for every pair, so a proper metric and no
#               bridging is possible. Distances scale by 0.443, so 10 SNP on
#               the primary core corresponds to ~4.4 SNP here.
#
# Both arms are audited against the SAME tree, built from the better-resolved
# primary alignment, because the clade test is a question about topology.
#
#   sbatch rebuild_751c.sh

set -euo pipefail

ANALYSIS=/scratch/ma95362/Eth_dataset_763/analysis
REF_MASK=../ref/h37rv_mask.bed
FILT_ALN=core-snp.full.751.aln.gz
PHYLO_ENV=phylo

cd "$ANALYSIS"
echo "=== ETH-751 two-arm rebuild :: $(date) :: $(hostname) ==="

[ -s "$FILT_ALN" ] || { echo "missing $FILT_ALN; run the filter first" >&2; exit 1; }

# --------------------------------- 0. preserve the min-frac 1.0 outputs
echo; echo "[0] preserving the metric arm already on disk"
for f in dist_751.tsv report_751.txt core_751.aln core_751.aln.fconst \
         core_751.aln.positions.txt; do
    if [ -e "$f" ]; then
        mv -v "$f" "${f/751/751_mf100}"
    fi
done

# ------------------------------------- 1. primary matrix and alignment
echo; echo "[1] strict_core_dist  min-frac 0.99 :: $(date +%H:%M:%S)"
python3 strict_core_dist.py --aln "$FILT_ALN" --mask "$REF_MASK" \
        --max-missing 0.99 --min-frac 0.99 \
        --out dist_751.tsv --report report_751.txt

echo; echo "[2] core_aln_from_callable  min-frac 0.99 :: $(date +%H:%M:%S)"
python3 core_aln_from_callable.py --aln "$FILT_ALN" --mask "$REF_MASK" \
        --min-frac 0.99 --max-missing 0.99 --out core_751.aln

NSITE=$(wc -l < core_751.aln.positions.txt)
FCONST=$(cat core_751.aln.fconst)
echo "    variable sites : $NSITE"
echo "    fconst         : $FCONST"
[ "$NSITE" -gt 20000 ] || { echo "unexpected: only $NSITE variable sites" >&2; exit 2; }

# ------------------------------------------------------------ 3. iqtree
echo; echo "[3] iqtree :: $(date +%H:%M:%S)"
IQ_ARGS=$(grep -m1 '^Command:' tree_756.log | sed 's/^Command: *//' || true)
[ -n "$IQ_ARGS" ] || IQ_ARGS="x -s core_756.aln -m GTR+F+I+G4 -fconst 0 -B 1000 --alrt 1000 -T 16 --prefix tree_756 --seqtype DNA -redo"
IQ_ARGS=${IQ_ARGS#* }
IQ_ARGS=${IQ_ARGS//core_756.aln/core_751.aln}
IQ_ARGS=${IQ_ARGS//tree_756/tree_751}
IQ_ARGS=$(echo "$IQ_ARGS" | sed "s/-fconst [0-9,]*/-fconst ${FCONST}/")
IQ_ARGS=$(echo "$IQ_ARGS" | sed "s/-T [0-9A-Za-z]*/-T ${SLURM_CPUS_PER_TASK:-16}/")

set +u; source activate "$PHYLO_ENV"; set -u
IQ_BIN=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || true)
[ -n "$IQ_BIN" ] || { echo "no iqtree in env '$PHYLO_ENV'" >&2; exit 1; }
echo "    $IQ_BIN $IQ_ARGS"
"$IQ_BIN" $IQ_ARGS
set +u; conda deactivate; set -u
[ -s tree_751.treefile ] || { echo "iqtree produced no treefile" >&2; exit 1; }

# ------------------------------------------------------- 4. both audits
echo; echo "[4] cluster audits :: $(date +%H:%M:%S)"
head -1 provenance_756.csv > provenance_751.csv
grep -vFf exclude_751.txt provenance_756.csv | tail -n +2 >> provenance_751.csv || true
echo "    provenance rows: $(( $(wc -l < provenance_751.csv) - 1 ))"

echo "    -- primary arm, min-frac 0.99"
python3 snp_cluster_audit.py --dist dist_751.tsv --tree tree_751.treefile \
        --metadata provenance_751.csv --id-col sample --group-col bioproject \
        --thresholds 2 5 10 12 --op le \
        --outdir cluster_audit_751_tree --label c751_tree

echo "    -- sensitivity arm, min-frac 1.0 (thresholds rescaled by 0.443)"
python3 snp_cluster_audit.py --dist dist_751_mf100.tsv --tree tree_751.treefile \
        --metadata provenance_751.csv --id-col sample --group-col bioproject \
        --thresholds 1 2 4 5 --op le \
        --outdir cluster_audit_751_mf100 --label c751_mf100

# ----------------------------------------------------------- 5. compare
echo; echo "=== done :: $(date) ==="
python3 - <<'PY'
import csv, glob

def summarise(path, thr):
    f = sorted(glob.glob(path))
    if not f: return None
    rows = [r for r in csv.DictReader(open(f[0]))
            if str(r.get('threshold')) == str(thr)
            and r.get('linkage') == 'complete']
    if not rows: return None
    exact = sum(1 for r in rows
                if str(r.get('is_clade', '')).lower() in ('true', '1', 'yes'))
    clustered = sum(len(r['members'].split(';')) for r in rows)
    return len(rows), exact, clustered

print(f"{'arm':<28} {'thr':>4} {'clusters':>9} {'exact':>6} {'%exact':>7} {'clustered':>10}")
for label, path, thr in (
        ('primary  min-frac 0.99', 'cluster_audit_751_tree/*_clusters.csv', 10),
        ('primary  min-frac 0.99', 'cluster_audit_751_tree/*_clusters.csv', 5),
        ('metric   min-frac 1.00', 'cluster_audit_751_mf100/*_clusters.csv', 4),
        ('metric   min-frac 1.00', 'cluster_audit_751_mf100/*_clusters.csv', 5)):
    s = summarise(path, thr)
    if s is None:
        print(f"{label:<28} {thr:>4} {'-- not written --':>9}"); continue
    n, e, c = s
    print(f"{label:<28} {thr:>4} {n:>9} {e:>6} {100*e/n:>6.1f}% {c:>10}")
print("\n10 SNP on the primary core corresponds to ~4.4 SNP on the metric core.")
PY