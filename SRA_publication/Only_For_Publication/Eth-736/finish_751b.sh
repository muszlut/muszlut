#!/bin/bash
#SBATCH --job-name=eth751-finish
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751b.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751b.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Remaining downstream work for N = 751, now that the CLIs are known.
#   bash finish_751b.sh 2>&1 | tee finish_751b.log
# Non-fatal throughout.

cd /scratch/ma95362/Eth_dataset_763/analysis
mkdir -p figures_751 res_751
PRIM=cluster_audit_751_tree/c751_tree_clusters.csv
METR=cluster_audit_751_mf100/c751_mf100_clusters.csv
SUMM=eth756_res/eth756.txt
VARS=eth756_res/variants_long_756.tsv

step () { echo; echo "======== $* ========"; }
run  () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?), continuing"; }

step "0  inputs"
WIDE=""
for c in eth756_res/*variants.txt eth756_res/*wide* eth756_res/tbprofiler.variants.txt \
         ../tbprofiler*/**/tbprofiler.variants.txt; do
    [ -f "$c" ] && { WIDE="$c"; break; }
done
for f in "$SUMM" "$VARS" tree_751.treefile dist_751.tsv core_751.aln \
         core_751.aln.positions.txt mtb_figures.py; do
    [ -e "$f" ] && echo "  ok      $f" || echo "  MISSING $f"
done
echo "  wide variants: ${WIDE:-not found (res756 may not need it)}"

# ------------------------------------------------------------ homoplasy
step "1  homoplasy"
run python3 homoplasy.py --tree tree_751.treefile --aln core_751.aln \
    --positions core_751.aln.positions.txt --exclude Reference \
    --out res_751/homoplasy_751.csv

# ---------------------------------------------------------- clonal clades
step "2  clone_clades"
run python3 clone_clades.py --tree tree_751.treefile --dist dist_751.tsv \
    --variants "$VARS" --summary "$SUMM" --exclude Reference \
    --out res_751/clone_groups_751.tsv

# ------------------------------------------------------------ resistance
step "3  res751"
if [ -n "$WIDE" ]; then
    run python3 res756.py --summary "$SUMM" --wide "$WIDE" --out res_751/res_751.tsv
else
    run python3 res756.py --summary "$SUMM" --out res_751/res_751.tsv
fi

step "3b table 1"
if [ -s res_751/res_751.tsv ]; then
    run python3 table1_756.py res_751/res_751.tsv
else
    echo "  skipped: res_751.tsv not written"
fi

# -------------------------------------------------------- dropout sweep
step "4  dropout_sweep on the 751 matrix (stopping rule applies)"
run python3 dropout_sweep.py --dist dist_751.tsv --aln core_751.aln \
    --exclude Reference --iterate --out res_751/dropout_sweep_751.tsv

# ---------------------------------------------------------------- figures
step "5  figure 2"
run python3 mtb_figures.py --figure 2 --tree tree_751.treefile \
    --summary "$SUMM" --provenance provenance_751.csv --min-purity 0.6 \
    --out figures_751/Figure2.pdf

step "5b figure 9"
run python3 mtb_figures.py --figure 9 --tree tree_751.treefile \
    --summary "$SUMM" --clusters "$PRIM" --provenance provenance_751.csv \
    --threshold 10 --linkage complete --keep-intruders \
    --width 16 --label-size 3.6 --label-limit 450 \
    --cluster-table figures_751/cluster_table_751.csv \
    --out figures_751/Figure9.pdf

step "5c figure 10"
run python3 mtb_figures.py --figure 10 --tree tree_751.treefile \
    --summary "$SUMM" --variants "$VARS" --flip-tree \
    --out figures_751/Figure10.pdf

# ------------------------------------------- the cluster-id bug, diagnosed
step "6  why polyphyly_attribution prints '?' for cluster IDs"
grep -n "cluster_id\|'cluster'\|\"cluster\"\|get('clus" polyphyly_attribution.py \
    | head -20
echo "--- header the audit actually writes ---"
head -1 "$PRIM" | tr ',' '\n' | nl | head -20

step "done"
ls -la figures_751/ res_751/ 2>/dev/null