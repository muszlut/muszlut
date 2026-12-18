#!/bin/bash
#SBATCH --job-name=eth751-finish
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Downstream work for the N = 751 rebuild. Fast — run interactively, not sbatch.
#
#   bash finish_751.sh 2>&1 | tee finish_751.log
#
# Every step is non-fatal: a failure is reported and the rest continues, so one
# wrong flag does not cost the whole pass.

cd /scratch/ma95362/Eth_dataset_763/analysis
mkdir -p figures_751
PRIM=cluster_audit_751_tree/c751_tree_clusters.csv
METR=cluster_audit_751_mf100/c751_mf100_clusters.csv

step () { echo; echo "======== $* ========"; }
run  () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?), continuing"; }

# ----------------------------------------------------------- 0. locate inputs
step "0  locating the tb-profiler summary"
SUMM=""
for c in eth751.txt eth756.txt eth756_res/eth756.txt eth756_res/*.txt \
         eth756_res/*.csv ../tbprofiler/*collate* tbprofiler/*collate*; do
    [ -f "$c" ] || continue
    if head -1 "$c" | grep -qiE 'sub_?lineage'; then SUMM="$c"; break; fi
done
if [ -n "$SUMM" ]; then
    echo "  summary : $SUMM"
    echo "  columns : $(head -1 "$SUMM" | cut -c1-120)"
else
    echo "  NOT FOUND -- figures need a table with sample/main_lineage/sub_lineage/drtype"
fi

VARS=""
for c in variants_long_751.tsv variants_long_756.tsv variants_long.tsv \
         eth756_res/variants_long*.tsv eth756_res/*variants*.tsv; do
    [ -f "$c" ] && { VARS="$c"; break; }
done
echo "  variants: ${VARS:-NOT FOUND (figure 10 will be skipped)}"

# -------------------------------------------- 1. where the two arms disagree
step "1  membership concentration, primary 10 SNP vs metric 4 SNP"
if [ -n "$SUMM" ]; then
    run python3 concentration_751.py --primary "$PRIM" --metric "$METR" \
        --summary "$SUMM" --thr-primary 10 --thr-metric 4 \
        --out arm_agreement_751.csv
else
    echo "  skipped: no summary table"
fi

# ----------------------------------------- 2. attribute the non-exact clusters
step "2  polyphyly_attribution, 10 SNP complete linkage"
run python3 polyphyly_attribution.py --clusters "$PRIM" \
    --tree tree_751.treefile --dist dist_751.tsv --summary "$SUMM" \
    --clones clones/clone_groups.tsv --threshold 10 --linkage complete

step "2b polyphyly_attribution, single linkage for comparison"
run python3 polyphyly_attribution.py --clusters "$PRIM" \
    --tree tree_751.treefile --dist dist_751.tsv --summary "$SUMM" \
    --clones clones/clone_groups.tsv --threshold 10 --linkage single

# ------------------------------------------------- 3. supplementary workbook
step "3  supplementary workbook"
run python3 make_supp_clusters.py --clusters "$PRIM" \
    --threshold 10 --operator le --tree tree_751.treefile \
    --clones clones/clone_groups.tsv --meta provenance_751.csv \
    --out Additional_file_S5_cluster_membership.xlsx

step "3b supplementary workbook, metric arm"
run python3 make_supp_clusters.py --clusters "$METR" \
    --threshold 4 --operator le --tree tree_751.treefile \
    --meta provenance_751.csv \
    --out Additional_file_S6_metric_arm.xlsx

# ------------------------------------------------------------- 4. figures
step "4  figure 2 (all isolates)"
[ -n "$SUMM" ] && run python3 mtb_figures.py --figure 2 \
    --tree tree_751.treefile --summary "$SUMM" \
    --provenance provenance_751.csv --min-purity 0.6 \
    --out figures_751/Figure2.pdf

step "4b figure 9 (clustered isolates, cluster IDs, non-exact flagged)"
[ -n "$SUMM" ] && run python3 mtb_figures.py --figure 9 \
    --tree tree_751.treefile --summary "$SUMM" --clusters "$PRIM" \
    --provenance provenance_751.csv --threshold 10 --linkage complete \
    --keep-intruders --cluster-table figures_751/cluster_table_751.csv \
    --out figures_751/Figure9.pdf

step "4c figure 10 (resistance heatmap)"
if [ -n "$SUMM" ] && [ -n "$VARS" ]; then
    run python3 mtb_figures.py --figure 10 --tree tree_751.treefile \
        --summary "$SUMM" --variants "$VARS" --flip-tree \
        --out figures_751/Figure10.pdf
else
    echo "  skipped: need both a summary and a long variants table"
fi

# --------------------------------- 5. CLIs I do not have, for the next pass
step "5  usage for the remaining scripts"
for s in homoplasy.py clone_clades.py res756.py table1_756.py dropout_sweep.py; do
    echo; echo "---- $s ----"
    [ -f "$s" ] || { echo "  not present"; continue; }
    python3 "$s" --help 2>&1 | head -40
done

step "done"
ls -la figures_751/ 2>/dev/null
ls -la Additional_file_S*.xlsx arm_agreement_751.csv 2>/dev/null