#!/bin/bash
#SBATCH --job-name=eth751-finish
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751d.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751d.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
# Remaining items after finish_751c. Non-fatal throughout.
#   bash finish_751d.sh 2>&1 | tee finish_751d.log

cd /scratch/ma95362/Eth_dataset_763/analysis
PRIM=cluster_audit_751_tree/c751_tree_clusters.csv
SUMM=eth751.txt
VARS=eth756_res/variants_long_756.tsv

step () { echo; echo "======== $* ========"; }
run  () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?), continuing"; }

# -------------------------------------------- 1. what Table 1 actually wants
step "1  table1_756.py expected input"
sed -n '1,45p' table1_756.py

step "1b try the per-sample summary, which has a 'sample' column"
run python3 table1_756.py "$SUMM"

step "1c if that failed, try the long variants table"
[ -f res_751/res751_out/variants_long_756.tsv ] && \
    run python3 table1_756.py res_751/res751_out/variants_long_756.tsv

# -------------------------------- 2. does the artefact window change anything
step "2  impact of the 2,123,1xx window on clustering"
run python3 artefact_impact.py --aln core_751.aln \
    --positions core_751.aln.positions.txt --dist dist_751.tsv \
    --from 2121000 --to 2124500 --threshold 10 --exclude Reference

step "2b what is at that locus"
awk '$2 < 2124500 && $3 > 2121000' ../ref/h37rv_mask.bed 2>/dev/null \
    || echo "  not in the mask"
awk '$2 < 2124500 && $3 > 2121000' ../ref/h37rv_resistance.bed 2>/dev/null \
    || echo "  not in the resistance BED"

# ----------------------------------------------- 3. matplotlib, then figures
step "3  matplotlib"
if python3 -c "import matplotlib" 2>/dev/null; then
    echo "  present in the active env"
else
    echo "  not present. Run this once, then re-run this script:"
    echo "    mamba create -y -n figs -c conda-forge python=3.11 matplotlib numpy"
    echo "    conda activate figs"
    echo "  (if mamba is interrupted again: mamba clean -y --all, then retry)"
fi

step "3b figures"
if python3 -c "import matplotlib" 2>/dev/null; then
    mkdir -p figures_751
    run python3 mtb_figures.py --figure 2 --tree tree_751.treefile \
        --summary "$SUMM" --provenance provenance_751.csv --min-purity 0.6 \
        --out figures_751/Figure2.pdf
    run python3 mtb_figures.py --figure 9 --tree tree_751.treefile \
        --summary "$SUMM" --clusters "$PRIM" --provenance provenance_751.csv \
        --threshold 10 --linkage complete --keep-intruders \
        --width 16 --label-size 3.6 --label-limit 450 \
        --cluster-table figures_751/cluster_table_751.csv \
        --out figures_751/Figure9.pdf
    run python3 mtb_figures.py --figure 10 --tree tree_751.treefile \
        --summary "$SUMM" --variants "$VARS" --flip-tree \
        --out figures_751/Figure10.pdf
    ls -la figures_751/
else
    echo "  skipped"
fi

# ------------------------------------ 4. tidy the misleading _756 file names
step "4  res751 outputs still named _756"
ls res_751/res751_out/
echo "  rename for the supplementary:"
for f in res_751/res751_out/*756*; do
    [ -e "$f" ] && echo "    mv $f ${f//756/751}"
done

step "done"