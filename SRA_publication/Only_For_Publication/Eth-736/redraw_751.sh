#!/bin/bash
#SBATCH --job-name=eth751-figs2
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/eth751_figs2.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/eth751_figs2.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Redraw Figures 2, 9, 10 with the scale bar in SNPs.
#   sbatch redraw_751.sh      (or: bash redraw_751.sh, after mamba activate figs)

set -uo pipefail
module load Mamba/23.11.0-0 2>/dev/null
source activate figs 2>/dev/null

cd /scratch/ma95362/Eth_dataset_763/analysis || exit 1
PRIM=cluster_audit_751_tree/c751_tree_clusters.csv
SUMM=eth751.txt
VARS=eth756_res/variants_long_756.tsv
SITES=$(wc -l < core_751.aln.positions.txt)
mkdir -p figures_751

run () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?), continuing"; }

echo "=== redraw at N=751, scale bar in SNPs ==="
echo "  variable sites: $SITES"

echo; echo "---- patching mtb_figures.py ----"
cp -n mtb_figures.py mtb_figures.py.bak 2>/dev/null
python3 patch_scalebar.py mtb_figures.py

echo; echo "---- Figure 2 ----"
run python3 mtb_figures.py --figure 2 --tree tree_751.treefile \
    --summary "$SUMM" --provenance provenance_751.csv --min-purity 0.6 \
    --sites "$SITES" --out figures_751/Figure2.pdf

echo; echo "---- Figure 9 ----"
run python3 mtb_figures.py --figure 9 --tree tree_751.treefile \
    --summary "$SUMM" --clusters "$PRIM" --provenance provenance_751.csv \
    --threshold 10 --linkage complete --keep-intruders \
    --width 16 --label-size 3.6 --label-limit 450 --sites "$SITES" \
    --cluster-table figures_751/cluster_table_751.csv \
    --out figures_751/Figure9.pdf

echo; echo "---- Figure 10 ----"
run python3 mtb_figures.py --figure 10 --tree tree_751.treefile \
    --summary "$SUMM" --variants "$VARS" --flip-tree --sites "$SITES" \
    --out figures_751/Figure10.pdf

echo; ls -la figures_751/