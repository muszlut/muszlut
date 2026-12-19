#!/bin/bash
#SBATCH --job-name=eth751-figs3
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/eth751_figs3.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/eth751_figs3.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
set -uo pipefail
module load Mamba/23.11.0-0 2>/dev/null
source activate figs 2>/dev/null

cd /scratch/ma95362/Eth_dataset_763/analysis || exit 1
mkdir -p figures_751
CL=cluster_audit_751_tree/c751_tree_clusters.csv
run () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?)"; }

echo "== whole tree, 751 isolates (tip labels do not fit at this count) =="
run python3 mtb_tree_figure.py --tree tree_751.treefile --summary eth751.txt \
    --clusters "$CL" --threshold 10 --linkage complete \
    --width 22 --out figures_751/Figure2_styled.pdf

echo
echo "== L4.2.2.2 only, with tip labels, at the reference figure's density =="
run python3 mtb_tree_figure.py --tree tree_751.treefile --summary eth751.txt \
    --clusters "$CL" --threshold 10 --linkage complete \
    --sublineage lineage4.2.2.2 --width 17 \
    --out figures_751/Figure2_L4222_styled.pdf

echo
echo "== L3.1.1 only, with tip labels =="
run python3 mtb_tree_figure.py --tree tree_751.treefile --summary eth751.txt \
    --clusters "$CL" --threshold 10 --linkage complete \
    --sublineage lineage3.1.1 --width 17 \
    --out figures_751/Figure2_L311_styled.pdf

ls -la figures_751/*styled*