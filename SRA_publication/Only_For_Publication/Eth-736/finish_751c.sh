#!/bin/bash
#SBATCH --job-name=eth751-figs
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/eth751_figs.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/eth751_figs.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Figures 2, 9, 10 at N = 751, plus the one step of finish_751c that is still
# outstanding (Table 1, which was given the wrong input last time).
#
#   sbatch finish_751_sbatch.sh              # figures + Table 1
#   RERUN_ALL=1 sbatch finish_751_sbatch.sh  # also redo res751, homoplasy, attribution
#
# NOTE on 'set -e': deliberately NOT used. Every step goes through run(), which
# reports a failure and continues, so one bad flag does not discard the rest of
# the pass. 'set -e' would also abort on harmless things such as a grep that
# matches nothing or a pipeline closed early by 'head'.

set -uo pipefail

module load Mamba/23.11.0-0
source activate figs

cd /scratch/ma95362/Eth_dataset_763/analysis || exit 1
PRIM=cluster_audit_751_tree/c751_tree_clusters.csv
SUMM756=eth756_res/eth756.txt
SUMM=eth751.txt
VARS=eth756_res/variants_long_756.tsv
WIDE=eth756_res/eth756.variants.txt
RERUN_ALL=${RERUN_ALL:-0}
mkdir -p figures_751 res_751

step () { echo; echo "======== $* ========"; }
run  () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?), continuing"; }

step "0  environment"
echo "  python : $(command -v python3)"
python3 -c "import sys, matplotlib, numpy; \
print('  version:', sys.version.split()[0]); \
print('  mpl    :', matplotlib.__version__); \
print('  numpy  :', numpy.__version__)" || {
    echo "  matplotlib missing in env 'figs'. Create it on a LOGIN node:"
    echo "    mamba create -y -n figs -c conda-forge python=3.11 matplotlib numpy"
    exit 1; }

[ -s "$SUMM" ] || {
    echo "  rebuilding $SUMM"
    head -1 "$SUMM756" > "$SUMM"
    grep -vFf exclude_751.txt "$SUMM756" | tail -n +2 >> "$SUMM"
}
echo "  $SUMM : $(( $(wc -l < "$SUMM") - 1 )) isolates"

# -------------------------------------------------------------- Table 1
# Last run passed mutation_frequencies_756.tsv, which has no 'sample' column.
# table1_756.py reads a tb-profiler collate summary -- that is eth751.txt.
step "1  Table 1 (correct input this time)"
run python3 table1_756.py "$SUMM"

# ------------------------------------------------------------- optional
if [ "$RERUN_ALL" = "1" ]; then
    step "R1 res751"
    rm -rf res_751/res751_out
    run python3 res756.py --summary "$SUMM" --wide "$WIDE" --out res_751/res751_out

    step "R2 homoplasy, annotated"
    RESBED=../ref/h37rv_res_derived.bed
    [ -s "$RESBED" ] || RESBED=../ref/h37rv_resistance.bed
    run python3 homoplasy.py --tree tree_751.treefile --aln core_751.aln \
        --positions core_751.aln.positions.txt --res-bed "$RESBED" \
        --exclude Reference --out res_751/homoplasy_751_annot.csv

    step "R3 polyphyly_attribution"
    run python3 polyphyly_attribution.py --clusters "$PRIM" \
        --tree tree_751.treefile --dist dist_751.tsv --summary "$SUMM" \
        --clones clones/clone_groups.tsv --threshold 10 --linkage complete
fi

# -------------------------------------------------------------- figures
step "2  Figure 2 — all isolates"
run python3 mtb_figures.py --figure 2 --tree tree_751.treefile \
    --summary "$SUMM" --provenance provenance_751.csv --min-purity 0.6 \
    --out figures_751/Figure2.pdf

step "3  Figure 9 — clustered isolates with cluster IDs"
run python3 mtb_figures.py --figure 9 --tree tree_751.treefile \
    --summary "$SUMM" --clusters "$PRIM" --provenance provenance_751.csv \
    --threshold 10 --linkage complete --keep-intruders \
    --width 16 --label-size 3.6 --label-limit 450 \
    --cluster-table figures_751/cluster_table_751.csv \
    --out figures_751/Figure9.pdf

step "4  Figure 10 — resistance mutations in tree order"
run python3 mtb_figures.py --figure 10 --tree tree_751.treefile \
    --summary "$SUMM" --variants "$VARS" --flip-tree \
    --out figures_751/Figure10.pdf

step "done"
ls -la figures_751/