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
# Rebuild the ETH analysis at N = 751, dropping the five isolates that meet
# the allele-dropout exclusion criterion.
#
#   sbatch rebuild_751.sh
#
# Steps 1-5 run unattended (iqtree is the long pole). The downstream scripts
# are printed at the end rather than run, because their flags differ per run.

set -euo pipefail

ANALYSIS=/scratch/ma95362/Eth_dataset_763/analysis
REF_MASK=../ref/h37rv_mask.bed
SRC_ALN=core-snp.full.final.aln.gz
PHYLO_ENV=phylo

cd "$ANALYSIS"
echo "=== ETH-751 rebuild :: $(date) :: $(hostname) ==="

# ---------------------------------------------------------------- 0. inputs
cat > exclude_751.txt <<'LIST'
SRR26800470
P97.
SRR27332342
SRR29318487
P46
LIST
echo "[0] excluding $(grep -cv '^#' exclude_751.txt) isolates:"
sed 's/^/      /' exclude_751.txt

for f in "$SRC_ALN" "$REF_MASK" provenance_756.csv filter_aln.py \
         strict_core_dist.py core_aln_from_callable.py snp_cluster_audit.py; do
    [ -e "$f" ] || { echo "MISSING INPUT: $f" >&2; exit 1; }
done

# ------------------------------------------------- 1. filter the alignment
echo; echo "[1] filtering the alignment  :: $(date +%H:%M:%S)"
python3 filter_aln.py --aln "$SRC_ALN" --drop exclude_751.txt \
        --out core-snp.full.751.aln.gz

# --------------------------------------------------- 2. distance matrix
echo; echo "[2] strict_core_dist         :: $(date +%H:%M:%S)"
python3 strict_core_dist.py --aln core-snp.full.751.aln.gz --mask "$REF_MASK" \
        --max-missing 0.99 --min-frac 0.99 \
        --out dist_751.tsv --report report_751.txt

# --------------------------------------------------- 3. core SNP alignment
echo; echo "[3] core_aln_from_callable   :: $(date +%H:%M:%S)"
python3 core_aln_from_callable.py --aln core-snp.full.751.aln.gz \
        --mask "$REF_MASK" --min-frac 0.99 --max-missing 0.99 \
        --out core_751.aln
echo "    SNP positions: $(wc -l < core_751.aln.positions.txt)"
echo "    fconst       : $(cat core_751.aln.fconst)"

# --------------------------------------------------------------- 4. iqtree
# Reuse the exact 756 invocation, rewritten for 751, so the model and support
# settings cannot silently drift between the two runs.
echo; echo "[4] iqtree                   :: $(date +%H:%M:%S)"
IQ_CMD=$(grep -m1 '^Command:' tree_756.log | sed 's/^Command: *//' || true)
if [ -z "$IQ_CMD" ]; then
    echo "    could not read the 756 command from tree_756.log; using default" >&2
    IQ_CMD="iqtree -s core_756.aln -fconst $(cat core_756.aln.fconst) -m MFP -B 1000 -alrt 1000 -T AUTO --prefix tree_756"
fi
echo "    756 command: $IQ_CMD"
IQ_CMD=${IQ_CMD//core_756.aln/core_751.aln}
IQ_CMD=${IQ_CMD//tree_756/tree_751}
IQ_CMD=$(echo "$IQ_CMD" | sed "s/-fconst [0-9,]*/-fconst $(cat core_751.aln.fconst)/")
IQ_CMD=$(echo "$IQ_CMD" | sed "s/-T AUTO/-T ${SLURM_CPUS_PER_TASK:-16}/")
echo "    751 command: $IQ_CMD"

set +u; source activate "$PHYLO_ENV"; set -u
eval "$IQ_CMD"
set +u; conda deactivate; set -u
[ -s tree_751.treefile ] || { echo "iqtree produced no treefile" >&2; exit 1; }

# ------------------------------------------------------- 5. cluster audit
echo; echo "[5] snp_cluster_audit        :: $(date +%H:%M:%S)"
python3 snp_cluster_audit.py --dist dist_751.tsv --tree tree_751.treefile \
        --metadata provenance_756.csv --id-col sample --group-col bioproject \
        --thresholds 2 5 10 12 --op le \
        --outdir cluster_audit_751_tree --label c751_tree

# ------------------------------------------------------------- 6. summary
echo; echo "=== done :: $(date) ==="
python3 - <<'PY'
import csv, glob
f = sorted(glob.glob('cluster_audit_751_tree/*_clusters.csv'))
if not f:
    print('no cluster table written'); raise SystemExit
rows = [r for r in csv.DictReader(open(f[0]))
        if str(r.get('threshold')) == '10' and r.get('linkage') == 'complete']
exact = sum(1 for r in rows
            if str(r.get('is_clade','')).lower() in ('true','1','yes'))
print(f'  10 SNP complete linkage: {len(rows)} clusters, '
      f'{exact} exact clades ({100*exact/len(rows):.1f}%), '
      f'{len(rows)-exact} not exact')
PY

cat <<'NEXT'

--- run these interactively once the above looks right ---
  python3 homoplasy.py            ... --tree tree_751.treefile
  python3 clone_clades.py         ... --exclude Reference
  python3 res756.py               ... (at 751)
  python3 table1_756.py           ... (at 751)
  python3 polyphyly_attribution.py --clusters cluster_audit_751_tree/c751_tree_clusters.csv \
          --tree tree_751.treefile --dist dist_751.tsv --summary \
          --clones clones/clone_groups.tsv --threshold 10 --linkage complete
  python3 dropout_sweep.py        --dist dist_751.tsv --iterate
  python3 make_supp_clusters.py   --clusters cluster_audit_751_tree/c751_tree_clusters.csv \
          --tree tree_751.treefile --clones clones/clone_groups.tsv \
          --meta provenance_751.csv --out Additional_file_S5_cluster_membership.xlsx
NEXT