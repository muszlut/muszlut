#!/bin/bash
#SBATCH --job-name=eth751-finish
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751c.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/bactopia_run/logs/finish_751c.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
# Fixes and reruns after finish_751b. Non-fatal throughout.
#   bash finish_751c.sh 2>&1 | tee finish_751c.log

cd /scratch/ma95362/Eth_dataset_763/analysis
PRIM=cluster_audit_751_tree/c751_tree_clusters.csv
SUMM756=eth756_res/eth756.txt
SUMM=eth751.txt
VARS=eth756_res/variants_long_756.tsv
WIDE=eth756_res/eth756.variants.txt
mkdir -p figures_751 res_751

step () { echo; echo "======== $* ========"; }
run  () { echo "+ $*"; "$@" || echo "  ^^ FAILED (rc=$?), continuing"; }

# ------------------------------------- 1. the cluster-id patch, precisely
step "1  patch polyphyly_attribution.py (line 225)"
python3 - <<'PY'
p = 'polyphyly_attribution.py'
s = open(p).read()
old = "r.get('cluster', '?')"
new = "r.get('cluster_id', r.get('cluster', '?'))"
if new in s:
    print('  already patched')
elif s.count(old) == 1:
    open(p, 'w').write(s.replace(old, new))
    print('  patched 1 occurrence')
else:
    print(f'  NOT patched: found {s.count(old)} occurrences of {old!r}')
PY

# ----------------------------------- 2. a summary filtered to the 751 set
step "2  build eth751.txt  (res756.py ran at N=756 last time)"
head -1 "$SUMM756" > "$SUMM"
grep -vFf exclude_751.txt "$SUMM756" | tail -n +2 >> "$SUMM"
echo "  $SUMM : $(( $(wc -l < $SUMM) - 1 )) isolates (expect 751)"

# ------------------------------------------------- 3. resistance, at 751
step "3  res751 on the filtered summary"
rm -rf res_751/res751_out
run python3 res756.py --summary "$SUMM" --wide "$WIDE" --out res_751/res751_out

step "3b locate the table res756 wrote, then Table 1"
T1=$(find res_751/res751_out -maxdepth 2 -name '*.tsv' 2>/dev/null | head -1)
echo "  candidate: ${T1:-none found}"
find res_751/res751_out -maxdepth 2 -type f 2>/dev/null | head -20
[ -n "$T1" ] && run python3 table1_756.py "$T1"

# ----------------------------- 4. homoplasy WITH the resistance annotation
step "4  resistance BED for homoplasy --res-bed"
ls -la ../ref/*.bed 2>/dev/null
RESBED=""
for c in ../ref/h37rv_res.bed ../ref/resistance.bed ../ref/res_loci.bed; do
    [ -f "$c" ] && { RESBED="$c"; break; }
done
if [ -z "$RESBED" ] && [ -f ../ref/h37rv_mask_plus_res.bed ] && [ -f ../ref/h37rv_mask.bed ]; then
    echo "  deriving res-only BED = mask_plus_res minus mask"
    python3 - <<'PY'
def load(p):
    out = []
    for ln in open(p):
        f = ln.split()
        if len(f) >= 3 and not ln.startswith(('#', 'track', 'browser')):
            out.append((f[0], int(f[1]), int(f[2])))
    return out
mask = load('../ref/h37rv_mask.bed')
both = load('../ref/h37rv_mask_plus_res.bed')
mk = {(c, s, e) for c, s, e in mask}
res = [r for r in both if r not in mk]
with open('../ref/h37rv_res_derived.bed', 'w') as fh:
    for c, s, e in sorted(res, key=lambda r: r[1]):
        fh.write(f'{c}\t{s}\t{e}\n')
print(f'  mask {len(mask)}, mask+res {len(both)}, res-only {len(res)}'
      f' -> ../ref/h37rv_res_derived.bed')
PY
    [ -s ../ref/h37rv_res_derived.bed ] && RESBED=../ref/h37rv_res_derived.bed
fi
echo "  using: ${RESBED:-NONE — in_resistance_locus will stay all False}"

step "4b homoplasy, annotated"
if [ -n "$RESBED" ]; then
    run python3 homoplasy.py --tree tree_751.treefile --aln core_751.aln \
        --positions core_751.aln.positions.txt --res-bed "$RESBED" \
        --exclude Reference --out res_751/homoplasy_751_annot.csv
else
    echo "  skipped"
fi

step "4c the 2,122,395-2,123,182 window: 4 homoplasic sites in 787 bp"
echo "  that density is a mapping-artefact signature, not convergence."
awk -F, 'NR==1 || ($1+0 >= 2121000 && $1+0 <= 2124500)' \
    res_751/homoplasy_751.csv 2>/dev/null | head -25
echo "  --- is that window already masked? ---"
awk '$2 < 2124500 && $3 > 2121000' ../ref/h37rv_mask.bed 2>/dev/null | head

# -------------------------------------------- 5. attribution, with real IDs
step "5  polyphyly_attribution, now with cluster IDs"
run python3 polyphyly_attribution.py --clusters "$PRIM" \
    --tree tree_751.treefile --dist dist_751.tsv --summary "$SUMM" \
    --clones clones/clone_groups.tsv --threshold 10 --linkage complete

# ------------------------------------------------------ 6. matplotlib
step "6  matplotlib"
python3 -c "import matplotlib; print('  base has matplotlib', matplotlib.__version__)" 2>/dev/null \
  || { echo "  base lacks matplotlib. Create an env once:"
       echo "    mamba create -y -n figs -c conda-forge python=3.11 matplotlib numpy"
       echo "  then rerun this script after: conda activate figs"; }

step "6b figures"
if python3 -c "import matplotlib" 2>/dev/null; then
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
else
    echo "  skipped until matplotlib is available"
fi

step "done"; ls -la figures_751/ res_751/