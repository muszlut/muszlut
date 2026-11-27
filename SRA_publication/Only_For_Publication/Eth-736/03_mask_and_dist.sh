#!/bin/bash
#SBATCH --job-name=Eth763_core
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/snippy_run/logs/core.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/snippy_run/logs/core.%j.err

# Builds THREE core alignments from the same per-sample snippy calls, so each masking
# decision can be attributed:
#   A unmasked                      -- baseline
#   B repetitive-masked             -- the comparison against the Gubbins-filtered run
#   C repetitive + resistance       -- the convergent-evolution sensitivity analysis
# and a snp-dists matrix for each. Same inputs, same core definition, one variable.

set -euo pipefail

module load Mamba/23.11.0-0
source activate bactopia4
export PYTHONNOUSERSITE=1

BASE="/scratch/ma95362/Eth_dataset_763"
SNIPPY_OUT="${BASE}/snippy_run/results"
CORE_DIR="${BASE}/snippy_run/core"
REF="/scratch/ma95362/gbk/ncbi_dataset/data/GCF_000195955.2/genomic.gbk"                      # H37Rv GenBank (NCBI datasets)
MASK="${BASE}/ref/h37rv_mask.bed"
RESBED="${BASE}/ref/h37rv_resistance.bed"

mkdir -p "$CORE_DIR"
cd "$CORE_DIR"

for t in snippy-core snp-dists; do
    command -v "$t" >/dev/null || { echo "ERROR: $t not on PATH."; \
        echo "Activate an env that provides snippy 4.6.0 and snp-dists 0.8.2, or set"; \
        echo "SNIPPY_ENV and re-submit."; exit 1; }
done
for f in "$REF" "$MASK"; do
    [[ -s "$f" ]] || { echo "ERROR: missing: $f"; exit 1; }
done

# ---- discover the per-sample snippy directories -------------------------------
mapfile -t DIRS < <(find "$SNIPPY_OUT" -mindepth 1 -maxdepth 3 -type d \
    -exec test -e '{}/snps.aligned.fa' \; -print | sort)
if [[ ${#DIRS[@]} -eq 0 ]]; then
    mapfile -t DIRS < <(find "$SNIPPY_OUT" -mindepth 1 -maxdepth 3 -type d \
        -exec test -e '{}/snps.vcf' \; -print | sort)
fi
echo "per-sample snippy directories found: ${#DIRS[@]}   (expected 763)"
[[ ${#DIRS[@]} -ge 2 ]] || { echo "ERROR: need >=2 snippy dirs; check SNIPPY_OUT=$SNIPPY_OUT"; exit 1; }
printf '%s\n' "${DIRS[@]}" > "${CORE_DIR}/snippy_dirs.txt"

# ---- seqid cross-check: a mask whose contig name does not match the reference -------
# silently masks NOTHING and snippy-core reports no error. Catch it here.
BED_ID=$(awk 'NF{print $1; exit}' "$MASK")
REF_ID=$(awk '/^VERSION/{print $2; exit}' "$REF")
[[ -n "$REF_ID" ]] || REF_ID=$(awk '/^LOCUS/{print $2; exit}' "$REF")
echo "mask contig id      : ${BED_ID}"
echo "reference contig id : ${REF_ID}"
if [[ "$BED_ID" != "$REF_ID" ]]; then
    echo "ERROR: mask BED contig '${BED_ID}' != reference contig '${REF_ID}'."
    echo "       Rebuild the mask from the SAME file used as --ref:"
    echo "         python3 02_build_mask.py --gbk ${REF} --out-mask ${MASK} \\"
    echo "             --out-resistance-bed ${RESBED} --report ref/mask_report.tsv"
    exit 1
fi
# and against what snippy actually wrote, which is the name that must match
FIRST_ALN="${DIRS[0]}/snps.aligned.fa"
if [[ -s "$FIRST_ALN" ]]; then
    ALN_ID=$(awk '/^>/{print substr($1,2); exit}' "$FIRST_ALN")
    echo "snippy contig id    : ${ALN_ID}"
    if [[ "$ALN_ID" != "$BED_ID" ]]; then
        echo "ERROR: snippy named the reference contig '${ALN_ID}' but the mask says '${BED_ID}'."
        echo "       The mask would be silently ignored, so stopping here."
        echo
        echo "       This is expected when snippy takes the name from the GenBank LOCUS line"
        echo "       rather than VERSION. The reference is a single contig, so only the label"
        echo "       differs and relabelling the BEDs is safe:"
        echo
        echo "         cd $(dirname "$MASK")"
        echo "         for b in $(basename "$MASK") $(basename "$RESBED"); do"
        echo "             [[ -s \"\$b\" ]] || continue"
        echo "             cp \"\$b\" \"\$b.bak\""
        echo "             awk -v id='${ALN_ID}' 'BEGIN{OFS=\"\\t\"}{\$1=id; print}' \"\$b.bak\" > \"\$b\""
        echo "         done"
        echo
        echo "       Then re-submit this script. Verify first:  cut -f1 $(basename "$MASK") | sort -u"
        exit 1
    fi
fi
echo "contig ids agree -- mask will apply"
echo

# ---- A: unmasked --------------------------------------------------------------
echo "=== A: unmasked core ==="
snippy-core --ref "$REF" --prefix coreA_unmasked "${DIRS[@]}"

# ---- B: repetitive mask -------------------------------------------------------
echo "=== B: repetitive-masked core ==="
snippy-core --ref "$REF" --mask "$MASK" --mask-char X --prefix coreB_masked "${DIRS[@]}"

# ---- C: repetitive + resistance ----------------------------------------------
if [[ -s "$RESBED" ]]; then
    cat "$MASK" "$RESBED" | sort -k1,1 -k2,2n > combined_mask.bed
    echo "=== C: repetitive + resistance-masked core ==="
    snippy-core --ref "$REF" --mask combined_mask.bed --mask-char X --prefix coreC_masked_res "${DIRS[@]}"
else
    echo "NOTE: $RESBED absent -- skipping analysis C"
fi

# ---- distances ----------------------------------------------------------------
for p in coreA_unmasked coreB_masked coreC_masked_res; do
    [[ -s "${p}.aln" ]] || continue
    echo "=== snp-dists: ${p} ==="
    snp-dists -q    "${p}.aln" > "${p}.snp_dists.tsv"
    snp-dists -q -m "${p}.aln" > "${p}.snp_dists.molten.tsv" 2>/dev/null || true
    echo "   sites in alignment: $(awk 'NR==2{print length($0)}' "${p}.aln")"
done

echo "=========================================="
echo "Outputs in $CORE_DIR"
ls -1 core*.{aln,txt,snp_dists.tsv} 2>/dev/null || true
echo
echo "NEXT:"
echo "  python3 04_summarise_snippy.py --core-dir $CORE_DIR \\"
echo "      --provenance provenance_763_v3.csv --outdir ${BASE}/snippy_run/summary"
echo "then re-run snp_cluster_audit.py on coreB_masked.snp_dists.tsv and compare with"
echo "the Gubbins-filtered matrix."
echo "=========================================="