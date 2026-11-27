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

# ---- resolve snippy-core and snp-dists -------------------------------------------
# Bactopia runs everything inside Singularity containers, so the host conda env has
# neither tool. Reuse the SAME images Bactopia already pulled: identical versions to the
# run that produced these calls, and nothing to install. Falls back to PATH if the tools
# happen to be available, and to an explicit override if you point at your own images.
CACHE="${NXF_SINGULARITY_CACHEDIR:-/scratch/ma95362/singularity_cache}"
SING=""
for c in singularity apptainer; do command -v "$c" >/dev/null && { SING="$c"; break; }; done
# bind only paths that exist; binding a missing path makes singularity fail outright
BINDS=()
for d in /scratch /work /lustre "$HOME"; do [[ -d "$d" ]] && BINDS+=(-B "$d"); done

find_img () {   # $1 = case-insensitive name fragment
    find "$CACHE" -maxdepth 2 \( -iname "*$1*.img" -o -iname "*$1*.sif" \) 2>/dev/null \
        | sort | tail -1
}

resolve () {    # $1 = executable, $2 = image fragment, $3 = name of the array to fill
    local exe="$1" frag="$2" arr="$3" img=""
    if command -v "$exe" >/dev/null; then
        eval "$arr=( \"$exe\" )"
        echo "  $exe -> host PATH ($(command -v "$exe"))"
        return 0
    fi
    [[ -n "$SING" ]] || { echo "  $exe -> NOT FOUND (no singularity/apptainer either)"; return 1; }
    img=$(find_img "$frag")
    [[ -n "$img" ]] || { echo "  $exe -> NOT FOUND (no *$frag* image in $CACHE)"; return 1; }
    eval "$arr=( \"$SING\" exec ${BINDS[*]} \"$img\" \"$exe\" )"
    echo "  $exe -> $SING exec $(basename "$img")"
    return 0
}

echo "resolving tools (binds: ${BINDS[*]:-none})"
resolve snippy-core snippy   SNIPPY_CORE || MISSING=1
# snp-dists may have its own image, or ship inside the snippy container
resolve snp-dists  snp-dists SNPDISTS || resolve snp-dists snippy SNPDISTS || MISSING=1
if [[ "${MISSING:-0}" == "1" ]]; then
    echo
    echo "ERROR: could not resolve snippy-core and/or snp-dists."
    echo "       Images searched in: $CACHE"
    ls -1 "$CACHE" 2>/dev/null | head -20
    echo
    echo "       Options:"
    echo "       1) point at the cache explicitly:"
    echo "            sbatch --export=ALL,NXF_SINGULARITY_CACHEDIR=/path/to/cache 03_mask_and_dist.sh"
    echo "       2) or build a small env once on the login node:"
    echo "            mamba create -y -n snippy -c conda-forge -c bioconda snippy snp-dists"
    echo "          then change 'source activate bactopia4' near the top to 'source activate snippy'."
    echo "          NOTE: this may resolve a different snippy version than the run used --"
    echo "          record whichever version you end up with for the Methods section."
    exit 1
fi

# Record the versions: the manuscript has to state them, and they must match the run.
echo
echo "versions:"
"${SNIPPY_CORE[@]}" --version 2>&1 | head -2 | sed 's/^/  /' || true
"${SNPDISTS[@]}"    -v        2>&1 | head -2 | sed 's/^/  /' || true
echo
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
EXPECT="${EXPECT_SAMPLES:-763}"
echo "per-sample snippy directories found: ${#DIRS[@]}   (expected ${EXPECT})"
[[ ${#DIRS[@]} -ge 2 ]] || { echo "ERROR: need >=2 snippy dirs; check SNIPPY_OUT=$SNIPPY_OUT"; exit 1; }

# A core alignment built from a PARTIAL set looks completely normal and is completely
# wrong: the core shrinks to whatever those isolates share, every distance changes, and
# nothing downstream can tell. So refuse unless the count is exact.
if [[ ${#DIRS[@]} -ne "$EXPECT" ]]; then
    echo
    echo "ERROR: expected ${EXPECT} isolates but found ${#DIRS[@]}."
    echo "       If 01_run_snippy.sh (or the array job) is still running, WAIT -- a core"
    echo "       alignment from a partial set is silently wrong, not merely incomplete."
    echo
    echo "       Check progress:"
    echo "         squeue --me"
    echo "         find \"$SNIPPY_OUT\" -mindepth 1 -maxdepth 3 -type d \\"
    echo "             -exec test -e '{}/snps.aligned.fa' \\; -print | wc -l"
    echo
    echo "       If the difference is deliberate (e.g. you dropped isolates on purpose),"
    echo "       re-submit with the expected count set explicitly:"
    echo "         sbatch --export=ALL,EXPECT_SAMPLES=${#DIRS[@]} 03_mask_and_dist.sh"
    exit 1
fi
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
"${SNIPPY_CORE[@]}" --ref "$REF" --prefix coreA_unmasked "${DIRS[@]}"

# ---- B: repetitive mask -------------------------------------------------------
echo "=== B: repetitive-masked core ==="
"${SNIPPY_CORE[@]}" --ref "$REF" --mask "$MASK" --mask-char X \
    --prefix coreB_masked "${DIRS[@]}"

# ---- C: repetitive + resistance ----------------------------------------------
if [[ -s "$RESBED" ]]; then
    cat "$MASK" "$RESBED" | sort -k1,1 -k2,2n > combined_mask.bed
    echo "=== C: repetitive + resistance-masked core ==="
    "${SNIPPY_CORE[@]}" --ref "$REF" --mask combined_mask.bed --mask-char X \
        --prefix coreC_masked_res "${DIRS[@]}"
else
    echo "NOTE: $RESBED absent -- skipping analysis C"
fi

# ---- distances ----------------------------------------------------------------
for p in coreA_unmasked coreB_masked coreC_masked_res; do
    [[ -s "${p}.aln" ]] || continue
    echo "=== snp-dists: ${p} ==="
    "${SNPDISTS[@]}" -q    "${p}.aln" > "${p}.snp_dists.tsv"
    "${SNPDISTS[@]}" -q -m "${p}.aln" > "${p}.snp_dists.molten.tsv" 2>/dev/null || true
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