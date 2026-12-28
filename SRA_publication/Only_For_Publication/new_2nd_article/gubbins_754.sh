#!/bin/bash
#SBATCH --job-name=eth754-gubbins
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/ma95362/new_eth763/snippy754/logs/gubbins754.%j.out
#SBATCH --error=/scratch/ma95362/new_eth763/snippy754/logs/gubbins754.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Recombination-filtering sensitivity analysis (Reviewer 1, comment 9).
#
# This is snippy754.sh with ONE line removed: --skip_recombination. Bactopia
# then runs Gubbins as it does by default, which is what the first manuscript
# used. Everything else -- reference, mask, mask character, resources,
# profile -- is byte-identical, so the only difference between this run and
# the primary analysis is the recombination filter.
#
# NXF_WORK is unchanged, so -resume reuses the cached per-sample SNIPPY_RUN
# results: only snippy-core, Gubbins and IQ-TREE re-run.
#
# --outdir is also unchanged. Bactopia writes each run into its own
# bactopia-runs/snippy-<timestamp>/ directory, so the primary results in
# snippy-20261224-112337 are not touched.
#
set -uo pipefail

module load Mamba/23.11.0-0
source activate bactopia4

REF=/scratch/ma95362/ref/H37Rv_NC_000962.3.gbk
MASK=/scratch/ma95362/ref/h37rv_mask.bed
IN=/scratch/ma95362/new_eth763
OUT=/scratch/ma95362/new_eth763/snippy754
CFG=/scratch/ma95362/ref/sapelo2.config

mkdir -p "$OUT/logs"
cd "$OUT" || exit 1

export NXF_WORK="$OUT/work"
export NXF_HOME="$OUT/.nextflow_home"
export NXF_OPTS='-Xms1g -Xmx4g'

# ---- preflight: fail loudly rather than 755 jobs later -------------------
die () { echo "PREFLIGHT FAILED: $*" >&2; exit 1; }
[ -s "$REF" ]  || die "reference missing: $REF"
[ -s "$MASK" ] || die "mask missing: $MASK"
[ -d "$IN" ]   || die "bactopia results missing: $IN"
# bactopia 4.1.0 ships no slurm profile; the executor comes from this file
[ -s "$CFG" ]  || die "nextflow config missing: $CFG"
[ -d "$NXF_WORK" ] || die "work directory missing: $NXF_WORK -- without it every
       sample re-runs from scratch instead of resuming"

V=~/.bactopia/conda/bioconda--bactopia-variants-1.0.4-bioconda--htslib-1.14
REFCTG=$(PATH=$V/bin:$PATH perl "$V/bin/any2fasta" "$REF" 2>/dev/null \
         | awk '/^>/{sub(/^>/,""); print $1; exit}')
MASKCTG=$(cut -f1 "$MASK" | sort -u)
echo "reference contig : '$REFCTG'"
echo "mask contig(s)   : '$MASKCTG'"
[ "$REFCTG" = "$MASKCTG" ] || die "contig mismatch -- snippy-core would mask nothing"

N_IN=$(ls -d "$IN"/*/main/qc 2>/dev/null | wc -l)
echo "samples with bactopia qc output: $N_IN"
[ "$N_IN" -gt 0 ] || die "no bactopia sample directories found under $IN"

# record which run directories exist now, so the new one is identifiable after
echo "--- bactopia-runs present before launch ---"
ls -1 "$OUT/full/bactopia-runs" 2>/dev/null

echo; echo "======== launching (recombination filtering ON) ========"; date

bactopia \
  --wf snippy \
  --bactopia "$IN" \
  --reference "$REF" \
  --snippy_core_mask "$MASK" \
  --snippy_core_mask_char N \
  --max_cpus 8 \
  --max_memory 32.GB \
  --max_time 12.h \
  -c "$CFG" \
  -resume \
  --outdir "$OUT/full"
RC=$?

echo; echo "======== finished rc=$RC ========"; date

# ---- what came out -------------------------------------------------------
echo; echo "--- bactopia-runs present after ---"
ls -1rt "$OUT/full/bactopia-runs" 2>/dev/null
NEWDIR=$(ls -1dt "$OUT/full/bactopia-runs"/snippy-* 2>/dev/null | head -1)
echo "newest run directory: $NEWDIR"
echo; echo "--- files in it ---"
ls -la "$NEWDIR" 2>/dev/null

# Gubbins output confirms the filter actually ran
echo; echo "--- recombination-filtered products ---"
find "$NEWDIR" -maxdepth 2 \( -name '*FINAL*' -o -name '*gubbins*' \
     -o -name '*recombination*' \) 2>/dev/null | head

ALN=$(find "$NEWDIR" -maxdepth 2 -name 'core-snp.full*.aln*' 2>/dev/null | head -1)
if [ -n "$ALN" ]; then
  echo; echo "--- alignment: $ALN ---"
  case "$ALN" in
    *.gz) zcat "$ALN" | grep -c '^>' ;;
    *)         grep -c '^>' "$ALN" ;;
  esac
fi
exit $RC