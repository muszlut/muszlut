#!/bin/bash
#SBATCH --job-name=eth754-snippy
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=72:00:00
#SBATCH --output=/scratch/ma95362/snippy754/logs/snippy754.%j.out
#SBATCH --error=/scratch/ma95362/snippy754/logs/snippy754.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Stage 4: snippy + snippy-core over the 754 bactopia results in new_eth763.
#
#   PILOT=1 sbatch snippy754.sh     # one sample, ~15 min, proves the contig name
#   sbatch snippy754.sh             # all 754
#
# This job is only the Nextflow DRIVER. It asks for 2 cores because Nextflow
# itself does nothing heavy -- it submits one child job per sample to the batch
# partition and waits. Hence the long walltime and small footprint.
#
# If Sapelo2 forbids job submission from compute nodes, the driver cannot spawn
# children. Run it on a login node inside tmux instead:
#   tmux new -s snippy; bash snippy754.sh; Ctrl-b d
#
# TWO DELIBERATE DEPARTURES FROM THE PREVIOUS RUN -- both reversible here:
#
#  1. --snippy_core_mask_char N   (bactopia default is X)
#     X is not an IUPAC nucleotide. snp-dists and IQ-TREE read N as missing;
#     X is either rejected or silently treated as a mismatch, which would
#     inflate every pairwise distance involving a masked site.
#
#  2. --skip_recombination        (bactopia runs Gubbins by default)
#     M. tuberculosis is clonal; homologous recombination is negligible. The
#     previous core was core-snp.full.FINAL.aln.gz, i.e. post-Gubbins, so
#     recombination filtering WAS applied before. Gubbins removes clustered
#     SNPs as putative recombination, and in a clonal organism those clusters
#     are real variation -- in a transmission study that is exactly the signal
#     the clustering depends on. To restore the old behaviour, delete the
#     --skip_recombination line and expect a different alignment.
#
set -uo pipefail

module load Mamba/23.11.0-0
source activate bactopia4

REF=/scratch/ma95362/ref/H37Rv_NC_000962.3.gbk
MASK=/scratch/ma95362/ref/h37rv_mask.bed
IN=/scratch/ma95362/new_eth763
OUT=/scratch/ma95362/new_eth763/snippy754
PILOT=${PILOT:-0}

mkdir -p "$OUT/logs"
cd "$OUT" || exit 1

# Nextflow scratch and cache stay out of $HOME, which has a 200 GB cap
export NXF_WORK="$OUT/work"
export NXF_HOME="$OUT/.nextflow_home"
export NXF_OPTS='-Xms1g -Xmx4g'

# ---- preflight: fail loudly rather than 755 jobs later -------------------
die () { echo "PREFLIGHT FAILED: $*" >&2; exit 1; }
[ -s "$REF" ]  || die "reference missing: $REF"
[ -s "$MASK" ] || die "mask missing: $MASK"
[ -d "$IN" ]   || die "bactopia results missing: $IN"

# the contig name in the mask must equal the one any2fasta derives from LOCUS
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

# ---- sample selection ---------------------------------------------------
ARGS=()
if [ "$PILOT" = "1" ]; then
  ls -d "$IN"/*/main/qc | head -1 | awk -F/ '{print $(NF-2)}' > pilot.txt
  echo "PILOT sample: $(cat pilot.txt)"
  ARGS+=(--include "$OUT/pilot.txt" --outdir "$OUT/pilot")
else
  ARGS+=(--outdir "$OUT/full")
fi

echo; echo "======== launching ========"; date

bactopia \
  --wf snippy \
  --bactopia "$IN" \
  --reference "$REF" \
  --snippy_core_mask "$MASK" \
  --snippy_core_mask_char N \
  --skip_recombination \
  --max_cpus 8 \
  --max_memory 32.GB \
  --max_time 12.h \
  -profile slurm \
  -resume \
  "${ARGS[@]}"
RC=$?

echo; echo "======== finished rc=$RC ========"; date

# ---- what came out ------------------------------------------------------
TARGET=$([ "$PILOT" = "1" ] && echo "$OUT/pilot" || echo "$OUT/full")
echo; echo "--- per-sample directories retained ---"
ls -d "$TARGET"/*/ 2>/dev/null | wc -l
echo "--- alignments produced ---"
find "$TARGET" -maxdepth 3 -name 'core-snp*' -o -maxdepth 3 -name '*.aln*' 2>/dev/null | head

ALN=$(find "$TARGET" -maxdepth 3 -name 'core-snp.full.aln*' 2>/dev/null | head -1)
if [ -n "$ALN" ]; then
  echo; echo "--- contig/sample names as written ---"
  case "$ALN" in
    *.gz) zcat "$ALN" | grep -m3 '^>' ;;
    *)         grep -m3 '^>' "$ALN" ;;
  esac
  echo "--- masking actually applied? N count in first record ---"
  case "$ALN" in
    *.gz) zcat "$ALN" ;;
    *)    cat  "$ALN" ;;
  esac | awk '/^>/{n++; if(n==2) exit; next} n==1{t+=gsub(/N/,"N")} END{print "N bases:", t+0}'
fi
exit $RC