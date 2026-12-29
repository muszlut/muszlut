#!/bin/bash
#SBATCH --job-name=eth754-maskdist
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/ma95362/new_eth763/snippy754/logs/maskdist.%j.out
#SBATCH --error=/scratch/ma95362/new_eth763/snippy754/logs/maskdist.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu
#
# Recovers the one output lost when IQ-TREE took the pipeline down: the
# pairwise SNP distance matrix of the Gubbins-masked alignment.
#
# This is GUBBINS:SNPDISTS:SNPDISTS_MODULE, run by hand with the same binary
# and the same argument bactopia staged for it
# (work/31/349afb230074c0c78de7c60978a9bf/.command.sh).
#
# NO module load, NO conda activate. A batch job does not source .bashrc, so
# the `conda` shell function does not exist there, and lmod was unavailable on
# the assigned node. snp-dists is a compiled binary inside the environment, so
# it is called by absolute path with the environment's lib on the loader path.
# snp-dists is deterministic: -j changes wall time, not the matrix.
#
set -uo pipefail

RUN=/scratch/ma95362/new_eth763/snippy754/full/bactopia-runs/snippy-20261228-065818
ENV=/home/ma95362/.bactopia/conda/bioconda--snp-dists-1.2.0
SD="$ENV/bin/snp-dists"
ALN="$RUN/core-snp.masked.aln.gz"
OUT="$RUN/core-snp.masked.distance.tsv"
STATS="$RUN/gubbins/core-snp.per_branch_statistics.csv"

die () { echo "PREFLIGHT FAILED: $*" >&2; exit 1; }
[ -s "$ALN" ] || die "masked alignment missing: $ALN"
[ -x "$SD" ]  || die "snp-dists binary not executable: $SD"
[ -s "$RUN/core-snp.distance.tsv" ] || die "primary matrix missing in the same run dir"
if [ -s "$OUT" ]; then
  echo "NOTE: $OUT already exists ($(wc -l < "$OUT") lines). Moving it aside."
  mv "$OUT" "$OUT.$(date +%Y%m%d-%H%M%S).bak"
fi

export LD_LIBRARY_PATH="$ENV/lib:${LD_LIBRARY_PATH:-}"
echo "snp-dists: $("$SD" -v 2>&1)" || die "snp-dists will not run -- check LD_LIBRARY_PATH"
echo "alignment: $ALN"
echo "threads  : 1 (single-threaded by design -- see note below)"
date

cd "$RUN" || exit 1
# SINGLE-THREADED, exactly as bactopia staged it. Parallel output was tried on
# 2026-12-29 (job 51580561) and produced a structurally corrupt matrix:
# interleaved writes concatenated sample labels and left some rows without one.
# The distance computation is deterministic; the output serialisation is not.
"$SD" core-snp.masked.aln.gz > "$OUT" 2> "$OUT.log" || die "snp-dists failed"
cat "$OUT.log"
date

# ---- verify the matrix is complete and comparable to the primary ----------
PRIM="$RUN/core-snp.distance.tsv"
WANT=$(head -1 "$PRIM" | awk -F'\t' '{print NF}')
echo
echo "expected field count per row (from the primary matrix): $WANT"

awk -F'\t' -v want="$WANT" '
  NF != want { bad++; if (bad <= 5) printf "  row %d has %d fields\n", NR, NF }
  END { printf "rows with wrong field count : %d of %d\n", bad+0, NR }
' "$OUT"

awk -F'\t' '$1 == "" { bad++ }
  END { printf "rows with an empty label    : %d\n", bad+0 }' "$OUT"

awk -F'\t' 'NR > 1 { if ($(NR) != 0) { bad++; if (bad <= 3) printf "  row %d: diagonal = %s\n", NR, $(NR) } }
  END { printf "non-zero diagonal entries   : %d\n", bad+0 }' "$OUT"

if diff <(tail -n +2 "$OUT" | cut -f1) <(tail -n +2 "$PRIM" | cut -f1) >/dev/null; then
  echo "sample labels               : identical to the primary, same order"
elif diff <(tail -n +2 "$OUT" | cut -f1 | sort) <(tail -n +2 "$PRIM" | cut -f1 | sort) >/dev/null; then
  echo "sample labels               : same SET as the primary, DIFFERENT order"
  echo "  (the comparison must key by label, not position)"
else
  echo "*** WARNING: sample label set differs from the primary matrix ***"
fi

# ---- what Gubbins actually removed (awk: python3 is not guaranteed here) --
echo
echo "--- recombination summary ---"
if [ -s "$STATS" ]; then
  echo "header: $(head -1 "$STATS")"
  awk -F'\t' '
    NR==1 {
      for (i=1; i<=NF; i++) {
        h=$i; gsub(/^[ \t"]+|[ \t"]+$/, "", h)
        if (h ~ /Inside Recombination/)  ci=i
        if (h ~ /Outside Recombination/) co=i
        if (h ~ /Recombination Blocks/)  cb=i
        if (h ~ /^Bases in Recombinations/) cx=i
      }
      next
    }
    { n++
      if (ci) si += $ci
      if (co) so += $co
      if (cb) nb += $cb
      if (cx) bx += $cx }
    END {
      printf "branches analysed       : %d\n", n
      if (cb) printf "recombination blocks    : %d\n", nb
      if (cx) printf "bases in recombinations : %d\n", bx
      if (ci && co && so > 0)
        printf "SNPs inside / outside   : %d / %d   r/m = %.4f\n", si, so, si/so
      else if (ci && co)
        printf "SNPs inside / outside   : %d / %d\n", si, so
      if (!ci) print "(could not locate the inside/outside SNP columns -- send me the header)"
    }' "$STATS"
else
  echo "per_branch_statistics.csv not found at $STATS"
fi
echo
echo "DONE: $OUT"