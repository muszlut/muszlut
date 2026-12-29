#!/bin/bash
#SBATCH --job-name=eth754-maskdist
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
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
echo "threads  : ${SLURM_CPUS_PER_TASK:-1}"
date

cd "$RUN" || exit 1
if ! "$SD" -j "${SLURM_CPUS_PER_TASK:-1}" core-snp.masked.aln.gz > "$OUT" 2> "$OUT.log"; then
  echo "-j rejected or run failed; retrying single-threaded as bactopia invoked it"
  cat "$OUT.log"
  "$SD" core-snp.masked.aln.gz > "$OUT" 2> "$OUT.log" || die "snp-dists failed"
fi
cat "$OUT.log"
date

# ---- verify the matrix is complete and comparable to the primary ----------
NF_NEW=$(head -1 "$OUT" | awk -F'\t' '{print NF}')
NR_NEW=$(wc -l < "$OUT")
NF_OLD=$(head -1 "$RUN/core-snp.distance.tsv" | awk -F'\t' '{print NF}')
NR_OLD=$(wc -l < "$RUN/core-snp.distance.tsv")
echo
echo "filtered matrix : $NR_NEW rows x $NF_NEW cols"
echo "primary  matrix : $NR_OLD rows x $NF_OLD cols"
if [ "$NR_NEW" = "$NR_OLD" ] && [ "$NF_NEW" = "$NF_OLD" ]; then
  echo "dimensions: match"
else
  echo "*** WARNING: dimensions differ -- do not run the comparison yet ***"
fi
if diff <(cut -f1 "$OUT") <(cut -f1 "$RUN/core-snp.distance.tsv") >/dev/null; then
  echo "row labels: identical to the primary matrix, same order"
else
  echo "*** WARNING: row labels differ from the primary matrix ***"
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