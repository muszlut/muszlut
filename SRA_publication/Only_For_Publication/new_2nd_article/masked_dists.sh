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
# This is GUBBINS:SNPDISTS:SNPDISTS_MODULE, run by hand with the same binary,
# the same conda environment and the same arguments bactopia staged for it
# (work/31/349afb230074c0c78de7c60978a9bf/.command.sh). snp-dists is
# deterministic, so -j only changes wall time, not the matrix; the script
# falls back to single-threaded if 1.2.0 rejects the flag.
#
set -uo pipefail

RUN=/scratch/ma95362/new_eth763/snippy754/full/bactopia-runs/snippy-20261228-065818
ENV=/home/ma95362/.bactopia/conda/bioconda--snp-dists-1.2.0
ALN="$RUN/core-snp.masked.aln.gz"
OUT="$RUN/core-snp.masked.distance.tsv"

die () { echo "PREFLIGHT FAILED: $*" >&2; exit 1; }
[ -s "$ALN" ] || die "masked alignment missing: $ALN"
[ -d "$ENV" ] || die "snp-dists conda env missing: $ENV"
[ -s "$RUN/core-snp.distance.tsv" ] || die "primary matrix missing in the same run dir"
# refuse to clobber a complete matrix from an earlier attempt
if [ -s "$OUT" ]; then
  echo "NOTE: $OUT already exists ($(wc -l < "$OUT") lines). Moving it aside."
  mv "$OUT" "$OUT.$(date +%Y%m%d-%H%M%S).bak"
fi

module load Mamba/23.11.0-0
source "$(conda info --json | awk '/conda_prefix/ { gsub(/"|,/, "", $2); print $2 }')/bin/activate" "$ENV" \
  || die "could not activate $ENV"
command -v snp-dists >/dev/null || die "snp-dists not on PATH after activation"
echo "snp-dists: $(snp-dists -v 2>&1)"
echo "alignment: $ALN"
date

cd "$RUN" || exit 1
if ! snp-dists -j "${SLURM_CPUS_PER_TASK:-1}" core-snp.masked.aln.gz > "$OUT" 2> "$OUT.log"; then
  echo "-j rejected or run failed; retrying single-threaded as bactopia invoked it"
  cat "$OUT.log"
  snp-dists core-snp.masked.aln.gz > "$OUT" 2> "$OUT.log" || die "snp-dists failed"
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
[ "$NR_NEW" = "$NR_OLD" ] && [ "$NF_NEW" = "$NF_OLD" ] \
  || echo "*** WARNING: dimensions differ -- do not run the comparison until this is understood ***"
# identical label sets, in the same order, or the comparison is not like-for-like
diff <(cut -f1 "$OUT") <(cut -f1 "$RUN/core-snp.distance.tsv") >/dev/null \
  && echo "row labels: identical to the primary matrix" \
  || echo "*** WARNING: row labels differ from the primary matrix ***"

# ---- what Gubbins actually removed ---------------------------------------
echo
echo "--- recombination summary (per_branch_statistics.csv) ---"
python3 - "$RUN/gubbins/core-snp.per_branch_statistics.csv" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
if not rows:
    rows = list(csv.DictReader(open(sys.argv[1])))
def col(*names):
    for n in names:
        if rows and n in rows[0]: return n
    return None
k_blocks = col('Num of Recombination Blocks','Number of Recombination Blocks')
k_in     = col('Num of SNPs Inside Recombinations','Number of SNPs Inside Recombinations')
k_out    = col('Num of SNPs Outside Recombinations','Number of SNPs Outside Recombinations')
k_bases  = col('Bases in Recombinations')
print(f'branches analysed      : {len(rows)}')
print(f'columns                : {list(rows[0].keys()) if rows else "none"}')
def total(k):
    if not k: return None
    t = 0
    for r in rows:
        try: t += float(r[k] or 0)
        except ValueError: pass
    return t
b, si, so, bb = total(k_blocks), total(k_in), total(k_out), total(k_bases)
if b  is not None: print(f'recombination blocks   : {b:,.0f}')
if bb is not None: print(f'bases in recombinations: {bb:,.0f}')
if si is not None and so is not None and so:
    print(f'SNPs inside / outside  : {si:,.0f} / {so:,.0f}   r/m = {si/so:.4f}')
PY
echo
echo "DONE: $OUT"