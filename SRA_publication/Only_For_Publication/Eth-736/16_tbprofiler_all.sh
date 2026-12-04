#!/bin/bash
#SBATCH --job-name=Eth763_tbp
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scratch/ma95362/Eth_dataset_763/tbprofiler/logs/tbprofiler.%j.out
#SBATCH --error=/scratch/ma95362/Eth_dataset_763/tbprofiler/logs/tbprofiler.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

# Create the log dir BEFORE submitting or Slurm cannot write the logs:
#   mkdir -p /scratch/ma95362/Eth_dataset_763/tbprofiler/logs
#
# TBProfiler over the whole dataset, by the same route as 14_tbprofiler_repeat.sh
# -- the Bactopia tbprofiler workflow over an existing Bactopia results
# directory, only pointed at the main run instead of the repeat run. Same env,
# same workflow, same TBProfiler version (tb-profiler 6.7.0, in the Bactopia
# conda env), so these calls sit on the same footing as the 20 repeat read sets
# already profiled.
#
# Like 14, this runs on Bactopia's QC'd (subsampled) reads. That is the right
# choice here: it is what the original 763 table used, so lineage and resistance
# calls stay comparable. It is NOT the sensitive test for mixed infection --
# the allele-frequency evidence for that needs full-depth reads off /work.
#
# -resume is set, so a timeout or a node failure costs only the unfinished
# samples. Re-submit the same script.
#
# AFTER this finishes, run 17_tbprofiler_collate756.sh. That assembles the 756
# analysis isolates -- dropping the seven excluded, dropping the three
# contaminated redo runs, substituting P35_first / P51_second / P171_first from
# the repeat run -- and collates them into eth756.txt and eth756.variants.txt.
# Do not take resistance percentages from this script's own merged output: it
# covers all 763 and still holds the contaminated read sets.

set -euo pipefail

module load Mamba/23.11.0-0
source activate bactopia4
export PYTHONNOUSERSITE=1
module load Apptainer 2>/dev/null || module load Singularity 2>/dev/null || true
export NXF_SINGULARITY_CACHEDIR=/scratch/ma95362/singularity_cache
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

BASE="/scratch/ma95362/Eth_dataset_763"
BACTOPIA_RESULTS="${BASE}/bactopia_run/results"
OUT_DIR="${BASE}/tbprofiler/results"
WORK_DIR="${BASE}/tbprofiler/work"

mkdir -p "$OUT_DIR" "$WORK_DIR" "${BASE}/tbprofiler/logs"
cd "${BASE}/tbprofiler"

# ---- preflight: the workflow reads an existing Bactopia run, so it must be there
[[ -d "$BACTOPIA_RESULTS" ]] || {
    echo "ERROR: no Bactopia results at $BACTOPIA_RESULTS" >&2
    echo "       candidates:" >&2
    ls -d "$BASE"/bactopia*/ 2>/dev/null >&2 || true
    exit 1
}
n_samples=$(find "$BACTOPIA_RESULTS" -maxdepth 2 -name '*.fastq.gz' 2>/dev/null \
            | sed 's|/[^/]*$||' | sort -u | wc -l)
echo "Bactopia results : $BACTOPIA_RESULTS"
echo "sample dirs with QC'd reads : $n_samples"
if (( n_samples < 700 )); then
    echo "WARNING: expected ~763 samples with QC'd reads, found $n_samples."
    echo "         If the QC'd reads were cleaned up, the workflow will have"
    echo "         nothing to profile. Check before letting this run 3 days:"
    echo "           ls $BACTOPIA_RESULTS | head"
fi

bactopia --wf tbprofiler --help >/tmp/tbp_help.$$ 2>&1 || {
    echo "ERROR: 'bactopia --wf tbprofiler' unavailable in this build."
    sed -n '1,25p' /tmp/tbp_help.$$; rm -f /tmp/tbp_help.$$; exit 1
}
rm -f /tmp/tbp_help.$$

echo "Starting tbprofiler workflow over $n_samples samples ..."
set -x
bactopia \
    --wf tbprofiler \
    --bactopia "$BACTOPIA_RESULTS" \
    --outdir "$OUT_DIR" \
    -w "$WORK_DIR" \
    --max_cpus 4 \
    --max_memory 100.GB \
    -profile singularity \
    -resume
set +x

# --max_cpus 4 rather than 8: with 32 allocated this runs ~8 samples at once
# instead of ~4, which matters at 763 samples and not at 20.

echo "=========================================="
echo "tbprofiler finished. Results: $OUT_DIR"
n_json=$(find "$OUT_DIR" -name '*.results.json' 2>/dev/null | wc -l)
echo "per-sample JSONs produced : $n_json"
if (( n_json < n_samples )); then
    echo "NOTE: $n_json of $n_samples profiled. Re-submit this script to"
    echo "      finish the rest; -resume skips what is already done."
fi
grep -rl 'db_version\|tbdb' "$OUT_DIR" 2>/dev/null | head -3
echo
echo "NEXT: bash 17_tbprofiler_collate756.sh"
echo "      -- assembles the 756 analysis isolates and writes"
echo "         eth756.txt and eth756.variants.txt, plus VERSIONS.txt with the"
echo "         TBProfiler version and WHO catalogue edition for the Methods."
echo "=========================================="