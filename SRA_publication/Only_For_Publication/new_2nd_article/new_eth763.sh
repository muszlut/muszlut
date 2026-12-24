#!/bin/bash
#SBATCH --job-name=copy_bactopia_results
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --time=07-00:00:00
#SBATCH --output=/scratch/ma95362/scratch/logs/copy_log.%j.out
#SBATCH --error=/scratch/ma95362/scratch/logs/copy_log.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

set -euo pipefail

# Source and destination directories
#SOURCE="/scratch/ma95362/Eth_dataset_763/bactopia_run/results"
SOURCE="/scratch/ma95362/Eth_repeat_check/bactopia/results/selected"
DEST="/scratch/ma95362/new_eth763"

echo "=========================================="
echo "Starting SRR and ERR directory transfer"
echo "Date: $(date)"
echo "Source: $SOURCE"
echo "Destination: $DEST"
echo "=========================================="

# Check directories
if [[ ! -d "$SOURCE" ]]; then
    echo "ERROR: Source directory does not exist!"
    exit 1
fi

mkdir -p "$DEST"

# Check rsync availability
command -v rsync >/dev/null 2>&1 || {
    echo "ERROR: rsync is not available."
    exit 1
}

# Count matching directories
TOTAL=$(find "$SOURCE" -mindepth 1 -maxdepth 1 -type d \
    \( -name 'SRR*' -o -name 'ERR*' \) | wc -l)

echo "Total SRR/ERR directories found: $TOTAL"

# Copy matching directories
COUNT=0

while IFS= read -r -d '' DIR; do

    NAME=$(basename "$DIR")

    echo "Copying: $NAME"

    rsync -a --info=progress2 "$DIR" "$DEST/"

    COUNT=$((COUNT + 1))

done < <(find "$SOURCE" -mindepth 1 -maxdepth 1 -type d \
    \( -name 'SRR*' -o -name 'ERR*' \) -print0)

echo "=========================================="
echo "Transfer completed!"
echo "Directories copied: $COUNT / $TOTAL"
echo "Date completed: $(date)"
echo "=========================================="