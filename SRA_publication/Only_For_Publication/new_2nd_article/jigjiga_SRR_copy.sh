#!/bin/bash
#SBATCH --job-name=copy_bactopia_results
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=120G
#SBATCH --time=07-00:00:00
#SBATCH --output=/scratch/ma95362/new_eth763/logs/copy_log.%j.out
#SBATCH --error=/scratch/ma95362/new_eth763/logs/copy_log.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ma95362@uga.edu

set -euo pipefail

SOURCE="/scratch/ma95362/Bio_project_publication"
DEST="/scratch/ma95362/new_eth763"

# Samples to EXCLUDE
EXCLUDE=(
    "SRR36546664"
    "SRR36546588"
    "SRR36546580"
    "SRR36546764"
)

echo "=========================================="
echo "Starting SRR directory transfer"
echo "Source: $SOURCE"
echo "Destination: $DEST"
echo "=========================================="

mkdir -p "$DEST"

COUNT=0
SKIPPED=0

for DIR in "$SOURCE"/SRR*; do

    # Skip if no matching directory
    [[ -d "$DIR" ]] || continue

    SAMPLE=$(basename "$DIR")

    # Exclude the four specified samples
    if [[ " ${EXCLUDE[*]} " == *" $SAMPLE "* ]]; then
        echo "EXCLUDED: $SAMPLE"
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    echo "Copying: $SAMPLE"

    rsync -a --info=progress2 "$DIR" "$DEST/"

    COUNT=$((COUNT + 1))

done

echo "=========================================="
echo "TRANSFER COMPLETED"
echo "Directories copied: $COUNT"
echo "Directories excluded: $SKIPPED"
echo "Date: $(date)"
echo "=========================================="