#!/bin/bash
#SBATCH --job-name=Downsample
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --time=16:00:00 # Might have to increase. I ran this for about 16 historical samples and 18 modern.
#SBATCH --cpus-per-task=4
#SBATCH --partition=cpuqueue
#SBATCH --qos=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.name@email.com

# ==============================================================================
# DOWNSAMPLE BAM FILES TO A TARGET COVERAGE
#
# What it does, for each BAM file:
#   1. Calculates the mean coverage
#   2. If coverage is above the target, randomly removes reads to reach the target
#      If coverage is at or below the target, keeps the original BAM
#   3. Writes the result to a summary table
#
# What you need:
#   - samtools version 1.13 or newer
#   - A text file with the full path to one BAM file per line, for example:
#         /path/to/bams/sample1.bam
#         /path/to/bams/sample2.bam
#
# How to run it:
#   1. Edit the SETTINGS section below
#   2. On a SLURM cluster:   sbatch downsample_bams.sh
#
# What you get (inside OUTPUT_DIR):
#   - 6x/sample1.down6x.bam    downsampled BAM (plus .bai index and .stats.txt)
#   - bams_6x.list             BAMs to use for the 6x dataset
#   - downsampling_summary.tsv coverage before and after, for every sample
# ==============================================================================


# ==============================================================================
# SETTINGS: edit this section
# ==============================================================================

# Text file with one BAM path per line
BAM_LIST="/path/to/bam_files.list"

# Folder where the results will be saved
OUTPUT_DIR="/path/to/output_folder"

# Coverage to downsample to. 
# This script can also downsample to several target coverages, if need. For several targets, use spaces: "6 5"
TARGET_COVERAGES="6"

# End of the BAM file names. This part is removed to get the sample name.
# Example: sample1.rmdup.bam with ".rmdup.bam" becomes sample1
BAM_ENDING=".bam"

# Random seed. The same seed always keeps the same reads.
SEED=0

# Load samtools (delete this line if you do not use modules)
module load samtools/1.21



# ==============================================================================
# You should not need to edit anything below this line
# ==============================================================================

# ===== Step 1: Create the output folders and files =====
mkdir -p "$OUTPUT_DIR"

SUMMARY="${OUTPUT_DIR}/downsampling_summary.tsv"
echo -e "Sample\tInput_BAM\tOriginal_coverage\tTarget_coverage\tFraction_kept\tFinal_BAM\tFinal_coverage" > "$SUMMARY"

for target in $TARGET_COVERAGES; do
    mkdir -p "${OUTPUT_DIR}/${target}x"
    # Create an empty BAM list for this target
    > "${OUTPUT_DIR}/bams_${target}x.list"
done


# ===== Function: calculate the mean coverage of a BAM =====
# samtools depth gives the depth at each position (-a includes positions with
# zero depth). awk adds them up and divides by the number of positions.

calculate_coverage() {
    samtools depth -@ "$SLURM_CPUS_PER_TASK" -a "$1" | awk '
        { total = total + $3; positions = positions + 1 }
        END {
            if (positions > 0) { print total / positions }
            else { print 0 }
        }'
}


# ===== Step 2: Go through each BAM file =====

while read -r bam || [[ -n "$bam" ]]; do

    # Skip empty lines
    if [[ -z "$bam" ]]; then
        continue
    fi

    # Skip BAMs that do not exist
    if [[ ! -f "$bam" ]]; then
        echo "WARNING: BAM not found, skipping: $bam" >&2
        continue
    fi

    sample=$(basename "$bam" "$BAM_ENDING")

    echo "[$(date '+%F %T')] ${sample}: calculating coverage"
    coverage=$(calculate_coverage "$bam")

    # Skip BAMs with no mapped reads
    if [[ "$coverage" == "0" ]]; then
        echo "WARNING: ${sample} has no coverage, skipping" >&2
        continue
    fi


    # ===== Step 3: Downsample to each target coverage =====

    for target in $TARGET_COVERAGES; do

        # Is the original coverage above the target? (bash cannot compare
        # decimal numbers, so awk does it)
        above_target=$(awk -v c="$coverage" -v t="$target" 'BEGIN { if (c > t) print "yes"; else print "no" }')

        if [[ "$above_target" == "yes" ]]; then

            final_bam="${OUTPUT_DIR}/${target}x/${sample}.down${target}x.bam"

            # Fraction of reads to keep = target / original coverage
            # Example: 10x down to 5x means keeping 5 / 10 = 0.5 of the reads
            fraction=$(awk -v c="$coverage" -v t="$target" 'BEGIN { printf "%.6f", t / c }')

            # The index is made last, so if it exists this BAM is already finished
            if [[ -f "${final_bam}.bai" ]]; then
                echo "[$(date '+%F %T')] ${sample}: ${target}x BAM already exists, not remaking it"
            else
                echo "[$(date '+%F %T')] ${sample}: downsampling ${coverage}x to ${target}x (keeping ${fraction} of reads)"

                samtools view -@ "$$SLURM_CPUS_PER_TASK" -b \
                    --subsample "$fraction" \
                    --subsample-seed "$SEED" \
                    -o "$final_bam" \
                    "$bam"

                samtools stats -@ "$$SLURM_CPUS_PER_TASK" "$final_bam" > "${final_bam%.bam}.stats.txt"
                samtools index -@ "$$SLURM_CPUS_PER_TASK" "$final_bam"
            fi

            # Check the coverage after downsampling
            final_coverage=$(calculate_coverage "$final_bam")

        else

            echo "[$(date '+%F %T')] ${sample}: ${coverage}x is not above ${target}x, keeping original BAM"
            final_bam="$bam"
            fraction="NA"
            final_coverage="$coverage"

        fi

        # Save the results
        echo "$final_bam" >> "${OUTPUT_DIR}/bams_${target}x.list"
        echo -e "${sample}\t${bam}\t${coverage}\t${target}\t${fraction}\t${final_bam}\t${final_coverage}" >> "$SUMMARY"

    done

done < "$BAM_LIST"


# ===== Finished =====

echo "[$(date '+%F %T')] Finished"
echo "Summary table: $SUMMARY"
for target in $TARGET_COVERAGES; do
    echo "${target}x BAM list: ${OUTPUT_DIR}/bams_${target}x.list"
done