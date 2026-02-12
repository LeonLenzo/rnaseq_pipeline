#!/bin/bash
#===============================================================================
# SCRIPT: 01_fastqc.sh
# PURPOSE: Run FastQC quality control on raw FASTQ files
#
# FastQC checks your raw sequencing data for:
#   - Per-base sequence quality (are the base calls reliable?)
#   - Adapter contamination (did adapters get sequenced?)
#   - Overrepresented sequences (e.g. rRNA, adapter dimers)
#   - GC content distribution (should match your organism's genome)
#   - Sequence duplication levels
#
# Run this BEFORE trimming so you know what issues exist in your raw data.
# Then run again AFTER trimming (optional) to confirm problems were fixed.
#
# HPC USAGE: This script is written for SLURM. Adjust #SBATCH options to
# match your HPC cluster's requirements (partition names, time limits, etc.)
#===============================================================================

#SBATCH --job-name=fastqc
#SBATCH --output=logs/fastqc_%A_%a.out     # %A = job ID, %a = array index
#SBATCH --error=logs/fastqc_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4                  # FastQC can use multiple threads
#SBATCH --mem=8G
#SBATCH --time=02:00:00                    # Adjust depending on number/size of files
#SBATCH --array=0-99%10                    # Job array: adjust upper limit to (n_samples - 1)
                                           # %10 means run max 10 jobs at once

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Directory containing your raw FASTQ files (straight from the sequencer)
RAW_DIR="/path/to/raw_fastq"

# Where FastQC results will be saved
OUT_DIR="/path/to/fastqc_results/raw"

# Path to FastQC executable (if not in your PATH, provide full path)
FASTQC="fastqc"

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

# Create output and log directories if they don't exist
mkdir -p "${OUT_DIR}"
mkdir -p logs

# Load FastQC module if using an environment module system (common on HPCs)
# Comment out if FastQC is already in your PATH (e.g., conda environment)
# module load fastqc

# ---------------------------------------------------------------------------
# FILE SELECTION
# ---------------------------------------------------------------------------

# Build an array of all FASTQ files in the raw directory.
# This handles both .fastq.gz and .fastq extensions.
# The script uses SLURM array jobs so each file is processed independently
# and in parallel, saving a lot of time.
FASTQ_FILES=(${RAW_DIR}/*.fastq.gz ${RAW_DIR}/*.fastq)

# Select the file corresponding to this array task
# SLURM_ARRAY_TASK_ID is automatically set by SLURM (0, 1, 2, ...)
SAMPLE="${FASTQ_FILES[$SLURM_ARRAY_TASK_ID]}"

# Safety check: make sure the file actually exists
if [[ ! -f "${SAMPLE}" ]]; then
    echo "ERROR: File not found: ${SAMPLE}"
    echo "Check that SLURM array range matches number of FASTQ files"
    exit 1
fi

echo "Processing sample: ${SAMPLE}"
echo "Job started at: $(date)"

# ---------------------------------------------------------------------------
# RUN FASTQC
# ---------------------------------------------------------------------------

${FASTQC} \
    --outdir "${OUT_DIR}" \    # Where to write the HTML reports
    --threads 4 \              # Number of CPU threads (match --cpus-per-task above)
    --extract \                # Also extract the zip file so MultiQC can read it
    "${SAMPLE}"

# Check if FastQC completed successfully
if [[ $? -eq 0 ]]; then
    echo "FastQC completed successfully for: ${SAMPLE}"
else
    echo "ERROR: FastQC failed for: ${SAMPLE}"
    exit 1
fi

echo "Job finished at: $(date)"

# ---------------------------------------------------------------------------
# NEXT STEP:
# After all array jobs finish, run 02_multiqc.sh to combine all reports.
# Then inspect the MultiQC report before proceeding to trimming.
# ---------------------------------------------------------------------------
