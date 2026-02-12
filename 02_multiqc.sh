#!/bin/bash
#===============================================================================
# SCRIPT: 02_multiqc.sh
# PURPOSE: Aggregate all FastQC reports into a single interactive HTML report
#
# MultiQC scans a directory for output from bioinformatics tools (FastQC in
# this case) and compiles everything into one easy-to-read HTML report.
#
# WHY USE MULTIQC?
#   Imagine having 24 samples - you don't want to open 24 separate FastQC
#   HTML files! MultiQC puts all the key metrics side-by-side so you can
#   quickly spot outliers (e.g., one sample with terrible quality, or one
#   with unexpected adapter contamination).
#
# KEY THINGS TO LOOK FOR IN THE REPORT:
#   - Any samples with very low sequence quality (Phred < 28)?
#   - Adapter content present? (Will be trimmed in next step)
#   - Any samples with unusually low read counts? (may need to be excluded)
#   - GC content consistent across samples? (big deviations = contamination)
#
# HPC USAGE: MultiQC is fast and low memory - can usually be run interactively
# or as a short job. SLURM directives included for convenience.
#===============================================================================

#SBATCH --job-name=multiqc
#SBATCH --output=logs/multiqc_%j.out
#SBATCH --error=logs/multiqc_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Directory containing FastQC output (the one you used in 01_fastqc.sh)
FASTQC_DIR="/path/to/fastqc_results/raw"

# Where to save the MultiQC report
OUT_DIR="/path/to/multiqc_results/raw"

# A descriptive name for this report (will appear in the HTML title)
REPORT_TITLE="P. nodorum RNA-seq - Raw Reads QC"

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

mkdir -p "${OUT_DIR}"
mkdir -p logs

# Load MultiQC module if using environment modules
# module load multiqc

# ---------------------------------------------------------------------------
# RUN MULTIQC
# ---------------------------------------------------------------------------

echo "Running MultiQC on FastQC results in: ${FASTQC_DIR}"
echo "Job started at: $(date)"

multiqc \
    "${FASTQC_DIR}" \              # Directory to search for FastQC reports
    --outdir "${OUT_DIR}" \        # Where to save the MultiQC HTML report
    --title "${REPORT_TITLE}" \    # Title shown in the HTML report
    --filename multiqc_report \    # Output filename (will add .html automatically)
    --verbose                      # Print detailed progress to the log

if [[ $? -eq 0 ]]; then
    echo ""
    echo "MultiQC completed successfully!"
    echo "Report saved to: ${OUT_DIR}/multiqc_report.html"
    echo "Open this HTML file in a web browser to review your QC results."
else
    echo "ERROR: MultiQC failed. Check the log file for details."
    exit 1
fi

echo "Job finished at: $(date)"

# ---------------------------------------------------------------------------
# AFTER REVIEWING THE REPORT:
#   - If adapter contamination is present -> proceed to 03_bbduk.sh (trimming)
#   - If quality drops sharply at read ends -> bbduk will handle this too
#   - Note any samples you may want to exclude before downstream analysis
# ---------------------------------------------------------------------------
