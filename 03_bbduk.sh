#!/bin/bash
#===============================================================================
# SCRIPT: 03_bbduk.sh
# PURPOSE: Trim adapter sequences and low-quality bases using BBDuk (BBMap suite)
#
# WHY TRIM?
#   Raw reads from the sequencer often contain:
#   1. ADAPTER SEQUENCES: Short synthetic sequences ligated during library prep.
#      If not removed, they will fail to align to the genome (they're not real
#      sequence!) and inflate your unmapped read count.
#   2. LOW QUALITY BASES: Base-calling accuracy drops toward the end of reads.
#      These uncertain bases can cause misalignments. We trim them off.
#   3. VERY SHORT READS: After trimming, some reads become too short to align
#      reliably. We discard reads shorter than a minimum length.
#
# BBDuk is part of the BBMap suite and is fast, memory-efficient, and handles
# paired-end reads correctly (removes a pair if either read becomes too short).
#
# NOTE: This script assumes PAIRED-END reads. If you have single-end reads,
# see the commented section at the bottom.
#
# HPC USAGE: BBDuk is CPU and memory intensive for large files. SLURM array
# jobs are used so each sample is trimmed in parallel.
#===============================================================================

#SBATCH --job-name=bbduk_trim
#SBATCH --output=logs/bbduk_%A_%a.out
#SBATCH --error=logs/bbduk_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-11%6    # Adjust: upper limit = (number of sample pairs - 1)
                           # %6 = run max 6 jobs simultaneously

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Directory containing your raw paired-end FASTQ files
RAW_DIR="/path/to/raw_fastq"

# Where to save trimmed FASTQ files
OUT_DIR="/path/to/trimmed_fastq"

# Path to the adapter reference file (comes bundled with BBMap)
# Common location if installed via conda: $CONDA_PREFIX/opt/bbmap*/resources/adapters.fa
# Or specify full path to your BBMap installation
ADAPTERS="/path/to/bbmap/resources/adapters.fa"

# Path to bbduk.sh (if not in your PATH)
BBDUK="bbduk.sh"

# ---------------------------------------------------------------------------
# TRIMMING PARAMETERS - These are well-tested defaults for Illumina RNA-seq
# ---------------------------------------------------------------------------

# ktrim=r      : Trim adapters from the RIGHT (3') end of reads (standard for Illumina)
# k=23         : Kmer size for adapter matching (23 is a good balance)
# mink=11      : Allow shorter kmers at read ends (catches partial adapter sequences)
# hdist=1      : Allow 1 mismatch in kmer matching (handles sequencing errors in adapters)
# qtrim=rl     : Trim low-quality bases from both Right and Left ends
# trimq=20     : Trim bases with Phred quality score below 20 (~1% error rate)
# minlen=36    : Discard reads shorter than 36 bp after trimming
# tpe          : Trim Pair Ends consistently (if one read is adapter-only, trim both)
# tbo          : Trim by Overlap detection (good for short insert sizes)

TRIM_PARAMS="ktrim=r k=23 mink=11 hdist=1 qtrim=rl trimq=20 minlen=36 tpe tbo"

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

mkdir -p "${OUT_DIR}"
mkdir -p logs

# Load BBMap module if using environment modules
# module load bbmap

# ---------------------------------------------------------------------------
# SAMPLE DETECTION (PAIRED-END)
# ---------------------------------------------------------------------------

# Build array of R1 files (forward reads). Adjust the naming pattern to match
# your files. Common patterns from sequencers:
#   *_R1_001.fastq.gz  (Illumina standard)
#   *_1.fastq.gz       (SRA download format)
R1_FILES=(${RAW_DIR}/*_R1_001.fastq.gz)

# Select the R1 file for this array task
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID]}"

# Automatically derive the R2 (reverse read) filename from R1
# Adjust the substitution pattern if your files use different naming
R2="${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}"

# Safety checks
if [[ ! -f "${R1}" ]]; then
    echo "ERROR: R1 file not found: ${R1}"
    exit 1
fi
if [[ ! -f "${R2}" ]]; then
    echo "ERROR: R2 file not found: ${R2}"
    echo "Check that your R2 files follow the naming pattern: *_R2_001.fastq.gz"
    exit 1
fi

# Extract sample name by removing directory path and R1 suffix
SAMPLE=$(basename "${R1}" _R1_001.fastq.gz)

echo "Processing sample: ${SAMPLE}"
echo "  R1: ${R1}"
echo "  R2: ${R2}"
echo "Job started at: $(date)"

# ---------------------------------------------------------------------------
# RUN BBDUK
# ---------------------------------------------------------------------------

${BBDUK} \
    in1="${R1}" \                              # Input forward reads
    in2="${R2}" \                              # Input reverse reads
    out1="${OUT_DIR}/${SAMPLE}_R1_trimmed.fastq.gz" \   # Trimmed forward reads
    out2="${OUT_DIR}/${SAMPLE}_R2_trimmed.fastq.gz" \   # Trimmed reverse reads
    ref="${ADAPTERS}" \                        # Adapter sequences to remove
    ${TRIM_PARAMS} \                           # Trimming parameters (defined above)
    stats="${OUT_DIR}/${SAMPLE}_bbduk_stats.txt" \      # Per-sample stats file
    threads=8                                  # Match --cpus-per-task above

EXIT_CODE=$?

if [[ ${EXIT_CODE} -eq 0 ]]; then
    echo ""
    echo "Trimming completed for: ${SAMPLE}"
    echo "Stats saved to: ${OUT_DIR}/${SAMPLE}_bbduk_stats.txt"
    echo "  (Check stats file to see how many reads were removed)"
else
    echo "ERROR: BBDuk failed for sample: ${SAMPLE} (exit code: ${EXIT_CODE})"
    exit 1
fi

echo "Job finished at: $(date)"

# ---------------------------------------------------------------------------
# SINGLE-END READS?
# If your data is single-end, replace the BBDuk command above with:
#
# ${BBDUK} \
#     in="${R1}" \
#     out="${OUT_DIR}/${SAMPLE}_trimmed.fastq.gz" \
#     ref="${ADAPTERS}" \
#     ${TRIM_PARAMS} \
#     stats="${OUT_DIR}/${SAMPLE}_bbduk_stats.txt" \
#     threads=8
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# NEXT STEPS:
#   1. Check the stats files: look for samples with very high adapter% (>30%)
#      as this may indicate a library prep problem.
#   2. Optionally re-run FastQC on trimmed reads and re-run MultiQC to confirm
#      adapter sequences have been removed.
#   3. Proceed to 04_star_index.sh to build the genome index for alignment.
# ---------------------------------------------------------------------------
