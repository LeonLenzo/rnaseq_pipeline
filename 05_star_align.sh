#!/bin/bash
#===============================================================================
# SCRIPT: 05_star_align.sh
# PURPOSE: Align trimmed RNA-seq reads to the P. nodorum genome using STAR
#
# WHY GENOME ALIGNMENT WITH STAR?
#   STAR (Spliced Transcripts Alignment to a Reference) is an ultra-fast aligner
#   that is splice-aware - meaning it can handle reads that span intron-exon
#   boundaries (a key feature of eukaryotic RNA-seq data).
#
#   Genome alignment gives you:
#   - A BAM file (binary alignment/map) showing exactly where each read maps
#   - Read counts per gene (via --quantMode GeneCounts)
#   - Splice junction discovery
#   - The ability to visualise alignments in a genome browser (e.g. IGV)
#
# NOTE ON TWO ALIGNMENT APPROACHES:
#   This pipeline uses BOTH STAR (genome) and Kallisto (transcript-level).
#   - STAR counts: good for genome-level analysis, visualisation, novel splice sites
#   - Kallisto counts: faster, quantifies isoforms, better for transcript-level DE
#   Running both gives you complementary information and acts as a cross-check.
#
# HPC USAGE: STAR alignment is memory and CPU intensive. Use job arrays to
# process all samples in parallel.
#===============================================================================

#SBATCH --job-name=star_align
#SBATCH --output=logs/star_align_%A_%a.out
#SBATCH --error=logs/star_align_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --array=0-11%6    # Adjust upper limit to (number of sample pairs - 1)

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Directory containing trimmed FASTQ files (output of 03_bbduk.sh)
TRIMMED_DIR="/path/to/trimmed_fastq"

# STAR genome index directory (output of 04_star_index.sh)
INDEX_DIR="/path/to/star_genome_index"

# Where to save STAR alignment outputs (BAM files, counts, logs)
OUT_DIR="/path/to/star_alignments"

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

mkdir -p "${OUT_DIR}"
mkdir -p logs

# Load STAR module if using environment modules
# module load star
# module load samtools    # Needed for BAM sorting/indexing at the end

# ---------------------------------------------------------------------------
# SAMPLE SELECTION
# ---------------------------------------------------------------------------

# Build array of trimmed R1 files
R1_FILES=(${TRIMMED_DIR}/*_R1_trimmed.fastq.gz)
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID]}"
R2="${R1/_R1_trimmed.fastq.gz/_R2_trimmed.fastq.gz}"

if [[ ! -f "${R1}" ]]; then
    echo "ERROR: R1 file not found: ${R1}"
    exit 1
fi
if [[ ! -f "${R2}" ]]; then
    echo "ERROR: R2 file not found: ${R2}"
    exit 1
fi

SAMPLE=$(basename "${R1}" _R1_trimmed.fastq.gz)
SAMPLE_OUT="${OUT_DIR}/${SAMPLE}/"

mkdir -p "${SAMPLE_OUT}"

echo "Aligning sample: ${SAMPLE}"
echo "  R1: ${R1}"
echo "  R2: ${R2}"
echo "  Output: ${SAMPLE_OUT}"
echo "Job started at: $(date)"

# ---------------------------------------------------------------------------
# RUN STAR ALIGNMENT
# ---------------------------------------------------------------------------

STAR \
    --runThreadN 8 \                        # CPU threads (match --cpus-per-task)
    --genomeDir "${INDEX_DIR}" \            # Pre-built genome index
    --readFilesIn "${R1}" "${R2}" \         # Input trimmed reads (R1 then R2)
    --readFilesCommand zcat \              # Decompress .gz files on the fly
    --outSAMtype BAM SortedByCoordinate \  # Output sorted BAM (needed for most tools)
    --outSAMattributes NH HI AS NM \       # Standard SAM attributes (needed for downstream tools)
    --outFileNamePrefix "${SAMPLE_OUT}" \  # Prefix for all output files
    --quantMode GeneCounts \               # Also count reads per gene (saves running featureCounts)
    --outFilterMultimapNmax 10 \           # Max number of multiple alignments (default=10)
    --outFilterMismatchNmax 10 \           # Max mismatches per read (default=10)
    --alignIntronMin 20 \                  # Min intron length (fungal introns can be small)
    --alignIntronMax 10000 \               # Max intron length (P. nodorum introns are small)
    --outSAMstrandField intronMotif \      # Required for unstranded libraries with downstream tools
    --outFilterIntronMotifs RemoveNoncanonical  # Remove reads spanning non-canonical junctions

EXIT_CODE=$?

if [[ ${EXIT_CODE} -ne 0 ]]; then
    echo "ERROR: STAR alignment failed for ${SAMPLE}"
    exit 1
fi

# ---------------------------------------------------------------------------
# INDEX THE BAM FILE
# ---------------------------------------------------------------------------
# A BAM index (.bai file) allows tools like IGV and samtools to rapidly
# access specific genomic regions without reading the whole file.

echo "Indexing BAM file for ${SAMPLE}..."

samtools index "${SAMPLE_OUT}Aligned.sortedByCoord.out.bam"

if [[ $? -eq 0 ]]; then
    echo ""
    echo "Alignment complete for: ${SAMPLE}"
    echo "Key output files:"
    echo "  BAM file:    ${SAMPLE_OUT}Aligned.sortedByCoord.out.bam"
    echo "  BAM index:   ${SAMPLE_OUT}Aligned.sortedByCoord.out.bam.bai"
    echo "  Gene counts: ${SAMPLE_OUT}ReadsPerGene.out.tab"
    echo "  Align stats: ${SAMPLE_OUT}Log.final.out  <- CHECK THIS for mapping rate"
else
    echo "WARNING: BAM indexing failed. Alignment likely succeeded - index manually."
fi

echo "Job finished at: $(date)"

# ---------------------------------------------------------------------------
# INTERPRETING STAR OUTPUT:
#   After all samples finish, check mapping rates in Log.final.out files.
#   For P. nodorum RNA-seq you should expect >70% uniquely mapped reads.
#   Low mapping rates (<50%) may indicate:
#     - Wrong organism genome used
#     - Heavy rRNA contamination
#     - Poor quality libraries
#
# ReadsPerGene.out.tab columns:
#   Col 1: Gene ID
#   Col 2: Counts for unstranded library
#   Col 3: Counts for stranded library (forward)
#   Col 4: Counts for stranded library (reverse)
#   Choose the correct column based on your library prep kit!
#   (Check with your sequencing facility if unsure)
#
# NEXT STEPS:
#   - Proceed to 06_kallisto_index.sh for transcript-level quantification
#   - OR go straight to 08_deseq2.R using the ReadsPerGene.out.tab files
# ---------------------------------------------------------------------------
