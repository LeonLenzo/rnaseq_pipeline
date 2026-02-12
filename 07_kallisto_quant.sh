#!/bin/bash
#===============================================================================
# SCRIPT: 07_kallisto_quant.sh
# PURPOSE: Quantify transcript expression for each sample using Kallisto
#
# WHAT DOES KALLISTO PRODUCE?
#   For each sample, Kallisto outputs:
#   - abundance.tsv : Tab-separated file with estimated counts and TPM per gene
#   - abundance.h5  : HDF5 format of the same data (used by downstream tools)
#   - run_info.json : Summary stats (total reads processed, pseudoalignment rate, etc.)
#
#   KEY METRIC - PSEUDOALIGNMENT RATE:
#   Check run_info.json after the run. For P. nodorum you should expect
#   >60-70% of reads to pseudoalign. Low rates may indicate contamination
#   or a mismatch between reads and the CDS sequences used for the index.
#
# TPM vs RAW COUNTS FOR DESEQ2:
#   DESeq2 requires RAW (un-normalised) counts, NOT TPM values.
#   We use the tximport R package to import Kallisto output and extract
#   estimated counts for DESeq2. This is handled in 08_deseq2.R.
#
# LOCAL USAGE: Run directly with: bash 07_kallisto_quant.sh
#   Samples are processed sequentially. Kallisto is fast enough that
#   this is practical even for many samples.
#===============================================================================

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Directory containing trimmed FASTQ files (output of 03_bbduk.sh)
TRIMMED_DIR="/path/to/trimmed_fastq"

# Kallisto index file (built in 06_kallisto_index.sh)
INDEX_FILE="/path/to/kallisto_index/pnodorum_cds.idx"

# Where to save Kallisto quantification results
# Each sample will get its own subdirectory here
OUT_DIR="/path/to/kallisto_output"

# Number of threads to use (set to number of available CPU cores)
THREADS=4

# Fragment length and standard deviation for single-end data ONLY
# Skip these if using paired-end reads (Kallisto estimates them automatically)
# FRAG_LENGTH=180    # Average insert size (ask your sequencing facility)
# FRAG_SD=20         # Standard deviation of insert size

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

mkdir -p "${OUT_DIR}"
mkdir -p logs

echo "Kallisto quantification started at: $(date)"
echo "Input directory:  ${TRIMMED_DIR}"
echo "Kallisto index:   ${INDEX_FILE}"
echo "Output directory: ${OUT_DIR}"
echo ""

# ---------------------------------------------------------------------------
# PROCESS ALL SAMPLES
# ---------------------------------------------------------------------------

# Build array of trimmed R1 files (paired-end assumed)
R1_FILES=(${TRIMMED_DIR}/*_R1_trimmed.fastq.gz)

if [[ ${#R1_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No R1 files found in ${TRIMMED_DIR}"
    echo "Expected pattern: *_R1_trimmed.fastq.gz"
    exit 1
fi

echo "Found ${#R1_FILES[@]} sample(s) to process."
echo ""

FAILED=0

for R1 in "${R1_FILES[@]}"; do
    R2="${R1/_R1_trimmed.fastq.gz/_R2_trimmed.fastq.gz}"
    SAMPLE=$(basename "${R1}" _R1_trimmed.fastq.gz)
    SAMPLE_OUT="${OUT_DIR}/${SAMPLE}"

    echo "----------------------------------------------------------------------"
    echo "Quantifying sample: ${SAMPLE}"
    echo "  R1: ${R1}"
    echo "  R2: ${R2}"
    echo "  Output: ${SAMPLE_OUT}"
    echo "  Started at: $(date)"

    if [[ ! -f "${R1}" ]]; then
        echo "  ERROR: R1 file not found: ${R1}"
        FAILED=$((FAILED + 1))
        continue
    fi
    if [[ ! -f "${R2}" ]]; then
        echo "  ERROR: R2 file not found: ${R2}"
        FAILED=$((FAILED + 1))
        continue
    fi

    # -----------------------------------------------------------------------
    # RUN KALLISTO QUANTIFICATION (PAIRED-END)
    # -----------------------------------------------------------------------

    kallisto quant \
        --index "${INDEX_FILE}" \          # Pre-built Kallisto index
        --output-dir "${SAMPLE_OUT}" \     # Output directory for this sample
        --threads ${THREADS} \             # Number of threads
        --bootstrap-samples 100 \          # Bootstrap resampling for uncertainty estimates
                                           # (needed for sleuth DE analysis if used later)
        "${R1}" "${R2}"                    # Paired-end input files (R1 then R2)

    # -----------------------------------------------------------------------
    # FOR SINGLE-END READS: Replace the command above with:
    #
    # kallisto quant \
    #     --index "${INDEX_FILE}" \
    #     --output-dir "${SAMPLE_OUT}" \
    #     --threads ${THREADS} \
    #     --bootstrap-samples 100 \
    #     --single \                       # Tell Kallisto this is single-end data
    #     --fragment-length ${FRAG_LENGTH} \   # Required for single-end
    #     --sd ${FRAG_SD} \                    # Required for single-end
    #     "${R1}"
    # -----------------------------------------------------------------------

    if [[ $? -eq 0 ]]; then
        echo ""
        echo "  Kallisto quantification complete for: ${SAMPLE}"
        echo "  Output files:"
        echo "    ${SAMPLE_OUT}/abundance.tsv    <- Human-readable counts + TPM"
        echo "    ${SAMPLE_OUT}/abundance.h5     <- Used by tximport in DESeq2 step"
        echo "    ${SAMPLE_OUT}/run_info.json    <- Check pseudoalignment rate here!"
        echo ""
        # Print pseudoalignment rate from run_info.json for quick QC check
        if command -v python3 &> /dev/null; then
            echo "  Pseudoalignment rate for ${SAMPLE}:"
            python3 -c "
import json
with open('${SAMPLE_OUT}/run_info.json') as f:
    info = json.load(f)
rate = info['p_pseudoaligned']
print(f'    {rate:.1f}% reads pseudoaligned')
if rate < 50:
    print('    WARNING: Low pseudoalignment rate! Check CDS file and read quality.')
"
        fi
    else
        echo "  ERROR: Kallisto quantification failed for ${SAMPLE}"
        FAILED=$((FAILED + 1))
    fi

done

# ---------------------------------------------------------------------------
# SUMMARY
# ---------------------------------------------------------------------------

echo ""
echo "======================================================================"
echo "Kallisto quantification finished at: $(date)"
TOTAL=${#R1_FILES[@]}
PASSED=$((TOTAL - FAILED))
echo "Samples processed: ${PASSED}/${TOTAL}"
if [[ ${FAILED} -gt 0 ]]; then
    echo "WARNING: ${FAILED} sample(s) failed. Check output above."
    exit 1
fi

# ---------------------------------------------------------------------------
# NEXT STEP:
#   Once all samples are quantified, proceed to 08_deseq2.R for
#   differential expression analysis. The DESeq2 script uses tximport
#   to read all the abundance.h5 files at once.
#
#   Make sure you have a sample metadata file (CSV) ready before running
#   DESeq2 - see 08_deseq2.R for the required format.
# ---------------------------------------------------------------------------
