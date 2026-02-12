#!/bin/bash
#===============================================================================
# SCRIPT: 06_kallisto_index.sh
# PURPOSE: Build a Kallisto index from the P. nodorum CDS (transcript) sequences
#
# WHY KALLISTO AND WHY CDS?
#   Kallisto uses a different approach to genome alignment: instead of mapping
#   reads to the whole genome, it pseudoaligns reads directly to the
#   TRANSCRIPTOME (the set of all known transcript/CDS sequences).
#
#   This is:
#   - Much faster than genome alignment (~10x)
#   - Better at quantifying alternative isoforms
#   - More sensitive for lowly expressed genes
#
#   For P. nodorum, we use the CDS (coding sequences) FASTA file from NCBI,
#   which contains the predicted mRNA sequences for all annotated genes.
#
# WHAT FILE DO YOU NEED?
#   From the NCBI FTP for GCA_016801405.1_ASM1680140v1, download:
#     GCA_016801405.1_ASM1680140v1_cds_from_genomic.fna
#   This file contains all the CDS sequences - one FASTA entry per gene/CDS.
#
#   Alternatively, you can extract transcript sequences from the genome FASTA
#   and GTF using gffread:
#     gffread genome.gtf -g genome.fna -w transcripts.fa
#
# NOTE: Like STAR, YOU ONLY NEED TO BUILD THIS INDEX ONCE.
#
# LOCAL USAGE: Run directly with: bash 06_kallisto_index.sh
#===============================================================================

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Path to the CDS FASTA file downloaded from NCBI
# File name: GCA_016801405.1_ASM1680140v1_cds_from_genomic.fna
CDS_FASTA="/path/to/GCA_016801405.1_ASM1680140v1_cds_from_genomic.fna"

# Where to save the Kallisto index file
# The index is a single binary file - choose a sensible location
INDEX_FILE="/path/to/kallisto_index/pnodorum_cds.idx"

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

# Create the output directory (dirname extracts just the directory part of the path)
mkdir -p "$(dirname ${INDEX_FILE})"
mkdir -p logs

echo "Building Kallisto index for P. nodorum CDS"
echo "Input CDS FASTA: ${CDS_FASTA}"
echo "Output index:    ${INDEX_FILE}"
echo "Job started at: $(date)"

# ---------------------------------------------------------------------------
# RUN KALLISTO INDEX
# ---------------------------------------------------------------------------

kallisto index \
    --index "${INDEX_FILE}" \    # Output index file path
    "${CDS_FASTA}"               # Input transcript/CDS sequences

if [[ $? -eq 0 ]]; then
    echo ""
    echo "Kallisto index built successfully!"
    echo "Index saved to: ${INDEX_FILE}"
    echo "Proceed to 07_kallisto_quant.sh to quantify your samples."
else
    echo "ERROR: Kallisto indexing failed. Check the log file."
    exit 1
fi

echo "Job finished at: $(date)"

# ---------------------------------------------------------------------------
# NEXT STEP: Run 07_kallisto_quant.sh to quantify expression for each sample
# ---------------------------------------------------------------------------
