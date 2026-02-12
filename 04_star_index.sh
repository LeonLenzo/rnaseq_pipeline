#!/bin/bash
#===============================================================================
# SCRIPT: 04_star_index.sh
# PURPOSE: Build a STAR genome index for Parastagonospora nodorum
#
# WHY DO WE NEED AN INDEX?
#   Before aligning reads to the genome, STAR needs to pre-process the genome
#   sequence and annotation into a special data structure (an index). This makes
#   future alignments extremely fast.
#
#   Think of it like the index at the back of a textbook: you build it once,
#   and then every future lookup is instant.
#
#   YOU ONLY NEED TO RUN THIS SCRIPT ONCE per genome/annotation combination.
#   Once the index is built, reuse it for all your samples in 05_star_align.sh.
#
# WHAT YOU NEED:
#   1. Genome FASTA (.fna or .fa): DNA sequence of the P. nodorum genome
#      Download from NCBI: GCA_016801405.1_ASM1680140v1
#      File will be named something like: GCA_016801405.1_ASM1680140v1_genomic.fna
#
#   2. Genome annotation (GFF3 or GTF): Tells STAR where the genes are.
#      Download from same NCBI page.
#      File: GCA_016801405.1_ASM1680140v1_genomic.gff
#
#      NOTE: STAR prefers GTF format. If you only have GFF3, convert it first:
#        gffread your_file.gff -T -o your_file.gtf
#      (gffread is available via conda: conda install -c bioconda gffread)
#
# IMPORTANT - GENOME SIZE:
#   P. nodorum has a small genome (~37 Mb). STAR's --genomeSAindexNbases
#   parameter must be adjusted for small genomes using this formula:
#     min(14, log2(GenomeSize)/2 - 1)
#   For ~37 Mb genome: log2(37,000,000)/2 - 1 = ~12.6, so use 12
#
# HPC USAGE: Indexing requires significant RAM. The genome is small so 32G
# should be more than sufficient.
#===============================================================================

#SBATCH --job-name=star_index
#SBATCH --output=logs/star_index_%j.out
#SBATCH --error=logs/star_index_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00    # Index building for a small fungal genome is fast

# ---------------------------------------------------------------------------
# EDIT THESE PATHS BEFORE RUNNING
# ---------------------------------------------------------------------------

# Path to the P. nodorum genome FASTA file (downloaded from NCBI)
GENOME_FASTA="/path/to/GCA_016801405.1_ASM1680140v1_genomic.fna"

# Path to the genome annotation file in GTF format
# (Convert from GFF3 using gffread if needed - see note above)
GENOME_GTF="/path/to/GCA_016801405.1_ASM1680140v1_genomic.gtf"

# Where STAR will write the genome index (directory will be created)
INDEX_DIR="/path/to/star_genome_index"

# ---------------------------------------------------------------------------
# SETUP
# ---------------------------------------------------------------------------

mkdir -p "${INDEX_DIR}"
mkdir -p logs

# Load STAR module if using environment modules
# module load star

echo "Building STAR genome index for P. nodorum"
echo "Genome FASTA: ${GENOME_FASTA}"
echo "Annotation GTF: ${GENOME_GTF}"
echo "Output index dir: ${INDEX_DIR}"
echo "Job started at: $(date)"

# ---------------------------------------------------------------------------
# RUN STAR GENOME GENERATION
# ---------------------------------------------------------------------------

STAR \
    --runMode genomeGenerate \
    --genomeDir "${INDEX_DIR}" \           # Where to write the index files
    --genomeFastaFiles "${GENOME_FASTA}" \ # Genome sequence
    --sjdbGTFfile "${GENOME_GTF}" \        # Splice junction database from annotation
    --sjdbOverhang 99 \                    # Read length minus 1 (adjust if your reads
                                           # are not 100bp; e.g. for 150bp reads use 149)
    --genomeSAindexNbases 12 \             # CRITICAL for small genomes (see note above)
                                           # Formula: min(14, log2(GenomeSize)/2 - 1)
                                           # For P. nodorum ~37Mb genome -> use 12
    --runThreadN 8                         # Number of threads (match --cpus-per-task)

if [[ $? -eq 0 ]]; then
    echo ""
    echo "STAR index built successfully!"
    echo "Index location: ${INDEX_DIR}"
    echo "You can now run 05_star_align.sh using this index."
else
    echo "ERROR: STAR genome generation failed. Check the log file."
    exit 1
fi

echo "Job finished at: $(date)"

# ---------------------------------------------------------------------------
# NEXT STEP: Run 05_star_align.sh to align your trimmed reads to this index
# ---------------------------------------------------------------------------
