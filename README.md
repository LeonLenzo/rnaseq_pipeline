# RNA-seq Analysis Pipeline: *Parastagonospora nodorum*

This pipeline takes raw, demultiplexed FASTQ files from an Illumina sequencer
and produces a list of differentially expressed genes using DESeq2.

---

## Table of Contents

1. [Overview](#overview)
2. [Required Software](#required-software)
3. [Required Reference Files](#required-reference-files)
4. [Directory Structure](#directory-structure)
5. [Pipeline Steps](#pipeline-steps)
   - [Step 1: Quality Control (FastQC)](#step-1-quality-control-fastqc)
   - [Step 2: Aggregate QC Reports (MultiQC)](#step-2-aggregate-qc-reports-multiqc)
   - [Step 3: Adapter Trimming (BBDuk)](#step-3-adapter-trimming-bbduk)
   - [Step 4: Build STAR Genome Index](#step-4-build-star-genome-index)
   - [Step 5: Genome Alignment (STAR)](#step-5-genome-alignment-star)
   - [Step 6: Build Kallisto Index](#step-6-build-kallisto-index)
   - [Step 7: Transcript Quantification (Kallisto)](#step-7-transcript-quantification-kallisto)
   - [Step 8: Differential Expression (DESeq2)](#step-8-differential-expression-deseq2)
6. [Preparing the Metadata File](#preparing-the-metadata-file)
7. [Tips and Troubleshooting](#tips-and-troubleshooting)

---

## Overview

### What does this pipeline do?

```
Raw FASTQ files
      │
      ▼
[FastQC + MultiQC]  ─── Quality check: are the reads good?
      │
      ▼
[BBDuk trimming]    ─── Remove adapters and low-quality bases
      │
      ├──────────────────────────────────────┐
      ▼                                      ▼
[STAR genome alignment]              [Kallisto quantification]
      │  Maps reads to the genome     │  Pseudoaligns reads to CDS
      │  Produces BAM files           │  Produces count/TPM tables
      │  Useful for visualisation     │  Fast, transcript-level
      │
      └──────────────────────────────────────┤
                                             ▼
                                    [DESeq2 in R]
                                      Differential expression
                                      Volcano plots, heatmaps
                                      List of significant DEGs
```

### Why two alignment approaches (STAR + Kallisto)?

- **STAR** maps reads to the full genome and produces BAM files. These are useful
  for visualising alignments in genome browsers (e.g. IGV), discovering novel splice
  sites, and cross-checking your results.

- **Kallisto** pseudoaligns reads directly to CDS sequences. It is much faster and
  better at quantifying expression at the transcript level. **We use Kallisto counts
  as input to DESeq2** via the `tximport` R package.

Running both gives you complementary data and a useful cross-check.

---

## Required Software

All tools can be installed via [conda](https://docs.conda.io/) (recommended):

```bash
conda create -n rnaseq_env -c bioconda -c conda-forge \
    fastqc multiqc bbmap star kallisto samtools gffread r-base

conda activate rnaseq_env
```

Required R packages (install once inside R):
```R
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("DESeq2", "tximport", "apeglm"))
install.packages(c("tidyverse", "pheatmap", "RColorBrewer", "ggrepel"))
```

| Tool | Version tested | Purpose |
|------|----------------|---------|
| FastQC | ≥ 0.11 | Per-sample read quality reports |
| MultiQC | ≥ 1.14 | Aggregated QC report |
| BBDuk (BBMap) | ≥ 39.0 | Adapter and quality trimming |
| STAR | ≥ 2.7 | Spliced genome alignment |
| Kallisto | ≥ 0.48 | Transcript-level quantification |
| samtools | ≥ 1.17 | BAM file manipulation |
| R | ≥ 4.2 | DESeq2 analysis environment |
| DESeq2 | ≥ 1.38 | Differential expression testing |
| tximport | ≥ 1.26 | Import Kallisto output into R |

---

## Required Reference Files

Download these from NCBI for *P. nodorum* assembly GCA_016801405.1:

1. **Genome FASTA** (`*_genomic.fna`)  
   The full genome sequence. Used for STAR alignment.

2. **Genome annotation** (`*_genomic.gff`)  
   Gene coordinates and structures. Convert to GTF format before use:
   ```bash
   gffread GCA_016801405.1_ASM1680140v1_genomic.gff -T -o pnodorum.gtf
   ```

3. **CDS sequences** (`*_cds_from_genomic.fna`)  
   All annotated coding sequences. Used to build the Kallisto index.

**Where to download:**  
Go to the NCBI page for accession `GCA_016801405.1` and navigate to the
FTP directory. Download all three files to a reference data folder before
starting the pipeline.

---

## Directory Structure

We recommend organising your project like this:

```
project/
├── raw_fastq/           ← Your raw FASTQ files go here (read-only)
├── reference/           ← Genome FASTA, GFF, CDS FASTA
│   ├── pnodorum_genome.fna
│   ├── pnodorum.gff
│   ├── pnodorum.gtf     ← Converted with gffread
│   └── pnodorum_cds.fna
├── fastqc_raw/          ← FastQC output (raw reads)
├── multiqc_raw/         ← MultiQC aggregated report
├── trimmed_fastq/       ← BBDuk output
├── star_index/          ← STAR genome index (built once)
├── star_alignments/     ← STAR BAM files and count tables
├── kallisto_index/      ← Kallisto index (built once)
├── kallisto_output/     ← Kallisto abundance files (one dir per sample)
├── deseq2_results/      ← DESeq2 results tables and plots
├── logs/                ← Job logs
├── scripts/             ← These pipeline scripts
└── metadata.csv         ← Sample metadata (see below)
```

---

## Pipeline Steps

### Step 1: Quality Control (FastQC)

**Script:** `01_fastqc.sh`  
**Purpose:** Generate quality reports for each raw FASTQ file.  
**Why:** You need to know if your data is good before doing anything else.
FastQC flags problems like adapter contamination, low-quality bases, and
unexpected sequence content.

**Before running:**
- Edit `RAW_DIR` to point to your raw FASTQ files
- Edit `OUT_DIR` for FastQC output
- Adjust `--array=0-N` where N = (number of FASTQ files - 1)

**Submit to HPC:**
```bash
sbatch 01_fastqc.sh
```

**What to look for in the reports:**
- **Per base sequence quality**: Should be mostly green (Phred ≥ 28). Yellow/red
  at read ends is normal and will be fixed by trimming.
- **Adapter content**: If adapters are present, BBDuk will remove them in Step 3.
- **Per sequence GC content**: Should be a roughly normal distribution centred
  on the expected GC% for *P. nodorum* (~47%).
- **Sequence duplication**: Moderate duplication is expected in RNA-seq due to
  highly expressed genes. Very high duplication (>70%) may indicate library problems.

---

### Step 2: Aggregate QC Reports (MultiQC)

**Script:** `02_multiqc.sh`  
**Purpose:** Combine all FastQC reports into one interactive HTML file.  
**Why:** Reviewing one report per sample is impractical. MultiQC lets you compare
all samples at once and quickly spot outliers.

**Before running:**
- Edit `FASTQC_DIR` to point to the FastQC output from Step 1
- Edit `OUT_DIR` for the MultiQC report

**Run after all FastQC jobs complete:**
```bash
sbatch 02_multiqc.sh
# OR interactively (it's fast):
bash 02_multiqc.sh
```

**What to do with the report:**
Open `multiqc_report.html` in a web browser. Look for any samples that look
different from the rest. Note any issues before proceeding to trimming.

---

### Step 3: Adapter Trimming (BBDuk)

**Script:** `03_bbduk.sh`  
**Purpose:** Remove adapter sequences and trim low-quality bases from reads.  
**Why:** Adapter sequences are synthetic and will fail to align to the genome.
Low-quality bases at read ends cause spurious misalignments. Both must be removed
before alignment.

**Before running:**
- Edit `RAW_DIR`, `OUT_DIR`, and `ADAPTERS` paths
- Confirm your files are named `*_R1_001.fastq.gz` / `*_R2_001.fastq.gz`
  (adjust the script's naming patterns if different)
- Adjust `--array` range

**Submit to HPC:**
```bash
sbatch 03_bbduk.sh
```

**After trimming:**
Check the `*_bbduk_stats.txt` files. The adapter contamination % tells you how
much was removed. Optionally re-run FastQC + MultiQC on trimmed reads to confirm
adapters are gone.

---

### Step 4: Build STAR Genome Index

**Script:** `04_star_index.sh`  
**Purpose:** Pre-process the genome into a searchable index for STAR.  
**Why:** STAR needs this index to rapidly locate where reads map. You only
build it once and reuse it for all samples.

> **IMPORTANT for *P. nodorum*:** The `--genomeSAindexNbases 12` parameter is
> set specifically for the small ~37 Mb genome. Do not use the default value
> (14) or STAR will give a warning and may fail.

**Before running:**
- Edit `GENOME_FASTA` and `GENOME_GTF` paths
- Edit `INDEX_DIR`
- Ensure you have converted GFF3 to GTF using `gffread` (see above)
- Adjust `--sjdbOverhang` to `(read_length - 1)` — e.g., for 150 bp reads, use 149

**Submit to HPC:**
```bash
sbatch 04_star_index.sh
```

---

### Step 5: Genome Alignment (STAR)

**Script:** `05_star_align.sh`  
**Purpose:** Align trimmed reads to the *P. nodorum* genome.  
**Why:** Genome-level alignment gives you BAM files for visualisation and
provides read counts per gene for cross-validation.

**Before running:**
- Edit `TRIMMED_DIR`, `INDEX_DIR`, and `OUT_DIR`
- Adjust `--array` range

**Submit to HPC:**
```bash
sbatch 05_star_align.sh
```

**After alignment:**
Check `Log.final.out` in each sample's output directory. Look at:
- **Uniquely mapped reads %** → should be >70% for a good experiment
- **% mapped to multiple loci** → typically 5-15% for fungi
- **% unmapped** → if >30%, investigate (wrong genome? poor quality library?)

The `ReadsPerGene.out.tab` file contains raw counts per gene. Choose column 2
(unstranded), 3 (stranded forward), or 4 (stranded reverse) depending on your
library prep protocol. Ask your sequencing facility if unsure.

---

### Step 6: Build Kallisto Index

**Script:** `06_kallisto_index.sh`  
**Purpose:** Build a Kallisto index from the *P. nodorum* CDS sequences.  
**Why:** Kallisto needs this index to pseudoalign reads to transcript sequences.
Built once, reused for all samples.

**Before running:**
- Edit `CDS_FASTA` (the `*_cds_from_genomic.fna` file from NCBI)
- Edit `INDEX_FILE` path

**Run locally:**
```bash
bash 06_kallisto_index.sh
```

---

### Step 7: Transcript Quantification (Kallisto)

**Script:** `07_kallisto_quant.sh`  
**Purpose:** Estimate expression levels for each gene in each sample.  
**Why:** Kallisto is extremely fast and provides accurate count estimates that
we feed into DESeq2 for differential expression analysis.

**Before running:**
- Edit `TRIMMED_DIR`, `INDEX_FILE`, and `OUT_DIR`
- Edit `THREADS` to match the number of CPU cores on your machine

**Run locally:**
```bash
bash 07_kallisto_quant.sh
```

All samples are processed sequentially. Kallisto is fast enough that this is
practical even for many samples. A summary of passed/failed samples is printed
at the end.

**After quantification:**
Check the `run_info.json` file in each sample directory. The
`p_pseudoaligned` value should be >60%. Low values may indicate the wrong
CDS file was used, or there is significant contamination.

---

### Step 8: Differential Expression (DESeq2)

**Script:** `08_deseq2.R`  
**Purpose:** Identify statistically significant differentially expressed genes.  
**Why:** DESeq2 is the gold-standard tool for RNA-seq differential expression.
It correctly handles the count-based, overdispersed nature of RNA-seq data.

**Before running:**
1. Prepare your `metadata.csv` file (see [Preparing the Metadata File](#preparing-the-metadata-file))
2. Edit paths and condition names at the top of the script
3. Install R packages (one-time setup, see [Required Software](#required-software))

**Run in R:**
```bash
Rscript 08_deseq2.R
```
Or open in RStudio and run interactively (recommended for your first time —
you can inspect each object as you go).

**Outputs:**
- `*_all_genes.csv` — Full results table with log2FC and padj for every gene
- `*_significant_DEGs.csv` — Filtered list of significant DE genes only
- `plots/pca_plot.pdf` — Check that samples cluster by condition
- `plots/volcano_plot.pdf` — Overview of significant genes
- `plots/heatmap_top50_DEGs.pdf` — Expression patterns of top hits
- `plots/MA_plot.pdf` — Fold change vs mean expression

**Interpreting results:**
- `log2FoldChange > 0`: Gene is expressed MORE in treatment vs control
- `log2FoldChange < 0`: Gene is expressed LESS in treatment vs control
- `padj < 0.05`: Gene is statistically significant after multiple testing correction
- Always use `padj` (not `pvalue`) as your significance threshold

---

## Preparing the Metadata File

Before running DESeq2, create a `metadata.csv` file describing your samples.
This is a plain text CSV file — you can create it in Excel and save as CSV.

**Minimum required columns:**

| sample | condition |
|--------|-----------|
| sample1 | control |
| sample2 | control |
| sample3 | control |
| sample4 | treatment |
| sample5 | treatment |
| sample6 | treatment |

> **Important:** The `sample` column values must exactly match the names of
> the subdirectories in your Kallisto output folder (which come from the
> FASTQ filenames).

For more complex experiments (multiple conditions, time points, or batch effects),
add additional columns and update the `design` formula in `08_deseq2.R`. For example:

```R
# Two-factor design correcting for batch effects:
design = ~batch + condition
```

---

## Tips and Troubleshooting

**Low mapping rates in STAR (<50%)**
- Confirm you downloaded the correct genome (check the NCBI accession)
- Check if rRNA depletion was performed — high rRNA contamination reduces mapping
- Re-run FastQC on trimmed reads to check for remaining contamination

**Low Kallisto pseudoalignment rate (<50%)**
- Verify the CDS FASTA is from the same assembly (GCA_016801405.1)
- Check that the reads are from the correct organism

**DESeq2 finds very few/no DE genes**
- Check PCA plot — do your conditions actually separate?
- Do you have enough biological replicates? (minimum 3 per condition recommended)
- Try relaxing thresholds (`padj_threshold <- 0.1`, `lfc_threshold <- 0.5`)
- Check your metadata file — are conditions labelled correctly?

**Kallisto quant processes no samples**
- Ensure files match the pattern `*_R1_trimmed.fastq.gz` in `TRIMMED_DIR`
- Run `ls trimmed_fastq/*_R1_trimmed.fastq.gz | wc -l` to confirm files exist

**GFF to GTF conversion**
```bash
# Install gffread if needed:
conda install -c bioconda gffread

# Convert:
gffread input.gff -T -o output.gtf
```

