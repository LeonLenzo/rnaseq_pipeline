#===============================================================================
# SCRIPT: 08_deseq2.R
# PURPOSE: Differential expression analysis using DESeq2
#
# This script uses Kallisto output (from 07_kallisto_quant.sh) as input,
# imported via the tximport package, and runs DESeq2 to identify genes that
# are significantly differentially expressed between conditions.
#
# WHAT IS DESeq2 DOING?
#   DESeq2 uses a statistical model based on the negative binomial distribution
#   to account for:
#   - Differences in sequencing depth between samples (normalisation)
#   - Biological variability between replicates
#   - The fact that RNA-seq counts are not normally distributed
#
#   It outputs for each gene:
#   - log2FoldChange: How much expression changed (e.g., 2 = 4x higher in treatment)
#   - pvalue: Raw statistical significance
#   - padj: p-value adjusted for multiple testing (use this threshold, not pvalue!)
#
# BEFORE RUNNING THIS SCRIPT:
#   1. Install required R packages (see PACKAGE INSTALLATION section below)
#   2. Prepare a sample metadata CSV file (see METADATA FILE FORMAT below)
#   3. Set all paths in the EDIT THESE PATHS section
#
# METADATA FILE FORMAT:
#   Create a CSV file with at minimum these columns:
#     sample    : Sample name (must match the directory names in kallisto output)
#     condition : The experimental group (e.g., "control", "treatment")
#   
#   Example metadata.csv:
#     sample,condition
#     sample1,control
#     sample2,control
#     sample3,control
#     sample4,treatment
#     sample5,treatment
#     sample6,treatment
#
#   Add extra columns for other variables (time point, batch, genotype, etc.)
#===============================================================================

# ===========================================================================
# PACKAGE INSTALLATION
# Run these lines ONCE in R to install required packages. Then comment out.
# ===========================================================================

# if (!requireNamespace("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")
# BiocManager::install(c("DESeq2", "tximport", "apeglm"))
# install.packages(c("tidyverse", "pheatmap", "RColorBrewer", "ggrepel"))

# ===========================================================================
# LOAD LIBRARIES
# ===========================================================================

library(DESeq2)        # Core differential expression analysis
library(tximport)      # Import Kallisto/Salmon output into R
library(tidyverse)     # Data manipulation and ggplot2 visualisation
library(pheatmap)      # Heatmap visualisation
library(RColorBrewer)  # Colour palettes for plots
library(ggrepel)       # Non-overlapping text labels in volcano plots

# ===========================================================================
# EDIT THESE PATHS BEFORE RUNNING
# ===========================================================================

# Directory containing all Kallisto output (each sample is a subdirectory)
kallisto_dir <- "/path/to/kallisto_output"

# Path to your sample metadata CSV file (see format described above)
metadata_file <- "/path/to/metadata.csv"

# Where to save all results and plots
output_dir <- "/path/to/deseq2_results"

# DEFINE YOUR COMPARISON:
# Which condition is the "treatment" and which is the "reference/control"?
# DESeq2 will calculate: log2FC = treatment / reference
# So positive log2FC means HIGHER in treatment compared to reference.
condition_treatment <- "treatment"    # Change to your treatment group name
condition_reference <- "control"      # Change to your reference/control group name

# Significance thresholds
padj_threshold <- 0.05     # Adjusted p-value cutoff (standard is 0.05)
lfc_threshold  <- 1        # log2 fold change cutoff (1 = 2-fold change)

# ===========================================================================
# SETUP
# ===========================================================================

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "plots"), recursive = TRUE, showWarnings = FALSE)

# ===========================================================================
# STEP 1: LOAD SAMPLE METADATA
# ===========================================================================

cat("Loading sample metadata...\n")

metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)

# Set condition as a factor with the reference level specified
# This is IMPORTANT: DESeq2 uses the first factor level as the reference
metadata$condition <- factor(metadata$condition,
                             levels = c(condition_reference, condition_treatment))

cat("Samples loaded:\n")
print(metadata)
cat("\n")

# ===========================================================================
# STEP 2: IMPORT KALLISTO DATA WITH TXIMPORT
# ===========================================================================

cat("Importing Kallisto quantification files...\n")

# Build paths to the abundance.h5 files for each sample
# The sample names in metadata$sample must match the directory names in kallisto_dir
kallisto_files <- file.path(kallisto_dir, metadata$sample, "abundance.h5")
names(kallisto_files) <- metadata$sample

# Check all files exist
missing_files <- kallisto_files[!file.exists(kallisto_files)]
if (length(missing_files) > 0) {
    stop("ERROR: The following Kallisto output files are missing:\n",
         paste(missing_files, collapse = "\n"),
         "\nCheck that sample names in metadata.csv match the Kallisto output directories.")
}

# Import Kallisto data
# type = "kallisto": tells tximport we're using Kallisto format
# ignoreTxVersion = TRUE: removes version numbers from transcript IDs if present
txi <- tximport(kallisto_files,
                type = "kallisto",
                ignoreTxVersion = TRUE)

cat("Kallisto data imported successfully.\n")
cat("Number of transcripts/genes:", nrow(txi$counts), "\n\n")

# ===========================================================================
# STEP 3: CREATE DESEQ2 DATASET
# ===========================================================================

cat("Creating DESeq2 dataset...\n")

# Create the DESeqDataSet object
# design = ~condition means we're testing for differences between conditions
# Add additional terms for more complex designs, e.g.:
#   design = ~batch + condition  (to correct for batch effects)
dds <- DESeqDataSetFromTximport(txi,
                                colData = metadata,
                                design = ~condition)

# Pre-filter: remove genes with very low counts across ALL samples
# This speeds up analysis and reduces the multiple testing burden
# Keep genes with at least 10 counts total across all samples
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

cat("Genes retained after low-count filtering:", nrow(dds), "\n\n")

# ===========================================================================
# STEP 4: RUN DESEQ2
# ===========================================================================

cat("Running DESeq2 differential expression analysis...\n")
cat("This may take a few minutes...\n")

dds <- DESeq(dds)

cat("DESeq2 analysis complete.\n\n")

# ===========================================================================
# STEP 5: EXTRACT RESULTS
# ===========================================================================

cat("Extracting results for comparison:", condition_treatment, "vs", condition_reference, "\n")

# Get results for our comparison of interest
# apeglm shrinkage reduces noise in log2FC estimates for lowly expressed genes
# This is the recommended approach for visualisation and ranking genes

res_raw <- results(dds,
                   contrast = c("condition", condition_treatment, condition_reference),
                   alpha = padj_threshold)

# Apply log2 fold change shrinkage (recommended for visualisation)
res_shrunk <- lfcShrink(dds,
                        coef = paste0("condition_", condition_treatment, "_vs_", condition_reference),
                        type = "apeglm")

# Convert to data frame and add gene ID column
res_df <- as.data.frame(res_shrunk) %>%
    rownames_to_column("gene_id") %>%
    arrange(padj)

# Print summary
cat("\n--- RESULTS SUMMARY ---\n")
summary(res_raw)
cat("\n")

# Count significant genes
sig_genes <- res_df %>% filter(padj < padj_threshold, abs(log2FoldChange) >= lfc_threshold)
up_genes  <- res_df %>% filter(padj < padj_threshold, log2FoldChange >= lfc_threshold)
down_genes <- res_df %>% filter(padj < padj_threshold, log2FoldChange <= -lfc_threshold)

cat("Significant DE genes (padj <", padj_threshold, ", |log2FC| >=", lfc_threshold, "):", nrow(sig_genes), "\n")
cat("  Upregulated in", condition_treatment, ":", nrow(up_genes), "\n")
cat("  Downregulated in", condition_treatment, ":", nrow(down_genes), "\n\n")

# ===========================================================================
# STEP 6: SAVE RESULTS TO FILE
# ===========================================================================

# Save full results table (all genes)
results_file <- file.path(output_dir, paste0(condition_treatment, "_vs_", condition_reference, "_all_genes.csv"))
write.csv(res_df, results_file, row.names = FALSE)
cat("Full results saved to:", results_file, "\n")

# Save significant DE genes only
sig_file <- file.path(output_dir, paste0(condition_treatment, "_vs_", condition_reference, "_significant_DEGs.csv"))
write.csv(sig_genes, sig_file, row.names = FALSE)
cat("Significant DEGs saved to:", sig_file, "\n\n")

# ===========================================================================
# STEP 7: VISUALISATION
# ===========================================================================

cat("Generating QC and results plots...\n")

# --- 7a: PCA PLOT ---
# Principal Component Analysis shows how similar your samples are to each other.
# Samples from the same condition should cluster together.
# If they don't, check for mislabelled samples or batch effects.

vsd <- vst(dds, blind = TRUE)   # Variance-stabilising transformation for PCA/heatmap

pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, colour = condition, label = name)) +
    geom_point(size = 4, alpha = 0.8) +
    geom_text_repel(size = 3, max.overlaps = 20) +
    scale_colour_brewer(palette = "Set1") +
    xlab(paste0("PC1: ", percent_var[1], "% variance")) +
    ylab(paste0("PC2: ", percent_var[2], "% variance")) +
    ggtitle("PCA - Sample clustering by condition") +
    theme_bw(base_size = 14) +
    theme(legend.title = element_blank())

ggsave(file.path(output_dir, "plots", "pca_plot.pdf"), pca_plot, width = 8, height = 6)
ggsave(file.path(output_dir, "plots", "pca_plot.png"), pca_plot, width = 8, height = 6, dpi = 300)
cat("PCA plot saved.\n")

# --- 7b: VOLCANO PLOT ---
# Shows the relationship between statistical significance and fold change.
# Top-right: significantly upregulated in treatment
# Top-left: significantly downregulated in treatment (upregulated in control)
# Grey points: not significant

volcano_data <- res_df %>%
    mutate(
        significance = case_when(
            padj < padj_threshold & log2FoldChange >= lfc_threshold  ~ "Upregulated",
            padj < padj_threshold & log2FoldChange <= -lfc_threshold ~ "Downregulated",
            TRUE ~ "Not significant"
        ),
        # Label top 20 most significant genes
        label = ifelse(rank(padj, ties.method = "first") <= 20, gene_id, NA)
    )

volcano_plot <- ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj), colour = significance)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_text_repel(aes(label = label), size = 2.5, max.overlaps = 15, colour = "black") +
    scale_colour_manual(values = c("Upregulated" = "#E41A1C",
                                   "Downregulated" = "#377EB8",
                                   "Not significant" = "grey70")) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(padj_threshold), linetype = "dashed", colour = "grey40") +
    xlab(paste0("log2 Fold Change (", condition_treatment, " / ", condition_reference, ")")) +
    ylab("-log10(adjusted p-value)") +
    ggtitle(paste("Volcano Plot:", condition_treatment, "vs", condition_reference)) +
    theme_bw(base_size = 14) +
    theme(legend.title = element_blank())

ggsave(file.path(output_dir, "plots", "volcano_plot.pdf"), volcano_plot, width = 9, height = 7)
ggsave(file.path(output_dir, "plots", "volcano_plot.png"), volcano_plot, width = 9, height = 7, dpi = 300)
cat("Volcano plot saved.\n")

# --- 7c: HEATMAP OF TOP DE GENES ---
# Shows expression patterns of the top 50 most significant DE genes.
# Useful for spotting clusters of co-regulated genes.

top_genes <- sig_genes %>%
    arrange(padj) %>%
    head(50) %>%
    pull(gene_id)

if (length(top_genes) >= 2) {
    mat <- assay(vsd)[top_genes, ]
    # Scale rows so each gene has mean=0, sd=1 (makes patterns easier to see)
    mat_scaled <- t(scale(t(mat)))

    # Annotation bar showing which condition each sample belongs to
    annotation_col <- data.frame(Condition = metadata$condition)
    rownames(annotation_col) <- metadata$sample

    ann_colours <- list(Condition = setNames(brewer.pal(2, "Set1"),
                                             levels(metadata$condition)))

    pdf(file.path(output_dir, "plots", "heatmap_top50_DEGs.pdf"), width = 10, height = 12)
    pheatmap(mat_scaled,
             annotation_col = annotation_col,
             annotation_colors = ann_colours,
             show_rownames = TRUE,
             show_colnames = TRUE,
             cluster_rows = TRUE,
             cluster_cols = TRUE,
             fontsize_row = 7,
             main = paste0("Top 50 DE Genes: ", condition_treatment, " vs ", condition_reference))
    dev.off()
    cat("Heatmap saved.\n")
} else {
    cat("NOTE: Fewer than 2 significant genes found - skipping heatmap.\n")
    cat("Try relaxing the padj or log2FC thresholds.\n")
}

# --- 7d: MA PLOT ---
# Shows log2FC vs mean expression level.
# Should be roughly symmetric around 0 for most genes.
# Shrinkage pulls extreme fold changes of low-count genes toward 0 (shown in blue).

pdf(file.path(output_dir, "plots", "MA_plot.pdf"), width = 8, height = 6)
plotMA(res_shrunk,
       main = paste0("MA Plot: ", condition_treatment, " vs ", condition_reference),
       ylim = c(-5, 5),
       alpha = padj_threshold,
       colSig = "#E41A1C")
dev.off()
cat("MA plot saved.\n")

# ===========================================================================
# STEP 8: SAMPLE CORRELATION HEATMAP
# ===========================================================================
# Shows pairwise Pearson correlation between all samples.
# All samples of the same condition should have high correlation (>0.95).
# Very low correlation with all others may indicate a problematic sample.

sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
colours <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

pdf(file.path(output_dir, "plots", "sample_distance_heatmap.pdf"), width = 8, height = 7)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colours,
         main = "Sample-to-sample distance heatmap")
dev.off()
cat("Sample distance heatmap saved.\n\n")

# ===========================================================================
# FINAL SUMMARY
# ===========================================================================

cat("=================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("=================================================================\n")
cat("Comparison:", condition_treatment, "vs", condition_reference, "\n")
cat("Total genes tested:", nrow(res_df), "\n")
cat("Significant DE genes:", nrow(sig_genes), "\n")
cat("  Upregulated:", nrow(up_genes), "\n")
cat("  Downregulated:", nrow(down_genes), "\n")
cat("\nResults saved to:", output_dir, "\n")
cat("Plots saved to:", file.path(output_dir, "plots"), "\n")
cat("\nFiles generated:\n")
cat("  - *_all_genes.csv        : Full results for all genes\n")
cat("  - *_significant_DEGs.csv : Significant DE genes only\n")
cat("  - plots/pca_plot.*       : Sample clustering PCA\n")
cat("  - plots/volcano_plot.*   : Significance vs fold change\n")
cat("  - plots/heatmap_top50.*  : Expression heatmap of top DEGs\n")
cat("  - plots/MA_plot.*        : Mean expression vs fold change\n")
cat("  - plots/sample_distance* : Sample-to-sample similarity\n")
cat("=================================================================\n")

# Save R session info for reproducibility
writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "session_info.txt"))
