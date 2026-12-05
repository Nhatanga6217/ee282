# =============================================================
# DESeq2: which genes change between Ex-4 and PBS (control)?
# Dataset: PRJNA392445 / GSE100660
# (juvenile human islet grafts in mice, one 6-year-old donor)
# Input:   STAR's ReadsPerGene.out.tab files (one per sample)
# Run with: sbatch run_deseq2.sh
# =============================================================


# ---- STEP 1: load the packages ------------------------------
library(DESeq2)        # the differential expression tool
library(ggplot2)       # for plots
library(AnnotationDbi) # for turning gene IDs into gene names
library(org.Hs.eg.db)  # the human gene name database


# ---- STEP 2: folders ----------------------------------------
# where STAR saved the *_ReadsPerGene.out.tab files
count_folder <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Practice_GSE100660/bam"

# where to save the DESeq2 results and plots
out_folder <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Practice_GSE100660/deseq2"


# ---- STEP 3: describe your samples ---------------------------
# From GEO GSE100660:
#   SRR5779703 = PBS-Control-1    SRR5779706 = EX4-Treated-1
#   SRR5779704 = PBS-Control-2    SRR5779707 = EX4-Treated-2
#   SRR5779705 = PBS-Control-3    SRR5779708 = EX4-Treated-3
samples <- data.frame(
  sample    = c("SRR5779703", "SRR5779704", "SRR5779705",
                "SRR5779706", "SRR5779707", "SRR5779708"),
  treatment = c("PBS", "PBS", "PBS",
                "Ex4", "Ex4", "Ex4")
)
# Make PBS the "baseline", so results read as "Ex-4 compared to PBS"
samples$treatment <- factor(samples$treatment, levels = c("PBS", "Ex4"))
rownames(samples) <- samples$sample
print(samples)


# ---- STEP 4: read the count files into one table -nd removes first four rows ------------
read_counts <- function(id) {
  file <- file.path(count_folder, paste0(id, "_ReadsPerGene.out.tab"))
  read.table(file, header = FALSE, row.names = 1)
}
all_files <- lapply(samples$sample, read_counts)

# The first 4 rows of each file are STAR's summary lines
# (N_unmapped, N_multimapping, ...), not genes. Show them, then drop them.
print(all_files[[1]][1:4, ])
all_files <- lapply(all_files, function(x) x[-(1:4), ])


# ---- STEP 5: check which count column to use and check if library is stranded -----------------
# STAR gives 3 count columns: 1 = unstranded, 2 = forward, 3 = reverse.
# If totals 2 and 3 below are about the same -> unstranded (use column 1).
# If one is much bigger than the other -> stranded (use that column).
print(colSums(all_files[[1]]))

count_column <- 1   # change to 2 or 3 only if the check above says so

counts <- sapply(all_files, function(x) x[, count_column])
rownames(counts) <- rownames(all_files[[1]])
colnames(counts) <- samples$sample
print(head(counts))


# ---- STEP 6: build the DESeq2 object and run it keeping genes with at least 10 reads across 6 samples ---------------
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData   = samples,
                              design    = ~ treatment)

# Drop genes with almost no reads anywhere
dds <- dds[rowSums(counts(dds)) >= 10, ]

# The main step: normalize, estimate variability, test every gene
dds <- DESeq(dds)


# ---- STEP 7: get the results: Ex-4 vs PBS ---------------------
res <- results(dds, contrast = c("treatment", "Ex4", "PBS"))
summary(res)


# ---- STEP 8: add gene names ------------------------------------
# GENCODE IDs look like ENSG00000254647.3 -- drop the ".3" to look them up
ensembl_ids <- sub("\\..*", "", rownames(res))
res$gene_name <- mapIds(org.Hs.eg.db, keys = ensembl_ids,
                        column = "SYMBOL", keytype = "ENSEMBL",
                        multiVals = "first")

# Sort so the most significant genes are at the top
res <- res[order(res$padj), ]
print(head(res, 20))


# ---- STEP 9: save the results ---------------------------------
write.csv(as.data.frame(res), file.path(out_folder, "DESeq2_Ex4_vs_PBS.csv"))

sig <- subset(res, padj < 0.05)
write.csv(as.data.frame(sig), file.path(out_folder, "DESeq2_Ex4_vs_PBS_significant.csv"))
cat("Number of significant genes:", nrow(sig), "\n")


# ---- STEP 10: plots, saved into one PDF -------------------------
pdf(file.path(out_folder, "DESeq2_plots.pdf"))

# PCA plot: do samples group by treatment?
vsd <- vst(dds)
print(plotPCA(vsd, intgroup = "treatment"))

# MA plot: change vs. how many reads a gene has (blue = significant)
plotMA(res, ylim = c(-4, 4))

# Volcano plot: change vs. significance
volcano <- as.data.frame(res)
volcano$significant <- !is.na(volcano$padj) & volcano$padj < 0.05
print(
  ggplot(volcano, aes(x = log2FoldChange, y = -log10(pvalue), colour = significant)) +
    geom_point(size = 0.8) +
    scale_colour_manual(values = c("grey", "red")) +
    labs(title = "Ex-4 vs PBS", x = "log2 fold change (Ex-4 / PBS)", y = "-log10 p-value") +
    theme_minimal()
)

dev.off()   # close the PDF so it saves properly
cat("Done. Results are in", out_folder, "\n")
