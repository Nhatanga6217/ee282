# DaPars2 differential 3'UTR usage: Ma et al. 2022 (GSE163963)
# hESC -> DE -> PP -> hILO, two biological replicates per stage.
# Combines the per-chromosome DaPars2 output, averages PDUI per stage,
# tests every transition in one limma model, writes tables and plots.
# PDUI runs 0 to 1: 1 = distal (long) 3'UTR, 0 = proximal (short).
# delta_PDUI = later stage - earlier stage; positive = longer.

# ---------------------------- settings ------------------------------
dapars_folder <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Ma2022_GSE163963/timecourse/dapars2"
deseq2_folder <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Ma2022_GSE163963/timecourse/deseq2"
p_column      <- "padj"
out_folder    <- file.path(dapars_folder,
                           ifelse(p_column == "padj", "R_results_padj", "R_results"))

samples <- data.frame(
  sample = c("SRR13320883", "SRR13320884",
             "SRR13320887", "SRR13320888",
             "SRR13320891", "SRR13320892",
             "SRR13320895", "SRR13320896"),
  stage  = rep(c("hESC", "DE", "PP", "hILO"), each = 2),
  stringsAsFactors = FALSE
)
stage_order <- c("hESC", "DE", "PP", "hILO")

comparisons <- list(
  DE_vs_hESC   = c("DE",   "hESC"),
  PP_vs_DE     = c("PP",   "DE"),
  hILO_vs_PP   = c("hILO", "PP"),
  hILO_vs_hESC = c("hILO", "hESC")
)

min_per_stage <- 2      # PDUI needed in both replicates of each stage
p_cutoff      <- 0.05
dpdui_cutoff  <- 0.1

genes_to_check <- c("POU5F1", "NANOG", "SOX17", "FOXA2", "PDX1", "NKX6-1",
                    "NEUROG3", "INS", "GCG", "CHGA", "CPE",
                    "NUDT21", "CPSF4", "CPSF6", "CPSF7", "CSTF2", "CSTF3",
                    "PABPN1", "PCF11", "CPSF1")

fnt <- "sans"
stage_colours <- c(hESC = "#4C72B0", DE = "#55A868", PP = "#DD8452", hILO = "#C44E52")
# ---------------------------------------------------------------------

# ---- 0. Packages and output folder -------------------------------------
library(limma)
library(ggplot2)
dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)
samples$stage <- factor(samples$stage, levels = stage_order)

# ---- 1. Find and combine the per-chromosome result files ---------------
files <- list.files(dapars_folder, pattern = "_result_temp\\.chr.*\\.txt$",
                    recursive = TRUE, full.names = TRUE)
files <- files[!grepl("R_results", files)]
cat("Found", length(files), "chromosome result files\n")
if (length(files) == 0) stop("No DaPars2 result files found. Check dapars_folder.")

tables <- lapply(files, function(f) {
  read.delim(f, check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = "NA", colClasses = c(Gene = "character"))
})
pdui <- do.call(rbind, tables)
cat("Transcripts reported by DaPars2:", nrow(pdui), "\n")

# ---- 2. Tidy column names and split the Gene column --------------------
# DaPars2 names each sample column after its wig file, e.g.
#   /share/.../wig/D0_E6.wig_PDUI  ->  D0_E6
sample_cols <- grep("_PDUI$", names(pdui), value = TRUE)
clean <- sub("\\.wig$", "", sub("_PDUI$", "", basename(sample_cols)))
names(pdui)[match(sample_cols, names(pdui))] <- clean

missing <- setdiff(samples$sample, names(pdui))
if (length(missing) > 0) stop("These samples are not in the DaPars2 results: ",
                              paste(missing, collapse = ", "))

# Gene column looks like  transcriptID|GENE|chr|strand
gene_parts      <- strsplit(pdui$Gene, "|", fixed = TRUE)
pdui$transcript <- sapply(gene_parts, `[`, 1)
pdui$gene_name  <- sapply(gene_parts, function(x) if (length(x) >= 2) x[2] else x[1])

for (s in samples$sample) pdui[[s]] <- as.numeric(pdui[[s]])

pdui <- pdui[, c("gene_name", "transcript", "Loci", "Predicted_Proximal_APA",
                 "fit_value", samples$sample)]
write.csv(pdui, file.path(out_folder, "1_all_PDUI_combined.csv"), row.names = FALSE)

cat("\nMissing (NA) PDUI values per sample:\n")
print(colSums(is.na(pdui[, samples$sample])))

# ---- 3. Mean PDUI per stage --------------------------------------------
stage_samples <- split(samples$sample, samples$stage)
for (st in stage_order) {
  cols <- stage_samples[[st]]
  pdui[[paste0("mean_", st)]] <- rowMeans(pdui[, cols, drop = FALSE], na.rm = TRUE)
  pdui[[paste0("n_", st)]]    <- rowSums(!is.na(pdui[, cols, drop = FALSE]))
}

# ---- 4. One limma model for all four stages ----------------------------
pdui_matrix <- as.matrix(pdui[, samples$sample])
rownames(pdui_matrix) <- seq_len(nrow(pdui))

design <- model.matrix(~ 0 + stage, data = samples)
colnames(design) <- stage_order
fit <- lmFit(pdui_matrix, design)

contrast_text <- sapply(comparisons, function(x) paste0(x[1], " - ", x[2]))
contrast_mat  <- makeContrasts(contrasts = contrast_text, levels = design)
colnames(contrast_mat) <- names(comparisons)
fit2 <- eBayes(contrasts.fit(fit, contrast_mat))

# ---- 5. Optional: DESeq2 expression change for the same gene -----------
get_deseq2 <- function(comp) {
  f <- file.path(deseq2_folder, paste0("1_all_genes_", comp, ".csv"))
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f)
  d <- d[!duplicated(d$gene_name), c("gene_name", "log2FoldChange", "padj")]
  names(d) <- c("gene_name", "expr_log2FC", "expr_padj")
  d
}

# ---- 6. Each comparison: table, significant list, plots ----------------
status_colors <- c("not significant" = "grey75",
                   "longer 3'UTR"    = "firebrick",
                   "shorter 3'UTR"   = "steelblue")
summary_rows <- list()
volcano_list <- list()      # volcanoes are saved after the loop, all on the same axes
max_y <- 0; max_x <- 0

for (comp in names(comparisons)) {
  later   <- comparisons[[comp]][1]
  earlier <- comparisons[[comp]][2]
  cat("\n=====", comp, ":", later, "vs", earlier, "=====\n")

  tt <- topTable(fit2, coef = comp, number = Inf, sort.by = "none")
  tt <- tt[as.character(seq_len(nrow(pdui))), ]    # line limma rows up with pdui rows
  res <- pdui[, c("gene_name", "transcript", "Loci", "Predicted_Proximal_APA",
                  stage_samples[[earlier]], stage_samples[[later]])]
  res$mean_earlier <- pdui[[paste0("mean_", earlier)]]
  res$mean_later   <- pdui[[paste0("mean_", later)]]
  res$delta_PDUI   <- res$mean_later - res$mean_earlier
  res$pvalue       <- tt$P.Value
  res$padj         <- NA

  keep <- pdui[[paste0("n_", earlier)]] >= min_per_stage &
          pdui[[paste0("n_", later)]]   >= min_per_stage &
          !is.na(res$pvalue)
  res <- res[keep, ]
  res$padj <- p.adjust(res$pvalue, method = "BH")   # adjust within tested transcripts
  names(res)[names(res) == "mean_earlier"] <- paste0("mean_PDUI_", earlier)
  names(res)[names(res) == "mean_later"]   <- paste0("mean_PDUI_", later)

  res$status <- "not significant"
  res$status[res[[p_column]] < p_cutoff & res$delta_PDUI >=  dpdui_cutoff] <- "longer 3'UTR"
  res$status[res[[p_column]] < p_cutoff & res$delta_PDUI <= -dpdui_cutoff] <- "shorter 3'UTR"

  ex <- get_deseq2(comp)
  if (!is.null(ex)) res <- merge(res, ex, by = "gene_name", all.x = TRUE)

  res <- res[order(res$pvalue), ]
  write.csv(res, file.path(out_folder, paste0("2_tested_", comp, ".csv")), row.names = FALSE)
  sig <- res[res$status != "not significant", ]
  write.csv(sig, file.path(out_folder, paste0("3_significant_", comp, ".csv")), row.names = FALSE)

  n_long  <- sum(res$status == "longer 3'UTR")
  n_short <- sum(res$status == "shorter 3'UTR")
  n_padj  <- sum(res$padj < 0.05 & abs(res$delta_PDUI) >= dpdui_cutoff)
  cat("Tested:", nrow(res), "| longer:", n_long, "| shorter:", n_short,
      "| (padj < 0.05 version:", n_padj, ")\n")
  summary_rows[[comp]] <- data.frame(comparison = comp, tested = nrow(res),
                                     significant = n_long + n_short,
                                     longer = n_long, shorter = n_short,
                                     significant_padj = n_padj,
                                     median_delta_PDUI = round(median(res$delta_PDUI), 4))

  # --- scatter: average PDUI, later vs earlier
  plot_df <- res[order(res$status != "not significant"), ]
  plot_df$status <- factor(plot_df$status, levels = names(status_colors))
  xcol <- paste0("mean_PDUI_", earlier); ycol <- paste0("mean_PDUI_", later)

  scatter <- ggplot(plot_df, aes(.data[[xcol]], .data[[ycol]], colour = status)) +
    geom_point(size = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    scale_colour_manual(values = status_colors, drop = FALSE,
                        labels = c("not significant",
                                   paste0("longer 3'UTR (", n_long, ")"),
                                   paste0("shorter 3'UTR (", n_short, ")"))) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = paste("Average PDUI:", later, "vs", earlier),
         subtitle = paste("coloured: limma", p_column, "<", p_cutoff, "and |delta PDUI| >=", dpdui_cutoff),
         x = paste("Average PDUI,", earlier), y = paste("Average PDUI,", later), colour = NULL) +
    theme_classic(base_size = 12, base_family = fnt)

  # alpha (transparency) makes overlapping points easier to see.
  max_y <- max(max_y, -log10(min(res[[p_column]], na.rm = TRUE)))
  max_x <- max(max_x, max(abs(res$delta_PDUI), na.rm = TRUE))

  volcano <- ggplot(plot_df, aes(delta_PDUI, -log10(.data[[p_column]]), colour = status)) +
    geom_point(size = 0.8, alpha = 0.6) +
    geom_vline(xintercept = c(-dpdui_cutoff, dpdui_cutoff), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = status_colors, drop = FALSE) +
    labs(title = paste("APA:", later, "vs", earlier),
         subtitle = paste0(n_long, " longer, ", n_short, " shorter (", p_column, " < ", p_cutoff,
                           ", |dPDUI| >= ", dpdui_cutoff, ")"),
         x = paste0("delta PDUI (", later, " - ", earlier, ")"),
         y = paste0("-log10 ", p_column, " (limma)"), colour = NULL) +
    theme_classic(base_size = 12, base_family = fnt)
  volcano_list[[comp]] <- volcano

  print(scatter); print(volcano)     # show in RStudio's Plots panel
  ggsave(file.path(out_folder, paste0("APA_scatter_", comp, ".png")), scatter, width = 7, height = 6, dpi = 300)
  ggsave(file.path(out_folder, paste0("APA_scatter_", comp, ".pdf")), scatter, width = 7, height = 6)
}

for (comp in names(volcano_list)) {
  v <- volcano_list[[comp]] + coord_cartesian(xlim = c(-max_x, max_x), ylim = c(0, max_y))
  ggsave(file.path(out_folder, paste0("APA_volcano_", comp, ".png")), v, width = 7, height = 6, dpi = 300)
  ggsave(file.path(out_folder, paste0("APA_volcano_", comp, ".pdf")), v, width = 7, height = 6)
}

apa_summary <- do.call(rbind, summary_rows)
cat("\n===== APA summary =====\n")
print(apa_summary, row.names = FALSE)
write.csv(apa_summary, file.path(out_folder, "4_APA_summary.csv"), row.names = FALSE)

# ---- 7. Wide table: mean PDUI per stage + delta for each comparison ----
wide <- pdui[, c("gene_name", "transcript", "Loci", paste0("mean_", stage_order))]
for (comp in names(comparisons)) {
  x <- comparisons[[comp]]
  wide[[paste0("dPDUI_", comp)]] <- wide[[paste0("mean_", x[1])]] - wide[[paste0("mean_", x[2])]]
}
write.csv(wide, file.path(out_folder, "5_mean_PDUI_per_stage.csv"), row.names = FALSE)

check <- wide[wide$gene_name %in% genes_to_check, ]
write.csv(check, file.path(out_folder, "6_genes_to_check.csv"), row.names = FALSE)
if (nrow(check) > 0) {
  cat("\nGenes to check (mean PDUI per stage):\n")
  print(cbind(check[, 1:2], round(check[, -(1:3)], 2)), row.names = FALSE)
}

# ---- 8. Sample-level checks: replicate correlation, PCA, PDUI by stage ---
complete <- pdui_matrix[complete.cases(pdui_matrix), , drop = FALSE]
complete <- complete[apply(complete, 1, var) > 0, , drop = FALSE]
cat("\nTranscripts with PDUI in all 12 samples:", nrow(complete), "\n")

cors <- round(cor(complete, method = "spearman"), 3)
cat("Spearman correlation of PDUI between samples:\n"); print(cors)
write.csv(cors, file.path(out_folder, "7_replicate_correlation.csv"))

pca <- prcomp(t(complete))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_df <- data.frame(sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2])
pca_df$stage <- samples$stage[match(pca_df$sample, samples$sample)]
pca_df$short <- sub("^SRR133208", "", as.character(pca_df$sample))
pca_plot <- ggplot(pca_df, aes(PC1, PC2, colour = stage, label = short)) +
  geom_point(size = 4) +
  geom_text(vjust = -1.2, size = 3.5, family = fnt, show.legend = FALSE) +
  scale_colour_manual(values = stage_colours) +
  labs(title = "PCA of samples (PDUI values)",
       x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"), colour = "Stage") +
  theme_classic(base_size = 12, base_family = fnt)

long <- data.frame(stage = factor(rep(stage_order, each = nrow(complete)), levels = stage_order),
                   PDUI  = unlist(lapply(stage_order, function(st)
                             rowMeans(complete[, stage_samples[[st]], drop = FALSE]))))
box_plot <- ggplot(long, aes(stage, PDUI, fill = stage)) +
  geom_violin(alpha = 0.5, colour = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = stage_colours, guide = "none") +
  labs(title = "3'UTR usage across differentiation",
       subtitle = paste(nrow(complete), "transcripts measured in all samples (mean of replicates)"),
       x = NULL, y = "PDUI (higher = longer 3'UTR)") +
  theme_classic(base_size = 12, base_family = fnt)

cat("\nMedian PDUI per stage:\n")
print(tapply(long$PDUI, long$stage, median))

print(pca_plot); print(box_plot)     # show in RStudio's Plots panel
for (p in list(list("APA_PCA", pca_plot, 6, 5), list("APA_PDUI_by_stage", box_plot, 6, 5))) {
  ggsave(file.path(out_folder, paste0(p[[1]], ".png")), p[[2]], width = p[[3]], height = p[[4]], dpi = 300)
  ggsave(file.path(out_folder, paste0(p[[1]], ".pdf")), p[[2]], width = p[[3]], height = p[[4]])
}

# ---- 9. Record settings ------------------------------------------------
writeLines(c(
  paste("Date:", Sys.time()),
  paste("DaPars2 folder:", dapars_folder),
  paste("Stages:", paste(stage_order, collapse = " -> ")),
  paste("Comparisons:", paste(names(comparisons), collapse = ", ")),
  paste("min_per_stage:", min_per_stage),
  paste("significance:", p_column, "<", p_cutoff, "| dpdui_cutoff:", dpdui_cutoff),
  "Statistics: one limma model (~0 + stage), contrasts.fit, eBayes; BH-adjusted within each comparison",
  paste("Chromosome files combined:", length(files)),
  "", capture.output(sessionInfo())
), file.path(out_folder, "settings_and_versions.txt"))

# ---- 10. Master workbook: significant transcripts split by direction ----
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
master <- list(summary = apa_summary)
for (comp in names(comparisons)) {
  s <- read.csv(file.path(out_folder, paste0("3_significant_", comp, ".csv")))
  L <- s[s$delta_PDUI > 0, ];  S <- s[s$delta_PDUI < 0, ]
  master[[paste0(comp, "_longer")]]  <- L[order(-L$delta_PDUI), ]
  master[[paste0(comp, "_shorter")]] <- S[order(S$delta_PDUI), ]
}
writexl::write_xlsx(master, file.path(out_folder, "Master_APA_by_stage.xlsx"))
print(sapply(master, nrow))

cat("\nDone. Results are in:", out_folder, "\n")
