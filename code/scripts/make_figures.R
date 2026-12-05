# Figures 1, 4 and 5 of the final project, from the DESeq2 output.
#   Figure 1  stage markers, reads per million, shaded by log2(RPM + 1)
#   Figure 4  poly(A) machinery expression relative to hESC
#   Figure 5  proliferation score, mean z of 20 cell-cycle genes
# Figure 2 comes from deseq2_cluster.R, Figures 3 and 8 from dapars2_limma.R,
# Figures 6 and 7 from m6a_vs_apa.R.
# ---------------------------- settings ------------------------------
project     <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Ma2022_GSE163963/timecourse"
count_folder<- file.path(project, "bam")
deseq2_folder <- file.path(project, "deseq2")
out_folder  <- file.path(project, "figures")

samples <- data.frame(
  sample = c("SRR13320883", "SRR13320884",     # hESC
             "SRR13320887", "SRR13320888",     # definitive endoderm
             "SRR13320891", "SRR13320892",     # pancreatic progenitor
             "SRR13320895", "SRR13320896"),    # islet-like organoid
  stage  = rep(c("hESC", "DE", "PP", "hILO"), each = 2),
  stringsAsFactors = FALSE
)
stage_order <- c("hESC", "DE", "PP", "hILO")
stage_colours <- c(hESC = "#4C72B0", DE = "#55A868", PP = "#DD8452", hILO = "#C44E52")

count_column <- 4

markers <- c("POU5F1", "NANOG", "SOX17", "FOXA2", "PDX1", "NKX6-1", "INS", "GCG")
marker_labels <- c(POU5F1 = "Oct-3/4")   # display names where they differ

# Figure 4: cleavage and polyadenylation machinery
machinery <- c("CPSF4", "CSTF3", "PCF11", "NUDT21", "CPSF7", "PABPN1")
machinery_colours <- c(CPSF4 = "#C44E52", CSTF3 = "#DD8452", PCF11 = "#E0A458",
                       NUDT21 = "#4C72B0", CPSF7 = "#64B5D9", PABPN1 = "#8172B2")

cell_cycle <- c("MKI67", "PCNA", "TOP2A", "CCNB1", "CCNA2", "CDK1", "PLK1",
                "AURKA", "AURKB", "BUB1", "CDC20", "MCM2", "MCM3", "MCM4",
                "MCM5", "MCM6", "MCM7", "E2F1", "CCNE1", "RRM2")

fnt <- "sans"
# ---------------------------------------------------------------------

library(ggplot2)
dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)
samples$stage <- factor(samples$stage, levels = stage_order)

# ---- FIGURE 1: stage markers as reads per million --------------------
read_star <- function(id) {
  f <- file.path(count_folder, paste0(id, "_ReadsPerGene.out.tab"))
  if (!file.exists(f)) stop("Missing STAR counts: ", f)
  d <- read.table(f, header = FALSE, row.names = 1)
  d <- d[-(1:4), , drop = FALSE]          # drop STAR's 4 summary rows
  setNames(d[[count_column - 1]], rownames(d))
}
counts <- sapply(samples$sample, read_star)
rpm    <- sweep(counts, 2, colSums(counts), "/") * 1e6

nc <- read.csv(file.path(deseq2_folder, "4_normalized_counts.csv"),
               stringsAsFactors = FALSE)
id_col <- if ("gene_id" %in% names(nc)) "gene_id" else names(nc)[1]
map <- setNames(nc$gene_name, sub("\\..*$", "", nc[[id_col]]))
rownames(rpm) <- map[sub("\\..*$", "", rownames(rpm))]
rpm <- rpm[!is.na(rownames(rpm)) & !duplicated(rownames(rpm)), ]

miss <- setdiff(markers, rownames(rpm))
if (length(miss)) cat("NOTE: markers not found:", paste(miss, collapse = ", "), "\n")

m <- rpm[intersect(markers, rownames(rpm)), samples$sample, drop = FALSE]
long <- do.call(rbind, lapply(rownames(m), function(g)
  data.frame(gene = g, sample = samples$sample, stage = samples$stage,
             rpm = as.numeric(m[g, ]), stringsAsFactors = FALSE)))
long$label <- ifelse(long$gene %in% names(marker_labels),
                     marker_labels[long$gene], long$gene)
long$label <- factor(long$label, levels = rev(unique(
  ifelse(markers %in% names(marker_labels), marker_labels[markers], markers))))
long$sample <- factor(long$sample, levels = samples$sample)
long$fill   <- log2(long$rpm + 1)

fig1 <- ggplot(long, aes(sample, label, fill = fill)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = round(rpm),
                colour = fill > max(long$fill) * 0.45), size = 3.4, show.legend = FALSE) +
  scale_fill_gradient(low = "#FFFFFF", high = "#B2182B", name = "log2(RPM + 1)") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#333333")) +
  scale_x_discrete(labels = sub("^SRR133208", "", samples$sample)) +
  labs(title = "Stage marker expression across differentiation",
       subtitle = "Reads per million (STAR gene counts)", x = NULL, y = NULL) +
  theme_minimal(base_size = 11, base_family = fnt) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(face = "italic"),
        plot.title = element_text(face = "bold"))
print(fig1)
ggsave(file.path(out_folder, "figure1.png"), fig1, width = 9, height = 5, dpi = 300)

# ---- FIGURE 4: cleavage and polyadenylation machinery ----------------
nc2 <- nc[!duplicated(nc$gene_name), ]
rownames(nc2) <- nc2$gene_name
stage_mean <- function(g) sapply(stage_order, function(s)
  mean(as.numeric(nc2[g, samples$sample[samples$stage == s]])))

mach <- do.call(rbind, lapply(intersect(machinery, rownames(nc2)), function(g) {
  v <- stage_mean(g)
  data.frame(gene = g, stage = stage_order,
             rel = log2((v + 1) / (v[["hESC"]] + 1)), stringsAsFactors = FALSE)
}))
mach$stage <- factor(mach$stage, levels = stage_order)
mach$gene  <- factor(mach$gene, levels = machinery)

fig4 <- ggplot(mach, aes(stage, rel, colour = gene, group = gene)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 0.8) + geom_point(size = 2.4) +
  scale_colour_manual(values = machinery_colours, name = NULL) +
  labs(title = "Poly(A) machinery expression across differentiation",
       x = NULL,
       y = "Expression vs hESC (log2)\n(0 = same, -1 = half, +1 = double)",
       caption = paste("DESeq2-normalized counts, mean of 2 replicates.",
                       "Dashed line = hESC level.")) +
  theme_bw(base_size = 11, base_family = fnt) +
  theme(panel.grid.minor = element_blank(),
        plot.caption = element_text(hjust = 0, colour = "grey30", size = 8))
print(fig4)
ggsave(file.path(out_folder, "figure4.png"), fig4, width = 7, height = 4, dpi = 300)

# ---- FIGURE 5: proliferation score ------------------------------------
# stages can be compared on a common scale.
cc <- intersect(cell_cycle, rownames(nc2))
cat("cell-cycle genes used:", length(cc), "of", length(cell_cycle), "\n")
mat <- log2(as.matrix(nc2[cc, samples$sample]) + 1)
z   <- t(scale(t(mat)))                       # z score within each gene
score <- colMeans(z, na.rm = TRUE)

ps <- data.frame(sample = samples$sample, stage = samples$stage,
                 score = as.numeric(score))
ps_stage <- aggregate(score ~ stage, ps, mean)
ps_stage$stage <- factor(ps_stage$stage, levels = stage_order)

fig5 <- ggplot(ps_stage, aes(stage, score, colour = stage)) +
  geom_point(size = 4.5) +
  scale_colour_manual(values = stage_colours, guide = "none") +
  labs(title = "Proliferation score by stage", x = NULL,
       y = "Proliferation score (mean z)") +
  theme_bw(base_size = 11, base_family = fnt) +
  theme(panel.grid.minor = element_blank())
print(fig5)
ggsave(file.path(out_folder, "figure5.png"), fig5, width = 5, height = 3.2, dpi = 300)

write.csv(ps, file.path(out_folder, "proliferation_score_per_sample.csv"), row.names = FALSE)

# ---- how the score relates to median PDUI -----------------------------
# correlated with median PDUI across the eight samples.
pdui_file <- file.path(project, "dapars2", "R_results_padj", "1_all_PDUI_combined.csv")
if (file.exists(pdui_file)) {
  pd <- read.csv(pdui_file, stringsAsFactors = FALSE)
  med <- sapply(samples$sample, function(s) median(pd[[s]], na.rm = TRUE))
  ct  <- cor.test(as.numeric(med), ps$score, method = "spearman")
  cat(sprintf("median PDUI vs proliferation score: rho = %+.3f, P = %s\n",
              ct$estimate, format.pval(ct$p.value, digits = 2)))
} else {
  cat("No combined PDUI file yet - run dapars2_limma.R to get the correlation.\n")
}

cat("\nDone. Figures are in:", out_folder, "\n")
