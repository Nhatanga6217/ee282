# =====================================================================
#  Pick 10 genes for IGV and make the helper files
#
#  WHAT IT PICKS (padj results; you can swap any gene afterwards)
#     2  longer 3'UTR at hESC -> DE       (main trend)
#     2  shorter 3'UTR at DE -> PP        (main trend)
#     2  longer 3'UTR at PP -> hILO       (main trend)
#     2  zig-zag genes (LSL)
#     1  longer at DE -> PP               (AGAINST the trend)
#     1  shorter at PP -> hILO            (AGAINST the trend)
#   Within each group: biggest change first, but only genes with enough reads
#   to look clear in IGV, and only named genes (no ENSG/LINC/ribosomal/etc.).
#
#  OUTPUT (in timecourse/igv/):
#     IGV_10_genes.csv          the genes, why each was picked, PDUI per stage, IGV location
#     DaPars2_3UTRs.bed         a track showing each 3'UTR (grey) and the
#                               predicted proximal poly(A) site (red)
#     IGV_snapshots_batch.txt   optional: makes all 10 IGV pictures in one click
#
#  HOW TO RUN: RStudio, one section at a time (highlight + Ctrl + Enter)
# =====================================================================


# ---- 1. SETTINGS -------------------------------------------------------
base         <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Ma2022_GSE163963/timecourse"
apa_folder   <- file.path(base, "dapars2/R_results_padj")
pat_folder   <- file.path(base, "dapars2/APA_patterns_padj")
deseq_folder <- file.path(base, "deseq2")
out_folder   <- file.path(base, "igv")
dir.create(out_folder, showWarnings = FALSE)

min_count <- 100      # gene must average >= 100 normalized reads (so IGV tracks aren't empty)
my_genes  <- c("CPE", "HMGA2", "NMT1", "DCTN3", "GLYCTK", "PDX1", "NPHP3")      # genes always want included, e.g. c("STX1A", "PDX1")
auto_pick <- FALSE     # FALSE = use ONLY my_genes (e.g. genes chosen from apa_candidates.R)

need <- c(file.path(deseq_folder, "4_normalized_counts.csv"),
          file.path(apa_folder, "1_all_PDUI_combined.csv"),
          file.path(apa_folder, "5_mean_PDUI_per_stage.csv"),
          file.path(pat_folder, "3_zigzag_LSL_genes.csv"))
need[!file.exists(need)]        # character(0) = nothing missing


# ---- 2. HOW WELL IS EACH GENE EXPRESSED? -------------------------------
nc   <- read.csv(file.path(deseq_folder, "4_normalized_counts.csv"))
nc   <- nc[!duplicated(nc$gene_name), ]
expr <- setNames(rowMeans(nc[, grep("^SRR", names(nc))]), nc$gene_name)   # mean of all 8 samples

# skip unnamed / ribosomal / mitochondrial / antisense / microRNA genes
good_name <- function(g) !grepl("^(ENSG|LINC|LOC|MIR|SNOR|RPL|RPS|MT-)|-AS|^RNU", g)

zigzag <- read.csv(file.path(pat_folder, "3_zigzag_LSL_genes.csv"))$gene_name


# ---- 3. A HELPER THAT PICKS THE TOP n GENES OF ONE GROUP ---------------
pick <- function(comp, direction, n, reason, only = NULL, exclude = c()) {
  a <- read.csv(file.path(apa_folder, paste0("3_significant_", comp, ".csv")))
  a <- if (direction == "longer") a[a$delta_PDUI > 0, ] else a[a$delta_PDUI < 0, ]
  if (!is.null(only)) a <- a[a$gene_name %in% only, ]
  a$mean_count <- expr[a$gene_name]
  a <- a[good_name(a$gene_name) & !is.na(a$mean_count) & a$mean_count >= min_count &
         !(a$gene_name %in% exclude), ]
  a <- a[order(-abs(a$delta_PDUI)), ]            # biggest change first
  a <- a[!duplicated(a$gene_name), ]
  a <- head(a, n)
  if (nrow(a) == 0) return(NULL)
  data.frame(gene = a$gene_name, transcript = a$transcript, reason = reason,
             picked_from = comp, delta_PDUI = round(a$delta_PDUI, 2), padj = signif(a$padj, 2),
             mean_count = round(a$mean_count), Loci = a$Loci,
             proximal_site = a$Predicted_Proximal_APA)
}


# ---- 4. PICK THE 10 GENES ----------------------------------------------
groups <- list(
  list("DE_vs_hESC", "longer",  2, "Longer at DE (main trend)"),
  list("PP_vs_DE",   "shorter", 2, "Shorter at PP (main trend)"),
  list("hILO_vs_PP", "longer",  2, "Longer at hILO (main trend)"),
  list("DE_vs_hESC", "longer",  2, "Zig-zag LSL", zigzag),
  list("PP_vs_DE",   "longer",  1, "Against trend: longer at PP"),
  list("hILO_vs_PP", "shorter", 1, "Against trend: shorter at hILO"))

picks <- NULL
if (!auto_pick) groups <- list()       # skip the automatic picks
for (g in groups) {
  new <- pick(g[[1]], g[[2]], g[[3]], g[[4]],
              only = if (length(g) >= 5) g[[5]] else NULL,
              exclude = picks$gene)                      # no gene picked twice
  picks <- rbind(picks, new)
}

# add any genes you asked for by name (their first measured transcript)
if (length(my_genes)) {
  all_pdui <- read.csv(file.path(apa_folder, "1_all_PDUI_combined.csv"), check.names = FALSE)
  for (g in setdiff(my_genes, picks$gene)) {
    r <- all_pdui[all_pdui$gene_name == g, ][1, ]
    if (is.na(r$gene_name)) { cat(g, "was not measured by DaPars2\n"); next }
    picks <- rbind(picks, data.frame(gene = g, transcript = r$transcript, reason = "Requested",
                   picked_from = NA, delta_PDUI = NA, padj = NA,
                   mean_count = round(expr[g]), Loci = r$Loci, proximal_site = r$Predicted_Proximal_APA))
  }
}


# ---- 5. ADD PDUI PER STAGE AND THE IGV LOCATION ------------------------
wide  <- read.csv(file.path(apa_folder, "5_mean_PDUI_per_stage.csv"))
m     <- match(picks$transcript, wide$transcript)
for (st in c("hESC", "DE", "PP", "hILO")) picks[[paste0("PDUI_", st)]] <- round(wide[m, paste0("mean_", st)], 2)

# Loci looks like chr1:1000-5000  ->  split into chr, start, end
loc <- do.call(rbind, strsplit(picks$Loci, "[:-]"))
picks$chr   <- loc[, 1]
picks$start <- as.numeric(loc[, 2])
picks$end   <- as.numeric(loc[, 3])

# show the 3'UTR plus a margin on each side (20% of its length, at least 500 nt)
pad <- pmax(500, round(0.2 * (picks$end - picks$start)))
picks$IGV_location <- paste0(picks$chr, ":", picks$start - pad, "-", picks$end + pad)

print(picks[, c("gene", "reason", "delta_PDUI", "padj", "mean_count",
                "PDUI_hESC", "PDUI_DE", "PDUI_PP", "PDUI_hILO", "IGV_location")], row.names = FALSE)
write.csv(picks, file.path(out_folder, "IGV_10_genes.csv"), row.names = FALSE)


# ---- 6. BED TRACK: 3'UTR (grey) + PREDICTED PROXIMAL SITE (red) --------
# BED counts from 0, so start - 1
prox <- suppressWarnings(as.numeric(picks$proximal_site))
utr_lines  <- paste(picks$chr, picks$start - 1, picks$end, paste0(picks$gene, "_3UTR"),
                    0, ".", picks$start - 1, picks$end, "150,150,150", sep = "\t")
prox_lines <- paste(picks$chr, prox - 10, prox + 10, paste0(picks$gene, "_proximal_pA"),
                    0, ".", prox - 10, prox + 10, "200,0,0", sep = "\t")[!is.na(prox)]
writeLines(c('track name="DaPars2 3UTR and proximal site" itemRgb="On"', utr_lines, prox_lines),
           file.path(out_folder, "DaPars2_3UTRs.bed"))


# ---- 7. OPTIONAL: IGV BATCH FILE (all 10 pictures in one go) -----------
# In IGV: load your tracks first, then Tools > Run Batch Script > pick this file.
# Edit the snapshotDirectory line to a folder on YOUR computer first.
batch <- c("snapshotDirectory C:/Users/YOUR_NAME/Desktop/IGV_snapshots",
           "maxPanelHeight 600",
           unlist(lapply(seq_len(nrow(picks)), function(i)
             c(paste("goto", picks$IGV_location[i]),
               paste0("snapshot ", sprintf("%02d", i), "_", picks$gene[i], ".png")))))
writeLines(batch, file.path(out_folder, "IGV_snapshots_batch.txt"))

list.files(out_folder)
