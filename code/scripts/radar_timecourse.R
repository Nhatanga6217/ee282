# =====================================================================
#  RADAR: where does m6A go up or down between stages?
#
#  THE IDEA, IN PLAIN WORDS
#   - The INPUT sample = all RNA in the cell (what we used for DESeq2/DaPars2).
#   - The IP sample    = only the RNA pieces that an anti-m6A antibody pulled down.
#   - RADAR chops every gene into 50-nt windows ("bins") and asks, for each bin:
#     "after correcting for how much of this RNA there is (input),
#      is there MORE or LESS antibody pull-down (IP) at stage B than stage A?"
#   - A significant bin = a place where m6A changed between the two stages.
#
#  COMPARISONS (same as the APA analysis)
#   DE_vs_hESC, PP_vs_DE, hILO_vs_PP, hILO_vs_hESC
#   logFC > 0  -> MORE m6A at the second stage (e.g. more at DE than hESC)
#   logFC < 0  -> LESS m6A at the second stage
#
#  NOTE: RADAR recommends 5+ replicates; we have 2. Treat results as
#  exploratory (good for finding candidates, not for final claims).
#
#  INPUT : BAM links made by run_radar.sub, in radar/bams/
#            <sample>.input.bam  and  <sample>.m6A.bam   (RADAR needs these names)
#  OUTPUT: radar/<comparison>/  one CSV of significant regions + a saved R object
#
#  RUN WITH: sbatch run_radar.sub   (not in RStudio: it is too slow/large)
# =====================================================================

suppressMessages(library(RADAR))
cat("RADAR version:", as.character(packageVersion("RADAR")), "\n")

# ---- 1. SETTINGS -----------------------------------------------------
project    <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Ma2022_GSE163963"
bam_folder <- file.path(project, "radar/bams")
out_base   <- file.path(project, "radar")
gtf        <- "/share/crsp/lab/qiny3/nhatanga/reference/gencode.v50.primary_assembly.annotation.gtf"
threads    <- as.integer(Sys.getenv("RADAR_THREADS", Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
cat("Threads used by RADAR:", threads, "\n")

fdr_cutoff  <- 0.1   # RADAR's default significance cut-off (FDR < 0.1)
beta_cutoff <- 0.5   # minimum size of change (log fold change of m6A)

# each comparison = c(reference stage, test stage)
comparisons <- list(DE_vs_hESC   = c("hESC", "DE"),
                    PP_vs_DE     = c("DE",   "PP"),
                    hILO_vs_PP   = c("PP",   "hILO"),
                    hILO_vs_hESC = c("hESC", "hILO"))


# ---- 2. RUN EACH COMPARISON ------------------------------------------
summary_rows <- list()

for (comp in names(comparisons)) {
  ref  <- comparisons[[comp]][1]
  test <- comparisons[[comp]][2]
  samples <- c(paste0(ref, "_", 1:2), paste0(test, "_", 1:2))   # e.g. hESC_1 hESC_2 DE_1 DE_2

  out_dir  <- file.path(out_base, comp)
  out_file <- file.path(out_dir, paste0("RADAR_significant_", comp, ".csv"))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # if this comparison already finished (e.g. job restarted), skip it
  if (file.exists(out_file)) { cat("\n", comp, ": already done, skipping\n"); next }

  cat("\n=====", comp, "=====  samples:", samples, " (", format(Sys.time()), ")\n")

  # (a) count reads in 50-nt bins along every gene, for input and IP
  args <- list(samplenames = samples, gtf = gtf, bamFolder = bam_folder,
               outputDir = out_dir, modification = "m6A",
               strandToKeep = "opposite",      # reverse-stranded library (same as STAR column 3)
               threads = threads, saveOutput = FALSE)
  if ("paired" %in% names(formals(countReads))) args$paired <- TRUE   # our reads are paired-end
  radar <- do.call(countReads, args)

  # (b) correct for sequencing depth
  radar <- normalizeLibrary(radar)

  # (c) correct IP for how much of each gene there is (uses the input)
  radar <- adjustExprLevel(radar)

  # (d) tell RADAR which samples are which stage (reference stage first)
  variable(radar) <- data.frame(stage = factor(c(ref, ref, test, test), levels = c(ref, test)))

  # (e) drop bins with too few reads to test
  radar <- filterBins(radar, minCountsCutOff = 15)

  # (f) the statistical test, bin by bin
  radar <- diffIP_parallel(radar, thread = threads)

  # (g) merge neighbouring significant bins into regions and report them
  radar <- reportResult(radar, cutoff = fdr_cutoff, Beta_cutoff = beta_cutoff, threads = threads)
  res   <- results(radar)

  write.csv(res, out_file, row.names = FALSE)
  saveRDS(radar, file.path(out_dir, paste0("RADAR_object_", comp, ".rds")))   # to look at more later

  # quick summary: how many regions/genes up and down?
  fc_col <- intersect(c("logFC", "beta"), colnames(res))[1]
  gene_col <- intersect(c("name", "gene", "geneID"), colnames(res))[1]
  up   <- if (!is.na(fc_col)) sum(res[[fc_col]] > 0) else NA
  down <- if (!is.na(fc_col)) sum(res[[fc_col]] < 0) else NA
  genes <- if (!is.na(gene_col)) length(unique(res[[gene_col]])) else NA
  cat(comp, ":", nrow(res), "regions in", genes, "genes;", up, "more m6A,", down, "less m6A\n")
  summary_rows[[comp]] <- data.frame(comparison = comp, regions = nrow(res), genes = genes,
                                     more_m6A = up, less_m6A = down)
}


# ---- 3. SUMMARY TABLE ------------------------------------------------
if (length(summary_rows)) {
  summ <- do.call(rbind, summary_rows)
  print(summ, row.names = FALSE)
  write.csv(summ, file.path(out_base, "RADAR_summary.csv"), row.names = FALSE)
}
cat("Done:", format(Sys.time()), "\n")
