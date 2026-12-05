#  m6A (RADAR) vs 3'UTR length (DaPars2)
#
#  QUESTIONS, ONE SECTION EACH
#   3. How many regions gain or lose m6A at each step?
#   4. Is m6A where it should be (near the stop codon and in 3'UTRs)?
#      -> a check that the m6A IP and RADAR worked
#   5. Are genes whose 3'UTR changed more likely to change m6A too?
#   6. Does the m6A change sit in the alternative part of the 3'UTR
#      (between the proximal and distal poly(A) sites - the piece that is
#      gained or lost)?
#   7. Candidate genes, and NEW candidates (3'UTR change + m6A change
#      in the alternative region at the same step)
#
#  RADAR's logFC: > 0 = MORE m6A at the later stage, < 0 = LESS.
#  RADAR already kept only regions with FDR < 0.1 and |logFC| > 0.5.
#  With n = 2 per stage these are candidates; a stricter set
#  (|logFC| >= 1, "strong") is reported alongside.
#
#  OUTPUT: timecourse/m6A_vs_APA/   (CSV tables, one Excel file, IGV tracks)

# ---- 1. SETTINGS -------------------------------------------------------
project    <- "/share/crsp/lab/qiny3/nhatanga/SRA_files/Ma2022_GSE163963"
radar_dir  <- file.path(project, "radar")
apa_dir    <- file.path(project, "timecourse/dapars2/R_results_padj")
pat_file   <- file.path(project, "timecourse/dapars2/APA_patterns_padj/1_all_gene_patterns.csv")
igv_dir    <- file.path(project, "timecourse/igv")
out_dir    <- file.path(project, "timecourse/m6A_vs_APA")
gtf        <- "/share/crsp/lab/qiny3/nhatanga/reference/gencode.v50.primary_assembly.annotation.gtf"
names_file <- "/share/crsp/lab/qiny3/nhatanga/reference/gencode_v50_gene_names.txt"
dir.create(out_dir, showWarnings = FALSE)

strong_cutoff <- 1      # |logFC| >= 1 (2-fold) = "strong" m6A change
stop_window   <- 200    # "near stop codon" = within 200 nt either side

comparisons <- c("DE_vs_hESC", "PP_vs_DE", "hILO_vs_PP", "hILO_vs_hESC")
global_direction <- c(DE_vs_hESC = "L", PP_vs_DE = "S", hILO_vs_PP = "L", hILO_vs_hESC = "L")
my_genes <- c("CPE", "HMGA2", "NMT1", "DCTN3", "GLYCTK", "PDX1", "NPHP3")

for (pkg in c("writexl")) if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
suppressMessages({ library(GenomicRanges); library(GenomicFeatures) })

# which RADAR comparisons are finished?
done <- comparisons[file.exists(file.path(radar_dir, comparisons,
                                paste0("RADAR_significant_", comparisons, ".csv")))]
done                                  # e.g. "DE_vs_hESC" "PP_vs_DE"


# ---- 2. GENE MODEL (built once, then reused) ---------------------------
db_file <- file.path(out_dir, "gencode_v50_txdb.sqlite")
if (file.exists(db_file)) {
  txdb <- AnnotationDbi::loadDb(db_file)
} else {
  mk <- if (requireNamespace("txdbmaker", quietly = TRUE)) txdbmaker::makeTxDbFromGFF else makeTxDbFromGFF
  txdb <- mk(gtf, format = "gtf")
  AnnotationDbi::saveDb(txdb, db_file)
}

# gene ID -> gene name (same table DESeq2 used)
gt <- read.table(names_file, sep = "\t", col.names = c("gene_id", "gene_name"), quote = "", comment.char = "")
strip <- function(x) sub("\\..*$", "", x)                 # ENSG...18 -> ENSG...
id2name <- setNames(gt$gene_name, strip(gt$gene_id))

# gene strand by name (needed to know which side of the proximal site is "alternative")
g <- genes(txdb)
gene_strand <- setNames(as.character(strand(g)), id2name[strip(names(g))])
gene_strand <- gene_strand[!duplicated(names(gene_strand)) & !is.na(names(gene_strand))]

# features for section 4
utr3 <- unlist(threeUTRsByTranscript(txdb))
utr5 <- unlist(fiveUTRsByTranscript(txdb))
cds_all <- cds(txdb)
cds_tx  <- range(cdsBy(txdb, by = "tx"))                   # one CDS span per transcript
stops   <- resize(unlist(cds_tx), width = 1, fix = "end")  # last base of the CDS = stop codon
stop_zone <- resize(stops, width = 2 * stop_window + 1, fix = "center")
gene_body <- g


# ---- 3. READ RADAR RESULTS ----------------------------------------------
radar <- list()
for (comp in done) {
  r <- read.csv(file.path(radar_dir, comp, paste0("RADAR_significant_", comp, ".csv")))
  r$gene_name <- unname(id2name[strip(r$name)])
  r$change    <- ifelse(r$logFC > 0, "more m6A", "less m6A")
  r$strong    <- abs(r$logFC) >= strong_cutoff
  radar[[comp]] <- r
}

count_tab <- do.call(rbind, lapply(done, function(comp) {
  r <- radar[[comp]]
  data.frame(comparison = comp, regions = nrow(r), genes = length(unique(r$gene_name)),
             more_m6A = sum(r$logFC > 0), less_m6A = sum(r$logFC < 0),
             strong_more = sum(r$strong & r$logFC > 0), strong_less = sum(r$strong & r$logFC < 0))
}))
print(count_tab, row.names = FALSE)


# ---- 4. WHERE ARE THE m6A CHANGES? (sanity check) -----------------------
# Each region gets ONE label, in this order of priority:
#   near stop codon > 3'UTR > coding (CDS) > 5'UTR > intron > outside genes
where_is <- function(gr) {
  lab <- rep("outside genes", length(gr))
  lab[overlapsAny(gr, gene_body)] <- "intron"
  lab[overlapsAny(gr, utr5)]      <- "5'UTR"
  lab[overlapsAny(gr, cds_all)]   <- "CDS"
  lab[overlapsAny(gr, utr3)]      <- "3'UTR"
  lab[overlapsAny(gr, stop_zone)] <- "near stop codon"
  factor(lab, levels = c("5'UTR", "CDS", "near stop codon", "3'UTR", "intron", "outside genes"))
}
loc_tab <- NULL
for (comp in done) {
  r  <- radar[[comp]]
  gr <- GRanges(r$chr, IRanges(r$start, r$end), strand = r$strand)   # RADAR regions: 50-nt bins, start..end inclusive
  r$location <- where_is(gr)
  radar[[comp]] <- r
  tab <- table(r$location)
  loc_tab <- rbind(loc_tab, data.frame(comparison = comp, t(as.matrix(round(100 * tab / sum(tab), 1))),
                                       check.names = FALSE))
}
cat("\n% of m6A-change regions in each part of the gene:\n")
print(loc_tab, row.names = FALSE)
# Expect most in 'near stop codon' + '3'UTR' (+ CDS). Lots in 'intron' would suggest noise.


# ---- 5. DO 3'UTR-CHANGE GENES ALSO CHANGE m6A? ---------------------------
# Universe = genes DaPars2 could test at that step.
# For each step: % of APA genes with an m6A change vs % of other tested genes.
overlap_tab <- NULL
for (comp in intersect(done, sub("^2_tested_(.*)\\.csv$", "\\1", list.files(apa_dir, "^2_tested_")))) {
  tested <- read.csv(file.path(apa_dir, paste0("2_tested_", comp, ".csv")))
  tested_genes <- unique(tested$gene_name)
  apa_genes    <- unique(tested$gene_name[tested$status != "not significant"])
  m6a_genes    <- unique(radar[[comp]]$gene_name)
  m6a_strong   <- unique(radar[[comp]]$gene_name[radar[[comp]]$strong])

  a  <- tested_genes %in% apa_genes
  m  <- tested_genes %in% m6a_genes
  ft <- fisher.test(table(factor(a, c(FALSE, TRUE)), factor(m, c(FALSE, TRUE))))
  overlap_tab <- rbind(overlap_tab, data.frame(
    comparison = comp, tested_genes = length(tested_genes), APA_genes = sum(a),
    pct_APA_genes_with_m6A_change   = round(100 * mean(m[a]), 1),
    pct_other_genes_with_m6A_change = round(100 * mean(m[!a]), 1),
    pct_APA_genes_strong_m6A        = round(100 * mean((tested_genes %in% m6a_strong)[a]), 1),
    pct_other_genes_strong_m6A      = round(100 * mean((tested_genes %in% m6a_strong)[!a]), 1),
    odds_ratio = round(unname(ft$estimate), 2), fisher_p = signif(ft$p.value, 2)))
}
print(overlap_tab, row.names = FALSE)
# odds_ratio > 1 (with small p) = APA genes change m6A MORE often than other genes


# ---- 6. m6A IN THE ALTERNATIVE PART OF THE 3'UTR -------------------------
# Alternative region = from the proximal poly(A) site to the end of the 3'UTR
# (the stretch only long transcripts have). Plus strand: proximal -> end;
# minus strand: start -> proximal.
alt_region <- function(tested) {
  loc <- do.call(rbind, strsplit(tested$Loci, "[:-]"))
  chr <- loc[, 1]; s <- as.numeric(loc[, 2]); e <- as.numeric(loc[, 3])
  prox <- suppressWarnings(as.numeric(tested$Predicted_Proximal_APA))
  str  <- unname(gene_strand[tested$gene_name])
  ok   <- !is.na(prox) & !is.na(str) & prox > s & prox < e
  st <- ifelse(str == "+", prox, s); en <- ifelse(str == "+", e, prox)
  list(gr = GRanges(chr[ok], IRanges(st[ok], en[ok]), strand = str[ok]), rows = which(ok))
}

alt_tab <- NULL; alt_hits <- list()
for (comp in intersect(done, sub("^2_tested_(.*)\\.csv$", "\\1", list.files(apa_dir, "^2_tested_")))) {
  tested <- read.csv(file.path(apa_dir, paste0("2_tested_", comp, ".csv")))
  ar <- alt_region(tested)
  t2 <- tested[ar$rows, ]
  r  <- radar[[comp]]
  rg <- GRanges(r$chr, IRanges(r$start, r$end), strand = r$strand)
  hits <- findOverlaps(ar$gr, rg)                      # same strand only

  t2$m6A_in_alt   <- seq_len(nrow(t2)) %in% queryHits(hits)
  # strongest m6A change in the alternative region, per transcript
  best <- tapply(r$logFC[subjectHits(hits)], queryHits(hits), function(x) x[which.max(abs(x))])
  t2$m6A_logFC_alt <- NA; t2$m6A_logFC_alt[as.integer(names(best))] <- round(best, 2)

  sig <- t2$status != "not significant"
  ft  <- fisher.test(table(factor(sig, c(FALSE, TRUE)), factor(t2$m6A_in_alt, c(FALSE, TRUE))))
  alt_tab <- rbind(alt_tab, data.frame(
    comparison = comp, transcripts = nrow(t2), APA_transcripts = sum(sig),
    pct_APA_with_m6A_in_alt   = round(100 * mean(t2$m6A_in_alt[sig]), 1),
    pct_other_with_m6A_in_alt = round(100 * mean(t2$m6A_in_alt[!sig]), 1),
    longer_more_m6A  = sum(sig & t2$delta_PDUI > 0 & t2$m6A_logFC_alt > 0, na.rm = TRUE),
    longer_less_m6A  = sum(sig & t2$delta_PDUI > 0 & t2$m6A_logFC_alt < 0, na.rm = TRUE),
    shorter_more_m6A = sum(sig & t2$delta_PDUI < 0 & t2$m6A_logFC_alt > 0, na.rm = TRUE),
    shorter_less_m6A = sum(sig & t2$delta_PDUI < 0 & t2$m6A_logFC_alt < 0, na.rm = TRUE),
    odds_ratio = round(unname(ft$estimate), 2), fisher_p = signif(ft$p.value, 2)))

  keep <- sig & t2$m6A_in_alt
  if (any(keep)) {
    h <- t2[keep, c("gene_name", "transcript", "delta_PDUI", "padj", "m6A_logFC_alt", "Loci")]
    h$comparison <- comp
    h$UTR_change <- ifelse(h$delta_PDUI > 0, "L", "S")
    h$against_trend <- h$UTR_change != global_direction[comp]
    alt_hits[[comp]] <- h
  }
}
print(alt_tab, row.names = FALSE)
# Note: a longer 3'UTR has more sequence that can carry m6A, so some link between
# "longer" and "more m6A" in this region is expected - interpret direction carefully.


# ---- 7. CANDIDATES ---------------------------------------------------------
# (a) your 7 genes: every m6A change at each finished step
mine <- do.call(rbind, lapply(done, function(comp) {
  r <- radar[[comp]][radar[[comp]]$gene_name %in% my_genes, ]
  if (!nrow(r)) return(NULL)
  data.frame(comparison = comp, gene = r$gene_name, location = as.character(r$location),
             logFC = round(r$logFC, 2), p_value = signif(r$p_value, 2),
             region = paste0(r$chr, ":", r$start, "-", r$end))
}))
cat("\nm6A changes in your 7 genes:\n"); print(mine, row.names = FALSE)
cat("Genes with no m6A change at any finished step:",
    paste(setdiff(my_genes, mine$gene), collapse = ", "), "\n")

# (b) NEW candidates: significant 3'UTR change + m6A change in the alternative region
new_cand <- do.call(rbind, alt_hits)
if (!is.null(new_cand)) {
  pat <- read.csv(pat_file)
  new_cand$pattern <- pat$pattern[match(new_cand$gene_name, pat$gene_name)]
  new_cand <- new_cand[order(!new_cand$against_trend, -abs(new_cand$m6A_logFC_alt)), ]
  cat("\nNew candidates (3'UTR change + m6A change in the alternative region):",
      nrow(new_cand), "transcripts;", sum(new_cand$against_trend), "go against the trend\n")
  print(head(new_cand[, c("gene_name", "comparison", "pattern", "UTR_change", "against_trend",
                          "delta_PDUI", "m6A_logFC_alt")], 20), row.names = FALSE)
}


# ---- 8. SAVE TABLES + IGV TRACKS -------------------------------------------
write.csv(count_tab,   file.path(out_dir, "1_m6A_counts.csv"), row.names = FALSE)
write.csv(loc_tab,     file.path(out_dir, "2_m6A_locations.csv"), row.names = FALSE)
write.csv(overlap_tab, file.path(out_dir, "3_APA_vs_m6A_genes.csv"), row.names = FALSE)
write.csv(alt_tab,     file.path(out_dir, "4_m6A_in_alternative_UTR.csv"), row.names = FALSE)
if (!is.null(mine))     write.csv(mine,     file.path(out_dir, "5_my_genes_m6A.csv"), row.names = FALSE)
if (!is.null(new_cand)) write.csv(new_cand, file.path(out_dir, "6_new_candidates.csv"), row.names = FALSE)
writexl::write_xlsx(Filter(Negate(is.null), list(
  m6A_counts = count_tab, m6A_locations = loc_tab, APA_vs_m6A_genes = overlap_tab,
  m6A_in_alt_UTR = alt_tab, my_genes = mine, new_candidates = new_cand)),
  file.path(out_dir, "m6A_vs_APA.xlsx"))

# IGV: one track per comparison, red = more m6A, blue = less
for (comp in done) {
  r <- radar[[comp]]
  bed <- data.frame(r$chr, r$start - 1, r$end, paste0(r$gene_name, "_", round(r$logFC, 2)), 0, r$strand,
                    r$start - 1, r$end, ifelse(r$logFC > 0, "200,0,0", "0,0,200"))
  f <- file.path(igv_dir, paste0("RADAR_", comp, ".bed"))
  writeLines(paste0('track name="m6A change ', comp, '" itemRgb="On"'), f)
  write.table(bed, f, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, append = TRUE)
}
list.files(out_dir); list.files(igv_dir, pattern = "^RADAR_")
