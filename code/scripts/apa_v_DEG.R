# =====================================================================
# Exploratory: how does the 3'UTR change relate to the expression change?
#
# THE QUESTION, IN PLAIN WORDS
#   For each candidate gene, at each step of the time course, we know two
#   things:
#       (a) did the 3'UTR get longer or shorter, and was that significant
#       (b) did the amount of the gene go up or down, and was that significant
#   This script puts (a) and (b) side by side and describes what it finds.
#
# NO DIRECTION IS ASSUMED
#   It is tempting to expect "longer 3'UTR -> more miRNA sites -> gene goes
#   down", but that is not something we know here. A longer 3'UTR can add a
#   destabilising element or a stabilising one; which it is depends on the
#   specific sequence, and we have not looked at the sequences. Alternative
#   polyadenylation can also change where a transcript is sent or how well
#   it is translated while leaving the amount of it unchanged.
#
#   So this script does not score genes against a prediction. It reports
#   what the four combinations look like, measures whether there is ANY
#   association between the two directions, and says which way it leans if
#   there is one. Every candidate is compared against the background of all
#   genes, so a lean can be judged against what the dataset does generally.
#
#   "No association" is a perfectly good answer. It would mean 3'UTR length
#   and expression level are regulated separately in these cells, which is
#   what the genome-wide numbers already suggested (APA genes are DEGs at
#   about the same rate as any other gene).
#
# IMPORTANT: this does NOT judge the APA calls. A gene whose expression is
#   flat is not a better candidate than one whose expression moves. PDUI is
#   a ratio measured inside the gene, so it does not care how much of the
#   gene there is. This script is only about whether the two changes travel
#   together.
#
# WHAT IT WRITES  (into out_folder)
#   1_APA_vs_expression_per_gene.csv   one row per gene per step, both results
#   2_direction_summary.csv            the 2x2 counts, association test, correlation
#   3_APA_vs_expression.png            scatter, candidates on the genome-wide cloud
#
# Run:  Rscript APA_vs_expression_candidates.R 2>&1 | tee apa_vs_expr.log
# =====================================================================


# ========================= SETTINGS =========================
base      <- "/share/crsp/lab/qiny3/nhatanga"
dapars    <- file.path(base, "SRA_files/Ma2022_GSE163963/timecourse/dapars2/R_results_padj")
deseq_dir <- file.path(base, "SRA_files/Ma2022_GSE163963/timecourse/deseq2")
ranked_file <- file.path(base, "candidate_genes/ma_top/igv_genes.txt")
out_folder  <- file.path(base, "candidate_genes/apa_vs_expression")

trajectory_genes <- c("CPE", "HMGA2", "NMT1", "DCTN3", "PDX1", "NPHP3")
m6A_genes        <- c("NUDT21", "MAGT1", "ZFAND6", "AGO1", "TCF19", "PPP2R3B")

# significance thresholds (same as the rest of the project)
APA_PADJ  <- 0.05
APA_DELTA <- 0.10
EXPR_PADJ <- 0.05
EXPR_FC   <- 1.5      # fold change, converted to log2 below

comparisons <- c("DE_vs_hESC", "PP_vs_DE", "hILO_vs_PP", "hILO_vs_hESC")
fnt <- "sans"
# ======================= END OF SETTINGS =====================


library(ggplot2)
dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)
EXPR_LFC <- log2(EXPR_FC)


# ---- STEP 1: the candidate list --------------------------------------
if (!file.exists(ranked_file)) stop("Can't find ", ranked_file)
ranked_genes <- read.table(ranked_file, sep = "\t", stringsAsFactors = FALSE)[, 1]
candidates <- unique(c(ranked_genes, trajectory_genes, m6A_genes))
route_of <- function(g) paste(c(
  if (g %in% ranked_genes)     "ranked",
  if (g %in% trajectory_genes) "trajectory",
  if (g %in% m6A_genes)        "m6A"), collapse = "+")
cat("Candidates:", length(candidates), "\n\n")


# ---- STEP 2: merge APA and expression, for EVERY gene ----------------
# (every gene, not just candidates, so the candidates have a background
#  to be compared against)
merged <- list()
for (comp in comparisons) {
  af <- file.path(dapars,    paste0("2_tested_", comp, ".csv"))
  ef <- file.path(deseq_dir, paste0("1_all_genes_", comp, ".csv"))
  if (!file.exists(af)) { cat("skipping, no APA file:", basename(af), "\n"); next }
  if (!file.exists(ef)) { cat("skipping, no DESeq2 file:", basename(ef), "\n"); next }

  a <- read.csv(af, stringsAsFactors = FALSE)
  dcol <- if ("delta_PDUI" %in% names(a)) "delta_PDUI" else "delta"
  a <- a[order(a$padj), ]; a <- a[!duplicated(a$gene_name), ]   # best transcript per gene

  e <- read.csv(ef, stringsAsFactors = FALSE)
  e <- e[!duplicated(e$gene_name), ]

  i <- match(a$gene_name, e$gene_name)
  d <- data.frame(
    gene        = a$gene_name,
    comparison  = comp,
    delta_PDUI  = round(a[[dcol]], 3),
    apa_padj    = a$padj,
    expr_log2FC = round(e$log2FoldChange[i], 3),
    expr_padj   = e$padj[i],
    baseMean    = round(e$baseMean[i]),
    stringsAsFactors = FALSE)

  d$apa_sig  <- !is.na(d$apa_padj)  & d$apa_padj  < APA_PADJ &
                abs(d$delta_PDUI) >= APA_DELTA
  d$expr_sig <- !is.na(d$expr_padj) & d$expr_padj < EXPR_PADJ &
                abs(d$expr_log2FC) >= EXPR_LFC

  d$apa_dir  <- ifelse(!d$apa_sig,  "ns", ifelse(d$delta_PDUI  > 0, "longer", "shorter"))
  d$expr_dir <- ifelse(!d$expr_sig, "ns", ifelse(d$expr_log2FC > 0, "up",     "down"))

  merged[[comp]] <- d
}
all_genes <- do.call(rbind, merged)
if (is.null(all_genes)) stop("No comparisons could be read - check the paths at the top")

# ---- put the comparisons in developmental order, not alphabetical ----
# The three consecutive steps first, then the endpoint comparison, which is
# a summary of the whole time course rather than another step.
step_label <- c(DE_vs_hESC   = "hESC → DE",
                PP_vs_DE     = "DE → PP",
                hILO_vs_PP   = "PP → hILO",
                hILO_vs_hESC = "hESC → hILO  (endpoints)")
all_genes$step <- factor(unname(step_label[all_genes$comparison]),
                         levels = unname(step_label[comparisons]))
all_genes$comparison <- factor(all_genes$comparison, levels = comparisons)


# ---- STEP 3: label the combination, with no direction assumed --------
# "3'UTR only" is split in two. A gene can fail the expression test either
# because nothing happened, or because something small but real happened
# that did not reach the 1.5-fold cut. Those are different claims, and
# only the first one is "expression did not change".
all_genes$expr_small <- !is.na(all_genes$expr_padj) &
                        all_genes$expr_padj < EXPR_PADJ &
                        abs(all_genes$expr_log2FC) < EXPR_LFC

all_genes$relationship <- with(all_genes,
  ifelse(apa_dir == "ns" & expr_dir == "ns", "neither changes",
  ifelse(apa_dir == "ns",                    "expression only",
  ifelse(expr_dir == "ns" & expr_small,      "3'UTR only (expression shift under 1.5x)",
  ifelse(expr_dir == "ns",                   "3'UTR only (expression flat)",
         paste0(apa_dir, " + ", expr_dir))))))
all_genes$both_changed <- all_genes$apa_dir %in% c("longer","shorter") &
                          all_genes$expr_dir %in% c("up","down")


# ---- STEP 4: the candidate table -------------------------------------
cand <- all_genes[all_genes$gene %in% candidates, ]
cand$route <- sapply(cand$gene, route_of)
cand <- cand[order(cand$gene, cand$comparison),
             c("gene","route","comparison","step","delta_PDUI","apa_padj","apa_dir",
               "expr_log2FC","expr_padj","expr_dir","baseMean",
               "relationship","both_changed","expr_small")]
cand$apa_padj  <- signif(cand$apa_padj, 2)
cand$expr_padj <- signif(cand$expr_padj, 2)
write.csv(cand, file.path(out_folder, "1_APA_vs_expression_per_gene.csv"), row.names = FALSE)

cat("=========== CANDIDATES: 3'UTR change beside expression change ===========\n")
# show only the rows where the 3'UTR actually changed - the rest is noise
show <- cand[cand$apa_dir != "ns", ]
print(show[, setdiff(names(show), c("both_changed","expr_small","comparison"))],
      row.names = FALSE)

cat("\n---- what the combinations look like (candidates, significant 3'UTR change) ----\n")
print(table(show$relationship))
cat("\nNote the two '3'UTR only' rows. 'expression flat' means the expression test\n")
cat("was not significant at all. 'expression shift under 1.5x' means it WAS\n")
cat("significant but the gene moved less than the", EXPR_FC, "fold cut, so it is not a\n")
cat("DEG by the lab's rule. Say 'changed by less than", paste0(EXPR_FC, "-fold'"),
    "for those, not\n'did not change'.\n")


# ---- STEP 5: is there ANY association between the two directions? ----
# A 2x2 test does not need an expected direction. It asks whether knowing
# the 3'UTR direction tells you anything about the expression direction.
# The odds ratio then DESCRIBES which way it leans.
#
# CAREFUL WITH THE DIRECTION. With rows (longer, shorter) and columns
# (down, up), fisher.test returns
#     OR = (longer_down * shorter_up) / (longer_up * shorter_down)
# so:
#   OR > 1 : longer goes with DOWN more than shorter does
#   OR < 1 : longer goes with UP   more than shorter does
#   OR ~ 1 : the two are unrelated
# The percentages printed underneath say the same thing without the
# algebra, and are the safer thing to quote.
describe_set <- function(d, what) {
  b <- d[d$both_changed, ]
  if (nrow(b) < 4) {
    cat("\n----", what, "----\n")
    cat("only", nrow(b), "genes changed in BOTH ways - too few to say anything\n")
    return(NULL)
  }
  tab <- table(factor(b$apa_dir,  levels = c("longer","shorter")),
               factor(b$expr_dir, levels = c("down","up")))
  n_long <- sum(tab["longer", ]); n_short <- sum(tab["shorter", ])
  ft  <- fisher.test(tab)
  or  <- unname(ft$estimate)

  # a row with no genes in it cannot support any statement
  lean <- if (n_long == 0 || n_short == 0)
            "uninformative - one of the two groups is empty" else
          if (!is.finite(or) || or == 0)
            "uninformative - a cell is zero, the ratio is unstable" else
          if (ft$p.value >= 0.05)
            "no clear lean either way (not significant)" else
          if (or > 1) "longer 3'UTRs lean towards LOWER expression" else
                      "longer 3'UTRs lean towards HIGHER expression"

  cat("\n----", what, "----\n")
  print(tab)
  if (n_long  > 0) cat(sprintf("  of the LONGER genes:  %.0f%% went down, %.0f%% went up  (n = %d)\n",
      100*tab["longer","down"]/n_long,  100*tab["longer","up"]/n_long,  n_long))
  if (n_short > 0) cat(sprintf("  of the SHORTER genes: %.0f%% went down, %.0f%% went up  (n = %d)\n",
      100*tab["shorter","down"]/n_short, 100*tab["shorter","up"]/n_short, n_short))
  cat(sprintf("  both changed: %d genes | odds ratio = %.2f | P = %s\n",
              nrow(b), or, format.pval(ft$p.value, digits = 2)))
  cat("  ", lean, "\n", sep = "")

  data.frame(set = what, n = nrow(b),
             longer_down  = tab["longer","down"],  longer_up  = tab["longer","up"],
             shorter_down = tab["shorter","down"], shorter_up = tab["shorter","up"],
             pct_longer_down  = round(100*tab["longer","down"]/max(n_long, 1)),
             pct_shorter_down = round(100*tab["shorter","down"]/max(n_short, 1)),
             odds_ratio = round(or, 2), p = signif(ft$p.value, 3),
             lean = lean, stringsAsFactors = FALSE)
}

cat("\n=================== IS THERE AN ASSOCIATION? ===================\n")
cat("No direction is expected in advance. The table below just describes\n")
cat("what the data do, and the background row says what the dataset does\n")
cat("generally, so the candidates can be judged against it.\n")
rows <- list()
rows[["cand_all"]] <- describe_set(cand, "Candidates, all steps pooled")
for (comp in comparisons[comparisons %in% cand$comparison])
  rows[[comp]] <- describe_set(cand[cand$comparison == comp, ],
                               paste("Candidates,", step_label[comp]))
rows[["background"]] <- describe_set(all_genes, "Every gene in the dataset (background)")

summ <- do.call(rbind, rows)
if (!is.null(summ)) write.csv(summ, file.path(out_folder, "2_direction_summary.csv"),
                              row.names = FALSE)


# ---- how strong is it, treating both as numbers rather than directions? ----
sp <- function(x, y, what) {
  ok <- !is.na(x) & !is.na(y)
  if (sum(ok) < 10) { cat(what, ": too few genes\n"); return(invisible(NULL)) }
  s <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  cat(sprintf("%-12s rho = %+.3f   P = %-10s  (n = %d)\n", what, s$estimate,
              format.pval(s$p.value, digits = 2), sum(ok)))
}
cat("\n---- size of the 3'UTR change against size of the expression change ----\n")
sp(cand$delta_PDUI[cand$apa_dir != "ns"], cand$expr_log2FC[cand$apa_dir != "ns"],
   "candidates")
sp(all_genes$delta_PDUI[all_genes$apa_sig], all_genes$expr_log2FC[all_genes$apa_sig],
   "background")
cat("rho near 0 = the two measures carry independent information.\n")
cat("rho is used rather than a straight line because neither measure is\n")
cat("expected to be linear, and a few extreme genes should not drive it.\n")


# ---- STEP 6: the picture ---------------------------------------------
bg <- all_genes[all_genes$apa_sig & !is.na(all_genes$expr_log2FC), ]
cd <- cand[cand$apa_dir != "ns" & !is.na(cand$expr_log2FC), ]
if (nrow(bg)) {
  p <- ggplot(bg, aes(delta_PDUI, expr_log2FC)) +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(colour = "grey80", size = 0.7, alpha = 0.5) +
    geom_point(data = cd, colour = "#1D6A8E", size = 2) +
    geom_text(data = cd, aes(label = gene), colour = "#17375E", size = 2.4,
              vjust = -0.8, family = fnt, check_overlap = TRUE) +
    facet_wrap(~ step, nrow = 1) +
    labs(title = "3'UTR change against expression change",
         subtitle = paste("grey = every gene with a significant 3'UTR change;",
                          "blue = candidates. Exploratory: no direction expected."),
         x = "delta PDUI   (positive = longer 3'UTR)",
         y = "expression log2 fold change") +
    theme_bw(base_size = 10, base_family = fnt) +
    theme(strip.background = element_rect(fill = "#EDF1F8", colour = NA),
          strip.text = element_text(face = "bold", colour = "#17375E"),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", colour = "#17375E"))
  print(p)
  ggsave(file.path(out_folder, "3_APA_vs_expression.png"), p,
         width = 12, height = 4.2, dpi = 300)
  ggsave(file.path(out_folder, "3_APA_vs_expression.pdf"), p, width = 12, height = 4.2)
}

cat("\nDone. Files are in:", out_folder, "\n")
