# HW4 part 1: Length and GC histograms for each genome partition
library(ggplot2)

for (part in c("le100kb", "gt100kb")) {
  nbins <- ifelse(part == "gt100kb", 10, 50)
d <- read.table(paste0("data/processed/dmel_", part, ".len_gc.txt"), col.names = c("length", "gc"))

  p <- ggplot(d, aes(x = length)) +
    geom_histogram(bins = nbins) +
    scale_x_log10() +
    labs(title = paste("Sequence length,", part), x = "Length (bp, log scale)", y = "Count")
  ggsave(paste0("output/figures/dmel_", part, "_length_hist.png"), p, width = 6, height = 4)

  p <- ggplot(d, aes(x = gc * 100)) +
    geom_histogram(bins = nbins) +
    labs(title = paste("GC content,", part), x = "GC (%)", y = "Count")
  ggsave(paste0("output/figures/dmel_", part, "_gc_hist.png"), p, width = 6, height = 4)
}
