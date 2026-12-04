# Homework 4

## Summarize partitions of a genome assembly

Scripts: [`hw4_genome_summary.sub`](code/scripts/hw4_genome_summary.sub), [`hw4_genome_plots.R`](code/scripts/hw4_genome_plots.R), [`hw4_plotCDF`](code/scripts/hw4_plotCDF)

I used the same FlyBase genome as Homework 3 (`dmel-all-chromosome-r6.66.fasta.gz`) and split it into sequences ≤ 100 kb and > 100 kb with `bioawk`, then summarized each part with `faSize`:

```bash
bioawk -c fastx 'length($seq) <= 100000 { print ">"$name"\n"$seq }' dmel-all-chromosome-r6.66.fasta.gz > dmel_le100kb.fa
bioawk -c fastx 'length($seq) >  100000 { print ">"$name"\n"$seq }' dmel-all-chromosome-r6.66.fasta.gz > dmel_gt100kb.fa
faSize dmel_le100kb.fa
faSize dmel_gt100kb.fa
```

### Summaries

| | ≤ 100 kb | > 100 kb |
|---|---|---|
| Total nucleotides | 6,178,042 | 137,547,960 |
| Total Ns | 662,593 | 490,385 |
| Total sequences | 1,863 | 7 |

The two parts add up to the Homework 3 totals (143,726,002 nucleotides, 1,152,978 Ns, 1,870 sequences). Only 7 sequences hold about 96% of the genome.

### Plots

Length and GC for each sequence were calculated together with `bioawk` (`length($seq)` and `gc($seq)`), and the histograms were made in R with ggplot2. I used 50 bins for the ≤ 100 kb set and 10 bins for the > 100 kb set, since it only has 7 sequences.

The cumulative plots use the class `plotCDF` script. I made a copy (`hw4_plotCDF`) with the x-axis extended to rank 3,000, because the original stops at rank 300 and the ≤ 100 kb set has 1,863 sequences.

**Sequences ≤ 100 kb**

![Length, <= 100 kb](output/figures/dmel_le100kb_length_hist.png)

![GC, <= 100 kb](output/figures/dmel_le100kb_gc_hist.png)

![Cumulative size, <= 100 kb](output/figures/dmel_le100kb_CDF.png)

**Sequences > 100 kb**

![Length, > 100 kb](output/figures/dmel_gt100kb_length_hist.png)

![GC, > 100 kb](output/figures/dmel_gt100kb_gc_hist.png)

![Cumulative size, > 100 kb](output/figures/dmel_gt100kb_CDF.png)

Most of the small sequences are 1-3 kb, and their cumulative curve keeps rising, so no single small piece holds much of the genome. The large set is 5 chromosome arms of about 20-32 Mb plus two smaller sequences, and the first few sequences make up almost all of it.

## Genome assembly

Script: [`hw4_assembly.sub`](code/scripts/hw4_assembly.sub)

I assembled the iso-1 PacBio HiFi reads with hifiasm using 16 threads (submitted with `sbatch`), then converted the primary contigs from GFA to FASTA:

```bash
hifiasm -o iso1 -t 16 /share/fscratch/class-ecoevo282/ISO_HiFi_Shukla2025.fasta.gz
awk '/^S/ { print ">"$2"\n"$3 }' iso1.bp.p_ctg.gfa > iso1.bp.p_ctg.fa
```

I used the primary contigs (`iso1.bp.p_ctg.fa`) as my main assembly. It has 159,127,788 bases in 148 contigs.

## Assembly assessment

Scripts: [`hw4_assembly_assessment.sub`](code/scripts/hw4_assembly_assessment.sub), [`hw4_compleasm.sub`](code/scripts/hw4_compleasm.sub)

### N50

I sorted the contig lengths from longest to shortest and found the contig where the running total passes half of the assembly:

```bash
bioawk -c fastx '{ print length($seq) }' iso1.bp.p_ctg.fa \
| sort -rn \
| awk '{ len[NR] = $1; total += $1 }
       END { for (i = 1; i <= NR; i++) { sum += len[i]
             if (sum >= total / 2) { print "N50:", len[i]; exit } } }'
```

| Assembly | Contig N50 |
|---|---|
| My hifiasm assembly | 21,715,751 bp (21.7 Mb) |
| Reference, Release 6 (GCF_000001215.4) | 21.5 Mb |

My assembly's contig N50 is about the same as the reference, slightly higher, so the hifiasm contigs are as long as the community reference contigs.

### Contiguity plot

I followed the FIFOs I example from class. The FlyBase scaffolds, the FlyBase contigs (scaffolds split at runs of 10 or more Ns with `faSplitByN`), and my assembly were each sorted by length and plotted together with `plotCDF2`.

![Contiguity plot](output/figures/hw4_contiguity_CDF.png)

My assembly follows the FlyBase contigs closely for the largest sequences, but it is in far fewer pieces (148 compared to 2,441 in the reference) and is about 15 Mb larger in total (159 Mb compared to 144 Mb). The extra sequence may come from repetitive regions that HiFi reads can span. The FlyBase scaffolds rise fastest because their contigs are joined into chromosome arms with N gaps. The `plotCDF2` x-axis stops at rank 1,000, so the long tail of small FlyBase sequences is cut off.

### compleasm

I ran compleasm with the Diptera lineage (`diptera_odb12`, 5,066 genes) on my assembly and on the FlyBase genome.

| | My assembly | FlyBase |
|---|---|---|
| Single copy (S) | 99.39% | 99.39% |
| Duplicated (D) | 0.39% | 0.47% |
| Fragmented (F) | 0.14% | 0.14% |
| Incomplete (I) | 0.00% | 0.00% |
| Missing (M) | 0.08% | 0.00% |

Both assemblies have about 99.8% of the expected genes complete. My assembly is missing only 4 of 5,066 genes, while FlyBase is missing none. My assembly also has slightly fewer duplicated genes, so the extra sequence in my assembly does not seem to be mostly duplicated genes. Overall, my assembly is nearly as complete as the reference.
