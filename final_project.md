# Alternative polyadenylation across human stem cell to islet differentiation

**Neha Hatangadi**
EE282 Final Project, Fall 2026

---

## Introduction

Most analyses of differentiation ask which genes are switched on. Transcripts are also
processed after they are made, and one of those processing choices is alternative
polyadenylation (APA): many genes carry more than one polyadenylation site in their 3′
untranslated region (3′UTR), and the site used determines whether the transcript ends up with
a short or a long 3′UTR. Because this choice happens after the stop codon, the protein stays the
same. What changes is the regulatory sequence the transcript carries. Longer 3′UTRs hold more
binding sites for microRNAs and RNA-binding proteins, and can change how stable a transcript
is, where it goes in the cell, and how well it is translated (Berkovits and Mayr 2015).

APA is not just a by-product of differentiation. Depleting the cleavage factor NUDT21
redirects cell fate during reprogramming (Brumbaugh et al. 2018), and single-cell APA analysis
of human embryonic stem cells differentiating toward definitive endoderm picked out
subpopulations that expression alone could not (Gao et al. 2021). That study stops at definitive
endoderm. Pancreatic specification is the lineage relevant to generating replacement β-cells,
which remain immature relative to adult islets (Hrvatin et al. 2014; Veres et al. 2019).
Whether poly(A) site usage continues to change through that lineage has not been described.

A second post-transcriptional mark, N6-methyladenosine (m6A), concentrates near stop codons
and in 3′UTRs, the same region in which APA acts, and published work disagrees about the
direction of their relationship: knockdown of the writers METTL3, METTL14 and WTAP shifted
transcripts toward proximal sites (Ke et al. 2015), whereas VIRMA depletion lengthened 3′UTRs
(Yue et al. 2018).

This project reanalyses a published MeRIP-seq time course of human pluripotent stem cell
differentiation toward islet-like organoids (Ma et al. 2022) to ask three questions. **(1)**
Does poly(A) site usage change in a stage-specific way across this lineage? **(2)** Is any such
change explained by gene expression, by the polyadenylation machinery, or by proliferation?
**(3)** Do m6A changes in the same 3′UTRs track the direction of 3′UTR length change?

## Methods

### Data acquisition

Raw reads for GSE163963 (Ma et al. 2022) were retrieved from the Sequence Read Archive with
`prefetch` and `fasterq-dump` onto the UCI HPC3 cluster
([`code/scripts/download_sra_Ma.sub`](code/scripts/download_sra_Ma.sub) and
[`code/scripts/download_sra_IP.sub`](code/scripts/download_sra_IP.sub)), reading the run
accessions from [`code/scripts/SRR_list_timecourse.txt`](code/scripts/SRR_list_timecourse.txt)
and [`code/scripts/SRR_list_IP.txt`](code/scripts/SRR_list_IP.txt). The series contains MeRIP-seq from
four stages, undifferentiated human embryonic stem cells (hESC), definitive endoderm (DE),
pancreatic progenitors (PP) and islet-like organoids (hILO), in two biological replicates per
stage, each with an immunoprecipitated (IP) and an input library. Because the input libraries
are conventional poly(A)-selected, paired-end RNA-seq with full-length coverage along
transcripts, they were used for the APA analysis.

### Read processing

All processing ran as SLURM array jobs, so each step handled all eight samples from one
submission: [`code/scripts/trim_ma.sub`](code/scripts/trim_ma.sub) for trimming, and
[`code/scripts/star_timecourse.sub`](code/scripts/star_timecourse.sub) and
[`code/scripts/star_IP.sub`](code/scripts/star_IP.sub) for alignment. Adapters and low-quality bases were removed
with Trim Galore v0.6.6 in paired-end mode. Reads were aligned to GRCh38 with STAR v2.7.10a
(Dobin et al. 2013) using the GENCODE v50 annotation (Frankish et al. 2021), with
`--quantMode GeneCounts` so that per-gene counts were produced during alignment rather than in
a separate step. Library strandedness was determined empirically by comparing the unstranded,
forward- and reverse-stranded count columns of `ReadsPerGene.out.tab`; the reverse-stranded
column was used throughout ([`code/scripts/qc_summary_timecourse.sub`](code/scripts/qc_summary_timecourse.sub)).
Uniquely mapped read counts ranged from 13 to 44 million per sample, with unique mapping rates of 70–71% (hESC), 89–90% (DE, PP) and 77% (hILO).

### Differential expression

Counts were analysed with DESeq2 v1.42.0 (Love et al. 2014) in R
([`code/scripts/deseq2_cluster.R`](code/scripts/deseq2_cluster.R)). Genes were called differentially expressed at an adjusted
*P* < 0.05 and fold change ≥ 1.5. Normalised mean expression (`baseMean`) was retained for use
as a coverage filter during candidate selection.

### Quantification of 3′UTR usage

APA was quantified with DaPars2 (Xia et al. 2014; Feng et al. 2018), which models each 3′UTR as
a two-isoform mixture separated by a predicted proximal poly(A) site and reports the Percentage
of Distal poly(A) site Usage (PDUI), which is the fraction of transcripts terminating at the
distal site. PDUI ranges from 0 (all short) to 1 (all long). A 3′UTR annotation was generated from the
same GENCODE release, per-sample coverage was supplied as wiggle files with sequencing depth,
and DaPars2 was run jointly across all eight samples with a coverage threshold of 10, so that a
single proximal site is estimated per 3′UTR from all samples together
([`code/scripts/make_wig_timecourse.sub`](code/scripts/make_wig_timecourse.sub),
[`code/scripts/run_dapars2_timecourse.sub`](code/scripts/run_dapars2_timecourse.sub)).

Differences in PDUI between stages were tested with limma (Ritchie et al. 2015), with
Benjamini–Hochberg correction. Transcripts were called lengthened or shortened at adjusted
*P* < 0.05 and |ΔPDUI| ≥ 0.1, where ΔPDUI is defined throughout as the later stage minus the
earlier stage, so that positive values indicate lengthening
([`code/scripts/dapars2_limma.R`](code/scripts/dapars2_limma.R)).

### Covariate analyses

Three potential confounders were tested. Overlap between significant APA transcripts and
differentially expressed genes was assessed in
[`code/scripts/apa_v_DEG.R`](code/scripts/apa_v_DEG.R). Expression of core cleavage and
polyadenylation factors (CPSF4, CSTF3, NUDT21, CPSF7), and a proliferation score computed as
the mean scaled expression of 20 cell-cycle genes, were both calculated in
[`code/scripts/make_figures.R`](code/scripts/make_figures.R).

### Differential m6A

Differential methylation between consecutive stages was called with RADAR (Zhang et al. 2019)
from the paired IP and input libraries at FDR < 0.1 and |log fold change| > 0.5, using a
transcript database built from the same GENCODE release
([`code/scripts/build_txdb.sub`](code/scripts/build_txdb.sub),
[`code/scripts/run_radar.sub`](code/scripts/run_radar.sub),
[`code/scripts/radar_timecourse.R`](code/scripts/radar_timecourse.R)). To separate
genuine methylation change from a coverage artefact, each significant 3′UTR was split at the
DaPars2 proximal site into a **shared** segment, present in both isoforms, and an **extra**
segment, present only in the long isoform, and significant bins were assigned to each
([`code/scripts/m6a_vs_apa.R`](code/scripts/m6a_vs_apa.R)).

### Visual inspection

Per-replicate coverage tracks were generated with `bamCoverage` from deepTools v4.1.0
(Ramírez et al. 2016; [`code/scripts/make_bigwigs.sub`](code/scripts/make_bigwigs.sub)) and inspected in IGV v2.19.8 (Robinson et al. 2011) alongside the DaPars2 proximal sites, the
measured 3′UTR intervals and poly(A) sites from PolyASite 2.0 (Herrmann et al. 2020). With
tracks autoscaled independently, a candidate was counted as supported when coverage downstream
of the proximal site changed in the predicted direction relative to coverage upstream, in both
replicates.

## Results

### The reprocessed data reproduce the published time course

Stage markers moved as expected at every transition (SOX17 +9.9 and FOXA2 +9.6 at DE; PDX1
+10.1 and NKX6-1 +8.7 at PP; GCG +15.1, INS +14.1 and CHGA +10.3 at hILO; OCT4 −14.3 and NANOG
−10.8 across the full course, all log₂ fold changes). Principal component analysis of expression
ordered the four stages with replicates clustering tightly (PC1 70%, PC2 16%), a variance split
closely matching the 66% and 18% reported in the original study (**Figures 1** and **2**).
Between 40% and 50% of genes changed expression at each step.

<img src="output/figures/figure1.png" width="760">

**Figure 1.** Stage marker expression across differentiation. Reads per million from STAR gene
counts, two replicates per stage, shaded by log₂(RPM + 1). Pluripotency markers are lost by DE,
endoderm and pancreatic markers appear in sequence, and the hormone genes *INS* and *GCG* are
restricted to hILO.

<img src="output/figures/figure2.png" width="520">

**Figure 2.** Principal component analysis of gene expression. Each point is one sample,
coloured by stage. PC1 (70%) orders the four stages along the differentiation trajectory and
PC2 (16%) separates DE from the rest; replicates are near-coincident at this scale.

### 3′UTRs follow a long–short–long trajectory

Median PDUI did not change monotonically: hESC 0.31, DE 0.44, PP 0.38, hILO 0.46 (**Figure 3**).
Differential testing gave a strongly one-sided result at every transition (**Table 1**). Across
the full course, 3,091 transcripts lengthened and only 102 shortened. Of the 215 genes
significant at all three consecutive steps, 205 followed the same long–short–long pattern,
indicating the zig-zag is reproduced gene by gene rather than being an artefact of taking a
median.

**Table 1.** Differential 3′UTR usage (limma; adjusted *P* < 0.05, |ΔPDUI| ≥ 0.1).

| Comparison | Tested | Longer | Shorter | Median ΔPDUI |
|---|---|---|---|---|
| DE vs hESC | 11,634 | 2,344 | 121 | +0.08 |
| PP vs DE | 11,901 | 186 | 756 | −0.03 |
| hILO vs PP | 13,250 | 706 | 27 | +0.055 |
| hILO vs hESC | 11,957 | 3,091 | 102 | +0.11 |

<img src="output/figures/figure3.png" width="900">

**Figure 3.** Average PDUI at each consecutive transition. Each point is a transcript; the
dashed line is no change. Transcripts passing limma at adjusted *P* < 0.05 with |ΔPDUI| ≥ 0.1
are coloured red for lengthening and blue for shortening. Lengthening dominates hESC→DE and
PP→hILO while shortening dominates DE→PP. The dense bands along the axes are transcripts at
PDUI 0 or 1, where DaPars2 reports exclusive use of one site.

Principal component analysis of the PDUI values alone separated the four stages, with
replicates adjacent (**Figure 4**). PC1 accounted for 45.5% of the variance and ordered the
samples hESC, PP, DE and hILO, the same order as median PDUI (0.31, 0.38, 0.44, 0.46), so the
first component corresponds to overall 3'UTR length. 3'UTR usage therefore carries enough
stage-specific information to distinguish the four populations on its own, although less
sharply than expression does (PC1 70%, Figure 2).

<img src="output/figures/figure4.png" width="500">

**Figure 4.** Principal component analysis of samples using PDUI values. Each point is one
sample, coloured by stage. Only transcripts with a PDUI in all eight samples were used, so the
analysis is restricted to the better-expressed transcripts.

### The pattern is not explained by expression, but tracks proliferation

Significant APA transcripts were no more likely to be differentially expressed (40–52% across
comparisons) than genes generally (40–50%), and ΔPDUI showed little correlation with expression
log fold change. Expression of the cleavage and polyadenylation factors fell at DE, rose at PP
and fell again at hILO. This is the inverse of the median PDUI trajectory, consistent with
more cleavage machinery favouring proximal site use. The proliferation score followed the same
zig-zag, highest in hESC and lowest in hILO, and was strongly negatively correlated with median
PDUI across the eight samples (**Figures 5** and **6**). Because each stage has a single
division rate, stage and proliferation cannot be separated in this design.

<img src="output/figures/figure5.png" width="620">

**Figure 5.** Expression of the cleavage and polyadenylation machinery relative to hESC
(DESeq2-normalized counts, mean of two replicates; 0 = unchanged, +1 = doubled). The machinery
dips at DE, rises at PP and falls at hILO, the inverse of the median PDUI trajectory,
consistent with more cleavage machinery favouring use of the proximal site.

<img src="output/figures/figure6.png" width="450">

**Figure 6.** Proliferation score by stage, the mean *z* score of 20 cell-cycle genes. Highest
in hESC and lowest in hILO, following the same zig-zag as median PDUI in the opposite direction.

### m6A changes sit in 3′UTRs and track the direction of length change

RADAR identified 37,176 changed regions in 8,094 genes (hESC→DE), 34,797 in 7,590 (DE→PP) and
78,198 in 13,695 (PP→hILO). At every step, 62–65% of changes fell near the stop codon or within
the 3′UTR, the region in which APA operates, against 8–9% in 5′UTRs, 16–17% in coding
sequence and 11–12% in introns (**Figure 7**).

<img src="output/figures/figure7.png" width="640">

**Figure 7.** Location of differentially methylated regions at each transition (RADAR,
FDR < 0.1, |log₂FC| > 0.5), as a percentage of all changed regions. The near-stop and 3′UTR
categories together account for 62–65% at every step.

Among transcripts with a significant 3′UTR change, the direction of m6A change in the
isoform-specific segment matched the direction of the length change (**Figure 8**): of those
gaining m6A, 841 of 861 lengthened at hESC→DE and 411 of 418 at PP→hILO, while of those losing
m6A, 253 of 281 shortened at DE→PP. Because lengthening dominates two of the three transitions,
the informative contrast is between the two m6A groups rather than the composition of either
one; transcripts gaining m6A were more likely to have lengthened than those losing it at every
step (Fisher's exact test, odds ratios 4.8–10.8, all *P* < 0.01).

This association is vulnerable to a coverage artefact. When a 3′UTR lengthens, more RNA covers
the extra segment, so the pull-down recovers more methylated material there even if methylation
per molecule is unchanged. Critically, the artefact is directional: it can only produce a change
in the **same direction** as the length change and only in the **extra** segment. Classifying
every significant APA gene accordingly, 4,180 had an unambiguous direction of m6A change, of
which 990 (24%) fell into the confounded category. The remaining 76% are opposite-direction
changes, or changes within the shared segment, and cannot be produced by coverage alone.

<img src="output/figures/figure8.png" width="880">

**Figure 8.** Direction of m6A change against direction of 3′UTR change. PDUI at each
consecutive transition; grey, all tested transcripts; coloured, transcripts with a significant
3′UTR change and a significant m6A change in the extra segment, red for more m6A and blue for
less. Points above the diagonal lengthened and points below shortened. At DE→PP, where the
global trend is shortening, red points lie predominantly above the diagonal and blue points
below, showing that the coupling holds transcript by transcript and not only as a global trend.

### Candidate genes

Thirty-six candidates were assembled by three routes: trajectory pattern (6 genes), ranked
effect size after five filters (25 genes), and correlation with m6A (6 genes), with ZFAND6
recovered by two routes (**Table 2**; [`code/scripts/igv_pick_genes.R`](code/scripts/igv_pick_genes.R)). The routes are complementary: the trajectory route finds
genes consistent across the whole time course or running against it, and so not attributable to
proliferation; the ranked route finds the largest and most reproducible single changes
independently of the global shift; and the m6A route admits genes moving in either direction,
since m6A can stabilise or destabilise depending on the reader protein that binds.

**Table 2.** Routes to the candidate list. ZFAND6 was recovered by two routes, so the
combined list is 36 unique genes.

*(a) Trajectory pattern, 6 genes*

| Pattern | Genes |
|---|---|
| Long–short–long, matching the global pattern | CPE, HMGA2 |
| Short–long–short, against the global pattern | NMT1, DCTN3 |
| Change only at the final step | PDX1 (longer), NPHP3 (shorter) |

*(b) Ranked effect size, 25 genes*

| Selection | Genes |
|---|---|
| Strongest lengthening, hESC to hILO | ZFAND6, SKI, BASP1, EBPL, PLBD2, GPATCH2L, TSPYL4, HMGN3, ADCY1, HIPK2 |
| Strongest shortening, hESC to hILO | ANKRD10, POLR2A, TUSC3, LONP1, PHLDB1 |
| Strongest changes, PP to hILO | LEFTY1, KATNAL2, ECHDC3, H2AJ, PNP, EXOSC6, STX1A, KLHL26, RNF38, NFAT5 |

*(c) Correlation with m6A, 6 genes*

| Relationship | Genes |
|---|---|
| 3′UTR and m6A moving the same way | NUDT21, MAGT1 |
| 3′UTR and m6A moving opposite ways | ZFAND6, AGO1, TCF19, PPP2R3B |

Ranked-route filters: adjusted *P* < 0.05; |ΔPDUI| ≥ 0.2; replicate separation ≥ 0.1;
baseMean ≥ 100; small RNAs, readthrough transcripts and near-identical paralogues excluded.
Transcripts were ordered by the summed ranks of adjusted *P*, effect size and replicate
separation.

Coverage tracks for all 36 were inspected in IGV: 24 were supported in
both replicates, 10 were unclear owing to low coverage at one or more stages, and two were
excluded as artefacts. These were LONP1, whose annotated 3′UTR overlaps a convergent gene on
the opposite strand, and PPP2R3B, whose apparent distal signal extended beyond the annotated 3′UTR end and
is attributable to low-level transcriptional readthrough.

## Discussion

This analysis gives three main results. First, 3′UTR usage changes in a stage-specific way,
and it does not move in one direction: 3′UTRs lengthen into definitive endoderm, shorten into
pancreatic progenitors, and lengthen again into islet-like organoids, ending up longer than
they started. Second, these length changes are not simply a side effect of genes turning on
and off, but they cannot be separated from how fast the cells are dividing, because each stage
has one division rate. Third, m6A changes sit in the same part of the transcript that APA acts
on and move in the same direction as the length change, and three quarters of that overlap
cannot be explained by the coverage artefact.

Proliferation is the main limitation. Fast-dividing cells are known to use short 3′UTRs, so a
global shift that follows division rate is what would be expected. This does not make the
result wrong, but it does change which genes are worth following up. The useful genes are the
ones that run against the global trend, because those cannot be put down to proliferation.
That is why candidate selection included a trajectory-based route and did not rank genes by
effect size alone.

There are two other limitations. With two replicates per stage there is limited statistical
power, so the results rest on effect size and on whether the two replicates agree, as much as
on the adjusted p-value. That is why replicate separation was used as an explicit filter and
why every candidate was checked in IGV. Second, DaPars2 reports a PDUI of 1.00 both when only
the distal site is used and when it could not find a proximal site at all. These transcripts
show up as the dense bands along the edges of the scatter plots, and they were removed before
candidates were ranked.

The next steps are all computational. The candidate list can be checked against three other
public differentiation datasets that have already been processed, against proteomics, and
against adult β-cell expression, since a change that reflects real maturation should move
toward the isoform that adult β-cells use. The disagreement about direction between Ke et al.
(2015) and Yue et al. (2018) could be settled by running the same DaPars2 pipeline on
published METTL3, METTL14 and VIRMA knockdown RNA-seq, which would need no new data.

---

## Repository structure

```
.
├── final_project.md
├── code/
│   └── scripts/
│       ├── download_sra_Ma.sub         # SRA download, RNA-seq time course
│       ├── download_sra_IP.sub         # SRA download, MeRIP IP samples
│       ├── SRR_list_timecourse.txt     # accessions, time course
│       ├── SRR_list_IP.txt             # accessions, IP samples
│       ├── trim_ma.sub                 # Trim Galore
│       ├── star_timecourse.sub         # STAR alignment + GeneCounts
│       ├── star_IP.sub                 # STAR alignment, IP samples
│       ├── qc_summary_timecourse.sub   # alignment and QC summary
│       ├── make_wig_timecourse.sub     # wiggle files for DaPars2
│       ├── run_dapars2_timecourse.sub  # DaPars2, PDUI per transcript
│       ├── dapars2_limma.R             # differential PDUI, Table 1, Figures 3 and 4
│       ├── deseq2_cluster.R            # differential expression and PCA, Figure 2
│       ├── build_txdb.sub              # annotation database for RADAR
│       ├── run_radar.sub               # RADAR, differential m6A
│       ├── radar_timecourse.R          # RADAR analysis
│       ├── m6a_vs_apa.R                # shared / extra segment classification
│       ├── apa_v_DEG.R                 # 3′UTR direction against expression
│       ├── make_bigwigs.sub            # coverage tracks for IGV
│       ├── igv_pick_genes.R            # ranked candidate selection, Table 2
│       └── make_figures.R              # Figures 1, 5 and 6
├── data/
│   ├── raw/                            # fastq from SRA, not tracked
│   └── processed/                      # ranked candidate list; large tables not tracked
└── output/
    └── figures/
        ├── figure1.png                 # stage markers
        ├── figure2.png                 # PCA of expression
        ├── figure3.png                 # PDUI at each transition
        ├── figure4.png                 # PCA of PDUI
        ├── figure5.png                 # cleavage and polyadenylation machinery
        ├── figure6.png                 # proliferation score
        ├── figure7.png                 # location of m6A changes
        └── figure8.png                 # m6A direction against length direction
```

## References

Berkovits BD, Mayr C. 2015. Alternative 3′ UTRs act as scaffolds to regulate membrane protein
localization. *Nature* **522**: 363–367.

Brumbaugh J, Di Stefano B, Wang X, Borkent M, Forouzmand E, Clowers KJ, Ji F, Schwarz BA,
Kalocsay M, Elledge SJ, et al. 2018. Nudt21 controls cell fate by connecting alternative
polyadenylation to chromatin signaling. *Cell* **172**: 106–120.

Dobin A, Davis CA, Schlesinger F, Drenkow J, Zaleski C, Jha S, Batut P, Chaisson M, Gingeras TR.
2013. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* **29**: 15–21.

Feng X, Li L, Wagner EJ, Li W. 2018. TC3A: The Cancer 3′UTR Atlas. *Nucleic Acids Res* **46**:
D1027–D1030.

Frankish A, Diekhans M, Jungreis I, Lagarde J, Loveland JE, Mudge JM, Sisu C, Wright JC,
Armstrong J, Barnes I, et al. 2021. GENCODE 2021. *Nucleic Acids Res* **49**: D916–D923.

Gao Y, Li L, Amos CI, Li W. 2021. Analysis of alternative polyadenylation from single-cell
RNA-seq using scDaPars reveals cell subpopulations invisible to gene expression. *Genome Res*
**31**: 1856–1866.

Herrmann CJ, Schmidt R, Kanitz A, Artimo P, Gruber AJ, Zavolan M. 2020. PolyASite 2.0: a
consolidated atlas of polyadenylation sites from 3′ end sequencing. *Nucleic Acids Res* **48**:
D174–D179.

Hrvatin S, O'Donnell CW, Deng F, Millman JR, Pagliuca FW, DiIorio P, Rezania A, Gifford DK,
Melton DA. 2014. Differentiated human stem cells resemble fetal, not adult, β cells. *Proc Natl
Acad Sci* **111**: 3038–3043.

Ke S, Alemu EA, Mertens C, Gantman EC, Fak JJ, Mele A, Haripal B, Zucker-Scharff I, Moore MJ,
Park CY, et al. 2015. A majority of m6A residues are in the last exons, allowing the potential
for 3′ UTR regulation. *Genes Dev* **29**: 2037–2053.

Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for
RNA-seq data with DESeq2. *Genome Biol* **15**: 550.

Ma X, Cao J, Zhou Z, Lu Y, Li Q, Jin Y, Chen G, Wang W, Ge W, Chen X, et al. 2022.
N6-methyladenosine modification-mediated mRNA metabolism is essential for human pancreatic
lineage specification and islet organogenesis. *Nat Commun* **13**: 4148.

Ramírez F, Ryan DP, Grüning B, Bhardwaj V, Kilpert F, Richter AS, Heyne S, Dündar F, Manke T.
2016. deepTools2: a next generation web server for deep-sequencing data analysis. *Nucleic
Acids Res* **44**: W160–W165.

Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. 2015. limma powers differential
expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res* **43**: e47.

Robinson JT, Thorvaldsdóttir H, Winckler W, Guttman M, Lander ES, Getz G, Mesirov JP. 2011.
Integrative Genomics Viewer. *Nat Biotechnol* **29**: 24–26.

Veres A, Faust AL, Bushnell HL, Engquist EN, Kenty JH, Harb G, Poh YC, Sintov E, Gürtler M,
Pagliuca FW, et al. 2019. Charting cellular identity during human in vitro β-cell
differentiation. *Nature* **569**: 368–373.

Xia Z, Donehower LA, Cooper TA, Neilson JR, Wheeler DA, Wagner EJ, Li W. 2014. Dynamic analyses
of alternative polyadenylation from RNA-seq reveal a 3′-UTR landscape across seven tumour types.
*Nat Commun* **5**: 5274.

Yue Y, Liu J, Cui X, Cao J, Luo G, Zhang Z, Cheng T, Gao M, Shu X, Ma H, et al. 2018. VIRMA
mediates preferential m6A mRNA methylation in 3′UTR and near stop codon and associates with
alternative polyadenylation. *Cell Discov* **4**: 10.

Zhang Z, Zhan Q, Eckert M, Zhu A, Chryplewicz A, De Jesus DF, Ren D, Kulkarni RN, Lengyel E,
He C, et al. 2019. RADAR: differential analysis of MeRIP-seq data with a random effect model.
*Genome Biol* **20**: 294.
