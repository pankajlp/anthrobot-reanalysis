# Anthrobot transcriptomics: reanalysis of GSE281379

Paper: Gumuskaya et al., "The Morphological, Behavioral, and Transcriptomic Life Cycle of Anthrobots",
*Advanced Science* 12(31):2409330, published online 6 June 2025, doi:10.1002/advs.202409330.
Data: GEO GSE281379 (gene counts from kallisto and tximport, Ensembl 110), plus the lab's own analysis report
`GSE281379_gizem_rnaseq.html`, which includes the code.

Rerun everything with `./run_all.sh` (see README.md). The outputs are in `out/`.

Note on terms: progenitors are the NHBE cells (normal human bronchial epithelial cells) the bots are made
from. ALI (air-liquid interface) culture is the standard way to grow those same cells into normal airway lining.

## 1. The pipeline reproduces
| Check | Paper | Rerun |
|---|---|---|
| Genes after filtering | 22,518 | **22,518** |
| TMM normalization factors | 0.84–1.26 | **0.84–1.26** |
| DEGs, Day-0 bots vs progenitors | 8,992 | **8,971** with FDR < 0.05 and \|log2FC\| > 1 (5,443 up, 3,528 down) |

**The paper's stated threshold is wrong.** The text says the DEGs were called with "log2 FC > 4" and the
Fig 2C caption says "p < 0.005". Under those rules there are only **1,461** DEGs (or 1,169 counting only
genes that go up). The 8,992 figure matches the lab report's default rule of FDR < 0.05 and \|log2FC\| > 1.
The 21-gene gap is probably down to the limma version.

## 2. The named "embryonic" genes (Fig 2D, Fig 4D)
Values are log2 fold changes from limma, with FDR in brackets.

| Gene | Paper, Day 0 vs progenitor | Data | Paper, Day 0 to Day 10 | Data |
|---|---|---|---|---|
| FOXA1 | up | **+2.81** (6e-10) ✓ | no change | −0.05 (0.66) ✓ |
| FOXA2 | up | **−6.78** (9e-6) ✗ **opposite** | no change | +1.94 (0.12) ✓ |
| FOXC1 | up | +2.76 (2e-9) ✓ | down | −0.85 (1e-5) ✓ |
| BMP7 | up | +6.04 (2e-6) ✓ | down | −2.84 (1e-4) ✓ |
| HESX1 | up | +1.65 (0.018) ✓ weak, very low counts | further up | +0.37 (0.44) ✗ not significant |
| FOXP2 | not yet up | **+2.62** (6e-7) ✗ already up | up | +0.62 (0.001) ✓ |
| SHH | not up | +0.21 (0.82) ✓ | up | +3.65 (7e-5) ✓ |

FOXA2 is not a borderline case. Raw counts fall from 718, 251 and 292 in the progenitors to 13, 1 and 13 in
the Day-0 bots. Of the 14 direction claims, 11 hold and 3 do not: FOXA2 goes the opposite way, FOXP2 is
already up at Day 0, and HESX1 does not keep rising.

## 3. Much of the change is ordinary airway differentiation
The dataset also contains ALI-differentiated airway epithelium made from the same cells. The paper does not
use it for this question.
- 57% of the genes that go up in Day-0 bots also go up in ALI culture. The same is true of 57% of the genes
  that go down. Across all genes, the fold changes of the two comparisons correlate at r = 0.70.
- Most of the "embryonic patterning" markers also change in normal differentiation (ALI vs progenitor):
  BMP7 +4.5, FOXA1 +2.4, FOXC1 +1.8, SHH +4.5, FOXA2 −8.1.
- Even so, the bots are not just ALI tissue. About 5,900 genes differ between Day-0 bots and ALI. The cilia
  genes FOXJ1 and TPPP3 are higher in bots, and the secretory genes SCGB1A1 and MUC5AC are lower. HESX1 and
  FOXP2 are modestly higher in bots than in ALI.
- So comparing bots against undifferentiated progenitors makes the reprogramming look bigger than it is.
  Comparing them against ALI would test the claim of embryonic-like gene expression properly.

## 4. Design caveats
- **Only 13 of the 22 GEO samples have counts.** SRA lists 22 runs, but the passage-4 progenitor and Day-0
  samples are missing from the counts matrix and the lab report. The paper's own data statement says
  "available upon request" and gives no accession. *Section 8 re-quantifies all 22 from the raw reads.*
- Group sizes are small: 3 progenitors, 3 Day-0 bots, and 2 Day-10 bots. No Day-25 RNA was sequenced.
- **Culture age (passage) overlaps with group.** All three Day-0 samples are passage 2. The progenitors are
  one passage-2 sample and two passage-3 samples. The two effects cannot be separated *in the 13 samples.*
  With all 22 they can, and passage turns out not to matter much (section 8).
- Dropping the deepest-sequenced sample (C6, 104M reads, 3–4× the others) changes nothing important. The
  Day-0 vs progenitor DEGs go from 8,971 to 8,602 and every named gene keeps its direction.

## 5. The "ancient genes" claim: the data show the opposite
Script: `phylostrata.R`, with outputs in `out/phylostrata_*.csv` and `out/phylostrata.log`.

The paper takes gene ages from Litman & Stein 2019. That table sits behind the publisher's paywall, so I used
the open table Litman built on: Liebeskind, McWhite & Marcotte 2016 (`marcottelab/Gene-Ages`,
`main_HUMAN.csv`). It gives ages for 18,584 protein-coding genes. "All life" here means genes that humans
share with bacteria or archaea.

**The paper's evidence is raw counts.** It reports that the number of ancient genes switched on rose, for
example "from 175 to 209 genes". But the bots switch on more genes in every age group, not just the oldest.
| Genes expressed (CPM > 1) | Progenitors | Day-0 bots | Day-10 bots |
|---|---|---|---|
| All-life genes | 1,904 | 2,004 (+100) | 2,024 (+120) |
| Eukaryota | 4,369 | 4,555 (+186) | 4,587 |
| Eumetazoa | 2,839 | 3,094 (+255) | 3,062 |
| Vertebrata | 1,244 | 1,373 (+129) | 1,362 |
| All-life genes as a share of all expressed genes | **16.14%** | **15.92%** | **16.04%** |

As a share of everything expressed, ancient genes do not go up. They go down slightly.

**Genes that go up are depleted of ancient genes and enriched for young ones.**
Up-regulated means FDR < 0.05 and log2FC > 2. Each test compares the share among up-regulated genes with the
share among all 14,536 tested genes that have an age (15.2% of them are all-life genes). Fisher's exact test.
| Comparison | All-life share of up-genes | Odds ratio | p | Mammal-specific share (7.0% of all) |
|---|---|---|---|---|
| Day 0 vs progenitor | 12.2% | 0.75 | 6e-5 | 10.5% |
| Day 10 vs progenitor | 12.5% | 0.77 | 4e-5 | 10.6% |
| ALI vs progenitor (normal differentiation) | 12.9% | 0.81 | 0.004 | 11.6% |
| Day 0 vs ALI | 11.0% | 0.67 | 2e-4 | 10.2% |

Using a broader "ancient" group (all-life plus Eukaryota genes) gives the same picture: they make up 35% of
the up-regulated genes against 49% of all tested genes. Normal airway differentiation shows the same
shift toward younger genes, so the trend reflects cells differentiating and turning on tissue-specific
genes. It is not a reversion to ancient programs.

**Caveat:** the age table is different from the paper's. Its oldest groups are smaller (1,904 expressed
all-life genes here, against 3,812 in the paper), so I could not reproduce the exact counts. The direction
of the result is the same under both definitions of "ancient" tried here.

## 6. Morula overlap: 13.4% is below chance, and the same as normal differentiation
Script: `morula.R`, with outputs in `out/morula_overlap.csv` and `out/morula.log`.
The paper reports that "13.4% of the overexpressed genes in Day0 bots compared to progenitor cells are genes
activated at the morula stage". The morula genes come from Yan et al. 2013 (GEO GSE36552), using RPKM > 2.
I took the per-cell RPKM tables for 16 morula cells and 20 eight-cell cells, which cover 18,966 genes.

The paper gives no baseline for its 13.4%, so I computed what share to expect if the up-regulated genes
were picked at random.

| Morula gene set | Day-0 up-genes in the set | All tested genes in the set | Normal airway differentiation (ALI) up-genes |
|---|---|---|---|
| Expressed in morula (RPKM > 2), denominator = all up-genes (closest to the paper) | **15.2%** | **32.1%** | 15.4% |
| Same set, only genes measured in both datasets | 31.0% | 57.8% (OR 0.24, p ≈ 1e-218) | 29.6% |
| "Activated": on in morula (> 2), off at 8-cell (≤ 2) | 7.1% | 6.4% (OR 1.15, p = 0.10) | 6.7% |
| "Activated": morula > 2 and more than twice the 8-cell level | 8.3% | 11.3% (OR 0.66, p = 2e-8) | 8.2% |

- The closest reading of the paper's method gives 15.2%, near its 13.4%. The exact gene-set definition is
  not stated. But **about a third of all tested genes are morula-expressed**, so the up-regulated genes are
  *depleted* of morula genes, not enriched.
- Under stricter "activated at morula" definitions there is no enrichment (OR about 1) or a depletion. The
  same holds with the paper's "log2FC > 4" rule and with the Day-10 bots.
- Normal ALI differentiation of the same cells gives the same percentages (15.4%, 6.7%, 8.2%). Nothing here
  is specific to the bots.
- Caveat: only 12,515 of the 22,518 tested genes match a Yan 2013 gene symbol. Yan uses older RefSeq names,
  and the matching does not handle renamed genes. Every reading tried points the same way.

## 7. GO enrichment: the "patterning" signal is cilia genes
Scripts: `gsea.R` and `gsea_extra.R`, with outputs in `out/gsea_*.csv` and `out/gsea*.log`.
The lab ran gene-set enrichment on GO terms (clusterProfiler `gseGO`) using signed z-scores from limma. I
reran it with fgsea on the same z-scores, using GO Biological Process sets of 10 to 800 genes from
org.Hs.eg.db (5,392 sets).

- **The top terms for Day-0 bots vs progenitors are all motile-cilia terms:** axoneme assembly, cilium
  movement, dynein arm assembly and similar (NES 2.6–3.7, adjusted p down to 1e-26). The same holds for
  Day-10 bots and for Day-0 bots vs ALI. That fits the fact that the bots swim with outward-facing cilia.
- **Patterning terms are only modestly up,** ranking around 350–590 out of 5,392:
  | Term | NES | adj. p | Rank |
  |---|---|---|---|
  | Pattern specification process | 1.54 | 0.011 | 381 |
  | Regionalization | 1.56 | 0.009 | 359 |
  | Embryonic morphogenesis | 1.44 | 0.036 | 587 |
  | Determination of left/right symmetry | 2.10 | 0.0007 | 47 |
  | Embryo development | −1.26 | 0.10 | — |
  | Anterior/posterior pattern specification | −1.25 | 0.29 | — |
  | Gastrulation | −0.97 | 0.62 | — |
  | Cell fate commitment | 1.01 | 0.55 | — |
- **This signal comes entirely from cilia genes.** Cilium genes make up 19–21% of the patterning sets and
  52% of the left/right set, because motile cilia set the body's left/right axis in the embryo. After
  removing the cilium genes from each set (`gsea_extra.R`):
  | Term | NES with cilium genes | NES without | p without |
  |---|---|---|---|
  | Pattern specification | +1.55 | **−1.16** | 0.18 |
  | Regionalization | +1.57 | **−1.29** | 0.08 |
  | Left/right symmetry | +2.02 | **−1.25** | 0.17 |
  | Embryonic morphogenesis | +1.43 | +1.23 | 0.08 |
- **"Multicellular organism development"** has 2,984 genes, so I tested it separately. It is up in bots vs
  progenitors (NES 1.41, p = 6e-10), but just as much in ALI vs progenitors (NES 1.47, p = 4e-12). In a
  direct comparison it is **lower in bots than in ALI** (NES −1.46, p = 8e-12).
- Overall, the GO profiles of bots and ALI correlate at r = 0.74. Of the 340 GO terms that go up in Day-0
  bots, 231 (68%) also go up in ALI.
- At Day 10, "embryo development" (NES −1.99), "gastrulation" (−2.48) and "embryonic morphogenesis" (−1.78)
  go significantly *down* compared with progenitors.

So the enrichment does show a patterning signal, but it comes from motile-cilia genes. It is not evidence
of an embryonic patterning program. Caveat: this is fgsea, not clusterProfiler, and the GO annotation
release differs from the lab's, so NES values won't match theirs exactly.

## 8. All 22 samples, re-quantified from the raw reads
Scripts: `quant/build_ref.sh`, `quant/run_quant.sh` (per run: `quant/quant_one.sh`) and `full22.R`. Outputs
are in `out/full22_*.csv` and `out/full22.log`. Per-sample kallisto and fastp logs are in `quant/`.

I downloaded all 22 runs from SRA (NCBI's AWS mirror; every file passed `vdb-validate`) and processed them the
way the lab report says: fastp with the same adapter and polyX trimming, then kallisto with
`-b 0 --single -l 180 -s 20 --rf-stranded` on an Ensembl 110 cDNA+ncRNA index, summed to genes as tximport
does. Differences from the lab: kallisto 0.52.0 instead of 0.50.1, and fastp 1.4.0 instead of 0.23.4.

**SRA holds only half the reads.** The lab report says each sample was sequenced on two lanes and the lanes
were concatenated. Every SRA run holds one lane. For all 13 samples in both sets, our counts are 0.50 of
the lab's (0.501–0.503).

**The re-quantification matches the lab's at half depth.** Per-sample logCPM correlates with the lab's
counts at r = 0.992–0.998. Run on our counts for the same 13 samples, the lab pipeline gives Day-0 vs
progenitor fold changes that correlate with those from the lab's counts at r = 0.983. Every named gene keeps
its direction. There are fewer DEGs (7,953 against 8,971), as expected at half the depth.

**The design with all 22 samples:**
| | P1 | P2 | P3 | P4 |
|---|---|---|---|---|
| Progenitors | | 2 | 3 | 2 |
| Day-0 bots | | 3 | | 3 |
| Day-10 bots | | 2 | | 2 |
| ALI | | 3 | | |
| Bridge bots | 1 | | 1 | |

Passage 2 and passage 4 each have progenitors, Day-0 bots and Day-10 bots. This gives two independent
replicate experiments.

**Passage does not explain the bot effect, which counts in the paper's favor.** The Day-0 vs progenitor
change was analysed separately in passage 2 and in passage 4:
- The fold changes correlate at r = 0.874 across 20,601 genes.
- 4,782 genes are DEGs in both passages, and 4,774 of them go the same way.
- Adjusting the 22-sample model for passage changes the DEG count only slightly (8,143 → 7,904).

| Analysis | Day-0 vs progenitor DEGs (FDR < 0.05, \|log2FC\| > 1) |
|---|---|
| Lab counts, 13 samples | 8,971 |
| Our counts, same 13 | 7,953 |
| Our counts, all 22 | 8,143 |
| All 22, adjusted for passage | 7,904 |
| Passage 2 only (2 vs 3) | 6,872 |
| Passage 4 only (2 vs 3) | 6,339 |

**The named genes, all 22 samples, passage-adjusted.** Values are log2FC with FDR in brackets. The last two
columns are the independent within-passage tests of Day 0 vs progenitors.
| Gene | Paper, D0 vs Prog | D0 vs Prog | Paper, D0→D10 | D0→D10 | P2 only | P4 only |
|---|---|---|---|---|---|---|
| FOXA1 | up | +2.83 (1e-12) ✓ | no change | +0.16 (0.29) ✓ | +3.16 | +2.51 |
| FOXA2 | up | **−6.59 (3e-9) ✗** | no change | **+2.68 (2e-4) ✗** | −7.50 | −5.56 |
| FOXC1 | up | +2.81 (8e-9) ✓ | down | −0.32 (0.25) ✗ n.s. | +2.73 | +2.87 |
| BMP7 | up | +4.48 (2e-7) ✓ | down | −2.26 (4e-4) ✓ | +5.27 | +3.55 |
| HESX1 | up | +1.00 (0.007) ✓ weak | further up | +0.33 (0.33) ✗ | +1.24 (0.06) | +0.64 (0.42) |
| FOXP2 | not yet up | **+2.37 (1e-6) ✗** | up | +0.28 (0.41) ✗ n.s. | +2.13 | +2.58 |
| SHH | not up | +1.07 (0.15) ✓ | up | +3.93 (2e-5) ✓ | +0.22 | +2.03 (0.27) |

- **FOXA2 goes down in both passages independently** (−7.5 and −5.6). With the full data it then rises
  significantly from Day 0 to Day 10, so the paper's "no change" also fails. It does not get back to
  progenitor levels.
- FOXP2 is already up at Day 0 in both passages, and its further rise to Day 10 is no longer significant.
- HESX1 is weak: it is not significant in the passage-4 experiment, and it does not keep rising.
- The Day-10 decline of FOXC1 is not significant once passage is in the model (the group-only model gives
  FDR = 0.049).
- **With all 22 samples, 8 of the 14 direction claims hold** (11 of 14 on the 13 GEO samples). FOXA1, FOXC1,
  BMP7 and SHH at Day 0 and BMP7 and SHH at Day 10 hold up well. HESX1 at Day 0 and FOXA1's flat Day-10
  profile also hold. The failures are FOXA2 (both claims), FOXP2 (both), and HESX1 and FOXC1 at Day 10.

**The other results do not change.**
- **Overlap with ALI:** 60% of the up-genes and 56% of the down-genes are shared with ALI differentiation,
  and the fold changes correlate at r = 0.75 (passage-adjusted). That is stronger than with 13 samples
  (57%, r = 0.70).
- **Ancient genes:** "all-life" genes are *depleted* among the Day-0 up-genes in every analysis: OR 0.77
  (all 22), 0.79 (passage-adjusted), 0.76 (passage 2 only) and 0.80 (passage 4 only), with p ≤ 0.003
  each time. The share is 12.3–12.9% against a 15.3% background.

## Not checked
- The Reactome and GTRD enrichment results. The lab ran these as well, but the paper makes no specific claims from them.
