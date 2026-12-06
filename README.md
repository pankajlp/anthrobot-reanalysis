# Anthrobot transcriptome reanalysis

This is an independent rerun of the RNA-seq analysis in:

> Gumuskaya G, Davey N, Srivastava P, Bender A, Pio-Lopez L, Hazel D, Levin M. *The Morphological,
> Behavioral, and Transcriptomic Life Cycle of Anthrobots.* Advanced Science 12(31):2409330 (2025).
> doi:10.1002/advs.202409330

The input is the public data on GEO (GSE281379), which includes the lab's own analysis report and code.
**[FINDINGS.md](FINDINGS.md) has the results.**

## Short version
- **The lab's pipeline reproduces.** The rerun gives the same 22,518 genes and normalization factors, and
  8,971 differentially expressed genes (DEGs) against the paper's 8,992.
- **The DEG cutoff stated in the paper doesn't match.** The 8,992 comes from FDR < 0.05 and |log2FC| > 1.
  The paper says log2FC > 4 and p < 0.005, which gives about 1,460 genes.
- **FOXA2 goes the opposite way.** The paper shows it up in the bots; it falls about 100-fold.
- **ALI culture shares most of the change.** ALI is the standard way to grow the same cells into normal
  airway lining. It shares about 57% of the bots' gene changes, including most of the "embryonic" markers.
- **No shift to ancient genes.** As a share of all expressed genes, the oldest genes do not go up, and the
  upregulated genes contain fewer ancient genes than expected.
- **The morula overlap is below chance.** 15.2% of the upregulated genes are morula genes (the paper says
  13.4%), against 32.1% of all tested genes.
- **The patterning GO terms are driven by motile-cilia genes.** Without the cilia genes, the enrichment
  disappears.

## Layout
| Path | What |
|---|---|
| `data/` | Every input, exactly as downloaded. `SHA256SUMS` lists checksums, and `get_data.sh` re-downloads everything from source. |
| `reproduce.R` | The lab's pipeline (edgeR filter, TMM, voom, limma), DEG counts, the named genes and sensitivity checks. |
| `ali_check.R` | Bots compared with ALI-differentiated airway epithelium. |
| `phylostrata.R` | The ancient-genes claim, tested with Liebeskind 2016 gene ages. |
| `morula.R` | The morula overlap, tested with Yan 2013 single-cell data (GSE36552). |
| `gsea.R`, `gsea_extra.R` | GO gene-set enrichment, with cilia genes removed in a second pass. |
| `out/` | All tables and logs from the committed run. `RUN_INFO.txt` holds timestamps, `sessionInfo.txt` the package versions, and `OUTPUT_SHA256SUMS` the output checksums. |

## Rerun it
```bash
Rscript install_packages.R   # limma, edgeR, fgsea, org.Hs.eg.db, GO.db into ./Rlib
./run_all.sh                 # checks input checksums, reruns every script, rewrites out/
```
The committed run used R 4.6.1 and Bioconductor 3.24 on macOS arm64, and took about 2.5 minutes.

## Data sources
- **GSE281379** (Levin lab): gene counts from kallisto and tximport (Ensembl 110), TPM, the analysis report
  and the sample sheet. Only 13 of the 22 GEO samples have processed counts.
- **HGNC complete set**: gene symbols. Fetched 2026-12-06; CC0.
- **Liebeskind, McWhite & Marcotte 2016**: consensus gene ages, from github.com/marcottelab/Gene-Ages. The
  paper used Litman & Stein 2019 ages, which are built on these, but that supplement is paywalled.
- **Yan et al. 2013** (GSE36552): per-cell RPKM tables for 20 eight-cell and 16 morula cells.

## Limitations
- The gene-age table differs from the paper's, so the exact phylostratum counts can't be matched.
- The morula gene set is reconstructed from the paper's description. Only 12,515 genes match Yan's older
  symbols.
- The enrichment analysis uses fgsea, not clusterProfiler, and a newer GO release, so NES values differ
  slightly from the lab's.
- Group sizes are small (3, 3 and 2), and passage overlaps with group.

Corrections are welcome. Please open an issue.
