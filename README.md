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
- **FOXA2 goes the opposite way.** The paper shows it up in the bots; it falls about 100-fold. It falls in
  both independent passage experiments in the full 22-sample data.
- **ALI culture shares most of the change.** ALI is the standard way to grow the same cells into normal
  airway lining. It shares about 57% of the bots' gene changes, including most of the "embryonic" markers.
- **No shift to ancient genes.** As a share of all expressed genes, the oldest genes do not go up, and the
  upregulated genes contain fewer ancient genes than expected.
- **The morula overlap is below chance.** 15.2% of the upregulated genes are morula genes (the paper says
  13.4%), against 32.1% of all tested genes.
- **The patterning GO terms are driven by motile-cilia genes.** Without the cilia genes, the enrichment
  disappears.
- **All 22 samples, re-quantified from the raw reads, give the same picture.** GEO has counts for only 13
  samples. SRA also turns out to hold only one of the two sequencing lanes, half the reads. Passage does not
  explain the bot effect: passage-2 and passage-4 experiments agree, r = 0.87. With the full data, 8 of the
  paper's 14 named-gene direction claims hold.

## Layout
| Path | What |
|---|---|
| `data/` | Every input, exactly as downloaded. `SHA256SUMS` lists checksums, and `get_data.sh` re-downloads everything from source. |
| `reproduce.R` | The lab's pipeline (edgeR filter, TMM, voom, limma), DEG counts, the named genes and sensitivity checks. |
| `ali_check.R` | Bots compared with ALI-differentiated airway epithelium. |
| `phylostrata.R` | The ancient-genes claim, tested with Liebeskind 2016 gene ages. |
| `morula.R` | The morula overlap, tested with Yan 2013 single-cell data (GSE36552). |
| `gsea.R`, `gsea_extra.R` | GO gene-set enrichment, with cilia genes removed in a second pass. |
| `quant/` | Re-quantification of all 22 SRA runs: `build_ref.sh` (Ensembl 110 kallisto index), `run_quant.sh`/`quant_one.sh` (download, fastp, kallisto), plus per-sample kallisto `run_info.json`/logs and fastp reports. |
| `full22.R` | Checks the re-quantification against the lab's counts, then reruns everything on all 22 samples, passage-adjusted and within passage. |
| `out/` | All tables and logs from the committed run. `RUN_INFO.txt` holds timestamps, `sessionInfo.txt` the package versions, and `OUTPUT_SHA256SUMS` the output checksums. |

## Rerun it
```bash
Rscript install_packages.R   # limma, edgeR, fgsea, org.Hs.eg.db, GO.db into ./Rlib
./run_all.sh                 # checks input checksums, reruns every script, rewrites out/
```
To redo the re-quantification from raw reads (about 25 GB downloaded, about 45 minutes on 18 cores; needs
`brew install kallisto fastp sratoolkit`):
```bash
quant/build_ref.sh && quant/run_quant.sh   # then ./run_all.sh also runs full22.R
```
The committed run used R 4.6.1 and Bioconductor 3.24 on macOS arm64, and took about 2.5 minutes.

## Data sources
- **GSE281379** (Levin lab): gene counts from kallisto and tximport (Ensembl 110), TPM, the analysis report
  and the sample sheet. Only 13 of the 22 GEO samples have processed counts.
- **SRA PRJNA1183755**: raw reads for all 22 samples (one lane each), used for the re-quantification.
- **Ensembl 110**: human cDNA and ncRNA FASTA, for the kallisto index.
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
- Group sizes are small (3, 3 and 2), and passage overlaps with group in the 13 GEO samples. The full
  22-sample analysis (FINDINGS section 8) addresses this.
- SRA holds one of the two sequencing lanes per sample, so the 22-sample counts have half the lab's depth.
  We used kallisto 0.52.0 and fastp 1.4.0; the lab used 0.50.1 and 0.23.4.

Corrections are welcome. Please open an issue.
