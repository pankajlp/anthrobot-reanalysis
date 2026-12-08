#!/usr/bin/env bash
# Rerun the whole reanalysis from the files in data/. Writes every table and log to out/.
# Needs R >= 4.4 with limma, edgeR, fgsea, AnnotationDbi, org.Hs.eg.db, GO.db (see install_packages.R).
set -euo pipefail
cd "$(dirname "$0")"
export R_LIBS_USER="${R_LIBS_USER:-$PWD/Rlib}"
(cd data && shasum -a 256 -c SHA256SUMS --quiet) && echo "input checksums OK"
for f in data/GSE281379_tx2gene_counts.rds data/GSE281379_tx2gene_tpm.rds data/GSE281379_gizem_rnaseq.html data/GSE281379_series_matrix.txt; do
  gunzip -kfc "$f.gz" > "$f"; done
mkdir -p out
clean() { sed 's/\r/\n/g' | grep -v '^ *|' | grep -v 'recommended' ; }
{ echo "run started: $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "host: $(uname -sm)"; } > out/RUN_INFO.txt
for s in reproduce ali_check phylostrata morula gsea gsea_extra; do
  echo "== $s.R"; Rscript "$s.R" 2>&1 | clean > "out/$s.log"; echo "   -> out/$s.log"
done
if [ "$(ls quant/kallisto/*/abundance.tsv 2>/dev/null | wc -l)" -eq 22 ] && [ -s ref/tx2gene.tsv ]; then
  echo "== full22.R"; Rscript full22.R 2>&1 | clean > out/full22.log; echo "   -> out/full22.log"
else echo "== full22.R skipped (run quant/build_ref.sh and quant/run_quant.sh first; out/full22.* kept from committed run)"; fi
Rscript -e 'suppressMessages({library(limma);library(edgeR);library(fgsea);library(org.Hs.eg.db);library(GO.db)}); sessionInfo()' > out/sessionInfo.txt 2>&1
echo "run finished: $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> out/RUN_INFO.txt
(cd out && shasum -a 256 *.csv > OUTPUT_SHA256SUMS)
echo "all done"
