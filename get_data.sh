#!/usr/bin/env bash
# Re-download every input from its original public source into data/.
# The committed copies in data/ are these exact files; SHA256SUMS lets you check they match.
set -euo pipefail
cd "$(dirname "$0")/data"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
# 1. Anthrobot RNA-seq: Gumuskaya et al. 2025, GEO GSE281379 (counts, TPM, lab's analysis report, sample sheet)
for f in GSE281379_gizem_rnaseq.html.gz GSE281379_tx2gene_counts.rds.gz GSE281379_tx2gene_tpm.rds.gz; do
  curl -sSfLO "$GEO/series/GSE281nnn/GSE281379/suppl/$f"; done
curl -sSfLO "$GEO/series/GSE281nnn/GSE281379/matrix/GSE281379_series_matrix.txt.gz"
# 2. Gene symbols: HGNC complete set (changes over time; the committed copy was fetched 2026-12-06)
curl -sSfL -o hgnc_complete_set.txt https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
# 3. Gene ages: Liebeskind, McWhite & Marcotte 2016 consensus ages (github marcottelab/Gene-Ages)
mkdir -p ages && curl -sSfL -o ages/main_HUMAN.csv https://raw.githubusercontent.com/marcottelab/Gene-Ages/master/Main/main_HUMAN.csv
# 4. Human embryo single-cell RNA-seq: Yan et al. 2013, GEO GSE36552 (8-cell: GSM922158-77, morula: GSM922178-93)
mkdir -p yan2013 && cd yan2013
curl -sSfL "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36552&targ=gsm&form=text&view=brief" \
  | grep -E '^\^SAMPLE|Sample_title|Sample_supplementary_file_2' | paste - - - | grep -E 'Morulae|8-cell' > samples.tsv
grep -o 'GSM[0-9]*/suppl/[^ ]*expression.txt.gz' samples.tsv | while read -r p; do
  gsm=${p%%/*}; curl -sSfLO "$GEO/samples/${gsm:0:6}nnn/$p"; done
echo "done; check with: (cd data && shasum -a 256 -c SHA256SUMS)"
