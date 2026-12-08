#!/usr/bin/env bash
# Ensembl 110 cDNA + ncRNA, kallisto index built as in the lab report, plus transcript->gene map.
set -euo pipefail
cd "$(dirname "$0")/.."; mkdir -p ref; cd ref
B=https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens
[ -s Homo_sapiens.GRCh38.cdna.all.fa.gz ] || curl -sSfO $B/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz
[ -s Homo_sapiens.GRCh38.ncrna.fa.gz ]    || curl -sSfO $B/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz
# Ensembl publishes BSD `sum` checksums
echo "local sum: $(sum Homo_sapiens.GRCh38.cdna.all.fa.gz)"; echo "ensembl:   $(curl -sSf $B/cdna/CHECKSUMS | grep cdna.all.fa.gz)"
[ -s Homo_sapiens.GRCh38.cdna.ncrna.idx ] || kallisto index -t 8 --index=Homo_sapiens.GRCh38.cdna.ncrna.idx --make-unique \
  Homo_sapiens.GRCh38.cdna.all.fa.gz Homo_sapiens.GRCh38.ncrna.fa.gz > index.log 2>&1
(gzcat Homo_sapiens.GRCh38.cdna.all.fa.gz; gzcat Homo_sapiens.GRCh38.ncrna.fa.gz) | grep '^>' \
  | sed -E 's/^>([^ ]+).* gene:([^ .]+).*/\1\t\2/' > tx2gene.tsv
