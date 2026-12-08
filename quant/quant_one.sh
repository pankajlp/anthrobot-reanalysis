#!/usr/bin/env bash
# Quantify one SRA run the way the lab did (GSE281379 report, section 4):
#   fastp --trim_poly_x --adapter_sequence GATCGGAAGAGCACACGTCTGAACTCCAGTCAC
#   kallisto quant -b 0 --single -l 180 -s 20 --rf-stranded  (Ensembl 110 cDNA+ncRNA index)
# Reads come from NCBI's AWS open-data mirror (.sra), checked with vdb-validate,
# streamed through fasterq-dump into fastp. Temporary files are deleted afterwards.
# Usage: quant_one.sh RUN TITLE
set -euo pipefail
RUN=$1; TITLE=$2
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=$ROOT/quant/kallisto/$TITLE
[ -s "$OUT/abundance.h5" ] && { echo "$TITLE: done already"; exit 0; }
TMP=$ROOT/quant/tmp/$RUN; mkdir -p "$TMP" "$ROOT/quant/fastp" "$OUT"
sra=$TMP/$RUN.sra
curl -sSf --retry 5 -C - -o "$sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$RUN/$RUN"
vdb-validate "$sra" > "$OUT/vdb-validate.log" 2>&1 || { echo "$TITLE: vdb-validate FAILED"; exit 1; }
fasterq-dump -Z --split-spot -e 4 -t "$TMP" "$sra" 2> "$OUT/fasterq-dump.log" \
 | fastp --stdin -o "$TMP/trimmed.fastq.gz" --trim_poly_x \
   --adapter_sequence GATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
   -h "$ROOT/quant/fastp/$TITLE.html" -j "$ROOT/quant/fastp/$TITLE.json" -w 4 2> "$ROOT/quant/fastp/$TITLE.log"
kallisto quant -i "$ROOT/ref/Homo_sapiens.GRCh38.cdna.ncrna.idx" -o "$OUT" \
  -b 0 -t 4 --single -l 180 -s 20 --rf-stranded "$TMP/trimmed.fastq.gz" 2> "$OUT/kallisto.log"
rm -rf "$TMP"
echo "$TITLE: ok $(grep -o '"n_processed": [0-9]*' "$OUT/run_info.json") $(grep -o '"p_pseudoaligned": [0-9.]*' "$OUT/run_info.json")"
