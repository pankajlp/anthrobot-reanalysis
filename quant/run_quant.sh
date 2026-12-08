#!/usr/bin/env bash
# Quantify all 22 GSE281379 runs, 3 at a time, largest first.
set -uo pipefail
cd "$(dirname "$0")/.."
sort -t$'\t' -k5,5nr data/ena_runs.tsv | grep ^SRR | cut -f1,3 \
 | xargs -P 3 -L 1 bash quant/quant_one.sh 2>&1 | tee -a quant/run_quant.log
