#!/usr/bin/env bash
# Counts the heterozygous calls that gnomAD masked in XY samples. Output: $ZIGO_WORK/results/unmasked_counts.tsv
# Usage: data/unmask_reads.sh gnomad.genomes.v3.1.2.hgdp_tgp.chrX.vcf.bgz     (146 GB; about 8 minutes with 16 threads)
set -euo pipefail
source "$(dirname "$0")/../config.sh"
mkdir -p "$RESULTS"
gcc -O2 -o "$RESULTS/unmask_reads" "$CODE/data/unmask_reads.c"
bgzip -dc -@ "${THREADS:-15}" "$1" | "$RESULTS/unmask_reads" > "$RESULTS/unmasked_counts.tsv"
