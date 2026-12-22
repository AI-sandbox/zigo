#!/usr/bin/env bash
# Simulated chromosome X of 3,000 individuals (stdpopsim 0.3.0, msprime 1.3.4). The run is not seeded: a new one gives
# different genomes with the same distribution.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
mkdir -p "$ZIGO_WORK/simulation"
stdpopsim HomSap -c chrX -g HapMapII_GRCh38 -d OutOfAfrica_3G09 -o "$ZIGO_WORK/simulation/trees.ts" YRI:1000 CEU:1000 CHB:1000
