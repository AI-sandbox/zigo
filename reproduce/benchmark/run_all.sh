#!/usr/bin/env bash
# Runs the benchmark: run_all.sh ["DATASET:METHOD ..."] (default: every combination, including the 1KGP subsets)
ALL=""
for m in zigo plink plink-ext bcftools bcftools-ext hail hail-ext peddy peddy-all; do ALL+=" hgdp-single:$m"; done
for d in kgp hgdp ukb kgp-random-{1..9} kgp-af-{1..5}; do
  for m in zigo plink bcftools hail peddy; do ALL+=" $d:$m"; done
done
for d in kgp hgdp ukb; do ALL+=" $d:peddy-all"; done
for run in ${1:-$ALL}; do
  "$(dirname "$0")/run.sh" "${run%%:*}" "${run#*:}" "${JOBS:-8}" || echo "FAILED $run"
done
