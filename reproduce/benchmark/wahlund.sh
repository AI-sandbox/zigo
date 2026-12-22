#!/usr/bin/env bash
# Wahlund effect on the X-chromosome F statistic: PLINK --check-sex with allele frequencies estimated
# from the whole cohort (pooled), within each genetic region, and within each population (--keep).
# Usage: benchmark/wahlund.sh
# Output: $ZIGO_WORK/results/wahlund/{kgp,hgdp}.{pooled,region,population}.sexcheck
set -euo pipefail
source "$(dirname "$0")/../config.sh"
OUT=$RESULTS/wahlund
META=$CODE/data/sample_meta.tsv
for ds in kgp hgdp; do
  case $ds in
    kgp)  VCF=$DATA/kgp/test_0.vcf.gz ;;
    hgdp) VCF=$DATA/hgdp/hgdp.vcf.gz ;;
  esac
  T=$OUT/tmp_$ds; mkdir -p "$T"
  $PLINK --vcf "$VCF" --double-id --split-x b38 no-fail --make-bed --out "$T/x" > /dev/null
  $PLINK --bfile "$T/x" --check-sex --out "$T/pooled" > /dev/null || true
  cp "$T/pooled.sexcheck" "$OUT/$ds.pooled.sexcheck"
  for level in region population; do
    col=$([[ $level == region ]] && echo 3 || echo 2)
    awk -v c=$col 'NR==FNR {g[$1]=$c; next} ($2 in g) {print $1, $2 > "'"$T"'/keep_" g[$2] ".txt"}' FS='\t' "$META" FS=' ' "$T/x.fam"
    head -1 "$T/pooled.sexcheck" > "$OUT/$ds.$level.sexcheck"
    for k in "$T"/keep_*.txt; do
      g=$(basename "$k" .txt); g=${g#keep_}
      $PLINK --bfile "$T/x" --keep "$k" --check-sex --out "$T/$g" > /dev/null || true
      tail -n +2 "$T/$g.sexcheck" | sed "s/\$/ $g/" >> "$OUT/$ds.$level.sexcheck"
    done
    rm -f "$T"/keep_*.txt
  done
  rm -rf "$T"
done
echo done
