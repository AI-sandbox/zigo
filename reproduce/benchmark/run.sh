#!/usr/bin/env bash
# Runs one sex-check method on one dataset, one VCF at a time (single-sample datasets: one VCF per sample).
# Usage: run.sh DATASET METHOD [JOBS]
#   DATASET: kgp | hgdp | ukb | hgdp-single | kgp-random-K (K = 1-9) | kgp-af-K (K = 1-5)
#   METHOD:  zigo | plink | hail | bcftools | peddy | peddy-all (peddy using every X site)
#            plink-ext | hail-ext | bcftools-ext   (external 1KGP frequencies; single-sample datasets only)
# Output: results/DATASET/METHOD/{parts/<vcf>.txt, logs/<vcf>.log, samples.txt, time.txt}
set -euo pipefail
source "$(dirname "$0")/../config.sh"

DATASET=$1
METHOD=$2
JOBS=${3:-1}

case $DATASET in
  kgp)              VCFS=("$DATA"/kgp/test_0.vcf.gz);                        LABELS=$DATA/labels/kgp;  BUILD=38 ;;
  hgdp)             VCFS=("$DATA"/hgdp/hgdp.vcf.gz);                         LABELS=$DATA/labels/hgdp; BUILD=38 ;;
  ukb)              VCFS=("$DATA"/ukb/ukb.vcf.gz);                           LABELS=$DATA/labels/ukb;  BUILD=37 ;;
  hgdp-single)      VCFS=("$SINGLE_VCFS"/*.vcf.gz);                          LABELS=$DATA/labels/hgdp; BUILD=38 ;;
  kgp-random-[1-9]) VCFS=("$DATA"/kgp/random/test_${DATASET#kgp-random-}.vcf.gz); LABELS=$DATA/labels/kgp; BUILD=38 ;;
  kgp-af-[1-5])     VCFS=("$DATA"/kgp/af/test_${DATASET#kgp-af-}.vcf.gz);    LABELS=$DATA/labels/kgp;  BUILD=38 ;;
  *) echo "Unknown dataset: $DATASET" >&2; exit 1 ;;
esac
if [[ $METHOD == *-ext && $DATASET != hgdp-single ]]; then
  echo "External frequencies are only used for single-sample datasets" >&2; exit 1
fi

OUT=$RESULTS/$DATASET/$METHOD
rm -rf "$OUT"
mkdir -p "$OUT"/{parts,logs,tmp}

# Contig name of chromosome X in a VCF (chrX if declared in the header, X otherwise)
contig() {
  if [[ $($BCFTOOLS view -h "$1" | grep -c '^##contig=<ID=chrX,') -gt 0 ]]; then echo chrX; else echo X; fi
}

run_zigo() {  # VCF NAME
  $ZIGO -i "$1" -o "$OUT/tmp/$2" --ped "$LABELS.ped" > "$OUT/logs/$2.log" 2>&1
  cp "$OUT/tmp/$2/results.sexcheck" "$OUT/parts/$2.txt"
}

run_plink() {  # VCF NAME [FRQ]
  local tmp=$OUT/tmp/$2
  # --split-x has to be its own --make-bed step in PLINK 1.9 (PAR -> chromosome XY)
  $PLINK --vcf "$1" --double-id --split-x b"$BUILD" no-fail --make-bed --out "$tmp" > /dev/null 2>&1
  # No --update-sex: with a known sex, PLINK sets male X hets to missing, which would leak the label into F
  # Position-based variant IDs (alleles sorted), to match the external frequency file; duplicates made unique
  awk 'BEGIN{OFS="\t"} {a = ($5 < $6) ? $5 : $6; b = ($5 < $6) ? $6 : $5; id = "X:"$4":"a":"b;
       if (seen[id]++) id = id "_" seen[id]; $2 = id; print}' "$tmp.bim" > "$tmp.bim.new"
  mv "$tmp.bim.new" "$tmp.bim"
  local freq=()
  [[ -n ${3:-} ]] && freq=(--read-freq "$3" --extract "$OUT/tmp/frq_ids.txt")
  $PLINK --bfile "$tmp" "${freq[@]}" --check-sex --out "$tmp" > /dev/null 2>&1 || true
  cat "$tmp".log > "$OUT/logs/$2.log"
  cp "$tmp.sexcheck" "$OUT/parts/$2.txt"
}

run_hail() {  # VCF NAME [FREQ_TSV]
  $HAIL "$1" "$OUT/parts/$2.txt" --reference-genome GRCh"$BUILD" ${3:+--freq-file "$3"} \
    --log "$OUT/logs/$2.hail.log" > "$OUT/logs/$2.log" 2>&1
}

run_bcftools() {  # VCF NAME [ext]
  local vcf=$1 c genome tag=GT af=()
  c=$(contig "$vcf")
  case $c$BUILD in X37) genome=b37 ;; X38) genome=b38 ;; chrX37) genome=hg19 ;; chrX38) genome=hg38 ;; esac
  if [[ -n ${3:-} ]]; then
    # Copy annotated with the 1KGP frequencies, keeping only the sites present in the panel
    mkdir -p "$ANNOTATED/$DATASET"
    vcf=$ANNOTATED/$DATASET/$2.vcf.gz
    $BCFTOOLS annotate -a "$FREQ_DIR/af.$c.vcf.gz" -c INFO/AF_1KGP:=INFO/AF --pair-logic exact "$1" -Ou \
      | $BCFTOOLS view -i 'INFO/AF_1KGP!="."' -Oz -o "$vcf" --write-index
    af=(--AF-tag AF_1KGP)
  fi
  # Genotype likelihoods when the VCF has them (the plugin default), genotypes otherwise
  [[ $($BCFTOOLS view -h "$vcf" | grep -c '^##FORMAT=<ID=PL,') -gt 0 ]] && tag=PL
  $BCFTOOLS +guess-ploidy "$vcf" -g "$genome" -t "$tag" "${af[@]}" -v > "$OUT/tmp/$2.txt" 2> "$OUT/logs/$2.log" \
    && mv "$OUT/tmp/$2.txt" "$OUT/parts/$2.txt"
}

run_peddy() {  # VCF NAME [N_SITES]
  $PEDDY "$1" "$LABELS.ped" "$OUT/parts/$2.txt" ${3:+--n-sites "$3"} > "$OUT/logs/$2.log" 2>&1
}

run_one() {  # VCF
  local name
  name=$(basename "$1" .vcf.gz)
  case $METHOD in
    zigo)         run_zigo "$1" "$name" ;;
    plink)        run_plink "$1" "$name" ;;
    plink-ext)    run_plink "$1" "$name" "$FREQ_DIR/af.frq" ;;
    hail)         run_hail "$1" "$name" ;;
    hail-ext)     run_hail "$1" "$name" "$FREQ_DIR/af.tsv" ;;
    bcftools)     run_bcftools "$1" "$name" ;;
    bcftools-ext) run_bcftools "$1" "$name" ext ;;
    peddy)        run_peddy "$1" "$name" ;;
    peddy-all)    run_peddy "$1" "$name" 100000000 ;;
    *) echo "Unknown method: $METHOD" >&2; exit 1 ;;
  esac
}

[[ $METHOD == plink-ext ]] && tail -n +2 "$FREQ_DIR/af.frq" | cut -f2 > "$OUT/tmp/frq_ids.txt"
for vcf in "${VCFS[@]}"; do $BCFTOOLS query -l "$vcf"; done > "$OUT/samples.txt"

start=$(date +%s.%N)
for vcf in "${VCFS[@]}"; do
  while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n || true; done
  run_one "$vcf" &
done
wait
echo "$(date +%s.%N) - $start" | bc -l > "$OUT/time.txt"

n_parts=$(ls "$OUT/parts" | wc -l)
# Keep the intermediate files only if some VCF failed
(( n_parts == ${#VCFS[@]} )) && rm -rf "$OUT/tmp"
echo "$DATASET $METHOD: $n_parts/${#VCFS[@]} VCFs processed in $(cat "$OUT/time.txt") s"
