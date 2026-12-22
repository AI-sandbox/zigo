#!/usr/bin/env bash
# Wall-clock benchmark: each tool from VCF to result, with the same number of threads.
# Inputs are copied to the node's local disk; one untimed warm-up round (file and Python/Java caches),
# then REPS rounds with the tools in rotating order. Single-sample: the 100 VCFs one after another.
# Usage: timing.sh DATASET [REPS]     (DATASET: kgp | hgdp | ukb | hgdp-single)
#        TOOLS="zigo plink bcftools" timing.sh ... to time only some tools; SUFFIX=x writes DATASET.x.tsv instead
#        THREAD_LIST="8" to time only 8 threads; peddy-all: peddy with every X site
#        hail-session: Hail started once for all the VCFs (as in a notebook) instead of once per VCF
# Output: results/timing/DATASET[.SUFFIX].tsv  (dataset, tool, threads, rep, wall_s, user_s, sys_s, max_rss_kb)
set -euo pipefail
source "$(dirname "$0")/../config.sh"
export BCFTOOLS   # in the paper: a native build (1.13), so that container start-up is not timed

DATASET=$1
REPS=${2:-5}
case $DATASET in
  kgp)         SRC=("$DATA"/kgp/test_0.vcf.gz);                BUILD=38; REGION=X:2781480-155701381;    THREADS="1 8"; LABELS=$DATA/labels/kgp.ped ;;
  hgdp)        SRC=("$DATA"/hgdp/hgdp.vcf.gz);                 BUILD=38; REGION=X:2781480-155701381;    THREADS="1 8"; LABELS=$DATA/labels/hgdp.ped ;;
  ukb)         SRC=("$DATA"/ukb/ukb.vcf.gz);                       BUILD=37; REGION=X:2699521-154931043;    THREADS="1 8"; LABELS=$DATA/labels/ukb.ped ;;
  hgdp-single) SRC=("$SINGLE_VCFS"/*.vcf.gz); BUILD=38; REGION=chrX:2781480-155701381; THREADS="1";   LABELS=$DATA/labels/hgdp.ped ;;
  *) echo "Unknown dataset: $DATASET" >&2; exit 1 ;;
esac
read -ra TOOLS <<< "${TOOLS:-zigo plink bcftools hail peddy peddy-all}"   # tools to time (env TOOLS to override)
THREADS=${THREAD_LIST:-$THREADS}   # env THREAD_LIST="8" to time one thread count only

W=$(mktemp -d "${TMPDIR:-/tmp}/sexcheck-timing.XXXXXX")
trap 'rm -rf "$W" 2>/dev/null || { sleep 5; rm -rf "$W"; }' EXIT   # retry: Hail's JVM may still be writing on exit
mkdir -p "$W/in" "$W/out"
for v in "${SRC[@]}"; do
  cp "$v" "$W/in/"
  for ix in "$v".tbi "$v".csi; do if [[ -e $ix ]]; then cp "$ix" "$W/in/"; fi; done
done
export W BUILD REGION ZIGO PLINK HAIL PEDDY LABELS

# Runs TOOL with THREADS threads on every input VCF
run_tool() {
  set -o pipefail
  local tool=$1 t=$2 v n
  for v in "$W"/in/*.vcf.gz; do
    n=$W/out/$(basename "$v" .vcf.gz)
    case $tool in
      zigo)
        $ZIGO -i "$v" -o "$n.zigo" -t "$t" > /dev/null 2>&1 || echo "FAILED zigo $v" >&2 ;;
      plink)
        $PLINK --vcf "$v" --double-id --split-x b"$BUILD" no-fail --make-bed --threads "$t" --out "$n" > /dev/null 2>&1
        $PLINK --bfile "$n" --check-sex --threads "$t" --out "$n" > /dev/null 2>&1 || true ;;
      bcftools)
        local tag=GT
        [[ $($BCFTOOLS view -h "$v" | grep -c '^##FORMAT=<ID=PL,') -gt 0 ]] && tag=PL
        # --threads N adds N decompression threads to the main one
        $BCFTOOLS view --threads $((t - 1)) -r "$REGION" -Ou "$v" | $BCFTOOLS +guess-ploidy -t "$tag" - > "$n.ploidy" \
          || echo "FAILED bcftools $v" >&2 ;;
      hail)
        $HAIL "$v" "$n.hail.tsv" --reference-genome GRCh"$BUILD" --cores "$t" --log "$n.hail.log" > /dev/null 2>&1 \
          || echo "FAILED hail $v" >&2 ;;
      peddy)  # single-threaded: the thread count is ignored; default settings (first 10,000 X sites)
        $PEDDY "$v" "$LABELS" "$n.peddy.tsv" > /dev/null 2>&1 || echo "FAILED peddy $v" >&2 ;;
      peddy-all)  # single-threaded, every X site
        $PEDDY "$v" "$LABELS" "$n.peddy.tsv" --n-sites 100000000 > /dev/null 2>&1 || echo "FAILED peddy-all $v" >&2 ;;
      hail-session)
        $HAIL --out-dir "$W/out" "$W"/in/*.vcf.gz --reference-genome GRCh"$BUILD" --cores "$t" --driver-memory 8g \
          --log "$W/out/session.hail.log" > /dev/null 2>&1 || echo "FAILED hail-session" >&2
        return ;;
    esac
  done
}
export -f run_tool

OUT=$RESULTS/timing/$DATASET${SUFFIX:+.$SUFFIX}.tsv
mkdir -p "$RESULTS/timing"
printf "dataset\ttool\tthreads\trep\twall_s\tuser_s\tsys_s\tmax_rss_kb\n" > "$OUT"
for rep in $(seq 0 "$REPS"); do
  for i in "${!TOOLS[@]}"; do
    tool=${TOOLS[$(( (i + rep) % ${#TOOLS[@]} ))]}
    for t in $THREADS; do
      cat "$W"/in/* > /dev/null
      /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$W/time.txt" bash -c "run_tool $tool $t"
      (( rep > 0 )) && printf "%s\t%s\t%s\t%s\t%s\n" "$DATASET" "$tool" "$t" "$rep" "$(cat "$W/time.txt")" >> "$OUT"
      echo "[$(date +%T)] rep $rep $tool t=$t: $(cut -f1 "$W/time.txt") s"
    done
  done
done
