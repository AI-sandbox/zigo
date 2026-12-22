#!/usr/bin/env bash
# HGDP-Single: calls chromosome X of one HGDP sample on its own, as diploid whatever its sex (no GVCF, no joint genotyping).
# Usage: call_sample.sh ROW     (row of hgdp_single_manifest.tsv, 1-100: sample, recorded sex 1 = M / 2 = F, CRAM URL)
# REF: GRCh38_full_analysis_set_plus_decoy_hla.fa, indexed (.fai, .dict)
set -euo pipefail
source "$(dirname "$0")/../config.sh"
: "${REF:?set REF to the reference FASTA}"
THREADS=${THREADS:-16}
read -r ID SEX URL < <(sed -n "${1}p" "$CODE/data/hgdp_single_manifest.tsv")
CRAM=$ZIGO_WORK/crams/$ID.chrX.cram
mkdir -p "$ZIGO_WORK/crams" "$SINGLE_VCFS"

# 1. Reads of chromosome X only, streamed from IGSR; retried, because the connection may fail
if [[ ! -s $CRAM.crai ]]; then
  for try in 1 2 3 4 5; do
    $SAMTOOLS view -@ "$THREADS" -C -T "$REF" -o "$CRAM.part" "$URL" chrX && break
    [[ $try == 5 ]] && exit 1
    sleep $((60 * try))
  done
  mv "$CRAM.part" "$CRAM"
  $SAMTOOLS index "$CRAM"
fi

# 2. Variant calling with the default settings
$GATK --java-options "-Xmx16g" HaplotypeCaller -R "$REF" -I "$CRAM" -L chrX \
  -O "$SINGLE_VCFS/$ID.vcf.gz" --native-pair-hmm-threads "$THREADS"
