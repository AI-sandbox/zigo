#!/usr/bin/env bash
# External allele frequencies from the 1KGP Reference Frequency Set (N=1,599; no test samples),
# in the format each competitor needs. Same SNPs and values for all three tools.
#   af.X.vcf.gz / af.chrX.vcf.gz : INFO/AF (bcftools --AF-tag), contig X or chrX
#   af.tsv                        : pos ref alt af (Hail)
#   af.frq                        : PLINK 1.9 --read-freq, ID = X:pos:allele1:allele2 (alleles sorted)
set -euo pipefail
source "$(dirname "$0")/../config.sh"
OUT=$FREQ_DIR
VCF=$DATA/kgp/reference_set.vcf.gz
mkdir -p "$OUT"

$BCFTOOLS view -v snps -m2 -M2 "$VCF" -Ou \
  | $BCFTOOLS +fill-tags -Ou -- -t AF,AN \
  | $BCFTOOLS view -G -i 'INFO/AN>0' -Oz -o "$OUT/af.X.vcf.gz" --write-index
echo "X chrX" > "$OUT/chr_rename.txt"
$BCFTOOLS annotate --rename-chrs "$OUT/chr_rename.txt" "$OUT/af.X.vcf.gz" -Oz -o "$OUT/af.chrX.vcf.gz" --write-index

$BCFTOOLS query -f '%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/AN\n' "$OUT/af.X.vcf.gz" > "$OUT/af.query.tmp"
cut -f1-4 "$OUT/af.query.tmp" > "$OUT/af.tsv"
awk 'BEGIN{OFS="\t"; print "CHR","SNP","A1","A2","MAF","NCHROBS"}
     {a = ($2 < $3) ? $2 : $3; b = ($2 < $3) ? $3 : $2; print 23, "X:"$1":"a":"b, $3, $2, $4, $5}' \
  "$OUT/af.query.tmp" > "$OUT/af.frq"
rm "$OUT/af.query.tmp"
echo "SNPs: $(wc -l < "$OUT/af.tsv")"
