"""Runs the sex check of peddy (Ped.sex_check, default settings) on one VCF.

peddy needs a PED file: one is written for the samples of the VCF, with their sex from LABELS
(-9 when unknown; peddy's prediction does not use it). Output TSV, one row per sample:
sample, prediction (1 = male, 2 = female, 0 = UNKNOWN), score (-het_ratio, larger = more male),
and the counts behind it.

Usage: peddy_sex_check.py VCF LABELS.ped OUT.tsv [--n-sites N] [--cutoff C]
"""
import argparse
import csv
import os
import tempfile

from cyvcf2 import VCF
from peddy import Ped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf")
    ap.add_argument("labels")
    ap.add_argument("out")
    ap.add_argument("--n-sites", type=int, default=10000, help="peddy default: first 10000 X sites")
    ap.add_argument("--cutoff", type=float, default=0.6, help="peddy default het_ratio cutoff")
    a = ap.parse_args()

    with open(a.labels, newline="") as f:
        sex = {r["Individual ID"]: r["Gender"] for r in csv.DictReader(f, delimiter="\t")}
    samples = VCF(a.vcf).samples
    fd, ped = tempfile.mkstemp(suffix=".ped")
    with os.fdopen(fd, "w") as f:
        for s in samples:
            f.write(f"{s}\t{s}\t0\t0\t{sex[s] if sex.get(s) in ('1', '2') else '-9'}\t-9\n")
    try:
        df = Ped(ped).sex_check(a.vcf, n_sites=a.n_sites, cutoff=a.cutoff)
    finally:
        os.unlink(ped)

    pred = {"male": 1, "female": 2}
    with open(a.out, "w") as f:
        f.write("sample\tprediction\tscore\thom_ref\thet\thom_alt\thet_ratio\n")
        for _, r in df.iterrows():
            p = pred.get(str(r["predicted_sex"]), 0)
            f.write(f"{r['sample_id']}\t{p}\t{-r['het_ratio']}\t{r['hom_ref_count']}\t{r['het_count']}\t"
                    f"{r['hom_alt_count']}\t{r['het_ratio']}\n")


if __name__ == "__main__":
    main()
