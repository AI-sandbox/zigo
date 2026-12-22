"""Variant subsets of the 1KGP evaluation set (Figure S4 and the common-variant points of Figures 1 and 2).

random/test_K.vcf.gz (K = 1-9): 1/2^K of the variants, drawn at random independently for each K.
af/test_K.vcf.gz (K = 1-5): the 1/2^K of the variants with the highest MAF.
Usage: python data/make_subsets.py     (reads $ZIGO_WORK/data/kgp/test_0.vcf.gz)
"""
import os
import shlex
import subprocess
from pathlib import Path

import numpy as np

BCFTOOLS = shlex.split(os.environ.get("BCFTOOLS", "bcftools"))
KGP = Path(os.environ["ZIGO_WORK"]) / "data/kgp"
VCF = KGP / "test_0.vcf.gz"


def write(ids, out):
    out.parent.mkdir(parents=True, exist_ok=True)
    listing = out.with_name(out.name + ".ids")
    listing.write_text("\n".join(ids) + "\n")
    subprocess.run([*BCFTOOLS, "view", "-i", f"ID=@{listing}", "-Oz", "-o", str(out), "--write-index", str(VCF)], check=True)
    listing.unlink()


def main():
    np.random.seed(42)
    filled = subprocess.Popen([*BCFTOOLS, "+fill-tags", str(VCF), "-Ou", "--", "-t", "AF"], stdout=subprocess.PIPE)
    rows = subprocess.run([*BCFTOOLS, "query", "-f", "%ID\\t%AF\\n"], stdin=filled.stdout, capture_output=True, text=True,
                          check=True).stdout.splitlines()
    ids, af = zip(*(r.split("\t") for r in rows))
    af = np.array([0.0 if a == "." else float(a.split(",")[0]) for a in af])
    by_maf = np.argsort(-np.minimum(af, 1 - af), kind="stable")
    for k in range(1, 10):
        n = int(len(ids) / 2**k)
        write(np.random.choice(ids, size=n, replace=False), KGP / f"random/test_{k}.vcf.gz")
        if k <= 5:
            write([ids[i] for i in by_maf[:n]], KGP / f"af/test_{k}.vcf.gz")


if __name__ == "__main__":
    main()
