"""Cache the zygosity proportions of the real benchmark datasets, read with the current zigo reader.

Writes $ZIGO_WORK/features/<dataset>.npz with X (n, 3) proportions [hom-ref, het, hom-alt],
y (n,) with 0 = male, 1 = female (zigo convention) and sample_ids.

Usage: python data/genotype_counts.py [DATASET ...] [-t THREADS]
"""
import argparse
import csv
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from zigo.reader import read_vcf

WORK = Path(os.environ["ZIGO_WORK"])
OUT = WORK / "features"
DATA = WORK / "data"

# name -> (VCFs pooled into one npz, labels file)
DATASETS = {
    "kgp": ([DATA / "kgp/test_0.vcf.gz"], DATA / "labels/kgp.ped"),
    "hgdp": ([DATA / "hgdp/hgdp.vcf.gz"], DATA / "labels/hgdp.ped"),
    "ukb": ([DATA / "ukb/ukb.vcf.gz"], DATA / "labels/ukb.ped"),
    "hgdp-single": (sorted((DATA / "hgdp-single").glob("*.vcf.gz")), DATA / "labels/hgdp.ped"),
}
for k in range(1, 6):
    DATASETS[f"kgp-af-{k}"] = ([DATA / f"kgp/af/test_{k}.vcf.gz"], DATA / "labels/kgp.ped")


def read_labels(path):
    with open(path, newline="") as f:
        return {r["Individual ID"]: int(r["Gender"]) for r in csv.DictReader(f, delimiter="\t")
                if r["Gender"] in ("1", "2")}


def read_one(args):
    vcf, threads = args
    hist, vcf_data, _ = read_vcf(str(vcf), threads=threads)
    return hist, list(vcf_data.samples)


def build(name, threads, jobs):
    vcfs, ped = DATASETS[name]
    labels = read_labels(ped)
    with ProcessPoolExecutor(jobs) as ex:
        parts = list(ex.map(read_one, [(v, threads) for v in vcfs]))
    X = np.vstack([h for h, _ in parts]).astype(np.float64)
    ids = np.array([s for _, samples in parts for s in samples])
    keep = np.array([s in labels for s in ids])
    X, ids = X[keep], ids[keep]
    y = np.array([labels[s] - 1 for s in ids])  # PLINK 1/2 -> zigo 0 = male, 1 = female
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / f"{name}.npz", X=X, y=y, sample_ids=ids)
    print(f"{name}: {len(ids)} samples ({(y == 0).sum()} M, {(y == 1).sum()} F), {(~keep).sum()} unlabeled dropped")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("datasets", nargs="*", default=list(DATASETS))
    p.add_argument("-t", "--threads", type=int, default=8)
    p.add_argument("-j", "--jobs", type=int, default=16, help="VCFs read in parallel (HGDP-Single)")
    a = p.parse_args()
    for name in a.datasets:
        build(name, a.threads, a.jobs)
