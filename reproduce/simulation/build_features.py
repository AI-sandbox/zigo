"""Genotype proportions of simulated males and females, computed from the stdpopsim tree sequence.

Only biallelic SNPs of the non-PAR region of chrX (2,781,480-154,931,043).
  joint view   each site polarized to its major allele in the simulated cohort, for MAF > 0 and 14 MAF thresholds
  single view  genotypes compared with the haplotype of a held-out individual, which acts as the reference genome;
               hom-ref calls are dropped
Errors: an allele flips with probability err * 4pq, with p the cohort frequency of the site. In males only the
duplicated copy can flip.

Usage: python simulation/build_features.py     (reads $ZIGO_WORK/simulation/trees.ts, see simulate.sh)
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import tskit

OUT = Path(os.environ["ZIGO_WORK"]) / "simulation"
TREES = OUT / "trees.ts"
NONPAR = (2781480, 154931043)
MAF_THRESHOLDS = [0.0, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1, 0.2, 0.3, 0.4, 0.48, 0.495, 0.498]
CHUNK = 2_000_000  # bp per worker task


def setup(n_ind, n_pop_ind, args):
    """Sex, cohort / reference split and reference haplotypes per sample (deterministic)."""
    rng = np.random.default_rng(args.seed)
    # Held-out reference individuals, the same number from each population
    ref_ind = np.concatenate([rng.choice(np.arange(p * n_pop_ind, (p + 1) * n_pop_ind), args.n_ref // 3, replace=False)
                              for p in range(3)])
    cohort = np.setdiff1d(np.arange(n_ind), ref_ind)
    male = rng.random(len(cohort)) < 0.5
    ref_haps = np.concatenate([2 * ref_ind, 2 * ref_ind + 1])
    ref_choice = np.stack([rng.choice(ref_haps, args.n_ref_per_sample, replace=False) for _ in cohort])
    return cohort, male, ref_choice


def process_chunk(task):
    left, right, args, setup_data = task
    cohort, male, ref_choice = setup_data
    ts = tskit.load(TREES)
    left, right = max(left, NONPAR[0]), min(right, NONPAR[1] + 1)
    n_thr, n = len(MAF_THRESHOLDS), len(cohort)
    joint = np.zeros((n_thr, n, 3), dtype=np.int64)
    single = np.zeros((ref_choice.shape[1], n, 3), dtype=np.int64)
    if left >= right:
        return joint, single, 0

    rows = []
    for v in ts.variants(left=left, right=right):
        if len(v.alleles) == 2 and v.alleles[1] is not None:
            rows.append(v.genotypes.astype(np.int8))
    if not rows:
        return joint, single, 0
    H = np.stack(rows)  # (sites, haplotypes), 0 = ancestral
    a1, a2 = H[:, 2 * cohort], H[:, 2 * cohort + 1]
    a2 = np.where(male, a1, a2)  # males: hemizygous, first allele duplicated

    rng = np.random.default_rng([args.seed, int(left)])
    p = (a1.sum(1) + (a2 * ~male).sum(1)) / (n + (~male).sum())  # true allele frequency (X chromosomes)
    prob = (args.err * 4 * p * (1 - p))[:, None]
    flip2 = rng.random(a2.shape) < prob
    flip1 = (rng.random(a1.shape) < prob) & ~male  # males: error only on the duplicated allele
    g1, g2 = a1 ^ flip1, a2 ^ flip2
    d = g1 + g2  # observed dosage (sites, n)

    # Joint view: cohort MAF on the observed genotypes, per-site polarization to the major allele
    af = d.sum(1) / (2 * n)
    maf = np.minimum(af, 1 - af)
    d_pol = np.where((af > 0.5)[:, None], 2 - d, d)
    for k, t in enumerate(MAF_THRESHOLDS):
        keep = maf > 0 if t == 0 else maf >= t
        dk = d_pol[keep]
        for c in range(3):
            joint[k, :, c] = (dk == c).sum(0)

    # Single view: mismatches against the reference haplotype of each sample
    for j in range(ref_choice.shape[1]):
        ref = H[:, ref_choice[:, j]]  # (sites, n)
        mism = (g1 != ref).astype(np.int8) + (g2 != ref)
        single[j, :, 1] = (mism == 1).sum(0)
        single[j, :, 2] = (mism == 2).sum(0)
    return joint, single, len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--err", type=float, default=0.02)
    ap.add_argument("--n-ref", type=int, default=30, help="held-out individuals whose haplotypes act as reference genomes")
    ap.add_argument("--n-ref-per-sample", type=int, default=len(MAF_THRESHOLDS),
                    help="single-view rows per sample, each with a different reference haplotype")
    ap.add_argument("--seed", type=int, default=2003)
    ap.add_argument("-j", "--jobs", type=int, default=64)
    args = ap.parse_args()

    ts = tskit.load(TREES)
    n_ind = ts.num_individuals
    setup_data = setup(n_ind, n_ind // 3, args)
    cohort, male, _ = setup_data
    tasks = [(l, l + CHUNK, args, setup_data) for l in range(0, int(ts.sequence_length), CHUNK)]
    with ProcessPoolExecutor(args.jobs) as ex:
        parts = list(ex.map(process_chunk, tasks))
    joint = sum(p[0] for p in parts)
    single = sum(p[1] for p in parts)
    n_sites = sum(p[2] for p in parts)

    n = len(cohort)
    y_sample = (~male).astype(int)  # 0 = male, 1 = female
    blocks = []  # (counts, view, maf threshold)
    for k, t in enumerate(MAF_THRESHOLDS):
        blocks.append((joint[k], "joint", t))
    for j in range(single.shape[0]):
        blocks.append((single[j], "single", np.nan))

    counts = np.concatenate([b[0] for b in blocks])
    X = counts / counts.sum(1, keepdims=True)
    out = OUT
    np.save(out / "X.npy", X.astype(np.float32))
    np.save(out / "counts.npy", counts)
    np.save(out / "y.npy", np.tile(y_sample, len(blocks)))
    np.save(out / "views.npy", np.concatenate([[b[1]] * n for b in blocks]))
    np.save(out / "maf.npy", np.concatenate([[b[2]] * n for b in blocks]))
    (out / "args.txt").write_text(f"{vars(args)}\nbiallelic non-PAR sites: {n_sites}\ncohort: {n} ({male.sum()} M)\n")
    print(f"{out}: {len(X)} rows, {n_sites} sites, cohort {n} ({male.sum()} M)")


if __name__ == "__main__":
    main()
