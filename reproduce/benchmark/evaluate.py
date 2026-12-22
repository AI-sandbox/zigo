#!/usr/bin/env python3
"""
Evaluates the outputs of run.sh against the PED labels.

For each dataset and method (results/DATASET/METHOD), every sample of the dataset (samples.txt) with a known sex
counts once:
  - #Err:   predicted the opposite sex, or no result for the sample
  - #Indet: the method did not decide (PLINK SNPSEX = 0, Hail is_female = NA)
  - Bal. Acc.: mean over sexes of the fraction of correct calls (errors and undetermined are not correct)
  - AUC: of the method's continuous score (higher = male); samples without a score get the median score
Usage: evaluate.py [DATASET ...]
"""
import argparse
import csv
import math
import os
from pathlib import Path

from sklearn.metrics import roc_auc_score

WORK = Path(os.environ["ZIGO_WORK"])
RESULTS = WORK / "results"
LABELS = {d: WORK / f"data/labels/{d.split('-')[0]}.ped"
          for d in ["kgp", "hgdp", "ukb", "hgdp-single"] + [f"kgp-random-{k}" for k in range(1, 10)] +
          [f"kgp-af-{k}" for k in range(1, 6)]}
METHODS = ["hail", "hail-ext", "plink", "plink-ext", "bcftools", "bcftools-ext", "zigo", "peddy", "peddy-all"]

MALE, FEMALE, INDET = 1, 2, 0


def read_labels(path: Path) -> dict[str, int]:
    with open(path, newline="") as f:
        return {r["Individual ID"]: int(r["Gender"]) for r in csv.DictReader(f, delimiter="\t")
                if r["Gender"] in ("1", "2")}


# ----- Parsers: file -> {sample: (prediction, score)} -----

def parse_sexcheck(path: Path) -> dict[str, tuple[int, float]]:
    """zigo and PLINK .sexcheck: SNPSEX (0 = undetermined in PLINK) and F (P(male) in zigo)."""
    with open(path) as f:
        rows = [line.split() for line in f if line.strip()]
    col = {name: i for i, name in enumerate(rows[0])}
    return {r[col["IID"]]: (int(r[col["SNPSEX"]]), float(r[col["F"]])) for r in rows[1:]}


def parse_hail(path: Path) -> dict[str, tuple[int, float]]:
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pred = {"True": FEMALE, "False": MALE}.get(r["is_female"], INDET)
            score = float(r["f_stat"]) if r["f_stat"] not in ("", "NA", "nan") else math.nan
            out[r["s"]] = (pred, score)
    return out


def parse_bcftools(path: Path) -> dict[str, tuple[int, float]]:
    """+guess-ploidy -v: SEX lines with sample, M/F and score (column 7, > 0 = male)."""
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("SEX"):
                p = line.rstrip("\n").split("\t")
                out[p[1]] = (MALE if p[2] == "M" else FEMALE, float(p[6]))
    return out


def parse_peddy(path: Path) -> dict[str, tuple[int, float]]:
    """peddy_sex_check.py: prediction (0 = UNKNOWN) and -het_ratio."""
    with open(path, newline="") as f:
        return {r["sample"]: (int(r["prediction"]), float(r["score"])) for r in csv.DictReader(f, delimiter="\t")}


PARSERS = {"peddy": parse_peddy, "zigo": parse_sexcheck, "plink": parse_sexcheck, "hail": parse_hail, "bcftools": parse_bcftools}


def evaluate(dataset: str, method: str) -> dict:
    d = RESULTS / dataset / method
    labels = read_labels(LABELS[dataset])
    samples = [s for s in (d / "samples.txt").read_text().split() if s in labels]
    parse = PARSERS[method.split("-")[0]]
    preds = {}
    for part in sorted((d / "parts").glob("*.txt")):
        preds.update(parse(part))

    n_err = n_indet = n_missing = 0
    correct = {MALE: 0, FEMALE: 0}
    total = {MALE: 0, FEMALE: 0}
    y_true, scores = [], []
    for s in samples:
        sex = labels[s]
        total[sex] += 1
        pred, score = preds.get(s, (None, math.nan))
        if pred is None:
            n_missing += 1
            n_err += 1
        elif pred == INDET:
            n_indet += 1
        elif pred == sex:
            correct[sex] += 1
        else:
            n_err += 1
        y_true.append(int(sex == MALE))
        scores.append(score)

    known = sorted(x for x in scores if not math.isnan(x))
    median = known[len(known) // 2] if known else 0.0
    scores = [median if math.isnan(x) else x for x in scores]
    bal_acc = sum(correct[k] / total[k] for k in total if total[k]) / sum(1 for k in total if total[k])
    auc = roc_auc_score(y_true, scores) if len(set(y_true)) == 2 else math.nan
    time = float((d / "time.txt").read_text()) if (d / "time.txt").exists() else math.nan
    return {"method": method, "n": len(samples), "bal_acc": bal_acc, "auc": auc,
            "err": n_err, "indet": n_indet, "missing": n_missing, "time": time}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("datasets", nargs="*", default=list(LABELS))
    args = parser.parse_args()

    for dataset in args.datasets:
        print(f"\n## {dataset}")
        print("| Method | N | Bal. Acc. | AUC | #Err | #Indet | Time (s) |")
        print("|---|---|---|---|---|---|---|")
        for method in METHODS:
            if not (RESULTS / dataset / method / "samples.txt").exists():
                continue
            r = evaluate(dataset, method)
            missing = f" ({r['missing']} missing)" if r["missing"] else ""
            print(f"| {method} | {r['n']} | {r['bal_acc']:.4f} | {r['auc']:.4f} | {r['err']}{missing} "
                  f"| {r['indet']} | {r['time']:.1f} |")


if __name__ == "__main__":
    main()
