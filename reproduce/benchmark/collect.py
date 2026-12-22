"""Caches the benchmark metrics (evaluate.py) for every dataset and method, plus per-sample
errors, into results/benchmark.json. Figures and tables read this file.
Usage: python benchmark/collect.py
"""
import json

import evaluate as ev

DATASETS = ["kgp", "hgdp", "ukb", "hgdp-single"] + [f"kgp-random-{k}" for k in range(1, 10)] + \
           [f"kgp-af-{k}" for k in range(1, 6)]
METHODS = ["plink", "plink-ext", "hail", "hail-ext", "bcftools", "bcftools-ext", "peddy", "peddy-all", "zigo"]


def errors(dataset, method):
    d = ev.RESULTS / dataset / method
    labels = ev.read_labels(ev.LABELS[dataset])
    parse = ev.PARSERS[method.split("-")[0]]
    preds = {}
    for part in sorted((d / "parts").glob("*.txt")):
        preds.update(parse(part))
    return sorted(s for s, sex in labels.items() if s in preds and preds[s][0] not in (sex, ev.INDET))


def main():
    out = {}
    for ds in DATASETS:
        for m in METHODS:
            if (ev.RESULTS / ds / m / "samples.txt").exists():
                r = ev.evaluate(ds, m)
                r["errors"] = errors(ds, m)
                out[f"{ds}/{m}"] = r
                print(ds, m, r["err"], r["indet"], r["errors"][:8])
    (ev.WORK / "results/benchmark.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
