"""Writes the generated table rows to $ZIGO_WORK/tables: accuracy (Table 1), run time (Table 2), per-sex recall and
precision (Table S3), misclassified samples (Table S4) and samples with an unusual karyotype (Table S5).
Usage: python figures/tables.py     (after bench.py)
"""
import json
import sys

import numpy as np
import pandas as pd

import style as st
from common import RESULTS, labels, load, timing

sys.path.insert(0, str(st.CODE / "benchmark"))
import evaluate as ev  # noqa: E402

OUT = st.WORK / "tables"
OUT.mkdir(parents=True, exist_ok=True)
B = json.loads((st.WORK / "results/benchmark.json").read_text())
DS = [("kgp", "1KGP"), ("hgdp", "HGDP"), ("ukb", "UKB"), ("hgdp-single", "HGDP-Single")]
TOOLS = [("Zigo", "zigo"), ("BCFtools", "bcftools"), ("PLINK", "plink"), ("Hail", "hail"), ("peddy", "peddy"),
         ("peddy, all sites", "peddy-all")]
EXT = [("BCFtools, ext.\\ AF", "bcftools-ext"), ("PLINK, ext.\\ AF", "plink-ext"), ("Hail, ext.\\ AF", "hail-ext")]
META = pd.read_csv(st.CODE / "data/sample_meta.tsv", sep="\t").set_index("sample")


def write(name, lines):
    (OUT / name).write_text("\n".join(lines) + "\n")
    print("written", name)


def accuracy():
    best = {ds: min(B[f"{ds}/{m}"]["err"] for _, m in TOOLS) for ds, _ in DS}

    def cells(ds, m):
        r = B.get(f"{ds}/{m}")
        if r is None:
            return ["--"] * 4
        err = f"\\textbf{{{r['err']}}}" if r["err"] == best[ds] else str(r["err"])
        return [f"{r['bal_acc']:.3f}", f"{r['auc']:.3f}", err, str(r["indet"])]

    row = lambda name, m: " & ".join([name] + sum((cells(ds, m) for ds, _ in DS), [])) + " \\\\"
    write("table_accuracy_rows.tex", [row(*t) for t in TOOLS] + ["\\addlinespace"] + [row(*t) for t in EXT])


def runtime():
    t = timing()
    vals = {m: [None if ds == "hgdp-single" and m in ("hail", "peddy", "peddy-all") else t[ds].get(m) for ds, _ in DS]
            for _, m in TOOLS}
    best = [min(v[j] for m, v in vals.items() if v[j] is not None and m != "peddy") for j in range(4)]
    lines = []
    for name, m in TOOLS:
        c = ["--" if v is None else f"\\textbf{{{v:.1f}}}" if v == best[j] and m != "peddy" else f"{v:.1f}"
             for j, v in enumerate(vals[m])]
        lines.append(" & ".join([name + ("$^{b}$" if m == "peddy" else "")] + c) + " \\\\")
    write("table_runtime_rows.tex", lines)


def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z / d * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return max(0, c - h), min(1, c + h)


def per_sex():
    """Recall per recorded sex (undetermined calls are not correct) and precision per call, Wilson 95% CI."""
    lines = []
    for ds, title in DS:
        lab = labels(ds)
        lab.index = lab.index.astype(str)
        lines.append(f"\\multicolumn{{5}}{{@{{}}l}}{{\\textit{{{title}}}}} \\\\")
        for name, m in TOOLS + (EXT if ds == "hgdp-single" else []):
            d = RESULTS / ds / m
            pred = {}
            for part in sorted((d / "parts").glob("*.txt")):
                pred.update(ev.PARSERS[m.split("-")[0]](part))
            s = [x for x in (d / "samples.txt").read_text().split() if x in lab.index and lab[x] in (1, 2)]
            y, p = np.array([lab[x] for x in s]), np.array([pred[x][0] for x in s])
            r = B[f"{ds}/{m}"]
            assert ((p != y) & (p != 0)).sum() == r["err"] and (p == 0).sum() == r["indet"]
            cells = []
            for num, den in [(((p == k) & (y == k)).sum(), (y == k).sum()) for k in (1, 2)] + \
                            [(((p == k) & (y == k)).sum(), (p == k).sum()) for k in (1, 2)]:
                if den == 0:
                    cells.append("--")
                    continue
                lo, hi = wilson(num, den)
                cells.append(f"{num / den:.3f} ({lo:.3f}--{hi:.3f})")
            lines.append(" & ".join([name] + cells) + " \\\\")
        lines.append("\\addlinespace")
    write("table_persex_rows.tex", lines[:-1])


def cohort(ds):
    X, y, ids = load({"kgp": "kgp"}.get(ds, ds))
    d = pd.DataFrame(dict(sex=np.where(y == 0, "male", "female"), ratio=X[:, 1] / X[:, 2]), index=ids)
    return d.join(META)


def errors():
    keys = [("Z", "zigo"), ("B", "bcftools"), ("P", "plink"), ("H", "hail"), ("p", "peddy"), ("pa", "peddy-all")]
    lines = []
    for ds, title in DS[:2]:
        c = cohort(ds)
        lines.append(f"\\multicolumn{{6}}{{@{{}}l}}{{\\textit{{{title}}}}} \\\\")
        for s in sorted({s for _, m in keys for s in B[f"{ds}/{m}"]["errors"]}):
            by = ", ".join(k for k, m in keys if s in B[f"{ds}/{m}"]["errors"])
            r = c.loc[s]
            lines.append(f"{s} & {r.population} & {r.sex} & {r.gnomad_karyotype} & {r.ratio:.3f} & {by} \\\\")
    write("table_errors_rows.tex", lines)


def karyotypes():
    """Samples of the two WGS cohorts whose gnomAD karyotype is not the usual one of their recorded sex."""
    lines = []
    for ds, title in DS[:2]:
        c = cohort(ds)
        c = c[c.gnomad_karyotype != c.sex.map({"male": "XY", "female": "XX"})].sort_values("ratio")
        lines.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\textit{{{title}}}}} \\\\")
        for s, r in c.iterrows():
            lines.append(f"{s} & {r.population} & {r.sex} & {r.gnomad_karyotype} & {r.x_ploidy:.2f} & {r.y_ploidy:.2f} & "
                         f"{r.ratio:.3f} \\\\")
    write("table_karyotype_rows.tex", lines)


if __name__ == "__main__":
    accuracy()
    runtime()
    per_sex()
    errors()
    karyotypes()
