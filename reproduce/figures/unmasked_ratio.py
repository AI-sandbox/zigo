"""Het/hom-alt ratio of the cohort males after adding back the hets that gnomAD masked (unmask_reads.sh).
Usage: python figures/unmasked_ratio.py"""
import numpy as np
import pandas as pd

from common import load, st

u = pd.read_csv(st.WORK / "results/unmasked_counts.tsv", sep="\t")
m = pd.read_csv(st.CODE / "data/sample_meta.tsv", sep="\t").set_index("sample").gnomad_karyotype
u["k"] = u["sample"].map(m)
u = u[u["sample"].isin(set(load("kgp")[2]) | set(load("hgdp")[2]))]
ctrl = ["HG03511", "HG02869", "HG03456", "HGDP01208"]
for f, g in u.groupby("filter"):
    c = g[g["sample"].isin(ctrl)].set_index("sample")
    print("\n==", f, "\ncontrols with diploid calls: share of the called hets that meet each criterion")
    print(pd.DataFrame(dict(het=c.het, strict=c.het_strict / c.het, loose=c.het_loose / c.het, ratio=c.het / c.hom_alt)).round(3))
    x = g[g.k == "XY"]
    for w in ("miss_het", "miss_loose"):
        r = (x[w] / x.hom_alt).values
        o = np.argsort(-r)[:6]
        print(w, len(r), "median %.4f p99 %.4f" % (np.median(r), np.quantile(r, .99)), "> 0.113:", (r > .11345).sum(), "> 0.046:", (r > .046).sum(),
              [(x["sample"].iloc[i], round(r[i], 3)) for i in o])
